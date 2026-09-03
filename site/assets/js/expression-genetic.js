/* Expression vs genetic change. Port of single_gene_mut_cpn.R and its UI.

   One deliberate change from production. The R code joins expression to the
   mutation calls with a plain merge(), an inner join, so only mutated samples
   reach the plot; the lines that would have labelled the rest Wild_Type are
   commented out at single_gene_mut_cpn.R:74-76. That leaves a module named
   "expression vs genetic change" showing mutant samples only, with nothing to
   compare them against, while BoxPlot.R still carries a Wild_Type level and a
   Wild_Type colour and the page's own tips text promises mutation cases shown
   "in a different color" against their cohort. We restore the wild-type arm.

   Wild type means assayed and not called, not merely absent: a sample counts
   only if the master table flags it as having mutation data. Copy number needs
   no such rule, since its source is a complete gene x sample grid and a sample
   outside that grid was never assayed. */
(async function () {
  'use strict';
  const { loadTable, loadJSON, loadExpression, boxPlot, isMissing, log2p,
          message, autocomplete, downloadCSV, downloadPlot, levels } = PCAT;
  PCAT.chrome();
  const el = id => document.getElementById(id);

  const [models, muts, cpn, store] = await Promise.all([
    loadTable('models'), loadTable('mutations'), loadJSON('cpn'), loadExpression('pptc'),
  ]);
  const DISEASE = 'histology';

  const clin = new Map();
  for (const r of models.rows) clin.set(models.get(r, 'sample_id'), models.obj(r));
  const mutAssayed = new Set(models.rows
    .filter(r => models.get(r, 'mutation') === '1')
    .map(r => models.get(r, 'sample_id')));
  const cpnGenes = new Set(cpn.genes);

  const diseases = [...new Set(models.rows.map(r => models.get(r, DISEASE)))]
    .filter(v => !isMissing(v)).sort();
  el('disease').innerHTML = ['pan-cancer', ...diseases]
    .map(d => `<option>${PCAT.esc(d)}</option>`).join('');

  const ac = autocomplete(el('gene'), { onPick: draw, onCommit: draw });

  /** The gene list depends on the mode: only genes on the copy number panel, or
      only genes with a mutation call, can be plotted. */
  function setGenes() {
    const mode = el('mode').value;
    const pool = mode === 'copy number'
      ? cpn.genes.filter(g => store.has(g))
      : [...muts.by('gene_name').keys()].filter(g => store.has(g));
    pool.sort();
    ac.setItems(pool, `${pool.length.toLocaleString()} genes with expression and ${mode} data`);
  }
  setGenes();

  el('mode').onchange = () => { setGenes(); draw(); };
  el('example').onclick = e => { e.preventDefault(); ac.set('CDKN2A'); draw(); };

  // A gene handed over from the portal entry field (analysis.html, ?gene=). Case
  // is normalised against the expression store so a lowercase symbol resolves;
  // ac.set() flags in the box itself anything the picker does not carry. The
  // draw() at the end of this function picks the value up, so do not call it
  // here: current is still in its temporal dead zone at this point.
  const seed = (PCAT.param('gene') || '').trim();
  if (seed) {
    const u = seed.toUpperCase();
    ac.set(store.genes.find(g => g.toUpperCase() === u) || seed);
  }
  el('minSize').oninput = () => { el('minSizeVal').textContent = el('minSize').value; draw(); };
  for (const id of ['disease', 'logScale', 'noJitter']) el(id).onchange = draw;

  let current = null;

  /** Status of every assayed sample for this gene: sample -> {group, hover}. */
  function callsFor(gene, mode) {
    const out = new Map();
    if (mode === 'copy number') {
      if (!cpnGenes.has(gene)) return null;
      for (const s of cpn.samples) out.set(s, { group: '0', hover: `${s}<br>copy number 0` });
      for (const [si, v] of (cpn.calls[gene] || [])) {
        out.set(cpn.samples[si], {
          group: String(v), hover: `${cpn.samples[si]}<br>copy number ${v}`,
        });
      }
      return out;
    }
    const rows = muts.lookup('gene_name', gene);
    if (!rows.length) return null;
    for (const s of mutAssayed) out.set(s, { group: 'Wild_Type', hover: `${s}<br>Wild_Type` });
    for (const r of rows) {
      const o = muts.obj(r);
      // One call per sample, keeping the first, as !duplicated() does.
      if (out.get(o.sample_id) && out.get(o.sample_id).group !== 'Wild_Type') continue;
      out.set(o.sample_id, {
        group: o.mut_group,
        hover: [o.sample_id, o.mut_group, o.variant_type, o.hgvsp_short,
          `t_alt ${o.t_alt_count} / t_ref ${o.t_ref_count}`]
          .filter(v => v != null && v !== '').join('<br>'),
      });
    }
    return out;
  }

  async function draw() {
    const gene = ac.value();
    const mode = el('mode').value;
    const disease = el('disease').value;
    el('downloadPlot').disabled = el('downloadData').disabled = true;
    current = null;

    if (!gene) { message(el('status'), 'please input a gene', 'info'); Plotly.purge(el('plot')); return; }

    const values = await store.values(gene);
    if (!values) {
      message(el('status'), 'gene expression is not available in this DB', 'error');
      Plotly.purge(el('plot')); return;
    }
    const calls = callsFor(gene, mode);
    if (!calls) {
      message(el('status'), mode === 'copy number'
        ? 'this gene is not available for copy number analysis'
        : 'this gene does not have mutations in this DB', 'error');
      Plotly.purge(el('plot')); return;
    }
    el('status').innerHTML = '';

    const log = el('logScale').checked;
    const points = [];
    store.samples.forEach((s, i) => {
      const row = clin.get(s), call = calls.get(s);
      if (!row || !call) return;
      if (disease !== 'pan-cancer' && row[DISEASE] !== disease) return;
      points.push({
        sample: s,
        value: log ? log2p(values[i]) : values[i],
        disease: row[DISEASE],
        group: call.group,
        hover: call.hover,
        ...(disease === 'pan-cancer' ? { x: row[DISEASE] } : {}),
      });
    });

    const cn = mode === 'copy number';
    const drawn = boxPlot(el('plot'), {
      points,
      ylabel: `${gene} Expression ${log ? 'log2(FPKM+0.1)' : '(FPKM)'}`,
      xlabel: disease === 'pan-cancer' ? DISEASE : mode,
      groupLabel: mode,
      groupLevels: cn ? levels.CPN_LEVELS : levels.MUT_LEVELS,
      colors: cn ? levels.CPN_COLORS : levels.MUT_COLORS,
      minGroupSize: +el('minSize').value,
      ascending: true,
      jitter: !el('noJitter').checked,
      // createBox skips the median reorder for copy number plots, leaving the
      // cohorts in their own order; mutation plots are reordered ascending.
      orderLevels: !cn,
    });

    if (drawn.empty) {
      message(el('status'), 'no enough data for box plot', 'error');
      Plotly.purge(el('plot')); return;
    }
    current = { gene, mode, rows: drawn.rows };
    el('downloadPlot').disabled = el('downloadData').disabled = false;
  }

  const slug = () => `${current.gene}_${current.mode.replace(' ', '_')}`;
  el('downloadData').onclick = () => {
    if (!current) return;
    downloadCSV(`pcat_genetic_${slug()}.csv`,
      ['sample_id', 'histology', current.gene, current.mode],
      current.rows.map(p => [p.sample, p.disease, p.value, p.group]));
  };
  el('downloadPlot').onclick = () => { if (current) downloadPlot(el('plot'), `pcat_genetic_${slug()}`); };

  draw();
})();
