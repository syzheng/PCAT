/* Drug response. Port of single_gene_preclinical.R and its UI.

   Expression of one gene against the response level of one drug, with each point
   coloured by that gene's mutation status unless the indicators are switched off.

   Two notes on fidelity. The drug list is filtered the way get_ava_features did:
   a drug is offered only if its tested models show more than one response level,
   which drops 7 of the 79. And, as on the genetic-change page, the R code inner
   joins the mutation table, so switching the indicators on silently reduced the
   plot to mutated samples; here the unmutated assayed models stay in as
   Wild_Type. Response level 0 is "not tested" and is already absent from the
   export, matching the R code's own filter. */
(async function () {
  'use strict';
  const { loadTable, loadExpression, boxPlot, isMissing, log2p, message,
          autocomplete, downloadCSV, downloadPlot, levels, esc } = PCAT;
  PCAT.chrome();
  const el = id => document.getElementById(id);

  const LEVEL = { 1: 'PD1', 2: 'PD2', 3: 'SD', 4: 'PR', 5: 'CR', 6: 'MCR' };

  const [models, drugs, resp, muts, store] = await Promise.all([
    loadTable('models'), loadTable('drugs'), loadTable('drug_response'),
    loadTable('mutations'), loadExpression('pptc'),
  ]);
  const DISEASE = 'histology';

  const clin = new Map();
  for (const r of models.rows) clin.set(models.get(r, 'sample_id'), models.obj(r));
  const mutAssayed = new Set(models.rows
    .filter(r => models.get(r, 'mutation') === '1')
    .map(r => models.get(r, 'sample_id')));
  const mechanism = new Map(drugs.rows.map(r => [drugs.get(r, 'drug_id'), drugs.obj(r)]));

  // sample -> level, per drug; only drugs with more than one observed level.
  const byDrug = new Map();
  for (const r of resp.rows) {
    const d = resp.get(r, 'drug_id');
    if (!byDrug.has(d)) byDrug.set(d, new Map());
    byDrug.get(d).set(resp.get(r, 'sample_id'), resp.get(r, 'response_level'));
  }
  const drugList = [...byDrug.entries()]
    .filter(([, m]) => new Set(m.values()).size > 1)
    .map(([d]) => d).sort();

  const diseases = [...new Set(models.rows.map(r => models.get(r, DISEASE)))]
    .filter(v => !isMissing(v)).sort();
  el('disease').innerHTML = ['pan-cancer', ...diseases]
    .map(d => `<option>${esc(d)}</option>`).join('');
  el('drug').innerHTML = drugList.map(d => `<option>${esc(d)}</option>`).join('');

  const ac = autocomplete(el('gene'), { onPick: draw, onCommit: draw });
  ac.setItems(store.genes, `${store.genes.length.toLocaleString()} genes with expression`);

  el('example').onclick = e => { e.preventDefault(); ac.set('EGFR'); draw(); };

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
  for (const id of ['disease', 'drug', 'noMut', 'logScale']) el(id).onchange = draw;

  let current = null;

  function showMechanism() {
    const d = mechanism.get(el('drug').value);
    el('mechanism').innerHTML = d
      ? `<strong>What is ${esc(d.display_name)}</strong><div>${esc(d.mechanism || 'not annotated')}</div>`
      : '';
  }

  /** Mutation status of this gene in every assayed model. */
  function mutStatus(gene) {
    const out = new Map();
    for (const s of mutAssayed) out.set(s, { group: 'Wild_Type', detail: 'Wild_Type' });
    for (const r of muts.lookup('gene_name', gene)) {
      const o = muts.obj(r);
      if (out.get(o.sample_id) && out.get(o.sample_id).group !== 'Wild_Type') continue;
      out.set(o.sample_id, {
        group: o.mut_group,
        detail: [o.mut_group, o.variant_type, o.hgvsp_short,
          `t_alt ${o.t_alt_count} / t_ref ${o.t_ref_count}`]
          .filter(v => v != null && v !== '').join('<br>'),
      });
    }
    return out;
  }

  async function draw() {
    showMechanism();
    const gene = ac.value();
    const drug = el('drug').value;
    const disease = el('disease').value;
    const withMut = !el('noMut').checked;
    el('downloadPlot').disabled = el('downloadData').disabled = true;
    current = null;

    if (!gene) { message(el('status'), 'please input a gene', 'info'); Plotly.purge(el('plot')); return; }

    const values = await store.values(gene);
    if (!values) {
      message(el('status'), 'This gene does not have expression data in this DB', 'error');
      Plotly.purge(el('plot')); return;
    }
    const status = withMut ? mutStatus(gene) : null;
    if (withMut && !muts.lookup('gene_name', gene).length) {
      message(el('status'), 'this gene does not have mutation data in this DB', 'error');
      Plotly.purge(el('plot')); return;
    }
    el('status').innerHTML = '';

    const responses = byDrug.get(drug);
    const log = el('logScale').checked;
    const points = [];
    store.samples.forEach((s, i) => {
      const row = clin.get(s), lvl = responses.get(s);
      if (!row || lvl === undefined) return;
      if (disease !== 'pan-cancer' && row[DISEASE] !== disease) return;
      const st = status ? status.get(s) : null;
      if (withMut && !st) return;              // model has no mutation calling
      points.push({
        sample: s,
        value: log ? log2p(values[i]) : values[i],
        disease: row[DISEASE],
        level: LEVEL[lvl],
        x: LEVEL[lvl],
        group: withMut ? st.group : 'samples',
        hover: `${s}<br>${LEVEL[lvl]}` + (st ? `<br>${st.detail}` : ''),
      });
    });

    const drawn = boxPlot(el('plot'), {
      points,
      ylabel: `${gene} Expression ${log ? 'log2(FPKM+0.1)' : '(FPKM)'}`,
      xlabel: `${drug} Response Level`,
      groupLevels: withMut ? levels.MUT_LEVELS : ['samples'],
      // The drug variant of the palette paints Wild_Type black, not grey.
      colors: withMut ? { ...levels.MUT_COLORS, Wild_Type: '#000000' } : { samples: '#666666' },
      minGroupSize: +el('minSize').value,
      ascending: true,
      // Response level is an ordered scale, so the boxes keep that order rather
      // than being reordered by median.
      orderLevels: false,
      axisOrder: levels.DRUG_LEVELS,
    });

    if (drawn.empty) {
      message(el('status'), 'no enough data for box plot', 'error');
      Plotly.purge(el('plot')); return;
    }
    current = { gene, drug, rows: drawn.rows };
    el('downloadPlot').disabled = el('downloadData').disabled = false;
  }

  el('downloadData').onclick = () => {
    if (!current) return;
    downloadCSV(`pcat_drug_${current.gene}_${current.drug}.csv`,
      ['sample_id', 'histology', current.gene, current.drug, 'mutation_status'],
      current.rows.map(p => [p.sample, p.disease, p.value, p.level, p.group]));
  };
  el('downloadPlot').onclick = () => {
    if (current) downloadPlot(el('plot'), `pcat_drug_${current.gene}_${current.drug}`);
  };

  draw();
})();
