/* Gene-gene correlation, two-gene mode. Port of single_gene_correlation.R,
   run_single_cor.r and createScatter(two_gene_mode=TRUE).

   The top-correlated-genes mode is dropped: it correlated one gene against all
   ~52,000 per query and was the reason the 899 MB IntermediateFiles directory
   existed. See notes/module-inventory.md.

   "Remove tissue effect" is computed here rather than read from a precomputed
   matrix. The original swapped in pptc_transformed_expr, which the tooltip
   describes as a per-cohort z-score; that is what this does, over the cohorts of
   the samples actually in the plot. The transformed matrix is not in data/, so
   the two have not been compared numerically.

   The log2 scale checkbox is an addition. createScatter takes a log_scale
   argument but run_single_cor never passes one and the block is commented out,
   so production always plotted raw FPKM. The default here is off, matching it. */
(async function () {
  'use strict';
  const { loadTable, loadExpression, scatterPlot, isMissing, log2p, message,
          autocomplete, downloadCSV, downloadPlot, esc } = PCAT;
  PCAT.chrome();
  const el = id => document.getElementById(id);

  const [models, store] = await Promise.all([loadTable('models'), loadExpression('pptc')]);
  const DISEASE = 'histology';

  const clin = new Map();
  for (const r of models.rows) clin.set(models.get(r, 'sample_id'), models.obj(r));

  const diseases = [...new Set(models.rows.map(r => models.get(r, DISEASE)))]
    .filter(v => !isMissing(v)).sort();
  el('disease').innerHTML = ['pan-cancer', ...diseases]
    .map(d => `<option>${esc(d)}</option>`).join('');

  const hint = `${store.genes.length.toLocaleString()} genes with expression`;
  const ac1 = autocomplete(el('gene1'), { onPick: draw, onCommit: draw });
  const ac2 = autocomplete(el('gene2'), { onPick: draw, onCommit: draw });
  ac1.setItems(store.genes, hint);
  ac2.setItems(store.genes, hint);

  el('example').onclick = e => {
    e.preventDefault(); ac1.set('BRCA1'); ac2.set('BRCA2'); draw();
  };

  // A gene handed over from the portal entry field (analysis.html, ?gene=) fills
  // the first box only; there is nothing to plot until the second is picked, and
  // picking it fires draw() through onPick.
  const seed = (PCAT.param('gene') || '').trim();
  if (seed) {
    const u = seed.toUpperCase();
    ac1.set(store.genes.find(g => g.toUpperCase() === u) || seed);
  }
  for (const id of ['method', 'disease', 'zScore', 'logScale']) el(id).onchange = draw;

  let current = null;

  /** Centre and scale within each cohort, as the "remove tissue effect" option. */
  function zByCohort(points, key) {
    const by = new Map();
    for (const p of points) {
      if (!by.has(p.disease)) by.set(p.disease, []);
      by.get(p.disease).push(p);
    }
    for (const group of by.values()) {
      const v = group.map(p => p[key]);
      const m = v.reduce((a, b) => a + b, 0) / v.length;
      const sd = Math.sqrt(v.reduce((a, b) => a + (b - m) ** 2, 0) / Math.max(v.length - 1, 1));
      for (const p of group) p[key] = sd ? (p[key] - m) / sd : 0;
    }
  }

  async function draw() {
    const g1 = ac1.value(), g2 = ac2.value();
    const disease = el('disease').value;
    const pan = disease === 'pan-cancer';
    el('zBox').style.display = pan ? '' : 'none';
    if (!pan) el('zScore').checked = false;
    const z = el('zScore').checked;
    const log = el('logScale').checked;
    el('downloadPlot').disabled = el('downloadData').disabled = true;
    current = null;

    if (!g1 || !g2) {
      message(el('status'), g1 ? 'please input gene2' : 'please input gene1', 'info');
      Plotly.purge(el('plot')); return;
    }
    if (g1 === g2) {
      message(el('status'), 'two input genes are same', 'error');
      Plotly.purge(el('plot')); return;
    }

    const [v1, v2] = await Promise.all([store.values(g1), store.values(g2)]);
    el('status').innerHTML = '';

    const points = [];
    store.samples.forEach((s, i) => {
      const row = clin.get(s);
      if (!row) return;
      if (!pan && row[DISEASE] !== disease) return;
      points.push({
        sample: s, disease: row[DISEASE],
        x: log ? log2p(v1[i]) : v1[i],
        value: log ? log2p(v2[i]) : v2[i],
      });
    });

    if (points.length < 5) {
      message(el('status'), 'no enough data for computing correlation', 'error');
      Plotly.purge(el('plot')); return;
    }
    if (z) { zByCohort(points, 'x'); zByCohort(points, 'value'); }

    const unit = z ? 'z-score' : log ? 'log2(FPKM+0.1)' : '(FPKM)';
    const drawn = scatterPlot(el('plot'), {
      points,
      xlabel: `${g1} Expression ${unit}`,
      ylabel: `${g2} Expression ${unit}`,
      method: el('method').value,
    });
    if (drawn.empty) {
      message(el('status'), 'no enough data for computing correlation', 'error');
      Plotly.purge(el('plot')); return;
    }
    current = { g1, g2, rows: drawn.rows, stat: drawn.stat };
    el('downloadPlot').disabled = el('downloadData').disabled = false;
  }

  el('downloadData').onclick = () => {
    if (!current) return;
    downloadCSV(`pcat_correlation_${current.g1}_${current.g2}.csv`,
      ['sample_id', 'histology', current.g1, current.g2],
      current.rows.map(p => [p.sample, p.disease, p.x, p.value]));
  };
  el('downloadPlot').onclick = () => {
    if (current) downloadPlot(el('plot'), `pcat_correlation_${current.g1}_${current.g2}`);
  };

  draw();
})();
