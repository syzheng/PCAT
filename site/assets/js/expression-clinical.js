/* Expression vs clinical parameters. Port of single_gene_expression.R and its UI.

   A categorical feature gives a box plot, faceted by histology in pan-cancer mode;
   a numeric feature gives a scatter, exactly as the R code branches on is.numeric.

   Two things the R code got from the database and we have to decide here. First,
   which columns count as clinical features: pdx_clin's column list is not in this
   repo, so the list is derived from models.json with the bookkeeping columns
   removed (sample_id, target_id, alias_name and the four data-availability flags)
   and get_ava_features applied to the rest. Second, which are numeric: every column
   in models.json is a string, because the master table encodes missing values as
   NA / Unknown / N/A text, so a column counts as numeric when every value that is
   not one of those tokens parses as a number. That recovers age and the three
   day-count columns, which would otherwise be plotted as 60-level factors. */
(async function () {
  'use strict';
  const { loadTable, loadExpression, boxPlot, scatterPlot, isMissing,
          log2p, message, autocomplete, downloadCSV, downloadPlot } = PCAT;
  PCAT.chrome();
  const el = id => document.getElementById(id);

  const SKIP = new Set(['sample_id', 'target_id', 'alias_name',
    'mutation', 'copy_number', 'expression_fusion', 'drug_testing']);
  // get_ava_features drops NA and the tokens Unknow / Other / unknown before
  // judging a feature. isMissing already covers the master table's other missing
  // markers (NA, N/A, Unknown), which reached MySQL as nulls, so only Other is
  // left to name here.

  const [models, store] = await Promise.all([loadTable('models'), loadExpression('pptc')]);
  const DISEASE = 'histology';

  const clin = new Map();                       // sample_id -> row object
  for (const r of models.rows) clin.set(models.get(r, 'sample_id'), models.obj(r));

  /** Feature list and per-feature type, by the rules described at the top. */
  const features = [];
  const numeric = new Set();
  for (const f of models.fields) {
    if (SKIP.has(f)) continue;
    const vals = models.rows.map(r => models.get(r, f)).filter(v => !isMissing(v));
    const isNum = vals.length > 0 && vals.every(v => v !== '' && isFinite(Number(v)));
    if (isNum) { features.push(f); numeric.add(f); continue; }
    const kept = models.rows.map(r => models.get(r, f))
      .filter(v => !isMissing(v) && v !== 'Other');
    const uniq = new Set(kept).size;
    if (uniq >= models.rows.length * 0.3 || uniq === 1) continue;
    features.push(f);
  }

  const diseases = [...new Set(models.rows.map(r => models.get(r, DISEASE)))]
    .filter(v => !isMissing(v)).sort();
  el('disease').innerHTML = ['pan-cancer', ...diseases]
    .map(d => `<option>${PCAT.esc(d)}</option>`).join('');
  el('feature').innerHTML = features.map(f => `<option>${PCAT.esc(f)}</option>`).join('');
  // Production defaulted to whatever column pdx_clin happened to list first.
  // histology is the one feature every model carries, so it is the default here.
  if (features.includes('histology')) el('feature').value = 'histology';

  const ac = autocomplete(el('gene'), { onPick: draw, onCommit: draw });
  ac.setItems(store.genes, `${store.genes.length.toLocaleString()} genes with expression`);

  el('example').onclick = e => { e.preventDefault(); ac.set('PDGFRA'); draw(); };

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
  for (const id of ['disease', 'feature', 'logScale', 'ascending', 'noJitter']) {
    el(id).onchange = draw;
  }

  let current = null;

  async function draw() {
    const gene = ac.value();
    const feature = el('feature').value;
    const disease = el('disease').value;
    el('downloadPlot').disabled = el('downloadData').disabled = true;
    current = null;

    const isNum = numeric.has(feature);
    el('boxOnly').style.display = isNum ? 'none' : '';
    el('orderBox').style.display = isNum ? 'none' : '';
    el('jitterBox').style.display = isNum ? 'none' : '';

    if (!gene) { message(el('status'), 'please select a gene', 'info'); Plotly.purge(el('plot')); return; }
    el('status').innerHTML = '';

    const values = await store.values(gene);
    if (!values) {
      message(el('status'), 'This gene is not available in this DB', 'error');
      Plotly.purge(el('plot'));
      return;
    }

    // Inner join on sample_id, as merge() does, then the cohort filter.
    const log = el('logScale').checked;
    const points = [];
    store.samples.forEach((s, i) => {
      const row = clin.get(s);
      if (!row) return;
      if (disease !== 'pan-cancer' && row[DISEASE] !== disease) return;
      points.push({
        sample: s,
        value: log ? log2p(values[i]) : values[i],
        raw: values[i],
        disease: row[DISEASE],
        feature: row[feature],
      });
    });

    const ylabel = `${gene} Expression ${log ? 'log2(FPKM+0.1)' : '(FPKM)'}`;
    let drawn;
    if (isNum) {
      drawn = scatterPlot(el('plot'), {
        points: points.map(p => ({ ...p, x: Number(isMissing(p.feature) ? NaN : p.feature) })),
        xlabel: feature, ylabel, method: 'spearman',
      });
    } else {
      // Pan-cancer keeps the histology facet - cancer types are never pooled -
      // with the feature as the colour group inside each cohort. A single
      // disease drops the facet and puts the feature on the axis.
      drawn = boxPlot(el('plot'), {
        points: points.map(p => ({
          ...p,
          group: p.feature,
          ...(disease === 'pan-cancer' ? { x: p.disease } : {}),
        })),
        ylabel,
        xlabel: disease === 'pan-cancer' ? DISEASE : feature,
        groupLabel: feature,
        minGroupSize: +el('minSize').value,
        ascending: el('ascending').checked,
        jitter: !el('noJitter').checked,
      });
    }

    if (drawn.empty) {
      message(el('status'), 'no enough data for this plot', 'error');
      Plotly.purge(el('plot'));
      return;
    }
    current = { gene, feature, rows: drawn.rows };
    el('downloadPlot').disabled = el('downloadData').disabled = false;
  }

  el('downloadData').onclick = () => {
    if (!current) return;
    downloadCSV(`pcat_expression_${current.gene}_${current.feature}.csv`,
      ['sample_id', 'histology', current.gene, current.feature],
      current.rows.map(p => [p.sample, p.disease, p.value, p.feature]));
  };
  el('downloadPlot').onclick = () => {
    if (current) downloadPlot(el('plot'), `pcat_expression_${current.gene}_${current.feature}`);
  };

  draw();
})();
