/* Heatmap visualization. Port of multiple_genes_clinical.R and ComplexHeatmap.R's
   Multigene_Heatmap, with the drawing in heatmap.js.

   The module gates on an explicit RUN, as the original did: at least two of the
   typed genes must exist in the expression store, and editing the gene box
   clears the plot until RUN is pressed again. Changing the cohort, the feature
   or either clustering box redraws straight away, which is also how the Shiny
   reactive behaved.

   The clinical feature list is derived here the same way expression-clinical.js
   derives it, because pdx_clin's column list is not in this repo. The two copies
   should be folded into pcat.js once nobody is mid-test on the single-gene
   pages. */
(function () {
  'use strict';
  const { loadTable, loadExpression, isMissing, message, downloadCSV,
          hclust, heatmapSVG, zscore, featureColors, esc } = PCAT;
  PCAT.chrome();
  const el = id => document.getElementById(id);

  // The 19-gene signature behind the original "Example genes" link.
  const EXAMPLE = ['PYCR1', 'PHGDH', 'DCTPP1', 'MCM5', 'MSH6', 'POLA2', 'HPDL',
    'DKC1', 'ANAPC1', 'POLE2', 'IMPDH2', 'FOXRED2', 'PFKM', 'PUS7', 'GTPBP1',
    'PRMT1', 'LIG3', 'ZNF317', 'LYAR'];

  const SKIP = new Set(['sample_id', 'target_id', 'alias_name',
    'mutation', 'copy_number', 'expression_fusion', 'drug_testing']);
  const DISEASE = 'histology';

  // Multigene_Heatmap drops one token more than BoxPlot.R does.
  const notNoted = v => /Not noted/.test(String(v ?? ''));
  const missing = v => isMissing(v) || notNoted(v);

  let models, store, clin, features, numeric, byUpper, current = null, ran = false;

  (async function init() {
    [models, store] = await Promise.all([loadTable('models'), loadExpression('pptc')]);

    clin = new Map();
    for (const r of models.rows) clin.set(models.get(r, 'sample_id'), models.obj(r));

    features = [];
    numeric = new Set();
    for (const f of models.fields) {
      if (SKIP.has(f)) continue;
      const vals = models.rows.map(r => models.get(r, f)).filter(v => !isMissing(v));
      if (vals.length && vals.every(v => v !== '' && isFinite(Number(v)))) {
        features.push(f); numeric.add(f); continue;
      }
      const kept = models.rows.map(r => models.get(r, f))
        .filter(v => !isMissing(v) && v !== 'Other');
      const uniq = new Set(kept).size;
      if (uniq >= models.rows.length * 0.3 || uniq === 1) continue;
      features.push(f);
    }

    byUpper = new Map();
    for (const g of store.genes) if (!byUpper.has(g.toUpperCase())) byUpper.set(g.toUpperCase(), g);

    const diseases = [...new Set(models.rows.map(r => models.get(r, DISEASE)))]
      .filter(v => !isMissing(v)).sort();
    el('disease').innerHTML = ['pan-cancer', ...diseases]
      .map(d => `<option>${esc(d)}</option>`).join('');
    el('feature').innerHTML = features.map(f => `<option>${esc(f)}</option>`).join('');
    if (features.includes(DISEASE)) el('feature').value = DISEASE;

    el('genes').oninput = () => { ran = false; check(); clear(); };
    el('example').onclick = e => {
      e.preventDefault(); el('genes').value = EXAMPLE.join('\n');
      ran = false; check(); clear();
    };
    el('run').onclick = () => { ran = true; draw(); };
    for (const id of ['disease', 'feature', 'rowCluster', 'colCluster']) {
      el(id).onchange = () => { if (ran) draw(); };
    }
    check();
  })();

  /** Split the box the way multiple_gene_processor does: any whitespace. */
  const typed = () => el('genes').value.split(/[\s,;]+/).map(s => s.trim()).filter(Boolean);

  /** Resolve typed names against the store, case-insensitively as the original
      did with toupper(), keeping the first occurrence of a repeat. */
  function resolve() {
    const found = [], notFound = [], seen = new Set();
    for (const t of typed()) {
      const g = byUpper.get(t.toUpperCase());
      if (!g) { if (!seen.has(t.toUpperCase())) notFound.push(t); }
      else if (!seen.has(g.toUpperCase())) found.push(g);
      seen.add((g || t).toUpperCase());
    }
    return { found, notFound };
  }

  function check() {
    const { found, notFound } = resolve();
    const box = el('geneCheck');
    if (!typed().length) box.innerHTML = '';
    else if (notFound.length) {
      box.innerHTML = `<div class="alert alert-danger mb-3">`
        + `${esc(notFound.join(', '))} ${notFound.length > 1 ? 'are' : 'is'} not found in this DB</div>`;
    } else box.innerHTML = `<div class="alert alert-success mb-3">All genes are good</div>`;

    const ok = found.length >= 2;
    el('run').textContent = ok ? 'RUN' : 'NOT RUNNABLE';
    el('run').className = `btn mt-3 ${ok ? 'btn-success' : 'btn-danger'}`;
    el('run').disabled = !ok;
    return found;
  }

  function clear() {
    el('plot').innerHTML = '';
    el('status').innerHTML = '';
    current = null;
    el('downloadPlot').disabled = el('downloadData').disabled = true;
  }

  async function draw() {
    const found = check();
    if (found.length < 2) return clear();
    clear();

    const feature = el('feature').value;
    const disease = el('disease').value;
    const values = await Promise.all(found.map(g => store.values(g)));

    // Inner join on sample_id, the cohort filter, then the feature filter that
    // Multigene_Heatmap applies before it scales anything.
    const keep = [];
    store.samples.forEach((s, i) => {
      const row = clin.get(s);
      if (!row) return;
      if (disease !== 'pan-cancer' && row[DISEASE] !== disease) return;
      if (missing(row[feature])) return;
      keep.push({ sample: s, i, disease: row[DISEASE], feature: String(row[feature]) });
    });
    if (keep.length < 2) {
      message(el('status'), 'too less data to plot', 'error');
      return;
    }

    // ComplexHeatmap.R calls a feature numeric only when every value it kept
    // matches ^-?[0-9.]+$, a stricter test than the box plot's Number() parse.
    const isNum = keep.every(k => /^-?[0-9.]+$/.test(k.feature));

    // Column order: sorted by the feature unless samples clustering takes over.
    keep.sort((a, b) => isNum ? Number(a.feature) - Number(b.feature)
      : a.feature.localeCompare(b.feature, undefined, { numeric: true }));

    const raw = found.map((g, r) => keep.map(k => values[r][k.i]));
    let z = raw.map(zscore);
    let genes = found.slice();

    let rowTree = null, colTree = null;
    if (el('rowCluster').checked && genes.length > 1) {
      rowTree = hclust(z);
      genes = rowTree.order.map(i => found[i]);
      z = rowTree.order.map(i => z[i]);
    }
    let cols = keep;
    if (el('colCluster').checked && keep.length > 1) {
      colTree = hclust(keep.map((k, c) => z.map(row => row[c])));
      cols = colTree.order.map(i => keep[i]);
      z = z.map(row => colTree.order.map(i => row[i]));
    }

    const levels = [...new Set(cols.map(c => c.feature))];
    const palette = featureColors(levels.length);
    const colors = new Map(levels.map((v, i) => [v, palette[i]]));

    el('plot').innerHTML = heatmapSVG({
      genes,
      samples: cols.map(c => c.sample),
      z,
      rowTree, colTree,
      feature: { name: feature, values: cols.map(c => c.feature), numeric: isNum, colors },
    });

    const dropped = z.filter(r => !r.some(Number.isFinite)).length;
    if (dropped) {
      message(el('status'),
        `${dropped} gene${dropped > 1 ? 's have' : ' has'} no variance across these `
        + `${cols.length} samples and cannot be z-scored; shown grey.`, 'info');
    }

    // raw is indexed by the pre-clustering column order, so carry that index
    // rather than re-deriving it from the possibly reordered `cols`.
    const rawCol = new Map(keep.map((k, i) => [k.sample, i]));
    current = { genes: found, feature, rows: cols, raw, rawCol };
    el('downloadPlot').disabled = el('downloadData').disabled = false;
  }

  el('downloadData').onclick = () => {
    if (!current) return;
    // Multigene_Heatmap writes the unscaled expression, not the z-scores.
    downloadCSV(`pcat_heatmap_${current.feature}.csv`,
      ['sample_id', 'histology', ...current.genes, current.feature],
      current.rows.map(r => [r.sample, r.disease,
        ...current.genes.map((g, gi) => current.raw[gi][current.rawCol.get(r.sample)]),
        r.feature]));
  };

  el('downloadPlot').onclick = () => {
    const svg = el('plot').querySelector('svg');
    if (!svg) return;
    const a = document.createElement('a');
    a.href = URL.createObjectURL(new Blob([svg.outerHTML], { type: 'image/svg+xml' }));
    a.download = `pcat_heatmap_${current.feature}.svg`;
    a.click();
    URL.revokeObjectURL(a.href);
  };
})();
