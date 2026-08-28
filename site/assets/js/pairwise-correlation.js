/* Pairwise correlation. Port of multiple_genes_pairwise_cor.R and
   ComplexHeatmap.R's Pairwise_Heatmap, drawn by corrplotSVG in heatmap.js.

   One deliberate correction rather than a faithful port. Production computes
   the matrix with cor(method = <chosen>) but takes its p-values from
   corrplot::cor.mtest(exp_data), which is called with no method argument and so
   always returns Pearson p-values. Picking spearman therefore blanked cells by
   a test of a different statistic than the one drawn. Here the p-value uses the
   method the user chose. Pearson is unaffected; only spearman differs, and only
   in which cells fall under p <= 0.05.

   Spearman is computed by ranking each gene once and running the Pearson path
   over the ranks, which is what cor.test(method="spearman", exact=FALSE) does
   and keeps a large signature from being O(pairs x n log n) twice over. */
(function () {
  'use strict';
  const { loadTable, loadExpression, isMissing, message, downloadCSV,
          corTest, corrplotSVG, esc } = PCAT;
  PCAT.chrome();
  const el = id => document.getElementById(id);

  /* Example signature: five epithelial markers then five mesenchymal ones, chosen
     to show what the plot is for. On the 244 PPTC samples all 20 within-block
     pairs are significant (weakest CDH1-KRT19, r 0.31, p 5.6e-07) and none of
     the 25 cross-block pairs are (largest |r| 0.055), so the corrplot draws two
     solid triangles with a blank rectangle between them.

     This replaces the original 36-gene list, which was a proliferation
     signature with no visible structure and which included RNF146, a symbol
     absent from the expression matrix.

     The split is clean under pearson, the default method. Under spearman the
     cross-block cells fill in: the epithelial markers are near zero in most of
     these models, and on ranks that floor still orders with stromal content. */
  const EXAMPLE = ['CDH1', 'CLDN4', 'KRT8', 'KRT18', 'KRT19',
    'CDH11', 'DCN', 'LUM', 'COL5A1', 'MMP2'];

  const DISEASE = 'histology';
  let models, store, clin, byUpper, current = null, ran = false;

  (async function init() {
    [models, store] = await Promise.all([loadTable('models'), loadExpression('pptc')]);
    clin = new Map();
    for (const r of models.rows) clin.set(models.get(r, 'sample_id'), models.obj(r));

    byUpper = new Map();
    for (const g of store.genes) if (!byUpper.has(g.toUpperCase())) byUpper.set(g.toUpperCase(), g);

    const diseases = [...new Set(models.rows.map(r => models.get(r, DISEASE)))]
      .filter(v => !isMissing(v)).sort();
    el('disease').innerHTML = ['pan-cancer', ...diseases]
      .map(d => `<option>${esc(d)}</option>`).join('');

    el('genes').oninput = () => { ran = false; check(); clear(); };
    el('example').onclick = e => {
      e.preventDefault(); el('genes').value = EXAMPLE.join('\n');
      ran = false; check(); clear();
    };
    el('run').onclick = () => { ran = true; draw(); };
    for (const id of ['disease', 'method', 'zScore']) {
      el(id).onchange = () => { syncCohort(); if (ran) draw(); };
    }
    syncCohort();
    check();
  })();

  /** "remove tissue effect" only means anything pan-cancer, as the original hid it. */
  function syncCohort() {
    const pan = el('disease').value === 'pan-cancer';
    el('zBox').style.display = pan ? '' : 'none';
    if (!pan) el('zScore').checked = false;
  }

  const typed = () => el('genes').value.split(/[\s,;]+/).map(s => s.trim()).filter(Boolean);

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
    el('run').className = `btn ${ok ? 'btn-success' : 'btn-danger'}`;
    el('run').disabled = !ok;
    return found;
  }

  function clear() {
    el('plot').innerHTML = '';
    el('status').innerHTML = '';
    current = null;
    el('downloadPlot').disabled = el('downloadData').disabled = true;
  }

  /** Average ranks with ties shared, as R's rank(ties.method="average"). */
  function ranks(v) {
    const ord = v.map((x, i) => i).sort((a, b) => v[a] - v[b]);
    const out = new Array(v.length);
    for (let i = 0; i < ord.length;) {
      let j = i;
      while (j + 1 < ord.length && v[ord[j + 1]] === v[ord[i]]) j++;
      const mean = (i + j) / 2 + 1;
      for (let k = i; k <= j; k++) out[ord[k]] = mean;
      i = j + 1;
    }
    return out;
  }

  /** Centre and scale each gene within each cohort, the "remove tissue effect" option. */
  function zByCohort(values, cohorts) {
    const by = new Map();
    cohorts.forEach((c, i) => {
      if (!by.has(c)) by.set(c, []);
      by.get(c).push(i);
    });
    const out = values.slice();
    for (const idx of by.values()) {
      const v = idx.map(i => values[i]);
      const m = v.reduce((a, b) => a + b, 0) / v.length;
      const sd = Math.sqrt(v.reduce((a, b) => a + (b - m) ** 2, 0) / Math.max(v.length - 1, 1));
      idx.forEach((i, k) => { out[i] = sd ? (v[k] - m) / sd : 0; });
    }
    return out;
  }

  async function draw() {
    const found = check();
    if (found.length < 2) return clear();
    clear();

    const disease = el('disease').value;
    const pan = disease === 'pan-cancer';
    const method = el('method').value;
    const values = await Promise.all(found.map(g => store.values(g)));

    const keep = [];
    store.samples.forEach((s, i) => {
      const row = clin.get(s);
      if (!row) return;
      if (!pan && row[DISEASE] !== disease) return;
      keep.push({ sample: s, i, disease: row[DISEASE] });
    });
    if (keep.length <= 5) {
      message(el('status'), 'too less data to compute correlation', 'error');
      return;
    }

    const cohorts = keep.map(k => k.disease);
    let cols = found.map((g, r) => keep.map(k => values[r][k.i]));
    if (el('zScore').checked) cols = cols.map(v => zByCohort(v, cohorts));

    // Rank once per gene for spearman; the Pearson path over ranks is the same
    // statistic and the same t approximation cor.test(exact=FALSE) uses.
    const work = method === 'spearman' ? cols.map(ranks) : cols;

    const n = found.length;
    const r = Array.from({ length: n }, () => new Array(n).fill(NaN));
    const p = Array.from({ length: n }, () => new Array(n).fill(NaN));
    for (let i = 0; i < n; i++) {
      r[i][i] = 1; p[i][i] = 0;
      for (let j = i + 1; j < n; j++) {
        const t = corTest(work[i], work[j], 'pearson');
        r[i][j] = r[j][i] = t.r;
        p[i][j] = p[j][i] = t.p;
      }
    }

    el('plot').innerHTML = corrplotSVG({ genes: found, r, p });
    const blanked = (() => {
      let c = 0;
      for (let i = 0; i < n; i++) for (let j = i + 1; j < n; j++) if (!(p[i][j] <= 0.05)) c++;
      return c;
    })();
    message(el('status'),
      `${found.length} genes, ${keep.length} samples, ${method}. `
      + `${blanked} of ${n * (n - 1) / 2} pairs left blank at p > 0.05.`, 'info');

    current = { genes: found, r, p, method, n: keep.length };
    el('downloadPlot').disabled = el('downloadData').disabled = false;
  }

  el('downloadData').onclick = () => {
    if (!current) return;
    // The original writes the R matrix, a blank line, then the p matrix.
    const { genes, r, p } = current;
    const rows = [];
    rows.push(['Rvalues', ...genes]);
    genes.forEach((g, i) => rows.push([g, ...r[i]]));
    rows.push([]);
    rows.push(['Pvalues', ...genes]);
    genes.forEach((g, i) => rows.push([g, ...p[i]]));
    downloadCSV(`pcat_pairwise_${current.method}.csv`, rows[0], rows.slice(1));
  };

  el('downloadPlot').onclick = () => {
    const svg = el('plot').querySelector('svg');
    if (!svg) return;
    const a = document.createElement('a');
    a.href = URL.createObjectURL(new Blob([svg.outerHTML], { type: 'image/svg+xml' }));
    a.download = `pcat_pairwise_${current.method}.svg`;
    a.click();
    URL.revokeObjectURL(a.href);
  };
})();
