/* Fusion module: four pages sharing one script, selected by <body data-page>.
   Port of UIs/gene_fusions.R and its four sub-pages.

   Two datasets. PPTC is the PDX panel; TARGET is patient tumours, included so a
   fusion's frequency can be read against real patient data. Neither needs the
   expression store, so TARGET fusions ship even though the rest of the portal is
   PPTC-only for now. The dataset travels between pages as ?db=. */
(async function () {
  'use strict';
  const { loadTable, renderTable, message, param, esc, autocomplete } = PCAT;
  PCAT.chrome();
  const el = id => document.getElementById(id);
  const page = document.body.dataset.page;
  const status = el('status'), results = el('results');

  let db = ['pptc', 'target'].includes(param('db')) ? param('db') : 'pptc';
  if (el('db')) el('db').value = db;   // reflect ?db= when arriving by link

  const cache = {};
  async function dataset(name) {
    if (cache[name]) return cache[name];
    if (name === 'pptc') {
      const [models, fusions] = await Promise.all(['models', 'fusions'].map(loadTable));
      const hist = new Map(), screened = new Map();
      for (const r of models.rows) {
        const m = models.obj(r);
        hist.set(m.sample_id, m.histology);
        if (m.expression_fusion === '1') screened.set(m.sample_id, m.histology);
      }
      const rows = fusions.rows.map(r => {
        const f = fusions.obj(r);
        f.disease = hist.get(f.sample_id) || 'NA';
        f.fusion_pair = `${f.donor_gene}--${f.acceptor_gene}`;
        return f;
      });
      cache[name] = { rows, screened, diseaseLabel: 'Histology', cols: PPTC_COLS };
    } else {
      const [t, denom] = await Promise.all([
        loadTable('fusions_target'),
        fetch('data/fusion_denominator_target.json').then(r => r.json())
      ]);
      const rows = t.rows.map(r => {
        const f = t.obj(r);
        f.fusion_pair = `${f.donor_gene}--${f.acceptor_gene}`;
        return f;
      });
      // Table S2's Full_list is the published denominator. One sample
      // (TARGET-21-PARBTV-41A) carries calls without appearing there, so union
      // the call list in rather than letting a rate exceed 100%.
      const screened = new Map(Object.entries(denom.samples));
      for (const f of rows) if (!screened.has(f.sample_id)) screened.set(f.sample_id, f.disease);
      cache[name] = { rows, screened, diseaseLabel: 'Disease', cols: TARGET_COLS };
    }
    return cache[name];
  }

  // ---- cell renderers -------------------------------------------------------
  const q = s => encodeURIComponent(s);
  const withDb = href => `${href}&db=${q(db)}`;
  const link = (href, text) => `<a href="${href}" target="_blank">${esc(text)}</a>`;
  const geneLink = g => link(withDb(`fusions-of-a-gene.html?gene_name=${q(g)}`), g);
  const sampleLink = s => link(withDb(`fusions-of-a-sample.html?sample_id=${q(s)}`), s);
  const pairLink = p => link(withDb(`fusion-summary.html?fusion_pair=${q(p)}`), p);
  // ?gene_fusion_expression_locator, carrying the same five values the original
  // put in its query string.
  const detailCell = r => link(
    `fusion-locator.html?donor_gene=${q(r.donor_gene)}&acceptor_gene=${q(r.acceptor_gene)}`
    + `&sample_id=${q(r.sample_id)}&cohort=${q(r.disease)}&db=${q(db)}`, 'View');

  const COMMON = [
    { key: 'detail', label: '', render: detailCell, text: () => '' },
    { key: 'sample_id', label: 'sample_id', render: r => sampleLink(r.sample_id) },
    { key: 'disease', label: 'Disease' },
    { key: 'donor_gene', label: 'donor_gene', render: r => geneLink(r.donor_gene) },
    { key: 'acceptor_gene', label: 'acceptor_gene', render: r => geneLink(r.acceptor_gene) },
    { key: 'fusion_pair', label: 'Fusion', render: r => pairLink(r.fusion_pair) }
  ];
  const PPTC_COLS = COMMON.concat([
    { key: 'dna_support', label: 'DNA_support' },
    { key: 'rna_support', label: 'RNA_support' },
    { key: 'method', label: 'Method' },
    { key: 'frame', label: 'Frame' },
    { key: 'donor_chr', label: 'donor_chr' },
    { key: 'leftbreak', label: 'LeftBreak' },
    { key: 'acceptor_chr', label: 'acceptor_chr' },
    { key: 'rightbreak', label: 'RightBreak' }
  ]);
  const TARGET_COLS = COMMON.concat([
    { key: 'method', label: 'Method' },
    { key: 'sample_type', label: 'SampleType' },
    { key: 'donor_chr', label: 'donor_chr' },
    { key: 'leftbreak', label: 'LeftBreak' },
    { key: 'acceptor_chr', label: 'acceptor_chr' },
    { key: 'rightbreak', label: 'RightBreak' },
    { key: 'donorgene_type', label: 'donor_biotype' },
    { key: 'acceptorgene_type', label: 'acceptor_biotype' },
    { key: 'number_junctionspanning_reads', label: 'junction_reads' },
    { key: 'number_discordant_read_pairs', label: 'discordant_pairs' },
    { key: 'pfi', label: 'PFI' },
    { key: 'sequence_similarity', label: 'seq_similarity' }
  ]);

  let currentRows = [], currentCols = [];
  function show(cols, rows, empty) {
    results.innerHTML = ''; status.innerHTML = '';
    if (!rows.length) { message(status, empty, 'warn'); el('download').disabled = true; return; }
    currentRows = rows; currentCols = cols;
    renderTable(results, cols, rows, { pageLength: 10 });
    el('download').disabled = false;
  }

  el('download').onclick = () => {
    const qq = s => `"${String(s ?? '').replace(/"/g, '""')}"`;
    const cols = currentCols.filter(c => c.key !== 'detail');
    const csv = [cols.map(c => qq(c.label)).join(',')]
      .concat(currentRows.map(r => cols.map(c => qq(c.text ? c.text(r) : r[c.key])).join(',')))
      .join('\n');
    const a = document.createElement('a');
    a.href = URL.createObjectURL(new Blob([csv], { type: 'text/csv' }));
    a.download = `pcat_fusion_${db}_${page}.csv`;
    document.body.appendChild(a); a.click(); a.remove();
  };

  // =========================================================================
  if (page === 'all') {
    let D, dAc, aAc;
    dAc = autocomplete(el('donor'), { onPick: run, onCommit: run, max: 50 });
    aAc = autocomplete(el('acceptor'), { onPick: run, onCommit: run, max: 50 });

    async function loadDb() {
      message(status, `Loading ${db} fusions...`, 'info');
      D = await dataset(db);
      const donors = [...new Set(D.rows.map(f => f.donor_gene))].sort((a, b) => a.localeCompare(b));
      const acceptors = [...new Set(D.rows.map(f => f.acceptor_gene))].sort((a, b) => a.localeCompare(b));
      dAc.setItems(donors, `${donors.length.toLocaleString()} donor genes, blank means any`);
      aAc.setItems(acceptors, `${acceptors.length.toLocaleString()} acceptor genes, blank means any`);
      run();
    }
    function run() {
      if (!D) return;
      const d = el('donor').value.trim(), a = el('acceptor').value.trim();
      if (d && !dAc.isValid()) { show(D.cols, [], `"${d}" is not a donor gene in ${db}`); return; }
      if (a && !aAc.isValid()) { show(D.cols, [], `"${a}" is not an acceptor gene in ${db}`); return; }
      const rows = D.rows.filter(f => (!d || f.donor_gene === d) && (!a || f.acceptor_gene === a));
      show(D.cols, rows, 'there is no fusion for selected genes');
    }
    el('db').onchange = () => { db = el('db').value; loadDb(); };
    el('reset').onclick = () => loadDb();
    el('donor').addEventListener('input', () => { if (!el('donor').value.trim()) run(); });
    el('acceptor').addEventListener('input', () => { if (!el('acceptor').value.trim()) run(); });
    await loadDb();

  // =========================================================================
  } else if (page === 'gene') {
    const g = param('gene_name');
    el('heading').textContent = g ? `All fusions of gene: ${g} (${db})` : 'No gene given';
    if (!g) { message(status, 'No gene_name in the URL.', 'error'); return; }
    const D = await dataset(db);
    show(D.cols, D.rows.filter(f => f.donor_gene === g || f.acceptor_gene === g),
      `no fusion involving ${g} in ${db}`);

  // =========================================================================
  } else if (page === 'sample') {
    const s = param('sample_id');
    el('heading').textContent = s ? `All fusions of sample: ${s} (${db})` : 'No sample given';
    if (!s) { message(status, 'No sample_id in the URL.', 'error'); return; }
    const D = await dataset(db);
    show(D.cols.filter(c => c.key !== 'sample_id'), D.rows.filter(f => f.sample_id === s),
      `no fusion recorded for ${s}`);

  // =========================================================================
  } else if (page === 'summary') {
    const p = param('fusion_pair');
    el('heading').textContent = p ? `Detail Summary of Fusion: ${p} (${db})` : 'No fusion given';
    if (!p) { message(status, 'No fusion_pair in the URL.', 'error'); return; }
    const D = await dataset(db);

    // Denominator, samples screened for fusions.
    //  pptc   - reconstructed from the curation flag expression/fusion == 1,
    //           because pptc_fusion_search_db was never dumped.
    //  target - published in Table S2 sheet Full_list, unioned with any sample
    //           that carries calls but is missing from that sheet.
    const sampleCount = new Map();
    for (const d of D.screened.values()) sampleCount.set(d, (sampleCount.get(d) || 0) + 1);
    const total = D.screened.size;

    const fusionSamples = new Map();
    for (const f of D.rows) {
      if (f.fusion_pair !== p) continue;
      if (!fusionSamples.has(f.disease)) fusionSamples.set(f.disease, new Set());
      fusionSamples.get(f.disease).add(f.sample_id);
    }
    const countIn = d => (fusionSamples.get(d) || new Set()).size;
    const totalPositive = [...fusionSamples.values()].reduce((a, s) => a + s.size, 0);

    const rows = [...sampleCount.entries()].map(([d, n]) => ({
      disease: d, sample_count: n, fusion_count: countIn(d),
      rate: `${(100 * countIn(d) / n).toFixed(1)}%`
    })).sort((a, b) => b.sample_count - a.sample_count);
    rows.unshift({
      disease: 'Pan-can', sample_count: total, fusion_count: totalPositive,
      rate: `${(100 * totalPositive / total).toFixed(1)}%`
    });

    show([{ key: 'disease', label: D.diseaseLabel },
          { key: 'sample_count', label: 'Sample_count' },
          { key: 'fusion_count', label: 'Fusion_count' },
          { key: 'rate', label: 'Rate' }], rows, `no sample carries ${p} in ${db}`);
    if (totalPositive === 0) message(status, `No sample carries ${p} in ${db}.`, 'warn');
  }
})();
