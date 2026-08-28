/* Fusion expression locator. Port of the ?gene_fusion_expression_locator half of
   gene_fusions.R, CirclosPlot.R's createCircos and ScatterPlot.R's fusionScatter.

   Reached from any fusion table's View button, carrying the same five values the
   original passed in its query string: donor_gene, acceptor_gene, sample_id, db
   and cohort. Three panels, as the original UI laid them out: the fusion's
   detail table, a circos of every fusion in that sample with this one in red,
   and the donor-against-acceptor expression scatter for the cohort.

   The expression panel is PPTC-only. TARGET fusions ship without TARGET
   expression, so for a TARGET fusion the detail table and the circos are drawn
   and the scatter says why it is absent rather than the page refusing to load.
   That is a deliberate widening of what the original did: the original simply
   had TARGET expression to hand. */
(async function () {
  'use strict';
  const { loadTable, loadExpression, renderDetail, message, param, esc, log2p,
          downloadCSV, downloadPlot, circosSVG } = PCAT;
  PCAT.chrome();
  const el = id => document.getElementById(id);
  // Table S2 carries PFI at full float precision; two decimals is all the
  // detail table needs. Non-numeric values pass through for the NA fallback.
  const round2 = v => (v === '' || v === null || v === undefined || isNaN(v))
    ? v : Number(v).toFixed(2);

  const donor = param('donor_gene') || '';
  const acceptor = param('acceptor_gene') || '';
  const sample = param('sample_id') || '';
  const cohort = param('cohort') || '';
  const db = ['pptc', 'target'].includes(param('db')) ? param('db') : 'pptc';
  const pair = `${donor}--${acceptor}`;

  if (!donor || !acceptor || !sample) {
    message(el('status'), 'This page needs a fusion to show. Open it from the View '
      + 'button in any fusion table.', 'error');
    return;
  }

  const fusions = await loadTable(db === 'pptc' ? 'fusions' : 'fusions_target');
  const all = fusions.rows.map(r => fusions.obj(r));
  const inSample = all.filter(f => f.sample_id === sample);
  const selected = inSample.filter(f => f.donor_gene === donor && f.acceptor_gene === acceptor);

  if (!selected.length) {
    message(el('status'),
      `No ${esc(pair)} call is recorded for sample ${esc(sample)} in ${db}.`, 'error');
    return;
  }
  const f0 = selected[0];

  // ---- detail table ---------------------------------------------------------
  // Two column sets, as the original branched on DB$name.
  let detail;
  if (db === 'pptc') {
    const models = await loadTable('models');
    const hist = new Map(models.rows.map(r => [models.get(r, 'sample_id'),
      models.get(r, 'histology')]));
    detail = [
      ['sample id', sample], ['donor gene', donor], ['acceptor gene', acceptor],
      ['Frame', f0.frame], ['Histology', hist.get(sample) || 'NA'],
      ['Method', f0.method],
    ];
  } else {
    detail = [
      ['sample id', sample], ['disease', f0.disease],
      ['donor gene', donor], ['acceptor gene', acceptor],
      ['donor chromosome', f0.donor_chr], ['acceptor chromosome', f0.acceptor_chr],
      ['donor break', f0.leftbreak], ['acceptor break', f0.rightbreak],
      ['method', f0.method],
      ['#junction spanning reads', f0.number_junctionspanning_reads],
      ['#discordant reads', f0.number_discordant_read_pairs],
      // Table S2 carries total reads at the junction; the original read
      // number_Consistent from the superseded PRADA-only table.
      ['#reads at junction', f0.total_reads_at_junction],
      ['Position Consistency', f0.position_consistency],
      ['Percentage Fusion Index', round2(f0.pfi)],
      ['Sequence Similarity', f0.sequence_similarity],
    ];
  }
  el('detail').innerHTML = `<table class="table table-sm table-bordered pcat-grid">`
    + `<tbody>${detail.map(([k, v]) =>
      `<tr><th class="text-left">${esc(k)}</th><td class="text-center">${esc(v ?? 'NA')}</td></tr>`
    ).join('')}</tbody></table>`;

  // ---- circos ---------------------------------------------------------------
  const drawn = circosSVG({
    links: inSample.map(f => ({
      donor_chr: f.donor_chr, leftbreak: f.leftbreak,
      acceptor_chr: f.acceptor_chr, rightbreak: f.rightbreak,
      selected: f.donor_gene === donor && f.acceptor_gene === acceptor,
    })),
    label: `${donor}-${acceptor}`,
  });
  el('circos').innerHTML = drawn.svg;
  el('circosNote').textContent =
    `${inSample.length} fusion${inSample.length === 1 ? '' : 's'} called in ${sample}`
    + (drawn.skipped ? `; ${drawn.skipped} not drawn (breakpoint off the assembly)` : '')
    + '. Positions are GRCh38.';
  el('downloadCircos').disabled = false;

  // ---- expression scatter ---------------------------------------------------
  if (db !== 'pptc') {
    message(el('exprStatus'),
      'The expression panel needs TARGET expression, which is not part of this build.', 'info');
    el('logBox').style.display = 'none';
    el('plot').style.display = 'none';
    wireCircosDownload();
    return;
  }

  /* The fusion table and the expression matrix were built years apart and do not
     agree on gene symbols: 5 of the 76 PPTC fusion partners are absent from the
     expression matrix purely because the fusion caller used the current HGNC
     name and the matrix kept the older one. Three are unambiguous HGNC renames
     and are resolved here; NBPF8 and RP11-9L18.2 have no confident counterpart
     and still report as missing.

     Production hit the same wall and simply said the gene had no expression,
     which silently disabled the panel for every KMT2A fusion - the single most
     important fusion class in this dataset, and the reason the MLL-* models are
     named as they are. The substitution is shown in the status line rather than
     made silently. See notes/gene-name-encoding.md. */
  const LEGACY = { KMT2A: 'MLL', NOL4L: 'C20orf112', REC114: 'C4orf21' };

  const store = await loadExpression('pptc');
  const resolve = g => store.has(g) ? g
    : (LEGACY[g] && store.has(LEGACY[g])) ? LEGACY[g] : null;
  const dKey = resolve(donor), aKey = resolve(acceptor);
  if (!dKey || !aKey) {
    const bad = !dKey ? donor : acceptor;
    message(el('exprStatus'), `${esc(bad)} does not have expression data is this DB`, 'error');
    el('logBox').style.display = 'none';
    wireCircosDownload();
    return;
  }
  const renamed = [[donor, dKey], [acceptor, aKey]]
    .filter(([a, b]) => a !== b)
    .map(([a, b]) => `${a} is stored as ${b}`);

  const models = await loadTable('models');
  const hist = new Map(models.rows.map(r => [models.get(r, 'sample_id'),
    models.get(r, 'histology')]));
  const [vd, va] = await Promise.all([store.values(dKey), store.values(aKey)]);
  const idx = new Map(store.samples.map((s, i) => [s, i]));

  // fusionScatter plots the fusion-by-clinical-by-expression join restricted to
  // the cohort, so the background is samples in that cohort carrying any fusion
  // call, one row each.
  const SELECTED = 'SELECTED SAMPLE';
  const SAME = 'SAMPLES HAVING QUERIED FUSION';
  const cohortName = cohort || hist.get(sample) || 'cohort';
  const seen = new Map();
  for (const f of all) {
    if ((hist.get(f.sample_id) || 'NA') !== cohortName) continue;
    if (!idx.has(f.sample_id)) continue;
    const group = f.sample_id === sample ? SELECTED
      : (f.donor_gene === donor && f.acceptor_gene === acceptor) ? SAME : cohortName;
    // The original orders by group before de-duplicating, so the strongest
    // label a sample earns is the one that survives.
    const rank = g => g === SELECTED ? 0 : g === SAME ? 1 : 2;
    const prev = seen.get(f.sample_id);
    if (!prev || rank(group) < rank(prev.group)) {
      seen.set(f.sample_id, { sample: f.sample_id, group });
    }
  }
  if (!seen.has(sample)) {
    // The queried sample is always on its own plot even if the cohort label
    // disagrees with the fusion table's disease column.
    if (idx.has(sample)) seen.set(sample, { sample, group: SELECTED });
  }
  const points = [...seen.values()];

  if (!points.length) {
    message(el('exprStatus'), 'sample does not have expression data', 'error');
    el('logBox').style.display = 'none';
    wireCircosDownload();
    return;
  }

  // colorRampPalette(c("orange","blue","red"))(3) over the sorted level order.
  const COLORS = { [cohortName]: 'orange', [SAME]: 'blue', [SELECTED]: 'red' };
  const ORDER = [cohortName, SAME, SELECTED];

  let current = null;
  function draw() {
    const log = el('logScale').checked;
    const val = (v) => log ? log2p(v) : v;
    const unit = log ? 'Expression log2(FPKM+0.1)' : 'Expression (FPKM)';
    const traces = ORDER.filter(g => points.some(p => p.group === g)).map(g => {
      const sel = points.filter(p => p.group === g);
      return {
        type: 'scatter', mode: 'markers', name: `${g} (n=${sel.length})`,
        x: sel.map(p => val(vd[idx.get(p.sample)])),
        y: sel.map(p => val(va[idx.get(p.sample)])),
        text: sel.map(p => p.sample),
        hoverinfo: 'text+x+y',
        marker: {
          size: g === cohortName ? 7 : 11, color: COLORS[g],
          line: { width: g === cohortName ? 0.5 : 1.2, color: '#333' },
        },
      };
    });
    Plotly.react(el('plot'), traces, {
      font: { family: 'Arial, Helvetica, sans-serif', size: 12 },
      margin: { l: 70, r: 20, t: 20, b: 60 },
      xaxis: { title: { text: `${donor} ${unit}` }, automargin: true },
      yaxis: { title: { text: `${acceptor} ${unit}` }, automargin: true },
      legend: { orientation: 'h', y: -0.2, x: 0 },
    }, { responsive: true, displaylogo: false, modeBarButtonsToRemove: ['lasso2d'] });
    current = { log, points };
    el('downloadPlot').disabled = el('downloadData').disabled = false;
  }
  el('logScale').onchange = draw;
  draw();
  message(el('exprStatus'),
    `${points.length} ${esc(cohortName)} sample${points.length === 1 ? '' : 's'} with a `
    + `fusion call and expression data.`
    + (renamed.length ? ` Expression matrix uses older symbols: ${renamed.join(', ')}.` : ''),
    'info');

  el('downloadData').onclick = () => {
    downloadCSV(`pcat_fusion_${sample}_${donor}-${acceptor}.csv`,
      ['sample_id', 'group', donor, acceptor],
      points.map(p => [p.sample, p.group, vd[idx.get(p.sample)], va[idx.get(p.sample)]]));
  };
  el('downloadPlot').onclick = () =>
    downloadPlot(el('plot'), `pcat_fusion_${sample}_${donor}-${acceptor}`);

  wireCircosDownload();

  function wireCircosDownload() {
    el('downloadCircos').onclick = () => {
      const svg = el('circos').querySelector('svg');
      if (!svg) return;
      const a = document.createElement('a');
      a.href = URL.createObjectURL(new Blob([svg.outerHTML], { type: 'image/svg+xml' }));
      a.download = `pcat_circos_${sample}.svg`;
      a.click();
      URL.revokeObjectURL(a.href);
    };
  }
})();
