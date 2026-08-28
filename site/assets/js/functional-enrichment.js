/* Functional enrichment. Port of multiple_genes_enrich_r.R, Enrich_R.R and
   request_enrich_result.py.

   This is the one module that always talked to something outside the portal, so
   it is also the one that survives a static rebuild unchanged in substance: the
   R code shelled out to Python to POST the gene list to Enrichr and GET the
   result, and the browser now makes those same two calls itself. Enrichr sends
   Access-Control-Allow-Origin back for any origin, so no proxy is needed.

   Production posts to http://amp.pharm.mssm.edu/Enrichr, the retired hostname.
   That host is not dead: it answers 307 to https://maayanlab.cloud/Enrichr, and
   a 307 preserves the POST body, so production still works through the
   redirect. The new host is used directly here to save the extra hop.

   Two deviations:
   - The original recomputed on every keystroke, because the Shiny output was
     reactive to the text box. Against a third-party API that is one request per
     character typed, so an explicit RUN button gates it here.
   - GTEx_Tissue_Sample_Gene_Expression_Profiles_up no longer exists at Enrichr;
     it is now GTEx_Tissue_Expression_Up, and that is what the dropdown offers.
     The other 25 libraries in the original list still answer, including the
     four that Enrichr no longer advertises (Reactome_2016 and the three
     GO_*_2018 sets), which stay queryable even though they are unlisted. */
(function () {
  'use strict';
  const { message, renderTable, downloadCSV, esc } = PCAT;
  PCAT.chrome();
  const el = id => document.getElementById(id);

  const ENRICHR = 'https://maayanlab.cloud/Enrichr';

  // The dropdown from UIs/multiple_genes_enrich_r.R, in its original order,
  // with the one renamed library corrected.
  const LIBRARIES = ['Reactome_2016', 'KEGG_2019_Human', 'WikiPathways_2019_Human',
    'GO_Biological_Process_2018', 'GO_Cellular_Component_2018',
    'GO_Molecular_Function_2018', 'BioCarta_2016', 'MSigDB_Computational',
    'MSigDB_Oncogenic_Signatures', 'Cancer_Cell_Line_Encyclopedia',
    'NCI-60_Cancer_Cell_Lines', 'Achilles_fitness_decrease',
    'Achilles_fitness_increase', 'DSigDB',
    'DepMap_WG_CRISPR_Screens_Broad_CellLines_2019',
    'DepMap_WG_CRISPR_Screens_Sanger_CellLines_2019', 'TargetScan_microRNA_2017',
    'miRTarBase_2017', 'ChEA_2016', 'Chromosome_Location',
    'ENCODE_Histone_Modifications_2015', 'ENCODE_TF_ChIP-seq_2015',
    'Epigenomics_Roadmap_HM_ChIP-seq', 'Transcription_Factor_PPIs',
    'ENCODE_and_ChEA_Consensus_TFs_from_ChIP-X', 'GTEx_Tissue_Expression_Up'];

  // The adrenocortical signature behind the original "Example genes" link.
  const EXAMPLE = ['CYP21A2', 'CYP11B1', 'HSD3B2', 'MGARP', 'STAR', 'CYP17A1',
    'NOV', 'SULT2A1', 'ATP4A', 'CYP11A1', 'FDXR', 'SOAT1', 'ABCB1', 'SCARB1',
    'CYP11B2', 'INHA', 'HOXA5', 'FDX1', 'TM7SF2', 'TBX3', 'AOX1', 'SLC16A9',
    'DLK1', 'MC2R', 'NR5A1'];

  // The nine columns request_enrich_result.py names, in Enrichr's array order.
  const COLUMNS = ['Rank', 'Term name', 'P-value', 'Z-score', 'Combined score',
    'Overlapping genes', 'Adjusted p-value', 'Old p-value', 'Old adjusted p-value'];
  const NUMERIC = new Set(['P-value', 'Z-score', 'Combined score', 'Adjusted p-value']);

  let current = null;

  el('library').innerHTML = LIBRARIES.map(l => `<option>${esc(l)}</option>`).join('');

  const typed = () => el('genes').value.split(/[\s,;]+/).map(s => s.trim()).filter(Boolean);

  function check() {
    const n = typed().length;
    el('run').textContent = n ? 'RUN' : 'NOT RUNNABLE';
    el('run').className = `btn ${n ? 'btn-success' : 'btn-danger'}`;
    el('run').disabled = !n;
    return n;
  }

  el('genes').oninput = () => { check(); };
  el('example').onclick = e => {
    e.preventDefault(); el('genes').value = EXAMPLE.join('\n'); check();
  };
  el('library').onchange = () => { if (current) run(); };
  el('run').onclick = run;

  /** format(x, scientific=TRUE, digits=2), the formatting process_df2dt applies. */
  const sci = v => Number.isFinite(v) ? v.toExponential(1) : '';

  async function run() {
    const genes = typed();
    if (!genes.length) {
      message(el('status'), 'please input at least one genes', 'info');
      return;
    }
    const library = el('library').value;
    el('results').innerHTML = '';
    el('downloadData').disabled = true;
    current = null;
    message(el('status'), `Querying Enrichr for ${genes.length} genes against ${library}…`, 'info');

    let rows;
    try {
      const form = new FormData();
      form.append('list', genes.join('\n'));
      form.append('description', 'pCAT');
      const add = await fetch(`${ENRICHR}/addList`, { method: 'POST', body: form });
      if (!add.ok) throw new Error(`addList returned ${add.status}`);
      const { userListId } = await add.json();

      const res = await fetch(
        `${ENRICHR}/enrich?userListId=${encodeURIComponent(userListId)}`
        + `&backgroundType=${encodeURIComponent(library)}`);
      if (!res.ok) throw new Error(`enrich returned ${res.status}`);
      const data = await res.json();
      rows = data[library] || [];
    } catch (err) {
      // Enrich_R.R shows one message for every failure mode; this one at least
      // says which call broke.
      message(el('status'),
        `Getting bad response from enrichr (${err.message}). `
        + `Enrichr may be down, or the gene list may not have been accepted.`, 'error');
      return;
    }

    // process_df2dt keeps only the terms below a raw p of 0.1.
    const kept = rows.filter(r => r[2] < 0.1).map(r => {
      const o = {};
      COLUMNS.forEach((c, i) => { o[c] = r[i]; });
      o['Overlapping genes'] = (r[5] || []).join(' ');
      return o;
    });

    if (!kept.length) {
      message(el('status'),
        `No term in ${library} reached p < 0.1 for these ${genes.length} genes.`, 'error');
      return;
    }
    message(el('status'),
      `${kept.length} of ${rows.length} ${library} terms at p < 0.1.`, 'info');

    renderTable(el('results'), COLUMNS.map(c => ({
      key: c,
      label: c,
      render: r => esc(NUMERIC.has(c) ? sci(r[c]) : r[c]),
      text: r => NUMERIC.has(c) ? r[c] : r[c],
    })), kept, { pageLength: 20 });

    current = { library, rows: kept };
    el('downloadData').disabled = false;
  }

  el('downloadData').onclick = () => {
    if (!current) return;
    downloadCSV(`pcat_enrichment_${current.library}.csv`, COLUMNS,
      current.rows.map(r => COLUMNS.map(c => NUMERIC.has(c) ? sci(r[c]) : r[c])));
  };

  check();
})();
