/* PDX search: clinical / mutation / fusion / drug modes over the exported tables.
   Port of UIs/PDX_model_selector.R + the selector half of PDX_model_analysis.R. */
(async function () {
  'use strict';
  const { loadTable, renderTable, message, esc, autocomplete } = PCAT;
  PCAT.chrome();

  const el = id => document.getElementById(id);
  const status = el('status'), results = el('results');

  let models, mutations, fusions, drugResponse, drugs;
  try {
    [models, mutations, fusions, drugResponse, drugs] = await Promise.all(
      ['models', 'mutations', 'fusions', 'drug_response', 'drugs'].map(loadTable));
  } catch (e) {
    message(status, `Could not load data: ${e.message}`, 'error');
    return;
  }

  // ---- shared column definitions -------------------------------------------
  const YN = v => (v === '1' ? 'Yes' : v === '0' ? 'No' : 'NA');
  const modelLink = sid =>
    `<a class="model-link" href="model.html?sample_id=${encodeURIComponent(sid)}" target="_blank">${esc(sid)}</a>`;

  // Excel stores some ages as binary floats (16.079999999999998). Format for
  // display only; the exported JSON keeps the value verbatim.
  const fmtAge = v => {
    const n = parseFloat(v);
    return (v === '' || v == null || isNaN(n)) ? (v || 'NA')
      : String(parseFloat(n.toFixed(1)));
  };

  const CLIN_TAIL = [
    ['sex', 'Sex'], ['phase', 'Phase'], ['age_year', 'Age_year'],
    ['mutation', 'HasMutationData'], ['copy_number', 'HasCopynumberData'],
    ['expression_fusion', 'HasFusionData'], ['drug_testing', 'HasDrugTestingData'],
    ['site_of_initial_tumor', 'Site_of_Initial_Tumor'],
    ['site_of_specimen', 'Site_of_Specimen'],
    ['stage_of_disease', 'Stage_of_Disease'], ['risk_group', 'Risk_Group'],
    ['cog_studies', 'COG_studies'], ['prior_therapy', 'Prior_Therapy']
  ];
  const FLAGS = new Set(['mutation', 'copy_number', 'expression_fusion', 'drug_testing']);
  const cellOf = (r, k) => FLAGS.has(k) ? YN(r[k])
    : k === 'age_year' ? fmtAge(r[k]) : (r[k] || '');
  const tailCols = keys => keys.map(([k, label]) => ({
    key: k, label,
    render: r => esc(cellOf(r, k) || 'NA'),
    text: r => cellOf(r, k)
  }));

  // ---- model lookup ---------------------------------------------------------
  const modelById = new Map(models.rows.map(r => [r[0], models.obj(r)]));
  const diseases = models.values('histology');

  const dSel = el('disease');
  dSel.innerHTML = `<option value="pan-cancer">pan-cancer</option>` +
    diseases.map(d => `<option>${esc(d)}</option>`).join('');

  const cohort = () => {
    const d = dSel.value;
    return d === 'pan-cancer'
      ? [...modelById.values()]
      : [...modelById.values()].filter(m => m.histology === d);
  };

  // ---- picker options, built from data actually present ---------------------
  // The Shiny app offered all 58,387 TARGET genes here regardless of mode, so most
  // choices dead-ended. These lists come from the tables themselves.
  const mutGenes = mutations.values('gene_name');
  const fusionGenes = [...new Set([...fusions.values('donor_gene'),
                                   ...fusions.values('acceptor_gene')])]
    .sort((a, b) => a.localeCompare(b));
  const drugList = drugs.values('drug_id');
  const drugMeta = new Map(drugs.rows.map(r => [r[0], drugs.obj(r)]));

  let currentRows = [], currentCols = [];

  // Type-ahead rather than a <select>: mutation mode alone has 13,916 genes.
  const picker = autocomplete(el('picker'), {
    onPick: () => run(), onCommit: () => run(), max: 50
  });

  function setPicker(mode) {
    const box = el('pickerBox');
    if (mode === 'clinical') { box.style.display = 'none'; el('mechanism').innerHTML = ''; return; }
    box.style.display = '';
    const cfg = {
      mutation: ['Type a gene:', mutGenes,
        `${mutGenes.length.toLocaleString()} genes carry a mutation in this dataset`],
      fusion: ['Type a gene:', fusionGenes,
        `${fusionGenes.length} genes take part in a fusion`],
      drug: ['Type a drug:', drugList,
        `${drugList.length} drugs have response data`]
    }[mode];
    el('pickerLabel').textContent = cfg[0];
    picker.setItems(cfg[1], cfg[2]);
    el('mechanism').innerHTML = '';
  }

  function showMechanism(drug) {
    const m = drugMeta.get(drug);
    if (!m) { el('mechanism').innerHTML = ''; return; }
    const pm = (m.pubmed_ids || '').split(';').filter(Boolean);
    el('mechanism').innerHTML =
      `<div class="pcat-tip"><strong>What is ${esc(drug)}</strong>
        <div class="mt-1">${esc(m.mechanism || 'Mechanism not recorded')}</div>
        ${m.annotation_name && m.annotation_name !== drug
          ? `<div class="mt-1 small">Also known as ${esc(m.annotation_name)}</div>` : ''}
        ${pm.length ? `<div class="mt-1 small">PubMed: ${pm.map(p =>
            `<a href="https://pubmed.ncbi.nlm.nih.gov/${encodeURIComponent(p)}/" target="_blank">${esc(p)}</a>`
          ).join(', ')}</div>` : `<div class="mt-1 small text-muted">No citation recorded</div>`}
      </div>`;
  }

  // ---- the four modes -------------------------------------------------------
  function run() {
    const mode = el('varType').value;
    const gene = picker.value();
    results.innerHTML = ''; status.innerHTML = '';
    el('download').disabled = true;

    const inCohort = new Map(cohort().map(m => [m.sample_id, m]));

    if (mode !== 'clinical' && !gene) {
      const typed = el('picker').value.trim();
      message(status, typed
        ? `"${typed}" is not in this dataset`
        : (mode === 'drug' ? 'please input a drug' : 'please input a gene'),
        typed ? 'warn' : 'info');
      return;
    }

    let rows, cols;
    if (mode === 'clinical') {
      rows = [...inCohort.values()];
      cols = [{ key: 'sample_id', label: 'sample_id', render: r => modelLink(r.sample_id) },
              { key: 'histology', label: 'Histology' },
              { key: 'histology_detailed', label: 'Histology_Detailed' },
              ...tailCols(CLIN_TAIL.filter(([k]) =>
                !['stage_of_disease', 'risk_group', 'cog_studies', 'prior_therapy'].includes(k)))];

    } else if (mode === 'mutation') {
      rows = mutations.lookup('gene_name', gene)
        .map(r => mutations.obj(r))
        .filter(m => inCohort.has(m.sample_id))
        .map(m => Object.assign({}, inCohort.get(m.sample_id),
          { hgvsp_short: m.hgvsp_short, mut_group: m.mut_group }));
      if (!rows.length) {
        message(status, 'this gene does not have mutation event in this cohort', 'warn');
        return;
      }
      cols = [{ key: 'sample_id', label: 'sample_id', render: r => modelLink(r.sample_id) },
              { key: 'histology', label: 'Histology' },
              { key: 'histology_detailed', label: 'Histology_Detailed' },
              { key: 'hgvsp_short', label: 'HGVSp_Short' },
              { key: 'mut_group', label: 'mut_group' },
              ...tailCols(CLIN_TAIL)];

    } else if (mode === 'fusion') {
      const hits = fusions.rows.map(r => fusions.obj(r))
        .filter(f => f.donor_gene === gene || f.acceptor_gene === gene);
      rows = hits.filter(f => inCohort.has(f.sample_id))
        .map(f => Object.assign({}, inCohort.get(f.sample_id), { fusion: f.fusion }));
      if (!rows.length) {
        message(status, 'this gene does not have fusion event in this cohort', 'warn');
        return;
      }
      cols = [{ key: 'sample_id', label: 'sample_id', render: r => modelLink(r.sample_id) },
              { key: 'histology', label: 'Histology' },
              { key: 'histology_detailed', label: 'Histology_Detailed' },
              { key: 'fusion', label: 'Fusion' },
              ...tailCols(CLIN_TAIL)];

    } else { // drug
      showMechanism(gene);
      rows = drugResponse.rows.map(r => drugResponse.obj(r))
        .filter(d => d.drug_id === gene && inCohort.has(d.sample_id))
        .map(d => Object.assign({}, inCohort.get(d.sample_id), {
          response_level: d.response_level,
          response_annotation: RL[d.response_level] || ''
        }));
      if (!rows.length) {
        message(status, 'no model in this cohort was tested with this drug', 'warn');
        return;
      }
      cols = [{ key: 'sample_id', label: 'sample_id', render: r => modelLink(r.sample_id) },
              { key: 'response_level', label: gene },
              { key: 'response_annotation', label: 'Response' },
              { key: 'histology', label: 'Histology' },
              { key: 'histology_detailed', label: 'Histology_Detailed' },
              ...tailCols(CLIN_TAIL)];
    }

    currentRows = rows; currentCols = cols;
    renderTable(results, cols, rows, { pageLength: 10 });
    el('download').disabled = false;
  }

  const RL = { 1: 'PD1', 2: 'PD2', 3: 'SD', 4: 'PR', 5: 'CR', 6: 'MCR' };

  // ---- CSV download ---------------------------------------------------------
  el('download').onclick = () => {
    const q = s => `"${String(s ?? '').replace(/"/g, '""')}"`;
    const body = [currentCols.map(c => q(c.label)).join(',')]
      .concat(currentRows.map(r => currentCols.map(c =>
        q(c.text ? c.text(r) : r[c.key])).join(',')))
      .join('\n');
    const a = document.createElement('a');
    a.href = URL.createObjectURL(new Blob([body], { type: 'text/csv' }));
    a.download = `pcat_pdx_search_${el('varType').value}.csv`;
    document.body.appendChild(a); a.click(); a.remove();
  };

  el('varType').onchange = () => { setPicker(el('varType').value); run(); };
  el('disease').onchange = run;

  setPicker('clinical');
  run();
})();
