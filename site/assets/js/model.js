/* Model detail page. Port of UIs/PDX_model_detail.R and the detail half of
   PDX_model_analysis.R: five stacked tables, each gated on its availability flag. */
(async function () {
  'use strict';
  const { loadTable, renderTable, renderDetail, message, param, esc } = PCAT;
  PCAT.chrome();
  const el = id => document.getElementById(id);

  const sid = param('sample_id');
  el('title').textContent = sid ? `sample ${sid} detail:` : 'no model selected';
  if (!sid) { message(el('patient'), 'No sample_id given in the URL.', 'error'); return; }

  let models, mutations, fusions, drugResponse, drugs;
  try {
    [models, mutations, fusions, drugResponse, drugs] = await Promise.all(
      ['models', 'mutations', 'fusions', 'drug_response', 'drugs'].map(loadTable));
  } catch (e) {
    message(el('patient'), `Could not load data: ${e.message}`, 'error');
    return;
  }

  const row = models.rows.find(r => r[0] === sid);
  if (!row) {
    ['patient', 'sample', 'mutations', 'fusions', 'preclinical'].forEach(h =>
      message(el(h), 'no clinical data for the selected sample', 'error'));
    return;
  }
  const m = models.obj(row);
  const YN = v => (v === '1' ? 'Yes' : v === '0' ? 'No' : 'NA');
  const has = flag => m[flag] === '1';
  const fmtAge = v => {
    const n = parseFloat(v);
    return (v === '' || v == null || isNaN(n)) ? (v || 'NA')
      : String(parseFloat(n.toFixed(1)));
  };

  // ---- Patient -------------------------------------------------------------
  renderDetail(el('patient'), [
    ['Histology', m.histology], ['Histology Detailed', m.histology_detailed],
    ['Molecular Subtype', m.molecular_subtype_brain],
    ['Sex', m.sex], ['Phase', m.phase], ['Age year', fmtAge(m.age_year)],
    ['Reported Ethnicity', m.reported_ethnicity],
    ['Inferred Ethnicity', m.inferred_ethnicity],
    ['HasDrugTestingData', YN(m.drug_testing)],
    ['Patient last alive year', m.patient_last_alive_year],
    ['Patient OS to last alive date days', m.patient_os_to_last_alive_date_days],
    ['Patient EFS from Dx to 1st Progression days',
      m.patient_efs_from_dx_to_1st_progression_days],
    ['Time from Dx to sample for model days',
      m.time_from_dx_to_sample_for_model_days]
  ]);

  // ---- Sample --------------------------------------------------------------
  renderDetail(el('sample'), [
    ['sample id', m.sample_id],
    ['Sample type', m.sample_type],
    ['Organ of Origin', m.organ_of_origin],
    ['Alias name', m.alias_name],
    ['TARGET ID', m.target_id],
    ['Site of Initial Tumor', m.site_of_initial_tumor],
    ['Site of Specimen', m.site_of_specimen],
    ['New Histopathology', m.new_histopathology],
    ['Stage of Disease', m.stage_of_disease],
    ['Risk Group', m.risk_group],
    ['COG studies', m.cog_studies],
    ['Prior Therapy', m.prior_therapy]
  ]);

  // ---- Mutations -----------------------------------------------------------
  if (!has('mutation')) {
    message(el('mutations'), 'No mutation data for this sample', 'info');
  } else {
    const rows = mutations.lookup('sample_id', sid).map(r => mutations.obj(r));
    if (!rows.length) message(el('mutations'), 'No mutation data for this sample', 'info');
    else renderTable(el('mutations'), [
      'gene_name', 'mut_group', 'variant_type', 'hgvsp_short', 'chromosome',
      'start_position', 'end_position', 'strand', 'reference_allele',
      'tumor_seq_allele1', 'tumor_seq_allele2', 't_alt_count', 'n_alt_count',
      't_ref_count', 'n_ref_count', 'matched_norm_sample_barcode', 'swissprot'
    ].map(k => ({ key: k, label: k })), rows, { pageLength: 10 });
  }

  // ---- Fusions -------------------------------------------------------------
  if (!has('expression_fusion')) {
    message(el('fusions'), 'No fusion data for this sample', 'info');
  } else {
    const rows = fusions.lookup('sample_id', sid).map(r => fusions.obj(r));
    if (!rows.length) message(el('fusions'), 'No fusion event found for this sample', 'info');
    else renderTable(el('fusions'),
      fusions.fields.filter(f => f !== 'sample_id').map(k => ({ key: k, label: k })),
      rows, { pageLength: 10 });
  }

  // ---- Preclinical ---------------------------------------------------------
  const RL = { 1: 'PD1', 2: 'PD2', 3: 'SD', 4: 'PR', 5: 'CR', 6: 'MCR' };
  if (!has('drug_testing')) {
    message(el('preclinical'), 'No drug testing data for this sample', 'info');
  } else {
    const meta = new Map(drugs.rows.map(r => [r[0], drugs.obj(r)]));
    const rows = drugResponse.lookup('sample_id', sid)
      .map(r => drugResponse.obj(r))
      .map(d => {
        const a = meta.get(d.drug_id) || {};
        return {
          drug_name: d.drug_id,
          alt_name: a.annotation_name && a.annotation_name !== d.drug_id ? a.annotation_name : '',
          response_level: d.response_level,
          response_annotation: RL[d.response_level] || '',
          mechanism: a.mechanism || '',
          pubmed: a.pubmed_ids || '',
          first_pub_date: a.first_pub_year || ''
        };
      });
    if (!rows.length) {
      message(el('preclinical'), 'all drug showing no response to this sample', 'info');
    } else {
      renderTable(el('preclinical'), [
        { key: 'drug_name', label: 'Drug_Name' },
        { key: 'alt_name', label: 'Alt_name' },
        { key: 'response_level', label: 'Response_Level' },
        { key: 'response_annotation', label: 'Response_Level_annotation' },
        { key: 'mechanism', label: 'Mechanism' },
        {
          key: 'pubmed', label: 'PubMed',
          render: r => (r.pubmed || '').split(';').filter(Boolean).map(p =>
            `<a href="https://pubmed.ncbi.nlm.nih.gov/${encodeURIComponent(p)}/" target="_blank">${esc(p)}</a>`
          ).join(', ')
        },
        { key: 'first_pub_date', label: 'First_Pub_Date' }
      ], rows, { pageLength: 10 });
    }
  }
})();
