'use strict';

// Source keys are stable identifiers for the results API and existing bookmarks.
// A study may inform several analyses. A link never implies a shared participant ID.
const route18 = {
  F1: ['Cell atlas', 'Cells and nuclei', [['Cell atlas', 'atlas'], ['Project maps', 'datasets?status=atlas'], ['Named subtypes', 'states']]],
  F2: ['Program families', '85 families in 33 cell classes', [['View family genes', 'tables?fig=F2&family=Early+response'], ['All families', 'tables?fig=F2&table=Family_summary'], ['Program landscape', 'landscape'], ['Donor contrasts', 'analysis?show=genes'], ['STAT1 evidence', 'evidence?gene=STAT1']]],
  F3: ['Cellular sources', 'RNA programs across organs', [['Source contrasts', 'tables?fig=F3&table=Source27_focus'], ['Epithelial stress', 'tables?fig=S76&source=Epithelial+stress'], ['S100 response', 'tables?fig=S76&source=S100+response'], ['Treatment pairs', 'tables?fig=S77&table=Source27_paired'], ['Compare profiles', 'tables?fig=F3&groups=Both'], ['IBDome', 1794], ['IBDverse', 19], ['Skin and blood', 385], ['Stable COPD', 968], ['COPD exacerbation', 967], ['Histology', 'bio?tab=histology']]],
  F4: ['Tissue regions', 'Regional shifts in immune states', [['Within-person contrasts', 'tables?fig=F4&table=Regional_adjusted'], ['Renal follow-up', 'tables?fig=S42&table=Renal_followup'], ['IBDverse', 19], ['Four genes by cell class', 'datasets?id=19&plot=signature&group=lineage&gene=CXCL9,CXCL10,CXCL8,S100A12'], ['Matched donors', 'datasets?id=19&plot=pairs'], ['C1QC expression', 'expression?gene=C1QC']]],
  F5: ['Spatial niches', 'Neighbors across six tissues', [['Spatial contrasts', 'tables?fig=F5&table=Shared_contrast'], ['Colon · GSE234713', 1724], ['Kidney · GSE294965', 1746], ['Skin · GSE202011', 1716], ['Skin · GSE206391', 1717], ['Spatial explorer', 'spatial'], ['CXCL10 expression', 'expression?gene=CXCL10']]],
  F6: ['Genetic regulation', 'Risk loci and expression', [['IBDverse eQTLs', 3120], ['GSE266616', 244], ['GSE282122', 271], ['Genetic associations', 'omics?tab=genetics'], ['QTLs', 'omics?tab=qtl'], ['Methylation', 'omics?tab=methylation']]],
  F7: ['Serum and blood', 'IBD and lupus cohorts', [['ILLUMINATE trials · GSE88884', 1471], ['IBDome', 1794], ['Lupus cohorts', 'datasets?dx=01.02'], ['Interferon programs', 'landscape?q=Interferon']]],
  F8: ['Tissue recovery', 'Endothelial selectivity and epithelial recovery', [["Paired comparisons", "tables?fig=F8&table=Axis26_focus"], ["Vascular comparisons", "tables?fig=F8&table=Vessel25_focus"], ["Immune scores", "tables?fig=F8&table=Recovery24_scores"], ["Cohorts", "tables?fig=F8&table=Recovery24_cohort"], ["Fractions", "tables?fig=F8&table=Recovery24_fractions"], ["RNA sources", "tables?fig=F8&table=Recovery24_shares"], ["Changes", "tables?fig=F8&table=Recovery24_changes"], ["Plasma cells", "tables?fig=F8&table=Recovery24_partition"], ["Anti-TNF \u00b7 GSE282122", 271], ["Paired designs", "tx?tab=pairs"], ["Earlier outcomes", "tables?fig=F8&table=Transfer_performance"]]]
};
const supp18 = {
  S76: [['Source fractions', 'tables?fig=S76&table=Source27_atlas'], ['Organ comparisons', 'tables?fig=S76&table=Source27_contrasts'], ['Named subtypes', 'tables?fig=S76&table=Source27_subtypes'], ['Studies', 'tables?fig=S76&table=Source27_studies'], ['Cluster scores', 'tables?fig=S76&table=Source27_clusters'], ['Epithelial stress', 'tables?fig=S76&source=Epithelial+stress'], ['S100 response', 'tables?fig=S76&source=S100+response'], ['Program families', 'tables?fig=F2&family=S100+response']],
  S77: [['Treatment pairs', 'tables?fig=S77&table=Source27_paired'], ['Leading subtypes', 'tables?fig=S77&table=Source27_leaders'], ['Measured genes', 'tables?fig=S77&table=Source27_coverage'], ['Cellular sources', 'tables?fig=S76&source=S100+response']],
  S78: [['Cellular trajectories', 'tables?fig=S78&table=Space27_cells'], ['Independent studies', 'tables?fig=S78&table=Space27_validation'], ['Correlation contrasts', 'tables?fig=S78&table=Space27_contrast'], ['Epithelial states', 'tables?fig=S78&table=Space27_tissue'], ['Skin neighborhoods', 'tables?fig=S78&table=Space27_skin'], ['Colon neighborhoods', 'tables?fig=S78&table=Space27_colon'], ['Marker genes', 'tables?fig=S78&table=Space27_markers'], ['Studies', 'tables?fig=S78&table=Space27_scope']],
  S79: [['Follow-up', 'tables?fig=S79&table=Return27_effects'], ['Clinical covariates', 'tables?fig=S79&table=Return27_adjusted'], ['Study design', 'tables?fig=S79&table=Return27_cohorts'], ['Mapped genes', 'tables?fig=S79&table=Return27_membership']],
  S71: [["Paired endothelial states", "tables?fig=S71&table=Select26_paired"], ["Within participants", "tables?fig=S71&table=Select26_within"], ["Linked responses", "tables?fig=S71&table=Select26_chains"], ["Study context", "tables?fig=S71&table=Select26_context"], ["Measurement depth", "tables?fig=S71&table=Select26_depth"], ["Endothelial atlas", "tables?fig=S70"]],
  S72: [["Paired skin responses", "tables?fig=S72&table=Skin26_programs"], ["Treatment groups", "tables?fig=S72&table=Skin26_cohorts"], ["Differences in recovery", "tables?fig=S72&table=Skin26_contrast"], ["Reference choice", "tables?fig=S72&table=Skin26_references"], ["Tissue genes", "tables?fig=S72&table=Skin26_genes"], ["Additional studies", "tables?fig=S72&table=Skin26_external"], ["Resolved epidermis", "tables?fig=S72&table=Skin26_resolved"], ["Clinical response", "tables?fig=S72&table=Skin26_clinical"], ["Psoriasis · GSE201827", 1059], ["Intestinal history", "tables?fig=S68"]],
  S73: [["Airway trajectories", "tables?fig=S73&table=Air26_trajectories"], ["Study scope", "tables?fig=S73&table=Air26_scope"], ["Paired results", "tables?fig=S73&table=Air26_paired"], ["Keratin expression", "tables?fig=S73&table=Air26_keratins"], ["Gene results", "tables?fig=S73&table=Air26_genes"], ["External cohorts", "tables?fig=S73&table=Air26_external"], ["Related skin studies", "tables?fig=S72"]],
  S74: [["Pooled recovery models", "tables?fig=S74&table=Axis26_pooled"], ["Paired changes", "tables?fig=S74&table=Axis26_changes"], ["Treatment comparisons", "tables?fig=S74&table=Axis26_treatment"], ["Model dimensions", "tables?fig=S74&table=Axis26_dimensions"], ["Program loadings", "tables?fig=S74&table=Axis26_loadings"], ["Similarity", "tables?fig=S74&table=Axis26_similarity"], ["Clinical endpoints", "tables?fig=S74&table=Axis26_endpoints"], ["Paired designs", "tx?tab=pairs"]],
  S75: [["Gut and skin transfer", "tables?fig=S75&table=Axis26_cross_transfer"], ["Transfer directions", "tables?fig=S75&table=Axis26_cross_direction"], ["RNA weights", "tables?fig=S75&table=Axis26_cross_weights"], ["Adjusted estimates", "tables?fig=S75&table=Axis26_cross_adjusted"], ["Local history", "tables?fig=S75&table=Axis26_gut_history"], ["Gut trajectories", "tables?fig=S75&table=Axis26_gut_trajectories"], ["Resolution", "tables?fig=S75&table=Axis26_gut_resolution"], ["Later visits", "tables?fig=S75&table=Axis26_gut_later"], ["Gut · GSE100833", 779], ["Anti-TNF · GSE282122", 271]],
  S66: [["RNA sources", "tables?fig=S66&table=Origin25_shares"], ["Cohorts", "tables?fig=S66&table=Origin25_cohorts"], ["Changes by cell type", "tables?fig=S66&table=Origin25_changes"], ["Cell fractions and expression", "tables?fig=S66&table=Origin25_partition"], ["Gut and skin", "tables?fig=S66&table=Origin25_joint"], ["Gene sets", "tables?fig=S66&table=Origin25_genes"], ["Anti-TNF · GSE282122", 271], ["Related cell states", "tables?fig=S61"]],
  S67: [["Spatial neighborhoods", "tables?fig=S67&table=Space25_niches"], ["Across studies", "tables?fig=S67&table=Space25_replication"], ["Distance bands", "tables?fig=S67&table=Space25_radii"], ["Tissue compartments", "tables?fig=S67&table=Space25_compartment"], ["Kidney", "tables?fig=S67&table=Space25_renal"], ["Marker sets", "tables?fig=S67&table=Space25_markers"], ["Spatial explorer", "spatial"], ["Colon · GSE234713", 1724], ["Kidney · GSE294965", 1746]],
  S68: [["RNA programs", "tables?fig=S68&table=History25_programs"], ["Participant counts", "tables?fig=S68&table=History25_context"], ["Paired visits", "tables?fig=S68&table=History25_trajectory"], ["Divergent responses", "tables?fig=S68&table=History25_differences"], ["Tissue genes", "tables?fig=S68&table=History25_genes"], ["Captured transcripts", "tables?fig=S68&table=History25_source"], ["Epithelial cells", "tables?fig=S68&table=History25_cell"], ["Subsequent activity", "tables?fig=S68&table=History25_outcome"], ["Gut · GSE100833", 779], ["Anti-TNF · GSE282122", 271], ["Segment follow-up", "tables?fig=S65"]],
  S69: [["Across treatment studies", "tables?fig=S69&table=Vessel25_pooled"], ["Study estimates", "tables?fig=S69&table=Vessel25_studies"], ["Treatment arms", "tables?fig=S69&table=Vessel25_arms"], ["Clinical outcomes", "tables?fig=S69&table=Vessel25_clinical"], ["Pooled outcomes", "tables?fig=S69&table=Vessel25_clinical_pool"], ["Matrix associations", "tables?fig=S69&table=Vessel25_matrix_summary"], ["Paired designs", "tx?tab=pairs"]],
  S70: [["Across cell studies", "tables?fig=S70&table=Vessel25_atlas_summary"], ["Study estimates", "tables?fig=S70&table=Vessel25_atlas_studies"], ["Local tissue", "tables?fig=S70&table=Vessel25_atlas_local"], ["Paired cells", "tables?fig=S70&table=Vessel25_cell_pair"], ["Changes by cell type", "tables?fig=S70&table=Vessel25_cell_changes"], ["Local comparisons", "tables?fig=S70&table=Vessel25_local"], ["Study sources", "tables?fig=S70&table=Vessel25_sources"], ["Cell atlas", "atlas"], ["Anti-TNF · GSE282122", 271]],
  S61: [["All 258 clusters", "tables?fig=S61&table=State24_catalog"], ["Matched subtypes", "tables?fig=S61&table=State24_matched"], ["Divergence", "tables?fig=S61&table=State24_divergence"], ["Persistence", "tables?fig=S61&table=State24_persistence"], ["S55", "tables?fig=S55"], ["S62", "tables?fig=S62"]],
  S62: [["Evidence", "tables?fig=S62&table=Context24_evidence"], ["Regulators", "tables?fig=S62&table=Context24_network"], ["Risk loci", "tables?fig=S62&table=Context24_risk"], ["Spatial data", "tables?fig=S62&table=Context24_space"], ["Methylation", "tables?fig=S62&table=Context24_methyl"], ["S56", "tables?fig=S56"], ["S52", "tables?fig=S52"]],
  S63: [["Cohorts", "tables?fig=S63&table=Clinical24_cohorts"], ["Change by recurrence", "tables?fig=S63&table=Clinical24_shift"], ["Month 6 RNA", "tables?fig=S63&table=Clinical24_baseline"], ["Tissue contrasts", "tables?fig=S63&table=Clinical24_effects"], ["Paired changes", "tables?fig=S63&table=Clinical24_changes"], ["Endoscopic scores", "tables?fig=S63&table=Clinical24_grades"], ["Markers", "tables?fig=S63&table=Clinical24_markers"], ["S59", "tables?fig=S59"], ["S65", "tables?fig=S65"]],
  S64: [["Across studies", "tables?fig=S64&table=Course24_pooled"], ["Trial data", "tables?fig=S64&table=Course24_trials"], ["Placebo comparisons", "tables?fig=S64&table=Course24_placebo"], ["Genes", "tables?fig=S64&table=Course24_genes"], ["S58", "tables?fig=S58"], ["S60", "tables?fig=S60"]],
  S65: [["Site history", "tables?fig=S65&table=Course24_history"], ["Site counts", "tables?fig=S65&table=Course24_follow_counts"], ["Quiet sites", "tables?fig=S65&table=Course24_quiet"], ["S57", "tables?fig=S57"], ["S63", "tables?fig=S63"]],
  S55: [["Cell contributions", "tables?fig=S55&table=Cell23_partition"], ["Paired changes", "tables?fig=S55&table=Cell23_changes"], ["Adjusted changes", "tables?fig=S55&table=Cell23_adjusted"], ["Depth matching", "tables?fig=S55&table=Cell23_depth"], ["Matched contrasts", "tables?fig=S55&table=Cell23_contrast"], ["Residual differences", "tables?fig=S55&table=Cell23_gaps"], ["Joint declines", "tables?fig=S55&table=Cell23_joint"], ["Subtype contrasts", "tables?fig=S55&table=Cell23_interactions"], ["Gut · GSE282122", 271], ["T cell responses", "tables?fig=S51"], ["Gut activity", "tables?fig=S57"]],
  S56: [["Plasma cell neighbors", "tables?fig=S56&table=Space23_compartment"], ["Lineage comparison", "tables?fig=S56&table=Space23_specificity"], ["Cell proximity", "tables?fig=S56&table=Space23_proximity"], ["IgG and IgA", "tables?fig=S56&table=Space23_isotype"], ["Tissue regions", "tables?fig=S56&table=Space23_regional_gap"], ["Plasma cells", "tables?fig=S55"], ["Colon · GSE234713", 1724], ["Kidney · GSE294965", 1746], ["Spatial explorer", "spatial"]],
  S57: [["Intestinal activity", "tables?fig=S57&table=Follow23_effects"], ["Blood signals", "tables?fig=S57&table=Follow23_blood"], ["Cell contributions", "tables?fig=S57&table=Follow23_switch"], ["Gut · GSE100833", 779], ["Gut follow-up", "tables?fig=S53"], ["Plasma cells", "tables?fig=S55"]],
  S58: [["Response phases", "tables?fig=S58&table=Recall23_serial_phases"], ["Skin comparisons", "tables?fig=S58&table=Recall23_skin"], ["Serial samples", "tables?fig=S58&table=Recall23_serial_summary"], ["GSE117239", 855], ["GSE201827", 1059], ["Treatment course", "tables?fig=S48"], ["Flare outcomes", "tables?fig=S59"]],
  S59: [["Relapse", "tables?fig=S59&table=Outcome23_relapse"], ["Flares", "tables?fig=S59&table=Outcome23_flare"], ["Disease activity", "tables?fig=S59&table=Outcome23_activity"], ["Gene contrasts", "tables?fig=S59&table=Outcome23_genes"], ["Gut activity", "tables?fig=S57"], ["Skin trajectories", "tables?fig=S58"]],
  S60: [["Study effects", "tables?fig=S60&table=Matrix23_studies"], ["Pooled effects", "tables?fig=S60&table=Matrix23_pooled"], ["Treatment arms", "tables?fig=S60&table=Matrix23_arms"], ["Synovium · GSE198520", 562], ["Colon · GSE92415", 1483], ["Skin · GSE201827", 1059], ["Paired tissues", "tables?fig=S50"], ["Spatial niches", "tables?fig=S56"]],
  S50: [['Paired changes', 'tables?fig=S50&table=Recovery_paired'], ['Skin and gut', 'tables?fig=S50&table=Recovery_epithelium'], ['Matrix changes', 'tables?fig=S50&table=Recovery_matrix_pool'], ['Placebo comparisons', 'tables?fig=S50&table=Recovery_adjusted'], ['Skin and adipose tissue', 'tables?fig=S50&table=Recovery_fat'], ['Long-term follow-up', 'tables?fig=S50&table=Recovery_long'], ['Synovium · GSE198520', 562], ['Colon · GSE92415', 1483], ['Skin · GSE201827', 1059], ['Skin trajectories', 'tables?fig=S48']],
  S51: [['T cell contrasts', 'tables?fig=S51&table=Cell_Tresponse'], ['Matched T cells', 'tables?fig=S51&table=Cell_equalized'], ['Tissue response', 'tables?fig=S51&table=Cell_resolution'], ['Within T cells', 'tables?fig=S51&table=Cell_Tstate'], ['Cell composition', 'tables?fig=S51&table=Cell_partition'], ['Treatment · GSE282122', 271], ['Gut follow-up', 'tables?fig=S53']],
  S52: [['Tissue measurements', 'tables?fig=S52&table=Quiet_effects'], ['Paired visits', 'tables?fig=S52&table=Quiet_longitudinal'], ['Serum', 'tables?fig=S52&table=Quiet_serum'], ['Tissue and serum', 'tables?fig=S52&table=Quiet_gap'], ['Rectal follow-up', 'tables?fig=S52&table=Rectal_follow'], ['Methylation', 'omics?tab=methylation'], ['IBDome', 1794]],
  S53: [['Segment counts', 'tables?fig=S53&table=Bowel_tracking'], ['Residual RNA', 'tables?fig=S53&table=Bowel_residual'], ['Ileal endoscopy', 'tables?fig=S53&table=Bowel_endoscopy'], ['Changes over time', 'tables?fig=S53&table=Bowel_change'], ['Ileum and colon · GSE100833', 779], ['Anti-TNF · GSE282122', 271], ['T cell contrasts', 'tables?fig=S51']],
  S54: [['Local programs', 'tables?fig=S54&table=Location_programs'], ['Colon and kidney', 'tables?fig=S54&table=Location_shared'], ['Colon · GSE234713', 1724], ['Kidney · GSE294965', 1746], ['Spatial explorer', 'spatial'], ['Spatial neighborhoods', 'tables?fig=S47']],
  S46: [['Program loadings', 'tables?fig=S46&table=Loadings'], ['Histology', 'tables?fig=S46&table=Histology'], ['Program viewer', 'tables?fig=F2&family=Early+response'], ['Regional injury', 'tables?fig=S49']],
  S47: [['Neighborhood profiles', 'tables?fig=S47&table=Niche_composition'], ['RNA by niche', 'tables?fig=S47&table=Niche_response'], ['Across tissues', 'tables?fig=S47&table=Crossplatform_sites'], ['Colon', 1724], ['Kidney', 1746], ['Spatial explorer', 'spatial']],
  S48: [['Mean responses', 'tables?fig=S48&table=Course_average'], ['Treatment arms', 'tables?fig=S48&table=Course_arms'], ['Early and late changes', 'tables?fig=S48&table=Course_speed'], ['Paired studies', 'tx?tab=pairs']],
  S49: [['Regional estimates', 'tables?fig=S49&table=Regional_effects'], ['Clinical transfer', 'tables?fig=S49&table=Clinical_transfer'], ['IBDome', 1794], ['Patient profiles', 'tables?fig=F3&groups=Both']],
  S42: [['Regional estimates', 'tables?fig=S42&table=Regional_adjusted'], ['Gut', 779], ['Skin I', 1059], ['Skin II', 430], ['Skin III', 489], ['Airways', 1353], ['Synovium', 979], ['Lung', 973], ['Kidney I', 1174], ['Kidney II', 1057]],
  S43: [['Spatial associations', 'tables?fig=S43&table=Shared'], ['Colon', 1724], ['Kidney', 1746], ['Skin I', 1717], ['Skin II', 1716], ['Lung', 1757], ['Synovium', 1764], ['Spatial explorer', 'spatial']],
  S44: [['Segment models', 'tables?fig=S44&table=segment_RNA'], ['Seven skin cohorts', 'tables?fig=S44&table=baseline_forecasts'], ['Gut · GSE100833', 779], ['Gut · GSE282122', 271], ['GSE117239', 855], ['GSE201827', 1059], ['GSE140684', 936], ['GSE268958', 641], ['GSE69967', 1390], ['GSE193128', 1052]],
  S45: [['View family genes', 'tables?fig=F2&family=Early+response'], ['Recalculate by study', 'tables?fig=F2&exclude=largest'], ['Program landscape', 'landscape']],
  S34: [['IBDome', 1794], ['IBDverse', 19], ['E-MTAB-14509', 385], ['GSE148877', 968], ['GSE148871', 967]],
  S35: [['GSE234713', 1724], ['GSE294965', 1746], ['GSE202011', 1716], ['GSE206391', 1717]],
  S36: [['Baseline · GSE88884', 1471], ['ILLUMINATE-1', 1472], ['ILLUMINATE-2', 1473], ['GSE121239', 870], ['GSE72326', 1400]],
  S37: [['Bulk RNA cohorts', 'datasets?assay=Bulk+RNA'], ['Interferon programs', 'landscape?q=Interferon']],
  S38: [['E-MTAB-14509', 385], ['IBDome', 1794], ['GSE198520', 562], ['GSE92415', 1483]],
  S39: [['GSE194078', 165], ['GSE133028', 90], ['GSE138266', 95]],
  S40: [['Crohn disease · GSE100833', 779], ['COPD · GSE119314', 864], ['Compare Crohn cohorts', 'tables?fig=F3&groups=GSE100833']],
  S41: [['Skin and blood · E-MTAB-14509', 385], ['GSE117239', 855], ['GSE178228', 1023], ['GSE201827', 1059], ['Stable COPD', 968], ['COPD exacerbation', 967]]
};
const sourceTopics18 = {
  ...Object.fromEntries(Object.entries(route18).map(([key, [label]]) => [key, label])),
  S34: 'Blood and tissue profiles',
  S35: 'Epithelial–fibroblast interfaces',
  S36: 'Circulating interferon activity',
  S37: 'Coupling of early response and S100',
  S38: 'Skin and blood during treatment',
  S39: 'Cerebrospinal fluid and blood',
  S40: 'Independent paired cohorts',
  S41: 'Skin inflammation and follow-up',
  S42: 'Regional immune responses',
  S43: 'CXCL10 neighborhoods',
  S44: 'Gut and skin involvement',
  S45: 'Myeloid and cytotoxic markers',
  S46: 'Tissue states and histology',
  S47: 'Fibroblast and myeloid neighborhoods',
  S48: 'Treatment response by program',
  S49: 'Regional injury and cell composition',
  S50: 'Paired tissue responses',
  S51: 'T cell states during treatment',
  S52: 'Mucosal RNA, serum proteins and methylation',
  S53: 'Intestinal recovery by site',
  S54: 'Spatial coupling of immune programs',
  S55: 'Intestinal plasma cells',
  S56: 'Plasma cell neighborhoods',
  S57: 'Intestinal inflammation at follow-up',
  S58: 'Skin recurrence',
  S59: 'Relapse and flare outcomes',
  S60: 'Extracellular matrix and inflammation',
  S61: 'Cell states in intestinal recovery',
  S62: 'Transcription factors and genetic susceptibility',
  S63: 'Surgery and recurrence',
  S64: 'Vascular responses to treatment',
  S65: 'History of intestinal inflammation',
  S66: 'Cellular sources of complement and collagen',
  S67: 'Vascular niches',
  S68: 'Glandular RNA and epithelial injury',
  S69: 'Vascular and myeloid programs',
  S70: 'Endothelial states',
  S71: 'Endothelial selectivity',
  S72: 'Epidermal recovery',
  S73: 'Airway responses',
  S74: 'Patterns of recovery',
  S75: 'Gut and skin RNA',
  S76: 'Program sources by tissue',
  S77: 'Paired treatment changes',
  S78: 'Epithelial niches',
  S79: 'Airway activity at follow-up'
};
function dataFiles18() {
  const files = [['/latest/Study_directory_17.xlsx', 'Study directory', 'XLSX'], ['/latest/Results_27.xlsx', 'Analysis results', 'XLSX'], ['/maps/landscape.xlsx', 'Program activity', 'XLSX'], ['/maps/Program_landscape.html', 'Interactive program heatmap', 'HTML']];
  return el('article', '<div class="section18"><h2>Datasets and analysis results</h2><a href="#tables">Browse source data →</a></div><div class="fileGrid18">' + files.map(([path, name, type]) => '<a download href="' + path + '">' + name + ' ↓<span>' + type + '</span></a>').join('') + '</div>', 'resources18');
}
function home18() {
  const topics = Object.entries(route18).map(([key, [label, brief]]) => '<li><a href="#tables?fig=' + key + '"><span>' + label + '<small>' + brief + '</small></span></a></li>');
  return el('section', '<div class="section18"><h2>Explore by topic</h2><a href="#tables?fig=S76&source=Epithelial+stress">Compare cellular sources →</a></div><ul class="chain18">' + topics.join('') + '</ul>', 'studyPath18');
}
function topicLinks18(key) {
  const links = route18[key]?.[2] || supp18[key] || [];
  const tools = links.map(([name, link]) => '<a href="#' + e(typeof link === 'number' ? 'datasets?id=' + link : link) + '">' + e(name) + '</a>');
  if (key === 'S63') tools.push('<a href="https://www.ncbi.nlm.nih.gov/geo/query/acc.cgi?acc=GSE186582" target="_blank" rel="noopener noreferrer">GSE186582 ↗</a>');
  if (key === 'S44') tools.push('<a href="https://www.ncbi.nlm.nih.gov/geo/query/acc.cgi?acc=GSE130588" target="_blank" rel="noopener noreferrer">GSE130588 ↗</a>');
  if (key === 'F1') tools.unshift('<a href="/atlas-clusters" target="_blank" rel="noopener">Explore 258 clusters ↗</a>');
  return tools.length ? '<div class="follow18"><b>Explore</b>' + tools.join('') + '</div>' : '';
}
function sourceTables18(par) {
  const f = Object.hasOwn(sourceTopics18, par.get('fig')) ? par.get('fig') : 'F1';
  const topics = Object.entries(sourceTopics18).sort((a, b) => a[1].localeCompare(b[1], 'en'));
  const view = el('article', '<div class="bar"><label>Topic <select>' + options(topics) + '</select></label><a href="#download">Download data</a></div>' + topicLinks18(f), 'sourceView18');
  const menu = view.querySelector('select');
  menu.value = f;
  menu.onchange = () => {
    location.hash = 'tables?fig=' + menu.value;
  };
  main.append(view);
  resultTables16(view, f, par);
  if (f === 'F2') recalc18(view, par);
  if (f === 'F3' || f === 'S76') origin27(view, par, f);
  if (f === 'F3') profiles19(view, par);
  if (f === 'F2') familyViewer20(view, par);
}
function recalc18(view, par) {
  const box = el('details', '<summary>Recalculate the program comparison · exclude one study</summary><div></div>', 'recalc18');
  view.append(box);
  const panel = box.querySelector('div');
  const requested = par.get('exclude') || '';
  const scopes = ['All', 'No skin or gut', 'Disease means'];
  let generation = 0;
  async function update(drop, scope) {
    const token = ++generation;
    const url = '/api/contrast18?exclude=' + encodeURIComponent(drop);
    try {
      const out = await get(url);
      if (token !== generation) return;
      const selected = out.rows.filter(r => r.scope === scope);
      const projects = [['', 'None'], ['largest', 'Largest study'], ...Object.entries(out.sizes).sort((a, b) => b[1] - a[1]).map(([k, n]) => [k, k + ' (n = ' + n + ')'])];
      const num = x => x.toFixed(3),
        prob = x => x < .001 ? x.toExponential(2) : num(x);
      const link = '#tables?fig=F2&exclude=' + encodeURIComponent(out.excluded) + '&scope=' + encodeURIComponent(scope);
      panel.innerHTML = '<div class="filters18"><label>Exclude <select name="drop">' + options(projects) + '</select></label><label>Group by <select name="weight">' + options(scopes.map(k => [k, k === 'All' ? 'All sources' : k])) + '</select></label><a href="' + url + '&format=tsv">Download TSV</a> <a href="' + link + '">Link to analysis</a></div>' + '<p>' + selected[0].sources + ' sources · ' + selected[0].observations.toLocaleString('en-US') + ' case observations · ' + selected[0].units + ' analysis units' + (out.excluded ? ' · Excluded ' + e(out.excluded) : '') + '</p>' + '<div class="wide18"><table><thead><tr><th>RNA program</th><th>CXCL8 / S100A12</th><th>CXCL9 / CXCL10</th><th>Difference (95% CI)</th><th>P</th><th>BH q</th></tr></thead><tbody>' + selected.map(r => '<tr><td>' + e(r.program) + '</td><td>' + num(r.CXCL8_S100A12) + '</td><td>' + num(r.CXCL9_10) + '</td><td>' + num(r.delta) + ' (' + num(r.lo) + ' to ' + num(r.hi) + ')</td><td>' + prob(r.p) + '</td><td>' + prob(r.q) + '</td></tr>').join('') + '</tbody></table></div><p>Each row compares two adjusted slopes from the same studies. Positive differences favor CXCL8 / S100A12. Two-sided t tests use the selected units. Each selection adjusts nine tests across three programs and three grouping options.</p>';
      const [study, group] = panel.querySelectorAll('select');
      study.value = drop;
      group.value = scope;
      study.onchange = group.onchange = () => update(study.value, group.value);
    } catch (err) {
      panel.textContent = 'Unable to recalculate. Select a study and try again.';
    }
  }
  let done = false;
  function load() {
    if (!done && box.open) {
      done = true;
      update(requested, scopes.includes(par.get('scope')) ? par.get('scope') : 'All');
    }
  }
  box.ontoggle = load;
  if (par.has('exclude')) {
    box.open = true;
    load();
  }
}

// F3 reads only the released group counts and regression summaries.
const labels19 = [['Both', 'IBDome · both diagnoses'], ['CD', 'IBDome · Crohn disease'], ['UC', 'IBDome · ulcerative colitis'], ['IBDverse CD', 'IBDverse · Crohn disease'], ['Psoriasis', 'Psoriasis · skin'], ['Stable COPD', 'Stable COPD · sputum'], ['Acute COPD', 'COPD exacerbation · sputum'], ['GSE100833', 'External · Crohn disease · GSE100833'], ['GSE119314', 'External · COPD · GSE119314']];
function table19(d, label, fields) {
  const clean = v => v.toLowerCase().replace(/[^a-z0-9]/g, '');
  const valid = a => Array.isArray(a) && a.length && fields.every(k => Object.hasOwn(a[0], k));
  const names = Object.keys(d).filter(k => valid(d[k]));
  const k = names.find(x => clean(x) === clean(label)) || names.find(x => clean(x).endsWith(clean(label)));
  return d[k] || (names.length === 1 ? d[names[0]] : []);
}
function group19(data, held, choice, specimen) {
  const rows = table19(data, 'Phenotypes', ['study', 'phenotype', 'n', 'total']);
  const hist = table19(data, 'Injury summary', ['diagnosis', 'profile', 'mean', 'resection']).filter(r => r.diagnosis === choice);
  const eff = table19(data, 'Injury effects', ['diagnosis', 'contrast', 'material', 'beta']).filter(r => r.diagnosis === choice && r.material === specimen);
  const other = table19(held, 'Cohorts', ['study', 'n', 'local_high_blood_low']).find(r => r.study === choice);
  const names = ['Local', 'Dual', 'Lower', 'Circulating'];
  let count;
  if (other) count = [other.local_high_blood_low, other.local_high_other, other.other_blood_low, other.other_other];else if (choice === 'Both') count = names.map(s => hist.find(x => x.profile === s)?.n);else {
    const key = ['CD', 'UC'].includes(choice) ? 'IBDome ' + choice : choice;
    count = names.map(s => rows.find(x => x.study === key && x.phenotype === s)?.n);
  }
  if (!count.every(n => n != null && n !== '' && Number.isInteger(+n) && +n >= 0)) return null;
  const total = count.reduce((n, m) => n + Number(m), 0);
  if (!total || other && total !== Number(other.n)) return null;
  return {
    choice,
    total,
    eff,
    hist,
    groups: names.map((name, j) => ({
      profile: name,
      n: +count[j],
      total,
      percent: 100 * Number(count[j]) / total
    }))
  };
}
function profiles19(view, par) {
  const box = el('details', '<summary>Compare four patient groups and tissue injury</summary><section></section>', 'recalc18 profiles19');
  view.append(box);
  const body = box.querySelector('section');
  let loaded = false;
  async function show() {
    if (!box.open || loaded) return;
    loaded = true;
    body.textContent = 'Loading cohort summaries…';
    try {
      const [f3, s40] = await Promise.all([query16({
        view: 'paper',
        fig: 'F3'
      }), query16({
        view: 'paper',
        fig: 'S40'
      }).catch(() => ({}))]);
      if (!box.isConnected) return;
      const choices = labels19.filter(([key]) => group19(f3, s40, key, 'All'));
      if (!choices.length) throw Error('Unavailable data');
      body.innerHTML = '<div class="filters18"><label>Cohort <select name="cohort">' + options(choices) + '</select></label><a class="share19">Link to selection</a><button type="button">Group counts ↓</button></div><div class="out19" aria-live="polite"></div>';
      const select = body.querySelector('select'),
        target = body.querySelector('.out19');
      if (choices.some(([k]) => par.get('groups') === k)) select.value = par.get('groups');
      const fixed = (x, n = 3) => x == null || !Number.isFinite(+x) ? '—' : Number(x).toFixed(n).replace('-', '−');
      const prob = x => x == null ? '—' : x < .001 ? '&lt;0.001' : fixed(x);
      function draw(filter) {
        const k = select.value,
          model = group19(f3, s40, k, filter);
        const {
          total,
          hist,
          eff,
          groups
        } = model;
        const link = new URLSearchParams({
          fig: 'F3',
          groups: k
        });
        if (filter === 'Biopsies') link.set('material', filter);
        body.querySelector('.share19').href = '#tables?' + link;
        const name = choices.find(r => r[0] === k)[1];
        csvButton(body.querySelector('button'), 'HiMOHub_F3_' + k.replaceAll(' ', '_'), () => groups.map(g => ({
          cohort: name,
          ...g
        })));
        const heights = groups.map(g => g.percent);
        const h = hist.length > 0;
        const source = k.startsWith('GSE') ? 'S40' : 'F3';
        const bands = groups.map((g, j) => {
          const pt = hist.find(r => r.profile === g.profile);
          const desc = ['Upper third · lower half', 'Upper third · upper half', 'Lower two thirds · lower half', 'Lower two thirds · upper half'][j];
          return '<tr><td><strong>' + g.profile + '</strong></td><td>' + desc + '</td><td>' + g.n + '</td><td><i aria-hidden="true"><b style="width:' + heights[j] + '%"></b></i>' + fixed(g.percent, 1) + '%</td>' + (h ? '<td>' + fixed(pt?.mean) + ' (' + fixed(pt?.lo) + ' to ' + fixed(pt?.hi) + ')</td>' : '') + '</tr>';
        }).join('');
        target.innerHTML = '<p><b>' + total + ' participants</b> · ' + (h ? 'Tissue RNA and serum proteins' : 'Local and blood RNA') + ' · <a href="#tables?fig=' + source + '&table=' + enc(source === 'S40' ? 'Cohorts' : k === 'Both' ? 'Injury summary' : 'Phenotypes') + '">Source table</a></p>' + '<p>Each group uses ranks of the CXCL9, CXCL10, CXCL8 and S100A12 score within its cohort and diagnosis. These relative ranks have no clinical cutoff.</p>' + '<div class="wide18"><table><thead><tr><th>Profile</th><th>Local rank · circulating rank</th><th>People</th><th>Share</th>' + (h ? '<th>Mean injury (95% CI)</th>' : '') + '</tr></thead><tbody>' + bands + '</tbody></table></div>';
        if (!h) return;
        target.insertAdjacentHTML('beforeend', '<p>Mean injury includes all samples. Histology scores are divided by the maximum for each diagnosis, tissue and procedure.</p>' + '<div class="filters18"><strong>Adjusted injury contrasts</strong><label>Specimens <select name="specimens"><option value="All">All samples</option><option value="Biopsies">Biopsies only</option></select></label><a href="#tables?fig=F3&table=Injury+effects">Source table</a></div>' + '<div class="wide18"><table><thead><tr><th>Comparison</th><th>People</th><th>Difference (95% CI)</th><th>P</th><th>BH q</th></tr></thead><tbody>' + eff.map(r => '<tr><td>' + e(r.contrast) + '</td><td>' + e(r.n) + '</td><td>' + fixed(r.beta) + ' (' + fixed(r.lo) + ' to ' + fixed(r.hi) + ')</td><td>' + prob(r.p) + '</td><td>' + prob(r.q) + '</td></tr>').join('') + '</tbody></table></div><p>Positive differences indicate greater injury in the first group. Models account for age, sex, sampling site, center, procedure and diagnosis where these vary. The q values cover nine tests per specimen selection.</p>');
        const material = target.querySelector('select');
        material.value = filter;
        material.onchange = () => {
          draw(material.value);
          target.querySelector('select').focus({
            preventScroll: true
          });
        };
      }
      select.onchange = () => draw('All');
      draw(par.get('material') === 'Biopsies' ? 'Biopsies' : 'All');
    } catch (error) {
      loaded = false;
      body.textContent = 'Group summaries are unavailable. Close and reopen this section to retry.';
    }
  }
  box.ontoggle = show;
  if (par.has('groups')) {
    box.open = true;
    show();
  }
}
