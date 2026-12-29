'use strict';

window.Donor70 = (() => {
  const types = {
    control: 'Study controls',
    activity: 'Activity or lesion',
    treatment: 'Treatment',
    disease: 'Other diseases',
    followup: 'Follow-up'
  };
  const levels = {
    all: 'All cells',
    class: 'Cell type',
    subtype: 'Cell subtype'
  };
  const present = n => typeof n === 'number' && Number.isFinite(n);
  const fixed = n => present(n) ? n.toFixed(2) : '—';
  const prob = n => !present(n) ? '—' : n === 0 ? '0' : n < 0.001 ? n.toExponential(2) : (v => {
    for (let digits = 3; digits <= 17; digits++) {
      const out = Number(v.toPrecision(digits));
      if (out !== 0.05 || v === 0.05) return String(out);
    }
    return String(v);
  })(n);
  const result = r => present(r.q) && r.q < .05 ? r.effect > 0 ? 'up' : r.effect < 0 ? 'down' : '' : '';
  const unit = r => r.paired ? r.n_donors + ' pairs' : r.n_case + ' vs ' + r.n_ref;
  const tissue = s => String(s || '').replaceAll('_', ' ');
  const title = r => [r.case, r.ref].join(' vs ');
  const select = (key, label, options, chosen) => '<label>' + e(label) + '<select name="' + key + '">' + options.map(([k, v]) => '<option value="' + e(k) + '"' + (k === chosen ? ' selected' : '') + '>' + e(v) + '</option>').join('') + '</select></label>';
  const unique = a => Array.from(new Set(a));
  const count = (n, s) => n + ' ' + s + (n === 1 ? '' : 's');
  const link = (r, origin) => {
    const url = new URL(r.url, location.origin);
    if (url.origin !== location.origin || url.pathname !== '/study') return '';
    if (origin) url.searchParams.set('from70', origin);
    return url.pathname + url.search;
  };
  const here = () => location.pathname + location.search;
  function origin70() {
    const origin = par.get('from70');
    if (!origin || origin.length > 2100) return;
    let dest;
    try {
      dest = new URL(origin, location.origin);
    } catch {
      return;
    }
    if (dest.origin !== location.origin || !['/program-compare', '/gene'].includes(dest.pathname)) return;
    return dest.pathname + dest.search;
  }
  function back() {
    const path = origin70();
    if (!path) return;
    const dest = new URL(path, location.origin);
    const anchor = document.querySelector('main h1');
    if (!anchor || document.querySelector('.return70')) return;
    const button = document.createElement('a');
    button.className = 'return70';
    button.href = dest.pathname + dest.search;
    button.textContent = dest.pathname === '/program-compare' ? '← Program comparison' : location.pathname === '/study' && dest.searchParams.get('view') === 'donor' ? '← Original donor results' : '← Donor effects';
    anchor.before(button);
  }
  function caption(rows) {
    const up = rows.filter(r => result(r) === 'up').length,
      down = rows.filter(r => result(r) === 'down').length;
    return count(rows.length, 'model') + ' · ' + up + ' higher, ' + down + ' lower at BH q < 0.05';
  }
  function optionsFor(dict, items, field, chosen, any) {
    const countBy = k => items.filter(r => r[field] === k).length;
    return [[any, 'All (' + items.length + ')'], ...Object.entries(dict).filter(([k]) => countBy(k) > 0 || k === chosen).map(([k, v]) => [k, v + ' (' + countBy(k) + ')'])];
  }
  function pass(r, k, v) {
    return v === 'any' || r[k] === v;
  }
  const methods = '<details class="guide70"><summary>How to read donor effects</summary><p>Disease and comparison filters refer to the original study groups. Positive log₂FC means higher expression in the first displayed group. Swapping groups reverses the effect and confidence limits. P and BH q stay the same. The interval is the 95% confidence interval. Donor counts are specific to each model.</p><p>BH q adjusts for genes tested within a model. Red and blue mark higher and lower expression at q &lt; 0.05. Models from the same cohort can share donors. Separate studies do not provide a direct test between diseases.</p></details>';
  const api = (gene, dx = '', site = '') => get(ur('/api/donors70', {
    gene,
    dx,
    site
  }));
  // Table text stays in the current tab. Neither query strings nor agent requests carry it.
  // Use a single short-lived, same-tab handoff. No table search text, free
  // query, external URL or list count from the address bar is trusted.
  const slot88 = 'HiMOHub.sourceModel88';
  function scope88(source) {
    if (source.pathname !== '/gene' || source.searchParams.get('view') !== 'donor') return '';
    const names = ['gene', 'dx', 'ids', 'has', 'tech', 'category', 'scope70', 'site70', 'pair70', 'cell84', 'reverse71', 'exclude87'];
    return JSON.stringify(names.map(k => source.searchParams.get(k) || ''));
  }
  function remember88(anchor, rows, word) {
    try {
      sessionStorage.removeItem(slot88);
      if (word.trim() || !rows.length) return;
      const dest = new URL(anchor.href, location.origin),
        params = dest.searchParams;
      if (dest.origin !== location.origin || dest.pathname !== '/study' || params.get('tab') !== 'genes' || params.get('from70') !== here()) return;
      const model = params.get('model'),
        id = params.get('id'),
        gene = params.get('gene');
      if (!rows.some(r => r.key === model && String(r.id) === id && r.gene === gene)) return;
      const scope = scope88(new URL(location.href));
      if (scope) sessionStorage.setItem(slot88, JSON.stringify({
        scope,
        model,
        id,
        gene,
        n: rows.length,
        at: Date.now()
      }));
    } catch {}
  }
  function changeOrder88(id, model, gene, flip) {
    const path = origin70();
    if (!path || !gene) return;
    let saved;
    try {
      saved = JSON.parse(sessionStorage.getItem(slot88));
    } catch {
      return;
    }
    if (!saved || saved.id !== String(id) || saved.model !== model || saved.gene !== gene || !Number.isSafeInteger(saved.n) || saved.n < 1) return;
    const age = Date.now() - saved.at;
    if (!(age >= 0 && age <= 1800000)) return;
    const dest = new URL(path, location.origin);
    if (!saved.scope || saved.scope !== scope88(dest) || dest.searchParams.get('gene') !== gene) return;
    if (dest.searchParams.get('reverse71') === '1' === !!flip) return;
    if (flip) dest.searchParams.set('reverse71', '1');else dest.searchParams.delete('reverse71');
    const link = document.createElement('a');
    link.className = 'return88';
    link.href = dest.pathname + dest.search;
    const models = saved.n === 1 ? 'this donor model' : 'all ' + fmt(saved.n) + ' donor models';
    link.textContent = 'View ' + models + (flip ? ' with groups swapped' : ' in study order');
    return link;
  }
  const store84 = 'HiMOHub.donor.return84';
  function carry84(dest) {
    const word = document.querySelector('#gene70 #dtab input[type=search]')?.value;
    try {
      const url = new URL(dest, location.origin);
      if (url.origin === location.origin && url.pathname === '/gene' && url.searchParams.get('view') === 'donor' && word) {
        sessionStorage.setItem(store84, JSON.stringify({
          dest: url.pathname + url.search,
          word
        }));
      } else sessionStorage.removeItem(store84);
    } catch {}
  }
  function saved84() {
    let state;
    try {
      state = JSON.parse(sessionStorage.getItem(store84));
      sessionStorage.removeItem(store84);
    } catch {}
    if (typeof history.state?.find84 === 'string') return history.state.find84;
    return state?.dest === here() && typeof state.word === 'string' ? state.word : '';
  }
  function match84(r, word) {
    const term = word.trim().toLowerCase();
    if (!term) return true;
    if (/^(?:un)?paired(?: donors?| groups?)?$/.test(term)) return r.paired === term.startsWith('paired');
    return [r.project, r.project_name, r.tissue, tissue(r.tissue), r.site, r.case, r.ref, r.contrast, r.label, r.cluster, r.key, r.disease, r.gene, r.mode, r.design].some(item => String(item ?? '').toLowerCase().includes(term));
  }
  // Source keys come from the atlas registry. They do not identify individuals.
  const names99 = {
    "CELLxGENE/8fbed309-d3d4-441b-b3ff-e2dcbcec2d35": "Anomalous Epithelial Variations and Ectopic Inflammatory Response in Chronic Obstructive Pulmonary Disease",
    "CELLxGENE/b61a921b-7fa3-4b42-b455-aaaf32447920": "A Unique Cellular Organization of Human Distal Airways and Its Disarray in Chronic Obstructive Pulmonary Disease",
    "CELLxGENE/a199ca73-035d-44e2-9893-4c493151db21": "CITEseq of JDM PBMCs",
    "HCA/cdabcf0b-7602-4abf-9afb-3b410e545703": "A blood atlas of COVID-19 defines hallmarks of disease severity and specificity",
    "CELLxGENE/9fcb0b73-c734-40a5-be9c-ace7eea401c9": "An Integrated Single Cell Meta-atlas of Human Periodontitis",
    "CELLxGENE/fe7aae33-6f7c-41a5-8d29-9996a9ddf1ab": "All cells from human cardiac tissue with myocarditis and healthy controls",
    "CELLxGENE/0e5c75da-7bc9-4a2c-83fc-ef1e378bd5f9": "IBDverse multitissue atlasing cohort",
    "CELLxGENE/789ad837-9bf5-436c-9b60-9f1153546e4c": "altra all samples",
    "CELLxGENE/9bfecd44-e6b5-4072-9b64-cb7f0a117f88": "IBD and HC 10x Single-cell transcriptomics data",
    "CELLxGENE/b0ef440b-e303-4ad2-ada8-ce13336280ba": "Multi-modal skin atlas identifies a multicellular immune-stromal community associated with altered cornification and specific T cell expansion in atopic dermatitis (Atopic Dermatitis Atlas)",
    "CELLxGENE/df1edb87-e512-43ae-b5f4-cb179cfc2bb4": "scRNA-seq for GZMK+CD8+ T cells Target A Specific Acinar Cell Type in Sj\u00f6gren\u2019s Disease",
    "CELLxGENE/e365d9c0-f30c-48b5-9839-f93ee12f9013": "EBV and multiple sclerosis: B cells with EBER1 PCR-augmented EBV detection",
    "CELLxGENE/218acb0f-9f2f-4f76-b90b-15a4b7c7f629": "multiplexed scRNA-seq of 1.2 million PBMCs from adult lupus samples",
    "CELLxGENE/5e9d9956-b1f8-4b59-9c67-91d13b47c8bd": "IBDverse multitissue atlasing cohort",
    "CELLxGENE/a37f857c-779f-464e-9310-3db43a1811e7": "TI immune",
    "CELLxGENE/0f4865d5-8000-4f68-8ac7-f5efea9e5e70": "TI stromal",
    "CELLxGENE/fe4b89d5-461e-440c-a5a8-621b37b122c0": "TI epithelial",
    "CELLxGENE/37a17b78-4864-4a42-b67b-31c00962795a": "MSSM_Cohort",
    "CELLxGENE/5c97eeeb-7e52-44b3-b010-b832b1f5424c": "HBCC_Cohort",
    "CELLxGENE/b796f27e-e191-4f2d-b40c-e6ac58163b4e": "adult human skin cells of health and psoriasis vulgaris",
    "CELLxGENE/8e47ed12-c658-4252-b126-381df8d52a3d": "Paediatric Human Gut (4-14y)",
    "GEO/GSE212837": "An autocrine signaling circuit in hepatic stellate cells underlies advanced fibrosis in non-alcoholic steatohepatitis",
    "CELLxGENE/3d8d8c97-9c3b-4743-881d-40a5f42fa560": "Myeloid Cells",
    "CELLxGENE/f2b69d9b-9f75-4a76-8c50-e44774680a7d": "T Cells",
    "CELLxGENE/ee782eb7-51c5-4742-ad1c-fb52ebea9719": "B Cells",
    "CELLxGENE/4b6af54a-4a21-46e0-bc8d-673c0561a836": "non-immune cells",
    "CELLxGENE/1e5bd3b8-6a0e-4959-8d69-cafed30fe814": "immune cells",
    "CELLxGENE/d18736c3-6292-4379-919a-d6d973204c87": "Single-cell RNA-seq analysis reveals cell subsets and gene signatures associated with Rheumatoid Arthritis Disease Activity",
    "CELLxGENE/2dc198e1-e0a6-4e88-b7a3-4b66be7e4a4a": "\u5b66\u9f84\u524d\u513f\u7ae5CF\u4e0e\u975eCF\u5bf9\u7167\uff0c\u517145\u4efd\u652f\u6c14\u7ba1\u80ba\u6ce1\u704c\u6d17\uff1b\u542b\u6709/\u65e0CFTR\u8c03\u8282\u5242\u7ec4\u3002",
    "CELLxGENE/9f222629-9e39-47d0-b83f-e08d610c7479": "An integrated cell atlas of the human lung in health and disease (full)",
    "GEO/GSE136831": "IPF Cell Atlas",
    "GEO/GSE180759": "A lymphocyte-microglia-astrocyte axis in chronic active multiple sclerosis",
    "CELLxGENE/19053a82-9c89-4fb8-bd19-d7b1800b0b7b": "Extended+ - 18485 genes",
    "GEO/GSE302339": "Lung NR3C1+ and CXCR6 High CD4 T cells distinguish immunopathogenesis of human emphysema",
    "GEO/GSE307297": "Single cell RNAseq on rheumatoid arthritis-related interstitial lung disease",
    "GEO/GSE173706": "Single Cell and Spatial Sequencing Characterizes Cell Type Composition and Cell-Cell Interaction in Psoriasis",
    "ArrayExpress/E-MTAB-14039": "sc/snRNAseq of human endometrium from controls and endometriosis patients",
    "GEO/GSE194078": "AXL+SIGLEC6+ dendritic cells in cerebrospinal fluid and brain tissues of patients with autoimmune inflammatory demyelinating disease of CNS",
    "GEO/GSE266616": "Reveal the key mediators of inflammation in Crohn's disease undergoing biological treatments",
    "GEO/GSE231993": "Selective oxidative protection leads to tissue topological changes orchestrated by macrophage during ulcerative colitis",
    "GEO/GSE298578": "Single cell RNA profiling of blood CD4+ T cells identifies distinct helper and dysfunctional regulatory clusters in children with SLE (5' PBMC validation dataset)",
    "GEO/GSE227781": "Interleukin-3 coordinates glial-peripheral immune crosstalk to incite multiple sclerosis",
    "GEO/GSE244515": "Uncovering systemic immunological modification by type 2 diabetes mellitus in periodontitis patients via single-cell RNA analysis",
    "GEO/GSE270667": "Single-cell sequencing highlights increased atypical AT2 interacting with M1 macrophage in COPD",
    "GEO/GSE253568": "Regulatory T cells and IFN-\u03b3-producing Th1 cells play a critical role in the pathogenesis of Sj\u00f6gren\u2019s Syndrome",
    "GEO/GSE309906": "Single-cell RNA sequencing of stem cell\u2013like memory T (Tscm) cells from rheumatoid arthritis patients and healthy controls",
    "GEO/GSE303481": "Spatio-temporal interaction of immune and renal cells determines glomerular crescent formation in autoimmune kidney disease",
    "GEO/GSE354519": "Citrullinated antigens induce TLR4-mediated cross-presentation to drive cytotoxic anti-citrullinated antigen CD8+ T cell responses in rheumatoid arthritis",
    "HCA/2b81ecc4-6ee0-438f-8c5b-c10b2464069e": "Single cell analysis of endometriosis reveals a coordinated transcriptional program driving immunotolerance and angiogenesis across eutopic and ectopic tissues",
    "DDBJ GEA/E-GEAD-872": "Single cell analysis of peripheral blood and kidney cells derived from SSc patients and healthy donors",
    "GEO/GSE159354": "Single-cell RNA-seq of sort human lung explants from IPF and SSc-ILD patients",
    "GEO/GSE282122": "A longitudinal single-cell atlas of anti-tumour necrosis factor treatment in inflammatory bowel disease",
    "GEO/GSE133028": "CSF B cells in relapsing multiple sclerosis are driven towards an antigen-experienced, inflammatory fate",
    "GEO/GSE233844": "Single-cell profiling reveals immune aberrations in progressive idiopathic pulmonary fibrosis",
    "GEO/GSE278330": "Systemic IL-23 blockade downregulates IL-23 receptor-expressing Type 17 T-cell subsets and upregulates regulatory gene expression in myeloid cells in human psoriasis skin",
    "GEO/GSE209635": "Tofacitinib blocks interferon-regulated biomarker genes in dermal and adventitial skin fibroblasts in early systemic sclerosis",
    "GEO/GSE214088": "Epiregulin is a dendritic cell-derived EGFR ligand that maintains skin and lung fibrosis",
    "GEO/GSE217235": "Multi cytokine producing liver CD4+ T cells characterize the liver of NASH patients",
    "GEO/GSE167363": "Dynamic changes in human single cell transcriptional signatures during fatal sepsis",
    "GEO/GSE168191": "The human respiratory airways contain a distinct multipotent secretory cell lineage that can regenerate lung alveoli",
    "ArrayExpress/E-MTAB-8322": "Single RNA-Seq of synovial tissue macrophages from Rheumatoid Arthritis patients with active disease and in disease remission.",
    "GEO/GSE202379": "Single Nuclei RNA-Seq to map progression of non-alcoholic fatty liver disease (NAFLD) in patients II",
    "GEO/GSE207633": "Single-cell RNA-Seq resolves phenotypically heterogeneous subtypes in systemic juvenile idiopathic arthritis (SJIA)",
    "GEO/GSE277276": "Immune Signaling Mediates Stromal Changes to Support Epithelial Reprogramming in Celiac Duodenum",
    "GEO/GSE335789": "scRNA-seq of biophysically separated immune cells in atherosclerosis",
    "GEO/GSE335977": "Peripheral gamma-delta T-cell remodeling in psoriasis is marked by late effector polarization and reduction of a circulating CSMD1-marked state",
    "GEO/GSE268626": "Systemic reprogramming of monocytes in Crohn\u2019s disease promotes their intestinal inflammatory function",
    "GEO/GSE345981": "CITE-seq of peripheral blood and cerebrospinal fluid immune cells in multiple sclerosis",
    "GEO/GSE342074": "CYP1B1-Mediated Metabolic Reprogramming Drives Immune Dysregulation in Sepsis: A Single-Cell Transcriptomic and Therapeutic Exploration",
    "GEO/GSE213849": "Single-cell transcriptome analysis of CD3+ T lymphocytes from prurigo nodularis lesional skin reveals Th17 polarization",
    "GEO/GSE249793": "scRNASeq Data of CD3 Negative Immune Cells in HS lesional skin, healthy skin, and matched blood",
    "GEO/GSE231794": "Single-Cell Transcriptomics Reveals Peripheral Immune Responses in Non-Segmental Vitiligo",
    "GEO/GSE315728": "Altered ileum epithelial and immune cell profiles in the intestine of patients with MS.",
    "GEO/GSE279570": "Gene expression profile at single cell level of clinical mild to moderate COPD",
    "GEO/GSE229173": "Comparative analysis of peripheral blood immunoinflammatory landscapes in patients with acute cholangitis and its secondary septic shock using single-cell RNA sequencing",
    "GEO/GSE169136": "Single-cell RNA sequencing of ILCs and T cells reveals enrichment of NK-like T cells in pediatric and adult inflammatory bowel disease",
    "GEO/GSE228421": "Using single-cell transcriptomics to characterise early mechanisms of psoriasis resolution",
    "GEO/GSE171213": "Single-cell RNA sequencing to identify 51248 single cells from periodontal tissues of healthy humans and periodontitis patients with or without treatment",
    "GEO/GSE292979": "Characterisation of a pathogenic non-migratory fibroblast population in systemic sclerosis skin [scRNA-Seq]",
    "GEO/GSE175453": "A Novel Single Cell RNA-seq Analysis of Circulating Immune Cells in Late Sepsis",
    "GEO/GSE296117": "A single-cell RNA-seq dataset of synovial fluid from rheumatoid arthritis treated with TNF-\u03b1/JAK inhibitor",
    "HCA/5bd01deb-01ee-4611-8efd-cf0ec5f56ac4": "Classification of human chronic inflammatory skin disease based on single-cell immune profiling",
    "GEO/GSE267033": "Single-cell landscape of peripheral immune cells in MAFLD/MASH [scRNA-seq]"
  };
  const collections99 = {
    "CELLxGENE/8fbed309-d3d4-441b-b3ff-e2dcbcec2d35": "dc4cd1f7-667a-4c29-ae77-9401b9700d7f",
    "CELLxGENE/b61a921b-7fa3-4b42-b455-aaaf32447920": "4f30b962-d49b-4624-a233-64f048cf8632",
    "CELLxGENE/a199ca73-035d-44e2-9893-4c493151db21": "c672834e-c3e3-49cb-81a5-4c844be4a975",
    "CELLxGENE/9fcb0b73-c734-40a5-be9c-ace7eea401c9": "71f4bccf-53d4-4c12-9e80-e73bfb89e398",
    "CELLxGENE/fe7aae33-6f7c-41a5-8d29-9996a9ddf1ab": "328d71f0-0ed7-4518-966f-be6bd0797324",
    "CELLxGENE/0e5c75da-7bc9-4a2c-83fc-ef1e378bd5f9": "7f7fdf50-aa0e-4a6f-979c-53655cac9d5d",
    "CELLxGENE/789ad837-9bf5-436c-9b60-9f1153546e4c": "3a518635-c062-4c66-a9bd-c4581a5e3c63",
    "CELLxGENE/9bfecd44-e6b5-4072-9b64-cb7f0a117f88": "7c7bd6c2-925b-4034-baab-620ef1b760e1",
    "CELLxGENE/b0ef440b-e303-4ad2-ada8-ce13336280ba": "5e143645-177c-45b6-952d-48770e29a54b",
    "CELLxGENE/df1edb87-e512-43ae-b5f4-cb179cfc2bb4": "21bbfaec-6958-46bc-b1cd-1535752f6304",
    "CELLxGENE/e365d9c0-f30c-48b5-9839-f93ee12f9013": "4f99649a-2021-47a3-9908-2b83c546cbc9",
    "CELLxGENE/218acb0f-9f2f-4f76-b90b-15a4b7c7f629": "436154da-bcf1-4130-9c8b-120ff9a888f2",
    "CELLxGENE/5e9d9956-b1f8-4b59-9c67-91d13b47c8bd": "1c705b89-f7cf-4730-a84b-1c56e007da67",
    "CELLxGENE/a37f857c-779f-464e-9310-3db43a1811e7": "5c868b6f-62c5-4532-9d7f-a346ad4b50a7",
    "CELLxGENE/0f4865d5-8000-4f68-8ac7-f5efea9e5e70": "5c868b6f-62c5-4532-9d7f-a346ad4b50a7",
    "CELLxGENE/fe4b89d5-461e-440c-a5a8-621b37b122c0": "5c868b6f-62c5-4532-9d7f-a346ad4b50a7",
    "CELLxGENE/37a17b78-4864-4a42-b67b-31c00962795a": "84ce6837-548d-4a1f-919f-0bc0d9a3952f",
    "CELLxGENE/5c97eeeb-7e52-44b3-b010-b832b1f5424c": "84ce6837-548d-4a1f-919f-0bc0d9a3952f",
    "CELLxGENE/b796f27e-e191-4f2d-b40c-e6ac58163b4e": "b1fd6a09-eb76-44ca-822d-68318548094c",
    "CELLxGENE/8e47ed12-c658-4252-b126-381df8d52a3d": "17481d16-ee44-49e5-bcf0-28c0780d8c4a",
    "CELLxGENE/3d8d8c97-9c3b-4743-881d-40a5f42fa560": "6c147b03-08e4-4bb7-afb7-2bcc0a814b65",
    "CELLxGENE/f2b69d9b-9f75-4a76-8c50-e44774680a7d": "6c147b03-08e4-4bb7-afb7-2bcc0a814b65",
    "CELLxGENE/ee782eb7-51c5-4742-ad1c-fb52ebea9719": "6c147b03-08e4-4bb7-afb7-2bcc0a814b65",
    "CELLxGENE/4b6af54a-4a21-46e0-bc8d-673c0561a836": "03cdc7f4-bd08-49d0-a395-4487c0e5a168",
    "CELLxGENE/1e5bd3b8-6a0e-4959-8d69-cafed30fe814": "03cdc7f4-bd08-49d0-a395-4487c0e5a168",
    "CELLxGENE/d18736c3-6292-4379-919a-d6d973204c87": "e1a9ca56-f2ee-435d-980a-4f49ab7a952b",
    "CELLxGENE/2dc198e1-e0a6-4e88-b7a3-4b66be7e4a4a": "30704a65-1b50-409b-9cf6-1f26bf644c99",
    "CELLxGENE/9f222629-9e39-47d0-b83f-e08d610c7479": "6f6d381a-7701-4781-935c-db10d30de293",
    "CELLxGENE/19053a82-9c89-4fb8-bd19-d7b1800b0b7b": "f11cb29c-b546-4738-9bd8-66ea621a7bd5"
  };
  function sourcePanel99(stats, rows, diagnosis, gene) {
    const node = document.createElement('details');
    node.id = 'sources99';
    node.innerHTML = '<summary></summary><div class="scope99"></div>';
    stats.after(node);
    const head = node.querySelector('summary'),
      body = node.querySelector('.scope99');
    const original = new Map(rows.map(r => [r.key, r]));
    let groups, eligible, groupList;
    // Match evidence68._rank on the *published* contrast, including after a swap.
    function rank(r) {
      const ref = r.ref.toLowerCase();
      return [ref.includes('healthy') ? 0 : /control|normal/.test(ref) ? 1 : 2, r.level !== 'all', !['Primary', 'Step 9'].includes(r.tier), !!r.small, -Math.min(r.n_case, r.n_ref), -r.n_donors, r.key];
    }
    function earlier(a, b) {
      const x = rank(original.get(a.key)),
        y = rank(original.get(b.key));
      for (let i = 0; i < x.length; i++) if (x[i] !== y[i]) return x[i] < y[i];
      return false;
    }
    function note(g) {
      if (g.projects.size < 2) return '';
      const projects = [...g.projects.keys()];
      const ids = unique(projects.map(p => collections99[p]));
      if (ids.includes(undefined)) return '';
      if (ids.length === 1) return 'Same CELLxGENE collection';
      return unique(projects.map(p => names99[p])).length === 1 ? 'Same study title in separate CELLxGENE collections' : 'Separate CELLxGENE collections';
    }
    function fields(r) {
      const g = groups.get(r.source);
      return {
        registry_project_title: names99[r.project] || r.project,
        collection_id: collections99[r.project] || '',
        source_projects_in_view: g.projects.size,
        source_contrasts_in_view: g.contrasts.size,
        source_models_in_view: g.rows.length,
        source_representative_in_view: g.rep ? Number(g.rep.key === r.key) : ''
      };
    }
    function update(visible) {
      groups = new Map();
      node.hidden = !visible.length;
      if (!visible.length) {
        body.textContent = head.textContent = '';
        return;
      }
      eligible = !!diagnosis && visible.every(r => r.level === 'all' && r.category === 'control' && original.get(r.key).dx === diagnosis);
      for (const r of visible) {
        if (!groups.has(r.source)) groups.set(r.source, {
          projects: new Map(),
          contrasts: new Set(),
          rows: [],
          rep: null
        });
        const g = groups.get(r.source);
        if (!g.projects.has(r.project)) g.projects.set(r.project, []);
        g.projects.get(r.project).push(r);
        g.contrasts.add(r.cid);
        g.rows.push(r);
        if (eligible && (!g.rep || earlier(r, g.rep))) g.rep = r;
      }
      groupList = [...groups.values()].sort((x, y) => y.projects.size - x.projects.size || y.rows.length - x.rows.length);
      for (const g of groupList) {
        g.higher = g.rows.filter(r => r.effect > 0).length;
        g.lower = g.rows.filter(r => r.effect < 0).length;
      }
      const shared = groupList.filter(g => g.projects.size > 1).length;
      head.textContent = count(groups.size, 'source group') + (shared ? ' · ' + shared + ' with multiple projects' : '');
      body.replaceChildren();
      if (node.open) show();
    }
    function exportGroups() {
      saveRows('HiMOHub_' + gene + '_source_groups', groupList.map(g => ({
        gene,
        source: g.rows[0].source,
        project_count: g.projects.size,
        contrast_count: g.contrasts.size,
        model_count: g.rows.length,
        registry_note: note(g),
        higher_models: eligible ? g.higher : '',
        lower_models: eligible ? g.lower : '',
        projects: [...g.projects.keys()].join(' | '),
        project_titles: [...g.projects.keys()].map(p => names99[p] || p).join(' | '),
        model_keys: g.rows.map(r => r.key).join(' | '),
        representative_project: g.rep?.project || '',
        representative_model: g.rep?.key || '',
        group_1: g.rep?.case || '',
        reference: g.rep?.ref || '',
        tissue: g.rep?.tissue || '',
        population: g.rep?.label || '',
        log2FC: g.rep?.effect ?? '',
        P: g.rep?.p ?? '',
        BH_q: g.rep?.q ?? '',
        model_url: g.rep?.url || ''
      })));
    }
    function details(g) {
      return (note(g) ? '<div class="note99">' + e(note(g)) + '</div>' : '') + [...g.projects.entries()].map(([project, models]) => {
        const id = shortid(project);
        return '<section><b title="' + e(project) + '">' + e(id) + '</b> · ' + e(names99[project] || project) + models.map(r => {
          const text = [tissue(r.tissue), title(r), r.label].join(' · ');
          return '<div class="row99">' + a30(link(r, here()), text) + '<span>log₂FC ' + fixed(r.effect) + ' · BH q ' + prob(r.q) + '</span>' + (r === g.rep ? '<strong>Representative</strong>' : '') + '</div>';
        }).join('') + '</section>';
      }).join('');
    }
    function show() {
      if (node.hidden || !node.open || body.hasChildNodes()) return;
      body.innerHTML = '<div class="toolbar99"><span>Atlas source groups track related projects. Donor overlap cannot be inferred from group counts.</span><button type="button">Source groups TSV</button></div>';
      body.querySelector('button').onclick = exportGroups;
      if (eligible) {
        const up = groupList.filter(g => g.rep.effect > 0).length,
          down = groupList.filter(g => g.rep.effect < 0).length;
        const hits = groupList.filter(g => result(g.rep)).length;
        body.insertAdjacentHTML('beforeend', '<div class="rep99"><b>One model per source group</b> · ' + up + ' higher, ' + down + ' lower in group 1 · ' + hits + ' at BH q &lt; 0.05</div><details class="rule99"><summary>How models are selected</summary>For all-cell comparisons against study controls, HiMOAgent ranks the filtered models by original control label (healthy first, then control or normal), model tier, small-sample flag, larger minimum group size, total donors and model ID. Swapping groups preserves the choice. Each BH q belongs to its donor model.</details>');
      }
      for (const g of groupList) {
        const card = document.createElement('details');
        card.className = 'group99';
        const summary = document.createElement('summary');
        summary.title = g.rows[0].source;
        const ids = [...g.projects.keys()];
        const names = unique(ids.map(p => names99[p] || shortid(p))).join(' + ');
        const title = ids.length > 1 && names.length <= 65 ? names + ' · ' + count(ids.length, 'project') : ids.map(shortid).join(' + ');
        summary.textContent = title + ' · ' + count(g.rows.length, 'model');
        if (eligible && g.higher && g.lower) {
          const differing = document.createElement('span');
          differing.textContent = ' · Both effect directions';
          summary.append(differing);
        }
        card.append(summary);
        function expand() {
          if (card.open && !card.querySelector('section')) card.insertAdjacentHTML('beforeend', details(g));
        }
        card.ontoggle = expand;
        card.open = g.projects.size > 1 && g.rows.length <= 10;
        expand();
        body.append(card);
      }
    }
    node.ontoggle = show;
    return {
      node,
      update,
      fields
    };
  }
  async function genePage(out, gene, diagnosis, allowed, updateLinks) {
    const response = await api(gene, diagnosis);
    const rows = response.rows.filter(r => allowed.has(+r.id)).map(r => ({
      ...r,
      design: r.paired ? 'Paired' : 'Unpaired',
      contrast: title(r),
      numbers: unit(r),
      project_name: shortid(r.project)
    }));
    const cover = response.coverage.filter(r => allowed.has(+r.id));
    const paramName = k => k === 'level' ? 'scope70' : k;
    const filters = {
      category: 'any',
      level: 'any',
      site70: 'any',
      pair70: 'any'
    };
    for (const k in filters) filters[k] = par.get(paramName(k)) || 'any';
    const category85 = {
      control: types.control,
      healthy: 'Explicitly healthy controls',
      ...types
    };
    const healthy85 = r => r.category === 'control' && ['healthy controls', 'healthy control', 'healthy donor', 'healthy'].includes(String(r.ref || '').trim().toLowerCase());
    if (!Object.hasOwn(category85, filters.category)) filters.category = 'any';
    if (!Object.hasOwn(levels, filters.level)) filters.level = 'any';
    if (!['paired', 'unpaired'].includes(filters.pair70)) filters.pair70 = 'any';
    let swap87 = par.get('reverse71') === '1';
    let exclude87 = filters.category === 'control' && par.get('exclude87') === 'healthy';
    if (par.has('exclude87') && !exclude87 || par.has('reverse71') && !['1', '0'].includes(par.get('reverse71'))) {
      out.textContent = 'Invalid comparison settings. Excluding explicitly healthy controls requires Study controls.';
      View71.clear();
      return;
    }
    const settings87 = () => ({
      ...(swap87 ? {
        reverse71: '1'
      } : {}),
      ...(exclude87 ? {
        exclude87: 'healthy'
      } : {})
    });
    const flipped87 = r => {
      const u = new URL(r.url, location.origin);
      u.searchParams.set('reverse71', '1');
      const v = {
        ...r,
        case: r.ref,
        ref: r.case,
        n_case: r.n_ref,
        n_ref: r.n_case,
        dx: r.ref_dx,
        ref_dx: r.dx,
        disease: r.ref_disease,
        ref_disease: r.disease,
        effect: -r.effect,
        lo: -r.hi,
        hi: -r.lo,
        url: u.pathname + u.search
      };
      v.contrast = title(v);
      v.numbers = unit(v);
      v.title = r.title.replace(title(r), v.contrast);
      return v;
    };
    let named = par.get('cell84') || '';
    const legacy = par.get('lineage');
    if (!named && legacy && ['any', 'class'].includes(filters.level) && Object.hasOwn(cat.lineages, legacy)) named = legacy;
    if (named && filters.level === 'any') filters.level = Object.hasOwn(cat.subtypes, named) ? 'subtype' : 'class';
    const sites = unique(cover.map(r => r.site || r.tissue).filter(Boolean)).sort();
    const siteOptions = [['any', 'All tissues'], ...unique([...sites, ...(filters.site70 === 'any' ? [] : [filters.site70])]).map(t => [t, tissue(t)])];
    const cols = {
      project: 'Study',
      tissue: 'Tissue',
      contrast: 'Group 1 vs reference',
      numbers: 'Donors',
      label: 'Population',
      effect: 'log₂FC',
      lo: '95% CI low',
      hi: '95% CI high',
      p: 'P',
      q: 'BH q'
    };
    const render = {
      project: r => a30(link(r, here()), r.project_name),
      tissue: r => e(tissue(r.tissue)),
      numbers: r => e(unit(r)),
      effect: r => '<span class="' + result(r) + '70">' + fixed(r.effect) + '</span>',
      lo: r => fixed(r.lo),
      hi: r => fixed(r.hi),
      p: r => prob(r.p),
      q: r => '<b class="' + result(r) + '70">' + prob(r.q) + '</b>'
    };
    out.innerHTML = '<p id="pending84" role="status" hidden>Search to update donor models.</p><div class="d70" id="gene70"><h2>' + e(gene) + (diagnosis ? ' · ' + e(dx[diagnosis]?.label) : '') + '</h2><div id="clinical70"></div><div class="order87"><label hidden><input type="checkbox" name="exclude87" value="healthy">Exclude explicitly healthy controls</label><button type="button" id="reverse87" aria-pressed="false">⇄ Swap groups</button></div><div class="total70" role="status"></div><div id="dtab"><div class="bar30"><input type="search" aria-label="Filter results" placeholder="Filter study, group or cell" autocomplete="off" maxlength="150"><span></span><div class="end30"></div><button type="button">Download TSV</button></div><label class="sort84">Sort models<select id="order84"></select></label><div id="table84"></div><div id="next84"></div></div>' + methods + '</div>';
    out.querySelector('.guide70').append(el('p', 'Explicitly healthy controls are the subset of study controls labelled “healthy”, “healthy control”, “healthy controls” or “healthy donor”. Excluding these models leaves controls whose health status is not explicitly labelled healthy.'));
    const root = out.querySelector('#gene70'),
      controls = root.querySelector('#clinical70'),
      stats = root.querySelector('.total70'),
      body = root.querySelector('#dtab');
    const provenance99 = sourcePanel99(stats, rows, diagnosis, gene);
    const [search, total, pager, download] = body.querySelector('.bar30').children;
    const table = body.querySelector('#table84'),
      form = document.querySelector('#gf');
    let page = 0,
      dir = 1,
      sort = '',
      base = [],
      visible = [];
    const order = body.querySelector('#order84'),
      next = body.querySelector('#next84');
    const compact = matchMedia('(max-width:920px)');
    let size = compact.matches ? 6 : 18;
    order.innerHTML = opts([['', 'BH q, then P'], ...Object.entries(cols).flatMap(([key, t]) => [[key, t + ' ↑'], ['-' + key, t + ' ↓']])]);
    order.onchange = () => {
      dir = order.value.startsWith('-') ? -1 : 1;
      sort = order.value.replace(/^-/, '');
      apply();
    };
    compact.addEventListener('change', () => {
      page = 0;
      size = compact.matches ? 6 : 18;
      if (root.isConnected) draw();
    });
    const reverse = root.querySelector('#reverse87'),
      exclude = root.querySelector('[name=exclude87]');
    reverse.onclick = () => {
      swap87 = !swap87;
      refresh();
    };
    exclude.onchange = () => {
      exclude87 = exclude.checked;
      refresh();
    };
    search.value = saved84().slice(0, 150);
    function pending() {
      const fields = new FormData(form);
      const dirty = fields.get('gene').trim().toUpperCase() !== gene.toUpperCase() || ['dx', 'has', 'tech'].some(k => fields.get(k) !== (par.get(k) || ''));
      root.hidden = dirty;
      out.querySelector('#pending84').hidden = !dirty;
      View71.sync();
    }
    function compare(a, b) {
      if (sort === 'numbers') return a.n_case - b.n_case || a.n_ref - b.n_ref;
      if (sort === 'project') return a.project_name.localeCompare(b.project_name);
      return typeof a[sort] === 'number' ? a[sort] - b[sort] : String(a[sort] ?? '').localeCompare(String(b[sort] ?? ''));
    }
    function draw() {
      order.value = sort ? (dir < 0 ? '-' : '') + sort : '';
      order.parentElement.hidden = !visible.length;
      pager.innerHTML = pager30(visible.length, page, size);
      next.innerHTML = compact.matches ? pager.innerHTML : '';
      table.innerHTML = table30(cols, visible.slice(page * size, page * size + size), render, true);
      for (const tr of table.querySelectorAll('tbody tr')) {
        Array.from(tr.cells).forEach((cell, i) => cell.dataset.label = Object.values(cols)[i]);
      }
      for (const b of table.querySelectorAll('button[data-key]')) {
        const key = b.dataset.key;
        if (key === sort) {
          b.parentElement.setAttribute('aria-sort', dir === 1 ? 'ascending' : 'descending');
          b.textContent += dir === 1 ? ' ↑' : ' ↓';
        }
        b.onclick = () => {
          dir = key === sort ? -dir : 1;
          sort = key;
          page = 0;
          visible.sort((a, b) => dir * compare(a, b));
          draw();
          table.querySelector('button[data-key="' + key + '"]').focus({
            preventScroll: true
          });
        };
      }
      for (const b of body.querySelectorAll('button[data-page]')) b.onclick = () => {
        const bottom = next.contains(b);
        page = Number(b.dataset.page);
        draw();
        if (bottom) body.scrollIntoView({
          block: 'start'
        });
        pager.querySelector('button.cur')?.focus({
          preventScroll: true
        });
      };
    }
    function apply() {
      page = 0;
      visible = base.filter(r => match84(r, search.value));
      if (sort) visible.sort((a, b) => dir * compare(a, b));
      const active = !!search.value.trim();
      history.replaceState({
        ...history.state,
        find84: search.value
      }, '', here());
      total.textContent = fmt(visible.length) + ' rows';
      stats.textContent = visible.length ? count(unique(visible.map(t => t.project)).length, 'project') + ' · ' + count(unique(visible.map(t => t.cid)).length, 'contrast') + ' · ' + caption(visible) : !cover.length ? 'No donor comparisons match this project selection.' : !rows.length ? 'No model tested ' + gene + ' in these projects.' : active && base.length ? 'No models match the table search.' : 'No models match these filters.';
      const matchesSite = r => filters.site70 === 'any' || (r.site || r.tissue) === filters.site70;
      if (!visible.length && filters.site70 !== 'any' && !cover.some(matchesSite)) {
        stats.textContent = 'No donor model for ' + tissue(filters.site70) + ' in this project selection.';
      } else if (!visible.length && filters.site70 !== 'any' && !rows.some(matchesSite)) {
        stats.textContent = 'No model tested ' + gene + ' in ' + tissue(filters.site70) + ' for this selection.';
      }
      if (filters.category === 'healthy') {
        stats.textContent = category85.healthy + ' · ' + stats.textContent;
      }
      if (exclude87) stats.textContent = 'Study controls excluding explicitly healthy · ' + stats.textContent;
      if (swap87) stats.textContent = 'Reversed · ' + stats.textContent;
      provenance99.update(visible);
      download.disabled = !visible.length;
      body.hidden = !rows.length && !active;
      draw();
      if (!visible.length || active) {
        View71.clear();
        return;
      }
      const chart = {
        kind: 'gene',
        gene,
        dx: diagnosis || '',
        ids: par.get('ids') || '',
        has: par.get('has') || '',
        tech: par.get('tech') || '',
        ...filters,
        ...settings87(),
        ...(named ? {
          cell84: named
        } : {})
      };
      const caption84 = [gene, diagnosis ? dx[diagnosis].ab : 'All diseases', filters.site70 === 'any' ? '' : tissue(filters.site70), exclude87 ? 'Study controls excluding explicitly healthy' : category85[filters.category] || '', swap87 ? 'Reversed' : '', named || levels[filters.level] || '', filters.pair70 === 'any' ? '' : filters.pair70, count(visible.length, 'model')].filter(Boolean).join(' · ');
      const src85 = origin70();
      if (src85?.startsWith('/program-compare?') && src85.length <= 1000) {
        const params = new URL(src85, location.origin).searchParams;
        const terms = new URLSearchParams();
        for (const key of ['a', 'siteA', 'b', 'siteB', 'program', 'programB', 'show', 'ref80', 'layer', 'gene', 'category', 'level', 'pop70']) {
          const value = params.get(key);
          if (value && /^[a-z0-9+ /_.-]{1,68}$/i.test(value)) terms.set(key, value);
        }
        if (['a', 'siteA', 'b', 'siteB', 'program'].every(k => terms.has(k))) chart.from85 = '/program-compare?' + terms;
      }
      View71.set(body, chart, caption84, () => !root.hidden && !search.value.trim());
    }
    function refresh(focus) {
      if (filters.category !== 'control') exclude87 = false;
      reverse.setAttribute('aria-pressed', String(swap87));
      reverse.textContent = swap87 ? '⇄ Restore study order' : '⇄ Swap groups';
      exclude.checked = exclude87;
      exclude.parentElement.hidden = filters.category !== 'control';
      const keep = (r, exclude) => (exclude === 'category' || !exclude87 || !healthy85(r)) && Object.keys(filters).every(k => k === exclude || filters[k] === 'any' || (k === 'category' && filters[k] === 'healthy' ? healthy85(r) : (k === 'site70' ? r.site || r.tissue : k === 'pair70' ? r.paired ? 'paired' : 'unpaired' : r[k]) === filters[k]));
      const available = rows.filter(r => keep(r, ''));
      base = named ? available.filter(r => r.label === named) : available;
      if (swap87) base = base.map(flipped87);
      const options = (dict, k) => optionsFor(dict, rows.filter(r => keep(r, k) && (k === 'level' || !named || r.label === named)), k, filters[k], 'any');
      const comparisonRows = rows.filter(r => keep(r, 'category') && (!named || r.label === named));
      const categories = optionsFor(types, comparisonRows, 'category', filters.category, 'any');
      const countHealthy = comparisonRows.filter(healthy85).length;
      const controlPosition = categories.findIndex(([k]) => k === 'control');
      categories.splice(controlPosition < 0 ? 1 : controlPosition + 1, 0, ['healthy', category85.healthy + ' (' + countHealthy + ')']);
      if (exclude87) {
        const opt = categories.find(x => x[0] === 'control');
        opt[1] = types.control + ' (' + comparisonRows.filter(r => r.category === 'control' && !healthy85(r)).length + ')';
      }
      const labels = new Map();
      for (const r of available) if (r.level !== 'all') labels.set(r.label, r.level);
      if (named && !labels.has(named)) labels.set(named, filters.level);
      const namedOptions = [['', 'All names'], ...Array.from(labels.keys()).sort((a, b) => a.localeCompare(b)).map(k => [k, k])];
      controls.innerHTML = select('site70', 'Tissue', siteOptions, filters.site70) + select('category', 'Comparison', categories, filters.category) + select('level', 'Population level', named ? [['any', 'All levels'], ...Object.entries(levels)] : options(levels, 'level'), filters.level) + select('cell84', 'Cell type or subtype', namedOptions, named) + select('pair70', 'Design', [['any', 'All designs'], ['paired', 'Paired donors'], ['unpaired', 'Unpaired groups']], filters.pair70) + '<button type="button">Clear</button>';
      const comparison = controls.querySelector('[name=category]');
      comparison.title = comparison.selectedOptions[0].textContent;
      controls.querySelector('[name=cell84]').disabled = !named && !labels.size;
      if (focus) controls.querySelector('select[name="' + focus + '"]')?.focus({
        preventScroll: true
      });
      const u = new URL(location.href);
      for (const [k, v] of Object.entries(filters)) {
        if (v === 'any') u.searchParams.delete(paramName(k));else u.searchParams.set(paramName(k), v);
      }
      u.searchParams.delete('lineage');
      u.searchParams.delete('reverse71');
      u.searchParams.delete('exclude87');
      for (const [k, v] of Object.entries(settings87())) u.searchParams.set(k, v);
      if (named) u.searchParams.set('cell84', named);else u.searchParams.delete('cell84');
      history.replaceState(history.state, '', u.pathname + u.search);
      updateLinks();
      apply();
    }
    controls.onchange = event => {
      const {
        name,
        value
      } = event.target;
      if (name === 'cell84') {
        named = value;
        if (named) filters.level = Object.hasOwn(cat.subtypes, named) ? 'subtype' : 'class';
      } else {
        filters[name] = value;
        if (name === 'level') named = '';
      }
      refresh(name);
    };
    controls.onclick = event => {
      if (!event.target.closest('button')) return;
      for (const k in filters) filters[k] = 'any';
      swap87 = false;
      exclude87 = false;
      named = '';
      search.value = '';
      sort = '';
      dir = 1;
      refresh();
    };
    search.oninput = apply;
    download.onclick = () => {
      if (!root.hidden && visible.length) saveRows('HiMOHub_' + gene + '_donor_models', visible.map(r => ({
        ...r,
        selected_category: filters.category,
        display_order: swap87 ? 'reversed' : 'published',
        excluded_control_labels: exclude87 ? 'explicitly healthy' : '',
        ...provenance99.fields(r)
      })));
    };
    document.addEventListener('click', event => {
      const a = event.target.closest('a');
      if (!a || event.metaKey || event.ctrlKey || event.shiftKey) return;
      if (body.contains(a) || provenance99.node.contains(a)) {
        remember88(a, visible, search.value);
        carry84(here());
      } else if (a.closest('#symbols68,#gn')) carry84(a.href);
    });
    form.addEventListener('input', pending);
    refresh();
    pending();
  }
  function interval(r, max) {
    const scale = x => 74 + 70 * x / max;
    if (![r.lo, r.hi, r.effect].every(present)) return '—';
    return '<svg viewBox="0 0 148 22" class="interval70" role="img" aria-label="log2 fold change ' + fixed(r.effect) + ', 95% CI ' + fixed(r.lo) + ' to ' + fixed(r.hi) + '">' + '<path stroke="#879aad" stroke-dasharray="3 3" d="M74 0v22"/><line x1="' + scale(r.lo) + '" x2="' + scale(r.hi) + '" y1="11" y2="11" stroke="currentColor" stroke-width="1.8"/><circle cx="' + scale(r.effect) + '" cy="11" r="3.5" fill="currentColor"/></svg>';
  }
  function tableFor(rows, max) {
    return '<table class="dt70"><thead><tr><th>Population</th><th>log₂FC [95% CI]</th><th>Donors</th><th>BH q</th></tr></thead><tbody>' + rows.map(r => '<tr><td>' + a30(link(r, here()), r.label) + '</td><td class="' + result(r) + '70">' + interval(r, max) + '<span>' + fixed(r.effect) + ' [' + fixed(r.lo) + ', ' + fixed(r.hi) + ']</span></td><td>' + e(unit(r)) + '</td><td class="' + result(r) + '70">' + prob(r.q) + '</td></tr>').join('') + '</tbody></table>';
  }
  function comparison(sync) {
    let mode = par.get('layer') === 'donor' ? 'donor' : 'bulk';
    let gene = par.get('gene') || '',
      generation = 0,
      previous = '',
      lastQuery = '';
    const choose = (dict, k, f) => Object.hasOwn(dict, par.get(k)) || par.get(k) === 'any' ? par.get(k) : f;
    let population = (par.get('pop70') || '').slice(0, 160);
    let category = choose(types, 'category', 'control'),
      level = choose(levels, 'level', 'class');
    const cache = new Map();
    const params = () => mode === 'donor' ? {
      layer: mode,
      gene,
      category,
      level,
      pop70: population
    } : {};
    const reset = () => {
      View71.clear();
      generation++;
      mode = 'bulk';
      gene = '';
      population = '';
      previous = '';
      lastQuery = '';
    };
    function request(g, d, s) {
      const key = JSON.stringify([g, d, s]);
      if (!cache.has(key)) {
        if (cache.size >= 16) cache.delete(cache.keys().next().value);
        const task = api(g, d, s).catch(err => {
          if (cache.get(key) === task) cache.delete(key);
          throw err;
        });
        cache.set(key, task);
      }
      return cache.get(key);
    }
    function render(details, plots, program, info, query, pair) {
      const [left, right] = pair;
      const base = {
        kind: 'bulk',
        a: left.dx,
        siteA: left.site,
        b: right.dx,
        siteB: right.site,
        program
      };
      const places = pair.map(c => dx[c.dx].ab + ' ' + tissue(c.site)).join(' / ');
      const members = info.genes;
      const direct = members.find(g => g.toUpperCase() === query.toUpperCase());
      const lead = info.name.split(/[^A-Za-z0-9.-]+/).find(x => members.includes(x));
      if (!members.includes(gene) || previous && query !== lastQuery && direct) gene = direct || lead || members[0] || '';
      previous = program;
      lastQuery = query;
      const description = details.querySelector('.pcText');
      description.insertAdjacentHTML('beforebegin', '<div class="pane70" role="group" aria-label="Evidence source"><button type="button" data-layer="bulk">Bulk studies</button><button type="button" data-layer="donor">Single-cell donor effects</button></div>');
      const pane = details.querySelector('.pane70');
      const block = document.createElement('div');
      block.className = 'd70';
      plots.after(block);
      const busy = '<p role="status">Loading donor models…</p>';
      block.innerHTML = '<div class="df70">' + select('member', 'Program gene', members.map(g => [g, g]), gene) + select('category', 'Comparison', [['any', 'All comparisons'], ...Object.entries(types)], category) + select('level', 'Population', [['any', 'All levels'], ...Object.entries(levels)], level) + '</div><div class="results70" aria-live="polite"></div>' + methods;
      const results = block.querySelector('.results70');
      function geneURL85(ctx, site, choiceLevel) {
        let modelLevel = level,
          cell = population;
        if (cell) {
          if (modelLevel === 'any') {
            modelLevel = cell === 'All named profiles' ? 'all' : choiceLevel || 'any';
          }
          if (modelLevel === 'all' && cell === 'All named profiles') cell = '';
        }
        return ur('/gene', {
          dx: ctx.dx,
          gene,
          view: 'donor',
          site70: site,
          category: category === 'any' ? '' : category,
          scope70: modelLevel === 'any' ? '' : modelLevel,
          cell84: cell,
          from70: here()
        });
      }
      function group(ctx, data, rows, max, choiceLevel) {
        const name = dx[ctx.dx].label;
        const all = geneURL85(ctx, '', choiceLevel);
        const start = '<section class="cohort70"><div class="scope85"><h3>' + e(name) + ' · ' + e(tissue(ctx.site)) + '</h3>' + a30(geneURL85(ctx, ctx.site, choiceLevel), gene + ' · ' + tissue(ctx.site) + ' models (' + rows.length + ') →', 'same85') + '</div>';
        const end = '<div class="all70">' + a30(all, gene + ' · All tissues in ' + dx[ctx.dx].ab + ' →') + '</div></section>';
        if (!data.coverage.length) {
          const available = data.availability;
          const links = (available?.alternatives || []).map(s => a30(geneURL85(ctx, s.site, choiceLevel), tissue(s.site))).join('');
          return start + '<p>' + e(available?.message || 'No donor model for this tissue.') + '</p>' + (links ? '<div class="alt71"><b>Other tissues</b>' + links + '</div>' : '') + end;
        }
        if (!data.rows.length) return start + '<p>' + e(gene) + ' was not tested in ' + count(data.models, 'model') + '.</p>' + end;
        if (!rows.length) return start + '<p>No models match these filters.</p><button type="button" data-clear>Show all comparisons and levels</button>' + end;
        const byContrast = new Map();
        for (const r of rows) {
          if (!byContrast.has(r.cid)) byContrast.set(r.cid, []);
          byContrast.get(r.cid).push(r);
        }
        return start + '<p class="groups99">' + count(unique(rows.map(r => r.project)).length, 'project') + ' · ' + count(unique(rows.map(r => r.source)).length, 'source group') + '</p>' + [...byContrast.values()].map(items => {
          const c = items[0],
            name = shortid(c.project);
          const label = e(name) + ' · ' + e(title(c)) + (c.mode === 'nucleus' ? ' · snRNA' : c.mode === 'cell' ? ' · scRNA' : '');
          return '<div class="study70"><h4>' + label + '</h4><div>' + e(caption(items)) + '</div>' + tableFor(items, max) + '</div>';
        }).join('') + end;
      }
      async function show() {
        const token = ++generation,
          restoreFocus = document.activeElement?.name === 'population70';
        sync();
        for (const btn of pane.querySelectorAll('button')) btn.setAttribute('aria-pressed', String(mode === btn.dataset.layer));
        block.hidden = mode !== 'donor';
        description.hidden = plots.hidden = !block.hidden;
        if (block.hidden) {
          View71.set(plots, base, program + ' · ' + places, () => !!plots.querySelector('#pc69sources'));
          return;
        }
        View71.clear();
        results.innerHTML = busy;
        try {
          const data = await Promise.all(pair.map(ctx => request(gene, ctx.dx, ctx.site)));
          if (token !== generation) return;
          const matching = data.map(d => d.rows.filter(r => pass(r, 'category', category) && pass(r, 'level', level)));
          const populations = unique(matching.flat().map(r => r.label)).sort();
          if (population && !populations.includes(population)) populations.push(population);
          const populationControl = populations.length > 1 || population ? select('population70', 'Cell population', [['', 'All populations'], ...populations.map(k => [k, k])], population) : '';
          const choiceLevel = population ? matching.flat().find(r => r.label === population)?.level : '';
          const visible = matching.map(a => a.filter(r => !population || r.label === population));
          const rows = visible.flat();
          const limit = Math.max(.01, ...rows.flatMap(r => [r.lo, r.hi, r.effect]).filter(present).map(Math.abs));
          results.innerHTML = '<div class="download70">' + populationControl + (rows.length ? '<button type="button" data-save>Donor TSV (' + rows.length + ')</button>' : '') + '</div>' + pair.map((ctx, i) => group(ctx, data[i], visible[i], limit, choiceLevel)).join('');
          if (restoreFocus) results.querySelector('select')?.focus({
            preventScroll: true
          });
          const pop = population || levels[level] || 'All levels';
          View71.set(results, {
            ...base,
            kind: 'donor',
            gene,
            category,
            level,
            pop70: population
          }, gene + ' · ' + places + ' · ' + (types[category] || 'All comparisons') + ' · ' + pop);
          const download = results.querySelector('[data-save]');
          if (download) download.onclick = () => saveRows('HiMOHub_' + program + '_' + gene + '_donor', rows.map(r => ({
            program,
            gene,
            ...r
          })));
        } catch {
          if (token === generation) results.innerHTML = '<p>Could not load the donor models. <button type="button" data-retry>Retry</button></p>';
        }
      }
      pane.onclick = ev => {
        const layer = ev.target.closest('button')?.dataset.layer;
        if (layer && layer !== mode) {
          mode = layer;
          show();
        }
      };
      block.onchange = ev => {
        if (ev.target.name === 'population70') population = ev.target.value;
        if (ev.target.name === 'level') population = '';
        gene = block.querySelector('[name=member]').value;
        category = block.querySelector('[name=category]').value;
        level = block.querySelector('[name=level]').value;
        show();
      };
      block.onclick = ev => {
        if (ev.target.matches('[data-clear]')) {
          population = '';
          block.querySelector('[name=category]').value = category = 'any';
          block.querySelector('[name=level]').value = level = 'any';
          show();
        } else if (ev.target.matches('[data-retry]')) show();
      };
      const genes = details.querySelector('.pcGenes');
      genes.onclick = ev => {
        const name = ev.target.closest('button')?.dataset.member;
        if (!name) return;
        genes.closest('details').open = false;
        block.querySelector('[name=member]').value = gene = name;
        mode = 'donor';
        show();
        pane.querySelector('[data-layer=donor]').focus({
          preventScroll: true
        });
        pane.scrollIntoView({
          block: 'nearest'
        });
      };
      show();
    }
    return {
      render,
      params,
      reset
    };
  }
  return {
    genePage,
    back,
    comparison,
    origin70,
    carry84,
    changeOrder88
  };
})();
