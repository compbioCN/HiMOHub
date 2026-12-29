'use strict';

const shortDX = 'RA SLE axSpA SjD SSc PM DM BD PsA Gout Still AAV CD UC CG AIH PBC MASH AP CP CeD Asthma COPD IPF CF Rhinitis CRS MS NMOSD AD PD GBS ASCVD Myocarditis T2D Obesity PsO AtD Vitiligo Acne Pemphigus HS IgAN LN anti-GBM IC Endometriosis Prostatitis Perio Gingivitis PI OLP RAS MMP OSF OC Pulpitis Apical Sepsis MAS'.split(' '),
  systemTitle = ['Rheumatic', 'Digestive', 'Respiratory', 'Nervous', 'Cardiometabolic', 'Skin', 'Urogenital', 'Oral', 'Systemic'],
  organ30 = i => '<svg class="organ" viewBox="0 0 48 48" aria-hidden="true" fill="#8AB6D6" stroke="#276D9F" stroke-width="1.8" stroke-linejoin="round" stroke-linecap="round">' + ['<path d="M12 4v11q-10 9 1 11q8-6 14-6q9-8 0-10L25 4M23 45v-8q-12-5-4-9l13-5q12-1 4 11v11"/><path d="M11 29l20-9m4-9q8 4 4 12" fill="none"/><circle cx="39" cy="18" r="4" fill="#60A897"/>', '<path d="M18 3v9c0 11 10 11 8 17s-12-8-19 1c-3 3-3 8-2 14h6c-2-10 1-12 6-8c17 11 29-5 26-18C41 6 31 7 27 12c-2-2-2-5-2-9"/><path d="M20 33q16 7 18-10" fill="none"/>', '<path d="M21 4v10C15 6 4 24 4 36c0 11 17 2 17-4V21h6v11c0 7 17 14 17 4S33 5 27 14V4"/><path d="M24 5v13L12 29m12-11 12 11m-18-5-5-1m18 1 5-1M17 25l1 6m11-6-1 6" fill="none"/>', '<path d="M24 10q-4-9-10-2q-7-1-7 7q-7 3-3 12q-1 9 7 9q5 12 13 2q8 10 13-2q8 0 7-9q4-9-3-12q0-8-7-7q-6-7-10 2Z"/><path d="M24 10v28M7 15q8-1 8 6m-9 6q10 3 13-5m-8 14q2-7 7-4m-4-24q-2 6 5 7m22 0q-8-1-8 6m9 6q-10 3-13-5m8 14q-2-7-7-4m4-24q2 6-5 7" fill="none"/>', '<path d="M14 16C10 3 1 10 6 19c-4 12 8 20 27 24c6-3 7-9 5-19q-2-8-11-10V5h-6v10Z"/><path d="M17 22Q26 6 40 12l1 6Q27 14 25 27M12 11l2-7m3 7 2-7M6 22q18-3 20 15m-3-8-9 2" fill="none"/>', '<path d="M4 14h40v25H4Z"/><path d="M4 22q5 4 10 0t10 0t10 0t10 0M4 32h40M21 27Q18 9 10 4M29 30Q29 13 38 6" fill="none"/><ellipse cx="19" cy="26" rx="2" ry="4" fill="#fff"/>', '<path d="M19 18C28 5 6 1 4 20c-2 14 14 21 16 10q1-3-3-6Z M29 18C20 5 42 1 44 20c2 14-14 21-16 10q-1-3 3-6Z"/><path d="M13 20q10-1 10 9v15m12-24q-10-1-10 9v15" fill="none"/>', '<path d="M24 8C14 1 2 8 8 21c4 8 3 21 9 21c4 0 2-17 7-17s3 17 7 17c6 0 5-13 9-21C46 8 34 1 24 8Z"/><path d="M18 10q6 5 12 1m-16 6q0 6 2 8" fill="none"/>', '<path d="M24 3C19 12 9 23 9 30a15 15 0 0 0 30 0C39 23 29 12 24 3Z"/><ellipse cx="22" cy="32" rx="8" ry="5" transform="rotate(-32 22 32)" fill="#fff"/><circle cx="29" cy="22" r="3" fill="#8AB6D6"/>'][i] + '</svg>',
  mesh30 = d => d.mesh ? a30('https://meshb.nlm.nih.gov/record/ui?ui=' + d.mesh, 'MeSH ' + d.mesh) + ' · ' + e(d.mh) : a30('https://www.ncbi.nlm.nih.gov/mesh/?term=' + enc(d.label), 'Look up in MeSH'),
  chips30 = d => {
    let t = cat.rows.filter(r => r.codes.includes(d.disease_id)),
      s = unq(t.map(r => r.assay));
    return s.map((k, i) => a30(ur('/datasets', {
      dx: d.disease_id,
      assay: k
    }), k + ' ' + t.filter(r => r.assay === k).length, 'chip30 c' + cat.assays.indexOf(k) % 4)).join('');
  };
const exact71 = {
  "CCL2": ["CCL2", "CCL20", "CCL21", "CCL22", "CCL23", "CCL24"],
  "CCL20": ["CCL20"],
  "CCL5": ["CCL5"],
  "CD11B": [["ITGAM"]],
  "CD11C": [["ITGAX"]],
  "CD127": [["IL7R"]],
  "CD14": ["CD14"],
  "CD152": [["CTLA4"]],
  "CD16A": [["FCGR3A"]],
  "CD19": ["CD19"],
  "CD20": [["MS4A1"]],
  "CD25": [["IL2RA"]],
  "CD274": ["CD274"],
  "CD279": [["PDCD1"]],
  "CD3D": ["CD3D"],
  "CD4": ["CD4", "CD40", "CD40LG", "CD44", "CD44-AS1", "CD44-DT"],
  "CD68": ["CD68"],
  "CD8A": ["CD8A"],
  "CP": ["CP", "CPA1", "CPA2", "CPA3", "CPA4", "CPA5", {
    "label": "CPVL and NRG3 expression",
    "meta": "Program",
    "url": "/program-compare?program=PF023"
  }, {
    "label": "CPAMD8 and CYP4F12 expression",
    "meta": "Program",
    "url": "/program-compare?program=PF057"
  }],
  "CSF2": ["CSF2", "CSF2RA", "CSF2RB"],
  "CTLA 4": [["CTLA4"]],
  "CTLA-4": [["CTLA4"]],
  "CTLA4": ["CTLA4"],
  "CXCL 10": [["CXCL10"]],
  "CXCL-10": [["CXCL10"]],
  "CXCL10": ["CXCL10"],
  "CXCL8": ["CXCL8"],
  "CXCL9": ["CXCL9"],
  "CXCR3": ["CXCR3"],
  "CXCR4": ["CXCR4"],
  "FCGR3A": ["FCGR3A"],
  "FOXP3": ["FOXP3"],
  "GM CSF": [["CSF2"]],
  "GM-CSF": [["CSF2"]],
  "GMCSF": [["CSF2"]],
  "GSE207502": [{
    "label": "GSE207502",
    "meta": "sc/snRNA",
    "url": "/study?id=137"
  }],
  "HAVCR2": ["HAVCR2"],
  "HLA-DRA": ["HLA-DRA"],
  "ICAM1": ["ICAM1"],
  "IFN BETA": [["IFNB1"]],
  "IFN GAMMA": [["IFNG"]],
  "IFN Β": [["IFNB1"]],
  "IFN Γ": [["IFNG"]],
  "IFN-BETA": [["IFNB1"]],
  "IFN-GAMMA": [["IFNG"]],
  "IFN-Β": [["IFNB1"]],
  "IFN-Γ": [["IFNG"]],
  "IFNAR1": ["IFNAR1"],
  "IFNB1": ["IFNB1"],
  "IFNBETA": [["IFNB1"]],
  "IFNG": ["IFNG", "IFNG-AS1", "IFNGR1", "IFNGR2"],
  "IFNGAMMA": [["IFNG"]],
  "IFNΒ": [["IFNB1"]],
  "IFNΓ": [["IFNG"]],
  "IL 1 ALPHA": [["IL1A"]],
  "IL 1 BETA": [["IL1B"]],
  "IL 1 Α": [["IL1A"]],
  "IL 1 Β": [["IL1B"]],
  "IL 1-ALPHA": [["IL1A"]],
  "IL 1-BETA": [["IL1B"]],
  "IL 1-Α": [["IL1A"]],
  "IL 1-Β": [["IL1B"]],
  "IL 17 A": [["IL17A"]],
  "IL 17-A": [["IL17A"]],
  "IL 17A": [["IL17A"]],
  "IL 1ALPHA": [["IL1A"]],
  "IL 1BETA": [["IL1B"]],
  "IL 1Α": [["IL1A"]],
  "IL 1Β": [["IL1B"]],
  "IL 8": [["CXCL8"]],
  "IL-1 ALPHA": [["IL1A"]],
  "IL-1 BETA": [["IL1B"]],
  "IL-1 Α": [["IL1A"]],
  "IL-1 Β": [["IL1B"]],
  "IL-1-ALPHA": [["IL1A"]],
  "IL-1-BETA": [["IL1B"]],
  "IL-1-Α": [["IL1A"]],
  "IL-1-Β": [["IL1B"]],
  "IL-17 A": [["IL17A"]],
  "IL-17-A": [["IL17A"]],
  "IL-17A": [["IL17A"]],
  "IL-1ALPHA": [["IL1A"]],
  "IL-1BETA": [["IL1B"]],
  "IL-1Α": [["IL1A"]],
  "IL-1Β": [["IL1B"]],
  "IL-8": [["CXCL8"]],
  "IL1 ALPHA": [["IL1A"]],
  "IL1 BETA": [["IL1B"]],
  "IL1 Α": [["IL1A"]],
  "IL1 Β": [["IL1B"]],
  "IL1-ALPHA": [["IL1A"]],
  "IL1-BETA": [["IL1B"]],
  "IL1-Α": [["IL1A"]],
  "IL1-Β": [["IL1B"]],
  "IL10": ["IL10", "IL10RA", "IL10RB", "IL10RB-DT"],
  "IL13": ["IL13", "IL13RA1", "IL13RA2"],
  "IL17 A": [["IL17A"]],
  "IL17-A": [["IL17A"]],
  "IL17A": ["IL17A"],
  "IL1A": ["IL1A"],
  "IL1ALPHA": [["IL1A"]],
  "IL1B": ["IL1B"],
  "IL1BETA": [["IL1B"]],
  "IL1Α": [["IL1A"]],
  "IL1Β": [["IL1B"]],
  "IL2": ["IL2", "IL20", "IL20RA", "IL20RB", "IL20RB-AS1", "IL21", {
    "label": "CXCL13 and IL21 expression",
    "meta": "Program",
    "url": "/program-compare?program=PF017"
  }, {
    "label": "SLC4A10 and IL23R expression",
    "meta": "Program",
    "url": "/program-compare?program=PF049"
  }],
  "IL23A": ["IL23A"],
  "IL2RA": ["IL2RA"],
  "IL4": ["IL4", "IL4I1", "IL4R", {
    "label": "IL4I1 and IDO1 expression",
    "meta": "Program",
    "url": "/program-compare?program=PF085"
  }],
  "IL6": ["IL6", "IL6-AS1", "IL6R", "IL6R-AS1", "IL6ST", "IL6ST-DT"],
  "IL7R": ["IL7R"],
  "IL8": [["CXCL8"]],
  "INTERFERON": [{
    "label": "Interferon response",
    "meta": "Program",
    "url": "/program-compare?program=PF004"
  }],
  "INTERFERON GAMMA": [["IFNG"]],
  "INTERFERON Γ": [["IFNG"]],
  "INTERFERON-GAMMA": [["IFNG"]],
  "INTERFERON-Γ": [["IFNG"]],
  "INTERFERONGAMMA": [["IFNG"]],
  "INTERFERONΓ": [["IFNG"]],
  "IP 10": [["CXCL10"]],
  "IP-10": [["CXCL10"]],
  "IP10": [["CXCL10"]],
  "ISG15": ["ISG15"],
  "ITGAM": ["ITGAM"],
  "ITGAX": ["ITGAX"],
  "LAG 3": [["LAG3"]],
  "LAG-3": [["LAG3"]],
  "LAG3": ["LAG3", {
    "label": "CES1 and LAG3 expression",
    "meta": "Program",
    "url": "/program-compare?program=PF027"
  }],
  "MS4A1": ["MS4A1", "MS4A10", "MS4A12", "MS4A13", "MS4A14", "MS4A15"],
  "MZB1": ["MZB1"],
  "PD 1": [["PDCD1"]],
  "PD L1": [["CD274"]],
  "PD L2": [["PDCD1LG2"]],
  "PD-1": [["PDCD1"]],
  "PD-L1": [["CD274"]],
  "PD-L2": [["PDCD1LG2"]],
  "PD1": [["PDCD1"]],
  "PDCD1": ["PDCD1", "PDCD10", "PDCD11", "PDCD1LG2"],
  "PDCD1LG2": ["PDCD1LG2"],
  "PDL1": [["CD274"]],
  "PDL2": [["PDCD1LG2"]],
  "S100A8": ["S100A8"],
  "S100A9": ["S100A9"],
  "STAT1": ["STAT1"],
  "TIM 3": [["HAVCR2"]],
  "TIM-3": [["HAVCR2"]],
  "TIM3": [["HAVCR2"]],
  "TNF": ["TNF", "TNFAIP1", "TNFAIP2", "TNFAIP3", "TNFAIP6", "TNFAIP8"],
  "TNF ALPHA": [["TNF"]],
  "TNF Α": [["TNF"]],
  "TNF-ALPHA": [["TNF"]],
  "TNF-Α": [["TNF"]],
  "TNFALPHA": [["TNF"]],
  "TNFΑ": [["TNF"]]
};
const terms373 = {
  "alias": {
    "CCL-11": "CCL11",
    "CCL-17": "CCL17",
    "CCL-19": "CCL19",
    "CCL-2": "CCL2",
    "CCL-20": "CCL20",
    "CCL-21": "CCL21",
    "CCL-22": "CCL22",
    "CCL-3": "CCL3",
    "CCL-4": "CCL4",
    "CCL-5": "CCL5",
    "CCR-2": "CCR2",
    "CCR-5": "CCR5",
    "CCR-6": "CCR6",
    "CCR-7": "CCR7",
    "CD106": "VCAM1",
    "CD120A": "TNFRSF1A",
    "CD120B": "TNFRSF1B",
    "CD123": "IL3RA",
    "CD124": "IL4R",
    "CD125": "IL5RA",
    "CD126": "IL6R",
    "CD129": "IL9R",
    "CD130": "IL6ST",
    "CD154": "CD40LG",
    "CD169": "SIGLEC1",
    "CD16B": "FCGR3B",
    "CD183": "CXCR3",
    "CD184": "CXCR4",
    "CD195": "CCR5",
    "CD196": "CCR6",
    "CD197": "CCR7",
    "CD206": "MRC1",
    "CD215": "IL15RA",
    "CD217": "IL17RA",
    "CD223": "LAG3",
    "CD273": "PDCD1LG2",
    "CD303": "CLEC4C",
    "CD31": "PECAM1",
    "CD32A": "FCGR2A",
    "CD32B": "FCGR2B",
    "CD366": "HAVCR2",
    "CD40L": "CD40LG",
    "CD45": "PTPRC",
    "CD54": "ICAM1",
    "CD56": "NCAM1",
    "CD62L": "SELL",
    "CD94": "KLRD1",
    "CXCL-1": "CXCL1",
    "CXCL-11": "CXCL11",
    "CXCL-12": "CXCL12",
    "CXCL-13": "CXCL13",
    "CXCL-2": "CXCL2",
    "CXCL-3": "CXCL3",
    "CXCL-5": "CXCL5",
    "CXCL-8": "CXCL8",
    "CXCL-9": "CXCL9",
    "CXCR-2": "CXCR2",
    "CXCR-3": "CXCR3",
    "CXCR-4": "CXCR4",
    "GCSF": "CSF3",
    "ICAM-1": "ICAM1",
    "IFN-ALPHA-2": "IFNA2",
    "IFN-Α-2": "IFNA2",
    "IFN-Α2": "IFNA2",
    "IFNALPHA2": "IFNA2",
    "IFNΑ2": "IFNA2",
    "IL 10": "IL10",
    "IL 11": "IL11",
    "IL 12A": "IL12A",
    "IL 12B": "IL12B",
    "IL 13": "IL13",
    "IL 15": "IL15",
    "IL 16": "IL16",
    "IL 17B": "IL17B",
    "IL 17C": "IL17C",
    "IL 17D": "IL17D",
    "IL 17F": "IL17F",
    "IL 17RA": "IL17RA",
    "IL 18": "IL18",
    "IL 19": "IL19",
    "IL 1A": "IL1A",
    "IL 1B": "IL1B",
    "IL 1RN": "IL1RN",
    "IL 2": "IL2",
    "IL 22": "IL22",
    "IL 23A": "IL23A",
    "IL 23R": "IL23R",
    "IL 24": "IL24",
    "IL 25": "IL25",
    "IL 26": "IL26",
    "IL 3": "IL3",
    "IL 31": "IL31",
    "IL 32": "IL32",
    "IL 33": "IL33",
    "IL 34": "IL34",
    "IL 37": "IL37",
    "IL 4": "IL4",
    "IL 4R": "IL4R",
    "IL 5": "IL5",
    "IL 6": "IL6",
    "IL 6R": "IL6R",
    "IL 7R": "IL7R",
    "IL 9": "IL9",
    "IL-10": "IL10",
    "IL-11": "IL11",
    "IL-12A": "IL12A",
    "IL-12B": "IL12B",
    "IL-13": "IL13",
    "IL-15": "IL15",
    "IL-16": "IL16",
    "IL-17B": "IL17B",
    "IL-17C": "IL17C",
    "IL-17D": "IL17D",
    "IL-17F": "IL17F",
    "IL-17RA": "IL17RA",
    "IL-18": "IL18",
    "IL-19": "IL19",
    "IL-1A": "IL1A",
    "IL-1B": "IL1B",
    "IL-1RN": "IL1RN",
    "IL-2": "IL2",
    "IL-22": "IL22",
    "IL-23A": "IL23A",
    "IL-23R": "IL23R",
    "IL-24": "IL24",
    "IL-25": "IL25",
    "IL-26": "IL26",
    "IL-3": "IL3",
    "IL-31": "IL31",
    "IL-32": "IL32",
    "IL-33": "IL33",
    "IL-34": "IL34",
    "IL-37": "IL37",
    "IL-4": "IL4",
    "IL-4R": "IL4R",
    "IL-5": "IL5",
    "IL-6": "IL6",
    "IL-6R": "IL6R",
    "IL-6RA": "IL6R",
    "IL-6RB": "IL6ST",
    "IL-7R": "IL7R",
    "IL-9": "IL9",
    "IL23P19": "IL23A",
    "INTERLEUKIN 10": "IL10",
    "INTERLEUKIN 13": "IL13",
    "INTERLEUKIN 18": "IL18",
    "INTERLEUKIN 2": "IL2",
    "INTERLEUKIN 33": "IL33",
    "INTERLEUKIN 4": "IL4",
    "INTERLEUKIN 6": "IL6",
    "INTERLEUKIN 7": "IL7",
    "MCP-1": "CCL2",
    "MCP1": "CCL2",
    "MCSF": "CSF1",
    "MRP14": "S100A9",
    "PDCD1LG1": "CD274",
    "RANTES": "CCL5",
    "S100-A8": "S100A8",
    "S100-A9": "S100A9",
    "SDF1": "CXCL12",
    "TGF-BETA1": "TGFB1",
    "TGF-BETA2": "TGFB2",
    "TGF-BETA3": "TGFB3",
    "TGF-Β1": "TGFB1",
    "TGF-Β2": "TGFB2",
    "TGF-Β3": "TGFB3",
    "TGFBETA1": "TGFB1",
    "TGFBETA2": "TGFB2",
    "TGFBETA3": "TGFB3",
    "TGFΒ1": "TGFB1",
    "TGFΒ2": "TGFB2",
    "TGFΒ3": "TGFB3",
    "TNFA": "TNF",
    "TNFR1": "TNFRSF1A",
    "TNFR2": "TNFRSF1B",
    "TUMOR NECROSIS FACTOR": "TNF",
    "VCAM-1": "VCAM1"
  },
  "groups": [{
    "genes": ["IFNG", "IFNB1", "IFNA1", "IFNA2", "IFNL1", "IFNL2", "IFNL3", "IFNA10", "IFNA13", "IFNA14", "IFNA16", "IFNA17", "IFNA21", "IFNA4", "IFNA5", "IFNA6", "IFNA7", "IFNA8", "IFNE", "IFNK", "IFNL4", "IFNW1"],
    "kind": "family",
    "terms": ["IFN"],
    "title": "Interferons"
  }, {
    "genes": ["IFNA1", "IFNA2", "IFNA4", "IFNA5", "IFNA6", "IFNA7", "IFNA8", "IFNA10", "IFNA13", "IFNA14", "IFNA16", "IFNA17", "IFNA21"],
    "kind": "family",
    "terms": ["IFNA", "IFN-Α", "IFNΑ", "IFN Α", "IFN-ALPHA", "IFNALPHA", "IFN ALPHA", "INTERFERON ALPHA", "INTERFERON-ALPHA"],
    "title": "Interferon alpha"
  }, {
    "genes": ["IFNL1", "IFNL2", "IFNL3", "IFNL4"],
    "kind": "family",
    "terms": ["IFNL", "IFN-Λ", "IFNΛ", "IFN Λ", "IFN-LAMBDA", "IFN LAMBDA"],
    "title": "Interferon lambda"
  }, {
    "genes": ["S100A8", "S100A9"],
    "kind": "subunits",
    "terms": ["CALPROTECTIN", "S100A8/A9", "S100A8/S100A9", "S100A8-A9", "S100A8-S100A9", "钙卫蛋白"],
    "title": "Calprotectin"
  }, {
    "genes": ["IL12A", "IL12B"],
    "kind": "subunits",
    "terms": ["IL12", "IL-12", "IL 12"],
    "title": "IL-12"
  }, {
    "genes": ["IL23A", "IL12B"],
    "kind": "subunits",
    "other": "IL37",
    "terms": ["IL23", "IL-23", "IL 23"],
    "title": "IL-23"
  }, {
    "genes": ["IL1A", "IL1B"],
    "kind": "family",
    "terms": ["IL1", "IL-1", "IL 1"],
    "title": "IL-1"
  }, {
    "genes": ["IL17A", "IL17B", "IL17C", "IL17D", "IL25", "IL17F"],
    "kind": "family",
    "terms": ["IL17", "IL-17", "IL 17"],
    "title": "IL-17"
  }, {
    "genes": ["TGFB1", "TGFB2", "TGFB3"],
    "kind": "family",
    "terms": ["TGFB", "TGF-Β", "TGFΒ", "TGF Β", "TGF-BETA", "TGFBETA", "TGF BETA"],
    "title": "TGF beta"
  }, {
    "genes": ["FCGR3A", "FCGR3B"],
    "kind": "family",
    "terms": ["CD16", "CD-16"],
    "title": "CD16"
  }, {
    "genes": ["FCGR2A", "FCGR2B", "FCGR2C"],
    "kind": "family",
    "terms": ["CD32", "CD-32"],
    "title": "CD32"
  }, {
    "genes": ["ABCC11", "ABCC8", "S100A8"],
    "kind": "alias",
    "terms": ["MRP8"],
    "title": "Shared alias"
  }, {
    "genes": ["IL17B", "IL20"],
    "kind": "alias",
    "terms": ["IL-20"],
    "title": "Shared alias"
  }, {
    "genes": ["IL21", "IL22"],
    "kind": "alias",
    "terms": ["IL-21"],
    "title": "Shared alias"
  }]
};
const canonical373 = new Set(Object.values(terms373.alias));
for (const [word, symbol] of Object.entries(terms373.alias)) exact71[word] = [[symbol]];
const groups373 = new Map(terms373.groups.flatMap(group => group.terms.map(term => [term, group])));
const key373 = word => word.trim().replace(/[！-～]/g, c => String.fromCharCode(c.charCodeAt(0) - 0xfee0)).replace(/　/g, ' ').toUpperCase().replace(/[‐‑‒–−]/g, '-');
const group373 = word => groups373.get(key373(word));
// Exact symbols still win. A historical alias is a choice even when only one
// of the genes is measured in the current selection.
const shared390 = {
  "dx": {
    "01.01": [11, 30, 31, 32, 36, 47, 60, 63, 65, 71, 82, 85, 94, 116, 122, 151, 155, 177, 184, 196, 223, 224, 251, 254],
    "01.02": [17, 30, 31, 32, 54, 79, 168, 170, 177, 206, 229],
    "01.03": [78, 123],
    "01.04": [15, 30, 31, 32, 59, 158, 213],
    "01.05": [30, 31, 32, 66, 67, 74, 75, 95, 113, 167, 180, 194, 202, 209, 225, 227, 230, 250],
    "01.06": [4, 202],
    "01.07": [4, 231],
    "01.09": [87, 146, 193, 216],
    "01.10": [192],
    "01.11": [90],
    "01.12": [62, 79],
    "02.01": [10, 12, 18, 19, 20, 21, 22, 23, 24, 28, 44, 51, 57, 68, 73, 81, 84, 91, 101, 104, 109, 120, 124, 125, 130, 131, 136, 138, 144, 163, 165, 195, 222, 236, 241],
    "02.02": [0, 12, 44, 52, 53, 57, 68, 73, 125, 128, 204, 243, 246],
    "02.03": [93],
    "02.04": [148],
    "02.05": [7, 8],
    "02.06": [29, 76, 88, 211, 239, 244, 259],
    "02.08": [166],
    "02.09": [44, 92, 133, 156, 214, 226],
    "03.01": [97, 139, 143, 149, 205, 237],
    "03.02": [1, 2, 3, 33, 34, 40, 41, 42, 45, 58, 80, 111, 132, 140, 143, 154, 159, 182, 201, 233, 240],
    "03.03": [70],
    "03.04": [38],
    "03.05": [41, 190],
    "03.06": [161, 176, 181, 200, 205],
    "04.01": [16, 25, 39, 43, 50, 55, 69, 86, 100, 110, 129, 150, 152, 169, 183, 232, 238, 242, 255],
    "04.02": [69, 258],
    "04.03": [14],
    "04.04": [114],
    "05.01": [26, 35, 99, 117, 127, 178, 186, 218],
    "05.02": [9, 61],
    "05.03": [46],
    "05.04": [46],
    "06.01": [27, 48, 72, 108, 118, 141, 147, 160, 171, 189, 219, 235, 248, 257],
    "06.02": [13, 103, 105, 133, 162, 164, 172, 173, 187, 191, 247, 257],
    "06.03": [121, 228],
    "06.04": [219, 245],
    "06.06": [119, 134, 160, 174, 179, 189, 198, 208, 217, 221],
    "07.01": [115, 157, 220],
    "07.02": [30, 31, 32, 79, 229],
    "07.05": [49, 64, 142, 175, 199, 207],
    "08.01": [6, 56, 83, 89, 107, 112, 135, 137, 188, 203, 249, 256],
    "08.02": [6, 153],
    "08.03": [252],
    "08.07": [212],
    "08.09": [37, 210],
    "08.10": [185, 197],
    "09.01": [5, 77, 96, 98, 102, 106, 126, 145, 215, 234, 253],
    "09.02": [90]
  },
  "labels": {
    "ABCC11": ["ABC transporter C11", "85320"],
    "ABCC8": ["ABC transporter C8", "6833"],
    "IL17B": ["Interleukin 17B", "27190"],
    "IL20": ["Interleukin 20", "50604"],
    "IL21": ["Interleukin 21", "59067"],
    "IL22": ["Interleukin 22", "50616"],
    "IL2RA": ["IL-2 receptor α", "3559"],
    "IL7": ["Interleukin 7", "3574"],
    "ISG20": ["IFN-stimulated exonuclease", "3669"],
    "KRT20": ["Keratin 20", "54474"],
    "LINC02605": ["Long non-coding RNA", "112935892"],
    "MS4A1": ["B-cell antigen CD20", "931"],
    "PDCD1": ["PD-1 receptor · CD279", "5133"],
    "RPL17": ["Ribosomal protein L17", "6139"],
    "RPL17-C18orf32": ["Readthrough RNA", "100526842"],
    "S100A8": ["S100 protein A8", "6279"],
    "SNCA": ["α-Synuclein", "6622"],
    "SPATA2": ["Spermatogenesis associated 2", "9825"]
  },
  "states": {
    "ABCC11": "22222222222222222222222222222222222220122222222222222222222222222222222222222222222222222222222222222222222222222222222222222222222222222222222222222222222222222222222222222122222212222222222122211222222222222212222222222221222222222022002020222210222222212222",
    "ABCC8": "22222222222222122222222222222200022202022222222222222222222222222122222222221212222121112221222222122222222222222222222222222212222212222222221221222211212122122222222212222212222211222221112121221122222222222221212222022211202222222222100020221222222221221112",
    "IL17B": "22222222222222122222222112222222222202202222222222222222222222222222222222221212222221122222222222122222222222122222222222222222222212222222222212222221222112122222222211222122222212222222112222221222222222222222221222222221202220222022200022122212222222202112",
    "IL20": "22212122122222122222212120022000022210002220222222222221222221222122222222222222222221220221022212121222221221222212212222222112222221221222222212222211122222222222222222222222222212222222222221211222222222222122221022222212222201221202100020022222222222002222",
    "IL21": "22212222222222121222121122222222122202202222222222222222222222222122222222222222122221222222202222122222222222222222222222222222222222222222222222122212222222222222222122221222222212222122222121222112222222222221122022020222202022222222220020212222222022202222",
    "IL22": "22212222222222122222222222222012222220002220222222222222222221222122222222222222222221220221222222122222222221222222222222222222222221222222222222222212222222122222222221222222222211222122222222222222221222122221122202021222222222222222220020222222222021202222",
    "IL2RA": "22222222222222122222222222222222222222221222222222222222222222222222222222222222222222222222222222222222222222222222222222222222222222222222222222222222222222222222222222222222222212222222222222222222222222222222222222222222222222222222220020222222222222212222",
    "IL7": "22222222222222122222222222222222222222222222222222222222222222222222222222222222222222222222222222222222222222222222222222222222222222222222222222222222222222222222222222222222222222222222222222222222222222222222222222222222222222222222220022222222222222212222",
    "ISG20": "22222222222222222222222222222222222222222222222222222222222222222222222222222222222222222222222222222222222222222222222222222222222222222222222222222222222222222222222222222222222222222222222222222222222222222222222222222222222222222222222222222222222222222222",
    "KRT20": "22211121222222112122222222202200000000001022222222122212221212222112211121212111211121112121220212122222221222122222122122222111212211222122221221221211121122122222121211212112211112221112222111221112221222122211212202021121202022122020200020021220222221001101",
    "LINC02605": "22212222222222122222222220022222222222200220022222222222222222222220200000000000000000002000200022222222222222222222221222222222222222222222222222222222122222200000000000000000000000000000000000000002200000000000000220200000000000000000000000000000202000200020",
    "MS4A1": "22212222222222222222222222222222222222201222222222222222222222222222222222222222222222222222222222222222222222222222222222222222222222222222222222222222222222222222222222222222222212222222222222222222222222222222222222222222222222222222202220222222222222202222",
    "PDCD1": "22212222222222222222222220022222222222221222222222222222222222222222222222222222222222222222222222222222222222222222222222222222222222222222222222222222222222222222222222222222222212222222222222222222222222222222222222222222222222222222220220222222222222212222",
    "RPL17": "22222222222222202222222220022222222222222202222222222222222222222222222222222222222222220222222022222222222222222222222222222222222222222222222222222222222222222222222222222222222222222222222222222222222222222222222222222222220222000222222220222220222222222222",
    "RPL17-C18orf32": "02000202222222200222222222202000022020002222000020000000202000002202222222222222222222220222020022200000022220020000020000000000000000001000020000000000000000022222222222222222222212222222222222222220202222222222222022220222020002000202220020222220000012202202",
    "S100A8": "22212222222222222222222222222222222222222222222222222222222222222222222222222222222222222221222222222222122222222222222222222222222222222222222222222221222222222222222222222222222222222222222222222222222222222222222222222222222222222222202220222222222222222222",
    "SNCA": "22222222222222222222222222222222222222222222222222222222222222222222222222222222222222222222222222222222222222222222222222222222222222222222222222222222222222222222222222222222222212222222222222222222222222222222222222222222222222222222222222222222222222222222",
    "SPATA2": "22222222222222222222222222222222222222222222222222222222222222222222222222222222222222222222222222222222222222222222222222222222222222222222222222222222222222222222222222222222222212222222222222222222222222222222222222222222222222222222220022222222222222222222"
  },
  "terms": {
    "CD20": ["MS4A1", "KRT20"],
    "CD25": ["IL2RA", "ISG20"],
    "IL-20": ["IL17B", "IL20"],
    "IL-21": ["IL21", "IL22"],
    "IL-7": ["IL7", "LINC02605"],
    "MRP8": ["ABCC11", "ABCC8", "S100A8"],
    "PD 1": ["PDCD1", "RPL17", "RPL17-C18orf32", "SNCA", "SPATA2"],
    "PD-1": ["PDCD1", "RPL17", "RPL17-C18orf32"],
    "PD1": ["PDCD1", "SNCA", "SPATA2"]
  }
};
for (const [word, genes] of Object.entries(shared390.terms)) {
  groups373.set(word, {
    kind: 'alias',
    title: 'Shared alias',
    genes,
    conflict390: true
  });
  delete exact71[word];
  for (const symbol of genes) {
    const upper = symbol.toUpperCase();
    if (!Object.hasOwn(exact71, upper)) exact71[upper] = [symbol];
    canonical373.add(symbol);
  }
}
const all390 = Array.from({
  length: 260
}, (_, i) => i);
function status390(symbol, ids = all390) {
  const data = shared390.states[symbol];
  if (!ids.length) return {
    text: 'No matching projects',
    measured: 0
  };
  let measured = 0,
    positive = 0;
  for (const i of ids) {
    if (data[i] === '2') positive++;
    if (data[i] === '2' || data[i] === '1') measured++;
  }
  const text = measured === 0 ? 'Not measured' : !positive ? 'Measured · no detection' : measured + '/' + ids.length + ' projects measured';
  return {
    text,
    measured,
    positive
  };
}
function resolve373(value) {
  if (!value || value.length > 4096) return;
  // Match complete phrases such as PD 1 and PD L1 before considering a
  // whitespace-delimited gene list. Do not split inside a symbol.
  const parts = [];
  for (const chunk of value.split(/[,;、，；和与]+/)) {
    const words = chunk.trim().split(/\s+/).filter(Boolean);
    for (let i = 0; i < words.length;) {
      let word = words[i],
        used = 1;
      for (let n = Math.min(3, words.length - i); n > 1; n--) {
        const candidate = words.slice(i, i + n).join(' ');
        const key = key373(candidate);
        if (groups373.has(key) || Object.hasOwn(exact71, key)) {
          word = candidate;
          used = n;
          break;
        }
      }
      parts.push(word);
      i += used;
    }
  }
  const j = parts.findIndex(group373);
  if (j >= 0) return {
    parts,
    j,
    group: group373(parts[j])
  };
}
function conflictRows390(group, ids = all390) {
  return group.genes.map(label => {
    const {
      text
    } = status390(label, ids);
    return {
      label,
      meta: shared390.labels[label][0] + ' · ' + text,
      url: '/gene?gene=' + encodeURIComponent(label)
    };
  });
}
function options373(group, word) {
  if (group.conflict390) return conflictRows390(group);
  const {
    title,
    genes,
    kind
  } = group;
  const sub = kind === 'subunits';
  const make = (label, meta, gene) => ({
    label,
    meta,
    url: '/gene?gene=' + encodeURIComponent(gene)
  });
  const rows = genes.map(g => make(g, title + (sub ? ' subunit' : ''), g));
  if (sub) rows.unshift(make(genes.join(' + '), 'Two transcripts', genes.join(',')));
  if (group.other) rows.push(make(group.other, 'Shared alias', group.other));
  return rows.length > 8 ? [...rows.slice(0, 7), make('See all ' + genes.length + ' genes', title, key373(word))] : rows;
}
const native378 = {
  "C10ORF105": "C10orf105",
  "C10ORF120": "C10orf120",
  "C10ORF143": "C10orf143",
  "C10ORF53": "C10orf53",
  "C10ORF55": "C10orf55",
  "C10ORF62": "C10orf62",
  "C10ORF67": "C10orf67",
  "C10ORF67-AS1": "C10orf67-AS1",
  "C10ORF71": "C10orf71",
  "C10ORF71-AS1": "C10orf71-AS1",
  "C10ORF88": "C10orf88",
  "C10ORF90": "C10orf90",
  "C10ORF95": "C10orf95",
  "C10ORF95-AS1": "C10orf95-AS1",
  "C11ORF16": "C11orf16",
  "C11ORF21": "C11orf21",
  "C11ORF24": "C11orf24",
  "C11ORF40": "C11orf40",
  "C11ORF42": "C11orf42",
  "C11ORF52": "C11orf52",
  "C11ORF54": "C11orf54",
  "C11ORF58": "C11orf58",
  "C11ORF65": "C11orf65",
  "C11ORF68": "C11orf68",
  "C11ORF71": "C11orf71",
  "C11ORF86": "C11orf86",
  "C11ORF87": "C11orf87",
  "C11ORF91": "C11orf91",
  "C11ORF96": "C11orf96",
  "C11ORF97": "C11orf97",
  "C11ORF98": "C11orf98",
  "C12ORF42": "C12orf42",
  "C12ORF42-AS1": "C12orf42-AS1",
  "C12ORF43": "C12orf43",
  "C12ORF50": "C12orf50",
  "C12ORF54": "C12orf54",
  "C12ORF56": "C12orf56",
  "C12ORF57": "C12orf57",
  "C12ORF60": "C12orf60",
  "C12ORF71": "C12orf71",
  "C12ORF75": "C12orf75",
  "C12ORF75-AS1": "C12orf75-AS1",
  "C12ORF76": "C12orf76",
  "C13ORF42": "C13orf42",
  "C13ORF46": "C13orf46",
  "C14ORF119": "C14orf119",
  "C14ORF132": "C14orf132",
  "C14ORF178": "C14orf178",
  "C14ORF180": "C14orf180",
  "C14ORF28": "C14orf28",
  "C14ORF39": "C14orf39",
  "C14ORF93": "C14orf93",
  "C15ORF32": "C15orf32",
  "C15ORF39": "C15orf39",
  "C15ORF40": "C15orf40",
  "C15ORF48": "C15orf48",
  "C15ORF61": "C15orf61",
  "C15ORF62": "C15orf62",
  "C16ORF46": "C16orf46",
  "C16ORF46-DT": "C16orf46-DT",
  "C16ORF54": "C16orf54",
  "C16ORF74": "C16orf74",
  "C16ORF78": "C16orf78",
  "C16ORF82": "C16orf82",
  "C16ORF86": "C16orf86",
  "C16ORF87": "C16orf87",
  "C16ORF89": "C16orf89",
  "C16ORF90": "C16orf90",
  "C16ORF92": "C16orf92",
  "C16ORF95": "C16orf95",
  "C16ORF95-DT": "C16orf95-DT",
  "C16ORF96": "C16orf96",
  "C17ORF100": "C17orf100",
  "C17ORF107": "C17orf107",
  "C17ORF113": "C17orf113",
  "C17ORF114": "C17orf114",
  "C17ORF49": "C17orf49",
  "C17ORF50": "C17orf50",
  "C17ORF58": "C17orf58",
  "C17ORF67": "C17orf67",
  "C17ORF75": "C17orf75",
  "C17ORF78": "C17orf78",
  "C17ORF99": "C17orf99",
  "C18ORF21": "C18orf21",
  "C18ORF32": "C18orf32",
  "C18ORF54": "C18orf54",
  "C18ORF63": "C18orf63",
  "C19ORF12": "C19orf12",
  "C19ORF18": "C19orf18",
  "C19ORF25": "C19orf25",
  "C19ORF33": "C19orf33",
  "C19ORF38": "C19orf38",
  "C19ORF44": "C19orf44",
  "C19ORF47": "C19orf47",
  "C19ORF48P": "C19orf48P",
  "C19ORF53": "C19orf53",
  "C19ORF67": "C19orf67",
  "C19ORF73": "C19orf73",
  "C19ORF81": "C19orf81",
  "C19ORF84": "C19orf84",
  "C19ORF85": "C19orf85",
  "C1ORF105": "C1orf105",
  "C1ORF115": "C1orf115",
  "C1ORF116": "C1orf116",
  "C1ORF122": "C1orf122",
  "C1ORF127": "C1orf127",
  "C1ORF131": "C1orf131",
  "C1ORF141": "C1orf141",
  "C1ORF146": "C1orf146",
  "C1ORF159": "C1orf159",
  "C1ORF162": "C1orf162",
  "C1ORF167": "C1orf167",
  "C1ORF167-AS1": "C1orf167-AS1",
  "C1ORF174": "C1orf174",
  "C1ORF185": "C1orf185",
  "C1ORF198": "C1orf198",
  "C1ORF202": "C1orf202",
  "C1ORF21": "C1orf21",
  "C1ORF21-DT": "C1orf21-DT",
  "C1ORF210": "C1orf210",
  "C1ORF216": "C1orf216",
  "C1ORF220": "C1orf220",
  "C1ORF226": "C1orf226",
  "C1ORF232": "C1orf232",
  "C1ORF35": "C1orf35",
  "C1ORF43": "C1orf43",
  "C1ORF50": "C1orf50",
  "C1ORF52": "C1orf52",
  "C1ORF53": "C1orf53",
  "C1ORF54": "C1orf54",
  "C1ORF56": "C1orf56",
  "C1ORF74": "C1orf74",
  "C1ORF87": "C1orf87",
  "C1ORF94": "C1orf94",
  "C20ORF141": "C20orf141",
  "C20ORF144": "C20orf144",
  "C20ORF173": "C20orf173",
  "C20ORF202": "C20orf202",
  "C20ORF203": "C20orf203",
  "C20ORF204": "C20orf204",
  "C20ORF96": "C20orf96",
  "C21ORF140": "C21orf140",
  "C21ORF58": "C21orf58",
  "C21ORF91": "C21orf91",
  "C21ORF91-OT1": "C21orf91-OT1",
  "C22ORF15": "C22orf15",
  "C22ORF23": "C22orf23",
  "C22ORF31": "C22orf31",
  "C22ORF39": "C22orf39",
  "C22ORF42": "C22orf42",
  "C22ORF46P": "C22orf46P",
  "C2ORF15": "C2orf15",
  "C2ORF42": "C2orf42",
  "C2ORF49": "C2orf49",
  "C2ORF49-DT": "C2orf49-DT",
  "C2ORF66": "C2orf66",
  "C2ORF68": "C2orf68",
  "C2ORF69": "C2orf69",
  "C2ORF72": "C2orf72",
  "C2ORF74": "C2orf74",
  "C2ORF74-AS1": "C2orf74-AS1",
  "C2ORF76": "C2orf76",
  "C2ORF78": "C2orf78",
  "C2ORF80": "C2orf80",
  "C2ORF81": "C2orf81",
  "C2ORF88": "C2orf88",
  "C2ORF92": "C2orf92",
  "C3ORF18": "C3orf18",
  "C3ORF20": "C3orf20",
  "C3ORF22": "C3orf22",
  "C3ORF33": "C3orf33",
  "C3ORF36": "C3orf36",
  "C3ORF38": "C3orf38",
  "C3ORF49": "C3orf49",
  "C3ORF52": "C3orf52",
  "C3ORF62": "C3orf62",
  "C3ORF70": "C3orf70",
  "C3ORF80": "C3orf80",
  "C3ORF85": "C3orf85",
  "C3ORF86P": "C3orf86P",
  "C4ORF17": "C4orf17",
  "C4ORF19": "C4orf19",
  "C4ORF3": "C4orf3",
  "C4ORF33": "C4orf33",
  "C4ORF36": "C4orf36",
  "C4ORF46": "C4orf46",
  "C4ORF50": "C4orf50",
  "C4ORF51": "C4orf51",
  "C4ORF54": "C4orf54",
  "C5ORF15": "C5orf15",
  "C5ORF22": "C5orf22",
  "C5ORF24": "C5orf24",
  "C5ORF34": "C5orf34",
  "C5ORF34-AS1": "C5orf34-AS1",
  "C5ORF46": "C5orf46",
  "C5ORF47": "C5orf47",
  "C5ORF52": "C5orf52",
  "C5ORF58": "C5orf58",
  "C5ORF63": "C5orf63",
  "C5ORF67": "C5orf67",
  "C6ORF118": "C6orf118",
  "C6ORF120": "C6orf120",
  "C6ORF132": "C6orf132",
  "C6ORF136": "C6orf136",
  "C6ORF141": "C6orf141",
  "C6ORF15": "C6orf15",
  "C6ORF163": "C6orf163",
  "C6ORF226": "C6orf226",
  "C6ORF47": "C6orf47",
  "C6ORF47-AS1": "C6orf47-AS1",
  "C6ORF52": "C6orf52",
  "C6ORF58": "C6orf58",
  "C6ORF62": "C6orf62",
  "C6ORF89": "C6orf89",
  "C7ORF25": "C7orf25",
  "C7ORF33": "C7orf33",
  "C7ORF50": "C7orf50",
  "C7ORF57": "C7orf57",
  "C7ORF78": "C7orf78",
  "C8ORF17": "C8orf17",
  "C8ORF33": "C8orf33",
  "C8ORF34": "C8orf34",
  "C8ORF34-AS1": "C8orf34-AS1",
  "C8ORF44": "C8orf44",
  "C8ORF44-SGK3": "C8orf44-SGK3",
  "C8ORF48": "C8orf48",
  "C8ORF58": "C8orf58",
  "C8ORF74": "C8orf74",
  "C8ORF76": "C8orf76",
  "C8ORF82": "C8orf82",
  "C8ORF88": "C8orf88",
  "C8ORF89": "C8orf89",
  "C8ORF90": "C8orf90",
  "C9ORF152": "C9orf152",
  "C9ORF153": "C9orf153",
  "C9ORF163": "C9orf163",
  "C9ORF40": "C9orf40",
  "C9ORF43": "C9orf43",
  "C9ORF50": "C9orf50",
  "C9ORF57": "C9orf57",
  "C9ORF72": "C9orf72",
  "C9ORF78": "C9orf78",
  "C9ORF85": "C9orf85",
  "CXORF38": "CXorf38",
  "CXORF49": "CXorf49",
  "CXORF49B": "CXorf49B",
  "CXORF51A": "CXorf51A",
  "CXORF51B": "CXorf51B",
  "CXORF58": "CXorf58",
  "CXORF65": "CXorf65",
  "CXORF66": "CXorf66",
  "HSA-MIR-1253": "hsa-mir-1253",
  "HSA-MIR-423": "hsa-mir-423",
  "HSPB2-C11ORF52": "HSPB2-C11orf52",
  "METAZOA_SRP": "Metazoa_SRP",
  "RNASEK-C17ORF49": "RNASEK-C17orf49",
  "RPL17-C18ORF32": "RPL17-C18orf32",
  "ZHX1-C8ORF76": "ZHX1-C8orf76"
};
for (const [key, gene] of Object.entries(native378)) exact71[key] = [gene];
function symbolList86(value) {
  if (resolve373(value)) return '';
  const tokens = [];
  const raw = value.replace(/[！-～]/g, c => String.fromCharCode(c.charCodeAt(0) - 0xfee0)).toUpperCase().replace(/[‐‑‒–−]/g, '-');
  for (const chunk of raw.split(/[,;、]+/)) {
    const words = chunk.split(/\s+/).filter(Boolean);
    for (let i = 0; i < words.length;) {
      let symbol = words[i],
        used = 1;
      for (let n = Math.min(words.length - i, 3); n > 0; n--) {
        const key = words.slice(i, i + n).join(' ');
        const hits = Object.hasOwn(exact71, key) ? exact71[key] : null;
        if (hits?.length === 1 && Array.isArray(hits[0]) && hits[0].length === 1) {
          symbol = hits[0][0];
          used = n;
          break;
        }
      }
      tokens.push(Object.hasOwn(native378, symbol) ? native378[symbol] : symbol);
      i += used;
    }
  }
  return [...new Set(tokens)].join(',');
}
const indexes372 = new WeakMap();
function diseaseIndex372() {
  const existing = indexes372.get(cat.diseases);
  if (existing) return existing;
  // Resolve only exact disease terms. Fold punctuation and diacritics in disease
  // names without changing gene symbols, IDs, or the original text of questions.
  const diseaseKey = s => fold68(String(s).replace(/['’]s\b/ig, '')).replace(/[‐‑‒–−]/g, '-').replace(/\s+/g, ' ');
  const names313 = {
    '01.04': ['Sjögren disease', 'Sjogren', 'Sjogrens syndrome', 'Sjogrens disease'],
    '01.08': ['Behçet syndrome'],
    '01.09': ['银屑病性关节炎'],
    '01.11': ['Still病'],
    '01.12': ['ANCA相关血管炎'],
    '02.01': ['Crohn', 'Crohns', 'Crohns disease', '克罗恩'],
    '02.02': ['溃结'],
    '02.09': ['Coeliac disease'],
    '06.01': ['牛皮癣'],
    '07.01': ['IgA肾病'],
    '03.02': ['Chronic obstructive pulmonary disease', '慢阻肺'],
    '04.02': ['Neuromyelitis optica spectrum disorder', 'Neuromyelitis optica spectrum disorders'],
    '02.06': ['Metabolic dysfunction-associated steatohepatitis'],
    '05.01': ['Atherosclerotic cardiovascular disease'],
    '05.03': ['Type 2 diabetes mellitus', 'T2DM', '2型糖尿病'],
    '06.02': ['Atopic eczema'],
    '07.03': ['Anti-glomerular basement membrane disease']
  };
  const diseaseTerms = new Map(),
    byTerm = new Map();
  for (const d of cat.diseases) if (d.n) {
    const terms = [...new Set([d.label, d.ab, d.disease, d.mesh, ...(names313[d.disease_id] || [])].filter(Boolean).map(diseaseKey))];
    diseaseTerms.set(d, terms);
    for (const term of terms) byTerm.set(term, byTerm.has(term) ? null : d);
  }
  const index = {
    diseaseKey,
    diseaseTerms,
    byTerm
  };
  indexes372.set(cat.diseases, index);
  return index;
}
// Only a complete unique disease name selects its catalogue code. Other
// queries can still match text, including study titles and tissue names.
function search372(term, directory = false) {
  const fallback = search68(term);
  if (!term.trim()) return fallback;
  const {
    diseaseKey,
    byTerm,
    diseaseTerms
  } = diseaseIndex372();
  const key = diseaseKey(normalize79(term)),
    d = byTerm.get(key);
  if (d) return codes => codes.includes(d.disease_id);
  if (!directory || !key) return fallback;
  const prefix = new Set();
  for (const [d, terms] of diseaseTerms) if (terms.some(t => t.includes(key))) prefix.add(d.disease_id);
  return (codes, text) => fallback(codes, text) || codes.some(c => prefix.has(c));
}
function home30() {
  const pos = [[37, 86], [53, 55], [39, 37], [50, 12], [51, 37], [14, 52], [65, 50], [50, 19], [47, 44]];
  const groups = cat.systems.map((s, i) => '<article data-org="' + i + '"><h3>' + organ30(i) + a30('/diseases?system=' + i, s) + '</h3><div class="abbr">' + cat.diseases.filter(d => d.n && d.group === i).map(d => '<a title="' + e(d.label) + '" href="/datasets?dx=' + d.disease_id + '">' + e(d.ab) + ' <span>(' + d.n + ')</span></a>').join('') + '</div></article>').join('');
  const count = (p, n, t) => '<a href="' + p + '"><strong>' + fmt(n) + '</strong> ' + t + '</a>';
  main.innerHTML = '<div class="hero30"><div class="wrap"><h1>Human Inflammation Multi-Omics Hub</h1><form class="lookup"><select name="mode" aria-label="Search by">' + opts([['gene', 'All'], ['datasets', 'Dataset'], ['diseases', 'Disease'], ['research', 'Question']]) + '</select>' + sym30('gene', '', 'Gene, disease, study or program') + '<button class="primary">Explore</button></form><div class="samples">Examples ' + ['S100A8', 'CXCL9', 'MZB1', 'STAT1'].map(geneLink).join('') + a30('/study?id=137', 'GSE207502') + '</div></div></div><div class="wrap body30"><div class="fast">' + count('/classic#atlas', cat.profiles.profiles, 'cells & nuclei') + count('/datasets?access=sc', cat.projects ?? cat.studies.length, 'atlas projects') + count('/datasets', cat.records ?? cat.rows.length, 'assay records') + count('/diseases', cat.diseases.filter(d => d.n).length, 'diseases') + '</div><div class="homegrid"><div class="anatomy"><img src="/anatomy.png" alt="Anatomical index">' + pos.map(([x, y], i) => '<a class="pin" data-org="' + i + '" title="' + cat.systems[i] + '" href="/diseases?system=' + i + '" style="left:' + x + '%;top:' + y + '%"></a>').join('') + '</div><div class="sysgrid">' + groups + '</div></div></div>';
  /* explorer42 */
  const quick42 = (key, value, name) => a30(ur('/datasets', {
    [key]: value
  }), name);
  const assays42 = [['access', 'cell', 'Single-cell RNA'], ['access', 'nucleus', 'Single-nucleus RNA'], ['assay', 'Bulk RNA', 'Bulk RNA'], ['assay', 'Spatial RNA', 'Spatial RNA'], ['assay', 'Proteomics', 'Proteomics']];
  const studies42 = [['access', 'clinical', 'Clinical groups'], ['access', 'verified', 'Healthy controls'], ['access', 'donor', 'Donor contrasts']];
  const browse42 = (title, items) => '<div><strong>' + title + '</strong>' + items.map(args => quick42(...args)).join('') + '</div>';
  main.insertAdjacentHTML('beforeend', '<nav aria-label="Explore datasets" class="explore42"><div class="wrap">' + browse42('Assays', assays42) + browse42('Comparisons', studies42).replace('</div>', a30('/program-compare', 'Programs') + '</div>') + '</div></nav>');
  for (const link of all('.anatomy .pin')) link.setAttribute('aria-label', link.title + ' diseases');
  for (const link of all('.sysgrid .abbr a')) link.setAttribute('aria-label', link.title + ', ' + link.querySelector('span').textContent.replace(/[()]/g, '') + ' records');
  const narrow42 = matchMedia('(max-width: 389px)');
  const hint42 = () => {
    const kind = $('.lookup select').value;
    const choices = narrow42.matches ? {
      gene: 'e.g. S100A8',
      datasets: 'Study ID',
      diseases: 'e.g. Asthma',
      research: 'Ask a question'
    } : {
      gene: 'Gene, disease, study or program',
      datasets: 'Accession, PMID or title',
      diseases: 'Disease name, MeSH ID or abbreviation',
      research: 'Ask a question about the atlas'
    };
    $('.lookup input').placeholder = choices[kind];
  };
  narrow42.addEventListener('change', hint42);
  $('.lookup').addEventListener('change', hint42);
  hint42();
  /* /explorer42 */
  for (let a of all('[data-org]')) for (let ev of ['mouseenter', 'focusin', 'mouseleave', 'focusout']) a.addEventListener(ev, () => {
    for (let q of all('[data-org="' + a.dataset.org + '"]')) q.classList.toggle('active', ['mouseenter', 'focusin'].includes(ev));
  });
  const form = $('.lookup'),
    m = form.elements.mode,
    t = form.elements.gene;
  t.setAttribute('aria-label', 'Search HiMOHub');
  m.onchange = () => {
    hint42();
    t.focus();
  };
  // The suggestion and submit paths share one exact lookup for each query.
  t.removeAttribute('list');
  const list = el('div', '', 'hits69');
  list.id = 'suggestions69';
  list.hidden = true;
  list.setAttribute('role', 'listbox');
  const wrap = el('div', '', 'type69');
  t.before(wrap);
  wrap.append(t, list);
  t.setAttribute('role', 'combobox');
  t.setAttribute('aria-autocomplete', 'list');
  t.setAttribute('aria-controls', list.id);
  const norm = v => v.trim().toLowerCase();
  const recent = new Map();
  const key71 = q => q.toUpperCase().replace(/[‐‑‒–−]/g, '-');
  const cached = q => {
    const key = key71(q);
    if (!Object.hasOwn(exact71, key)) return recent.get(key);
    return exact71[key].map(v => {
      if (typeof v === 'string') return {
        label: v,
        meta: 'Gene',
        url: '/gene?gene=' + v
      };
      return Array.isArray(v) ? {
        label: v[0],
        meta: 'Gene · ' + key,
        url: '/gene?gene=' + v[0]
      } : v;
    });
  };
  let timer,
    pending,
    active = -1,
    seq = 0,
    composing = false;
  const close = () => {
    seq++;
    clearTimeout(timer);
    pending?.controller.abort();
    pending = null;
    list.hidden = true;
    active = -1;
    t.setAttribute('aria-expanded', 'false');
    t.removeAttribute('aria-activedescendant');
  };
  close();
  function lookup(q) {
    const key = key71(q),
      prior = cached(q);
    if (prior) return Promise.resolve(prior);
    if (pending?.key === key) return pending.task;
    pending?.controller.abort();
    const controller = new AbortController();
    const task = fetch('/api/find69?q=' + enc(q), {
      signal: controller.signal
    }).then(res => res.ok ? res.json() : []).then(rows => {
      if (rows.length && !controller.signal.aborted) {
        if (recent.size >= 24) recent.delete(recent.keys().next().value);
        recent.set(key, rows);
      }
      return rows;
    }).finally(() => {
      if (pending?.controller === controller) pending = null;
    });
    pending = {
      key,
      controller,
      task
    };
    return task;
  }
  const {
    diseaseKey,
    diseaseTerms,
    byTerm
  } = diseaseIndex372();
  const keyOf = (d, q) => diseaseTerms.get(d)?.includes(diseaseKey(q));
  const exactDisease = q => byTerm.get(diseaseKey(q));
  const dxHits = q => {
    const key = diseaseKey(q),
      hits = [...diseaseTerms.keys()];
    const exact = hits.filter(d => diseaseTerms.get(d).includes(key));
    return exact.length ? exact : hits.filter(d => diseaseTerms.get(d).some(s => s.includes(key))).slice(0, 4);
  };
  const diseaseOption = d => ({
    label: d.label === d.ab ? d.label : d.label + ' (' + d.ab + ')',
    meta: 'Disease · ' + d.n + (d.n === 1 ? ' record' : ' records'),
    url: ur('/datasets', {
      dx: d.disease_id
    })
  });
  const geneHit = (rows, gene) => rows?.find(t => t.meta === 'Gene' && key71(t.label) === key71(gene));
  // Require two complete gene tokens around a Chinese connector. A study,
  // disease, program, ambiguous alias or free text is never a gene token.
  function symbol377(raw) {
    if (!raw || raw.length > 48 || exactDisease(raw) || identifiers79(raw).length || /^PF[0-9]{3}$/i.test(raw) || group373(raw)) return;
    const key = key71(raw);
    if (!Object.hasOwn(exact71, key) && !/^[A-Z][A-Z0-9.-]{1,47}$/.test(key)) return;
    const gene = symbolList86(raw);
    if (/^[A-Z][A-Z0-9.-]{1,47}$/.test(gene)) return gene;
  }
  function pair377(q) {
    if (q.length > 120 || !/[和与、]/.test(q) || /[?？,;，；]/.test(q)) return;
    const parts = q.split(/[和与、]/).map(v => v.trim());
    if (parts.length !== 2 || !parts[0] || !parts[1]) return;
    const [a, b] = parts.map(symbol377);
    if (a && b) return a === b || q.includes('、') ? null : {
      genes: [a, b]
    };
    if (!a && !b) return;
    // Look for an exact disease or disease + tissue at the other end.
    // Never break inside a Latin symbol, even if its suffix is a disease code.
    const rest = parts[a ? 1 : 0],
      seen = new Map();
    for (let i = 1; i < rest.length; i++) {
      if (!/[\s\u3400-\u9fff]/.test(rest.slice(i - 1, i + 1))) continue;
      const prefix = rest.slice(0, i).trim(),
        suffix = rest.slice(i).trim();
      const symbol = symbol377(a ? prefix : suffix);
      if (!symbol || symbol === (a || b)) continue;
      const text = (a ? suffix.replace(/^(?:在|in\s+)/i, '') : prefix.replace(/的$/, '')).trim();
      if (!text) continue;
      const disease = exactDisease(text);
      if (disease && geneHit(cached(text), text)) continue;
      const area = disease ? {
        d: disease
      } : tagged313(text);
      if (!area || area.gene) continue;
      const result = {
        genes: a ? [a, symbol] : [symbol, b],
        d: area.d,
        site: area.site
      };
      seen.set([symbol, area.d.disease_id, area.site].join('|'), result);
    }
    if (seen.size === 1) return seen.values().next().value;
  }
  const known377 = g => canonical373.has(g) || geneHit(cached(g), g);
  function option377(pair) {
    if (!pair || !pair.genes.every(known377)) return;
    const {
        genes,
        d,
        site
      } = pair,
      dx = d?.disease_id;
    const ids = site ? tags313[site]?.[dx] : null;
    if (site && !ids?.length) return {
      ...option313({
        d,
        site,
        gene: ''
      }, []),
      empty: true
    };
    if (dx && !site && !Object.values(tags313).some(t => t[dx]?.length)) return {
      ...diseaseOption(d),
      empty: true
    };
    const label = [genes.join(', '), d?.ab, site].filter(Boolean).join(' · ');
    const meta = site ? option313({
      d,
      site,
      gene: ''
    }, []).meta : 'Gene expression';
    const url = ur('/gene', {
      gene: genes.join(','),
      focus86: genes[0],
      dx: dx || '',
      ids: ids?.join(',') || '',
      site320: site || ''
    });
    return {
      label,
      meta,
      url
    };
  }
  async function lookup377(pair, valid) {
    for (const gene of pair.genes) {
      if (!known377(gene)) await lookup(gene);
      if (!valid() || !known377(gene)) return;
    }
    return option377(pair);
  }
  // Preserve mixed modalities and natural questions intact. In particular
  // an ambiguous cytokine must not be converted into one chosen subunit.
  const mixed377 = q => /[A-Z0-9αβγ]\s*[和与]\s*[A-Z]/i.test(q) || /[A-Z0-9αβγ]\s*、\s*[A-Z]/i.test(q) && /[\u3400-\u9fff]/.test(q);
  const ask377 = q => ({
    label: 'Ask HiMOAgent',
    meta: 'Question',
    url: '/research#q=' + enc(normalize79(t.value) === q ? t.value.trim() : q)
  });
  // Stay on the home page until an exact pair is resolved. Never silently
  // substitute a single gene or open an unrestricted project selection.
  function suggest377(pair, q) {
    const row = option377(pair);
    if (row) return display([row]);
    const turn = seq;
    const current = () => turn === seq && document.activeElement === t && m.value === 'gene' && normalize79(t.value) === q;
    timer = setTimeout(async () => {
      const item = await lookup377(pair, current).catch(() => null);
      if (current()) display([item || ask377(q)]);
    }, 150);
  }
  function list170(value) {
    if (!/[\s,;、]/.test(value)) return;
    const genes = symbolList86(value).split(',');
    if (genes.length > 1 && genes.length <= 8 && genes.every(g => canonical373.has(g) || geneHit(cached(g), g))) {
      return {
        label: genes.join(', '),
        meta: 'Gene expression',
        url: ur('/gene', {
          gene: genes.join(',')
        })
      };
    }
  }
  // Match the exact project tags used by the dataset browser. The lightweight
  // homepage doesn't download either the full catalogue or expression data.
  const tags313 = {
    "Alveoli and parenchyma": {
      "03.02": [240]
    },
    "BAL": {
      "01.05": [209],
      "03.01": [149, 97]
    },
    "Bronchi": {
      "03.02": [240]
    },
    "CSF": {
      "04.01": [69, 86, 50, 169, 110, 100, 152],
      "04.02": [69]
    },
    "Nasal": {
      "03.02": [240]
    },
    "PBMC": {
      "01.01": [223, 155],
      "01.02": [206, 168, 54],
      "01.03": [123],
      "01.04": [59],
      "01.05": [66, 225],
      "01.11": [90],
      "02.04": [148],
      "03.03": [70],
      "04.01": [86, 50],
      "04.02": [258],
      "05.01": [99],
      "06.03": [228],
      "08.01": [256, 56],
      "09.01": [234, 98, 96, 145],
      "09.02": [90]
    },
    "UBERON_0000059": {
      "02.01": [241]
    },
    "UBERON_0002108": {
      "02.01": [241]
    },
    "adipose": {
      "02.01": [120],
      "05.01": [178],
      "05.03": [46],
      "05.04": [46]
    },
    "adjacent peritoneum": {
      "07.05": [64]
    },
    "airway": {
      "03.02": [80]
    },
    "alveolus of lung": {
      "03.02": [34, 33]
    },
    "artery": {
      "05.01": [186, 218, 127]
    },
    "ascending colon": {
      "02.01": [24, 23, 22],
      "02.02": [0]
    },
    "blood": {
      "01.01": [65, 71, 116, 30, 11, 36, 32, 31, 85, 224, 122, 60, 63],
      "01.02": [17, 30, 32, 31],
      "01.03": [78],
      "01.04": [30, 32, 31],
      "01.05": [30, 32, 31],
      "01.06": [4],
      "01.07": [4],
      "01.09": [87],
      "01.10": [192],
      "02.01": [10, 81, 130, 125],
      "02.02": [125],
      "02.09": [133],
      "03.01": [237, 143, 139],
      "03.02": [143, 132],
      "04.01": [16, 242, 169, 110, 150],
      "04.04": [114],
      "06.01": [118],
      "06.02": [133],
      "06.06": [179],
      "07.02": [30, 32, 31],
      "08.01": [83],
      "09.01": [77, 253, 106, 102, 5]
    },
    "body of stomach": {
      "02.01": [44],
      "02.02": [44],
      "02.09": [44]
    },
    "bone marrow": {
      "01.01": [65]
    },
    "brain": {
      "04.01": [39, 43, 55],
      "09.01": [215]
    },
    "brain white matter": {
      "04.01": [39, 255]
    },
    "bronchus": {
      "03.02": [2]
    },
    "buccal_mucosa": {
      "08.01": [203]
    },
    "caecum epithelium": {
      "02.01": [24, 23]
    },
    "caecum lamina propria": {
      "02.01": [24, 23, 22]
    },
    "carotid artery segment": {
      "05.01": [35]
    },
    "cartilage": {
      "01.01": [251]
    },
    "caudate lobe of liver": {
      "02.05": [7, 8]
    },
    "colon": {
      "02.01": [44, 24, 23, 22, 81, 144, 236, 51, 104],
      "02.02": [53, 44, 243, 246, 204, 52],
      "02.09": [44]
    },
    "colonic epithelium": {
      "02.01": [44, 24, 23, 22],
      "02.02": [44],
      "02.09": [44]
    },
    "colonic mucosa": {
      "02.01": [44],
      "02.02": [44],
      "02.09": [44]
    },
    "coronary artery": {
      "05.01": [35]
    },
    "dental pulp": {
      "08.09": [37]
    },
    "descending colon": {
      "02.01": [24, 23, 22],
      "02.02": [0]
    },
    "dorsolateral prefrontal cortex": {
      "04.01": [25],
      "04.03": [14],
      "05.01": [26]
    },
    "duodenal epithelium": {
      "02.01": [44],
      "02.02": [44],
      "02.09": [44]
    },
    "duodenum": {
      "02.01": [44],
      "02.02": [44],
      "02.09": [44, 214, 92, 226]
    },
    "endometrium": {
      "07.05": [49, 207, 142, 175, 64]
    },
    "enthesis": {
      "01.09": [146]
    },
    "epithelium of small intestine": {
      "02.01": [44, 19, 21],
      "02.02": [44],
      "02.09": [44]
    },
    "epithelium of stomach": {
      "02.01": [44],
      "02.02": [44],
      "02.09": [44]
    },
    "esophagus": {
      "02.01": [44],
      "02.02": [44],
      "02.09": [44]
    },
    "femoral artery": {
      "05.01": [35]
    },
    "gingiva": {
      "08.01": [6, 188, 203, 137, 135, 112],
      "08.02": [6, 153],
      "08.03": [252]
    },
    "heart": {
      "05.02": [61]
    },
    "heart left ventricle": {
      "05.02": [9]
    },
    "ileal epithelium": {
      "02.01": [20, 44, 19, 21],
      "02.02": [44],
      "02.09": [44]
    },
    "ileal mucosa": {
      "02.01": [28]
    },
    "ileum": {
      "02.01": [10, 20, 44, 18, 19, 21, 136, 138, 130, 51],
      "02.02": [44, 128],
      "02.09": [44],
      "04.01": [232],
      "06.02": [105]
    },
    "ileum lamina propria": {
      "02.01": [20, 44, 19, 21],
      "02.02": [44],
      "02.09": [44]
    },
    "intestine": {
      "02.01": [44, 222, 124, 68],
      "02.02": [44, 68],
      "02.09": [44]
    },
    "kidney": {
      "01.02": [79],
      "01.12": [79, 62],
      "07.01": [220, 115, 157],
      "07.02": [79]
    },
    "labial gland": {
      "01.04": [15]
    },
    "lamina propria of mucosa of colon": {
      "02.01": [44, 24, 23, 22],
      "02.02": [44],
      "02.09": [44]
    },
    "lamina propria of small intestine": {
      "02.01": [20, 44, 19, 21],
      "02.02": [44],
      "02.09": [44]
    },
    "liver": {
      "02.06": [239, 244, 88, 29, 76]
    },
    "lung": {
      "01.01": [47],
      "01.05": [67, 113, 230, 202],
      "01.06": [202],
      "02.01": [130],
      "03.02": [41, 42, 80, 201, 182, 111, 40, 140, 58, 233, 159, 45],
      "03.04": [38],
      "03.05": [41]
    },
    "lung parenchyma": {
      "03.02": [1, 41],
      "03.05": [41]
    },
    "medial orbital frontal cortex": {
      "03.02": [3]
    },
    "mesenteric lymph node": {
      "02.01": [44],
      "02.02": [44],
      "02.09": [44]
    },
    "mucosa of ascending colon": {
      "02.01": [12],
      "02.02": [12]
    },
    "mucosa of descending colon": {
      "02.01": [12],
      "02.02": [12]
    },
    "mucosa of rectum": {
      "02.01": [12],
      "02.02": [12]
    },
    "mucosa of sigmoid colon": {
      "02.01": [12],
      "02.02": [12]
    },
    "mucosa of transverse colon": {
      "02.01": [12],
      "02.02": [12]
    },
    "nasal": {
      "03.05": [190],
      "03.06": [181, 176, 161, 200]
    },
    "nasal mucosa": {
      "03.01": [205],
      "03.06": [205]
    },
    "nose": {
      "03.02": [41],
      "03.05": [41]
    },
    "oral_mucosa": {
      "08.01": [83],
      "08.07": [212]
    },
    "ovary": {
      "07.05": [64]
    },
    "periodontal tissue": {
      "08.01": [249]
    },
    "periodontal_tissue": {
      "08.01": [107]
    },
    "peritoneum": {
      "07.05": [64]
    },
    "pyloric antrum": {
      "02.01": [44],
      "02.02": [44],
      "02.09": [44]
    },
    "pylorus": {
      "02.01": [44],
      "02.02": [44],
      "02.09": [44]
    },
    "rectum": {
      "02.01": [10, 44, 131, 163, 195],
      "02.02": [44, 0],
      "02.09": [44]
    },
    "respiratory airway": {
      "03.02": [41],
      "03.05": [41]
    },
    "salivary_gland": {
      "01.04": [158]
    },
    "segmental bronchus": {
      "03.02": [2]
    },
    "sigmoid colon": {
      "02.01": [24, 23, 22]
    },
    "sigmoid colon epithelium": {
      "02.01": [24, 23, 22]
    },
    "sigmoid colon lamina propria": {
      "02.01": [24, 23, 22]
    },
    "skin": {
      "01.02": [170],
      "01.05": [74, 75, 227, 250, 95, 167],
      "01.07": [231],
      "06.01": [171, 48, 235, 160, 141, 248, 108, 72, 189, 147, 257],
      "06.02": [247, 164, 187, 191, 172, 173, 103, 162, 257],
      "06.03": [121],
      "06.04": [245],
      "06.06": [221, 208, 198, 160, 134, 174, 179, 119, 189]
    },
    "skin of body": {
      "06.01": [27],
      "06.02": [13]
    },
    "small intestine": {
      "02.01": [20, 44, 19, 21],
      "02.02": [44],
      "02.09": [44]
    },
    "stomach": {
      "02.01": [44],
      "02.02": [44],
      "02.09": [44]
    },
    "superior parietal gyrus": {
      "05.01": [117]
    },
    "synoval fluid": {
      "01.03": [78]
    },
    "synovial fluid": {
      "01.01": [254],
      "01.09": [87]
    },
    "synovial membrane": {
      "01.01": [71, 82],
      "01.09": [87]
    },
    "synovial_fluid": {
      "01.09": [193]
    },
    "synovium": {
      "01.01": [85, 94, 63]
    },
    "terminal bronchus": {
      "03.02": [2]
    },
    "transverse colon": {
      "02.02": [0]
    },
    "visceral adipose tissue": {
      "05.03": [46],
      "05.04": [46]
    },
    "white blood cells": {
      "02.06": [259]
    }
  };
  const sites313 = new Map();
  for (const site of Object.keys(tags313)) {
    const key = fold68(site);
    // The catalogue contains both "Nasal" and "nasal". Require exact spelling
    // on collisions rather than silently selecting a different project set.
    sites313.set(key, sites313.has(key) ? null : site);
  }
  const synonyms313 = new Map(Object.entries({
    '结肠': 'colon',
    '回肠': 'ileum',
    '直肠': 'rectum',
    '肺': 'lung',
    '皮肤': 'skin',
    '血液': 'blood',
    '滑膜': 'synovium',
    '牙龈': 'gingiva',
    '脑': 'brain',
    '肾': 'kidney',
    '肝': 'liver',
    '鼻黏膜': 'nasal mucosa'
  }));
  // Expand only a complete disease and Chinese tissue at a word boundary.
  // The existing S313 resolver still validates symbols, aliases and projects.
  function split375(value) {
    if (value.length > 120 || !/[\u3400-\u9fff]/.test(value) || /[,;，；、?？]/.test(value) || exactDisease(value)) return value;
    function pair(raw) {
      if (raw.length < 3 || exactDisease(raw)) return;
      let result;
      for (const [site, tag] of synonyms313) {
        if (!Object.hasOwn(tags313, tag)) continue;
        for (const first of [true, false]) {
          if (!(first ? raw.startsWith(site) : raw.endsWith(site))) continue;
          const term = first ? raw.slice(site.length) : raw.slice(0, -site.length);
          if (term.length < 2 || term !== term.trim() || !exactDisease(term) || geneHit(cached(term), term)) continue;
          if (result) return;
          result = first ? site + ' ' + term : term + ' ' + site;
        }
      }
      return result;
    }
    const plain = pair(value);
    if (plain) return plain;
    // A separate symbol can still be resolved remotely by the usual lookup.
    // Never split a Latin symbol or infer a gene from a fragment of prose.
    if (/\s/.test(value)) {
      const words = value.split(/\s+/);
      if (words.length > 18) return value;
      // The registered disease term may itself contain spaces, as in IgA 肾病.
      for (let n = 1; n <= Math.min(4, words.length - 1); n++) {
        for (const first of [true, false]) {
          const raw = (first ? words.slice(n) : words.slice(0, -n)).join(' ');
          const expanded = pair(raw);
          if (!expanded) continue;
          const symbol = (first ? words.slice(0, n) : words.slice(-n)).join(' ');
          return first ? symbol + ' ' + expanded : expanded + ' ' + symbol;
        }
      }
      return value;
    }
    const left = value.match(/^([A-Za-z][A-Za-z0-9_.αβγΑΒΓ‐‑‒–−-]{1,47})(?=[\u3400-\u9fff])/);
    const right = value.match(/[\u3400-\u9fff]([A-Za-z][A-Za-z0-9_.αβγΑΒΓ‐‑‒–−-]{1,47})$/);
    let result;
    for (const [hit, first] of [[left, true], [right, false]]) {
      if (!hit) continue;
      const token = hit[1];
      const group = pair(first ? value.slice(token.length) : value.slice(0, -token.length));
      if (!group || exactDisease(token)) continue;
      const key = key71(token),
        gene = symbolList86(token);
      if (!Object.hasOwn(exact71, key) || !/^[A-Za-z0-9_.-]{2,48}$/.test(gene)) continue;
      if (!cached(token).some(x => x.label === gene && (x.meta === 'Gene' || x.meta === 'Gene · ' + key))) continue;
      if (result) return value;
      result = first ? token + ' ' + group : group + ' ' + token;
    }
    return result || value;
  }
  function tagged313(value) {
    value = split375(value);
    if (!/\s/.test(value) || value.length > 120 || /[,;，；]/.test(value)) return;
    const words = value.trim().split(/\s+/);
    if (words.length < 2 || words.length > 18) return;
    // Observe whole labels. Never strip a word from the middle of a disease,
    // accept a partial tissue, or interpret a free-form question as an ID.
    const siteOf = s => Object.hasOwn(tags313, s) ? s : sites313.get(fold68(s)) || synonyms313.get(s);
    function tryWords(tokens, gene) {
      for (let i = 1; i < tokens.length; i++) {
        const a = tokens.slice(0, i).join(' '),
          b = tokens.slice(i).join(' ');
        const d = exactDisease(a),
          other = exactDisease(b);
        const site = d ? siteOf(b) : other ? siteOf(a) : null;
        if (site && Object.hasOwn(tags313, site)) return {
          d: d || other,
          site,
          gene
        };
      }
    }
    const plain = tryWords(words, '');
    if (plain) return plain;
    // A single symbol or known alias may precede or follow the two labels.
    for (const first of [true, false]) {
      for (let n = 1; n <= Math.min(3, words.length - 2); n++) {
        const raw = (first ? words.slice(0, n) : words.slice(-n)).join(' ');
        if (n > 1 && !Object.hasOwn(exact71, key71(raw))) continue;
        const gene = symbolList86(raw);
        if (!/^[A-Za-z0-9_.-]{2,48}$/.test(gene) || /^IN$/.test(gene)) continue;
        const rest = first ? words.slice(n) : words.slice(0, -n);
        if (first && /^in$/i.test(rest[0])) rest.shift();
        const hit = tryWords(rest, gene);
        if (hit) return hit;
      }
    }
  }
  function option313({
    d,
    site,
    gene
  }, rows) {
    const dx = d.disease_id,
      ids = tags313[site][dx] || [];
    const valid = !gene || geneHit(rows, gene);
    const label = [valid && gene, d.ab, site].filter(Boolean).join(' · ');
    const meta = ids.length + ' tagged project' + (ids.length === 1 ? '' : 's');
    // The expression endpoint treats an empty ID list as all studies.
    // Missing coverage only offers the original, strictly filtered catalogue.
    if (!valid || !ids.length || !gene) return {
      label,
      meta,
      url: ur('/datasets', {
        dx,
        tissue: site
      })
    };
    return {
      label,
      meta,
      url: ur('/gene', {
        gene,
        dx,
        ids: ids.join(','),
        site320: site
      })
    };
  }
  function scoped170(value) {
    if (!/\s/.test(value)) return tagged313(value);
    if (!/\s/.test(value) || /[,;，；]/.test(value) || value.length > 120) return;
    // Full aliases such as PD L1 or PD L2 take priority over PD as a disease.
    if (Object.hasOwn(exact71, key71(value))) return;
    const words = value.split(/\s+/);
    if (words.length > 18) return;
    const tagged = tagged313(value);
    if (tagged) return tagged;
    // Require a complete disease name at one end and a single symbol at the
    // other. A code such as CP is itself a gene, so retain that gene list.
    for (let n = words.length - 1; n > 0; n--) {
      for (const prefix of [true, false]) {
        const term = (prefix ? words.slice(0, n) : words.slice(-n)).join(' ');
        const d = exactDisease(term);
        if (!d || geneHit(cached(term), term)) continue;
        const raw = (prefix ? words.slice(n) : words.slice(0, -n)).join(' ').replace(/\s+in$/i, '');
        if (exactDisease(raw) && !geneHit(cached(raw), raw)) continue;
        const gene = symbolList86(raw);
        if (/^[A-Za-z0-9_.-]{2,48}$/.test(gene)) return {
          gene,
          d
        };
      }
    }
  }
  const pairOption = (pair, rows) => pair?.site ? option313(pair, rows) : pair && geneHit(rows, pair.gene) ? {
    label: pair.gene + ' · ' + pair.d.label,
    meta: 'Gene expression',
    url: ur('/gene', {
      gene: pair.gene,
      dx: pair.d.disease_id
    })
  } : null;
  // Keep an accepted public lookup on the current history entry only. Never
  // save draft text, free-form searches, or questions in storage or the URL.
  const store170 = state => {
    try {
      history.replaceState(state, '');
    } catch {}
  };
  const forget170 = () => {
    if (history.state?.lookup170) {
      const next = {
        ...history.state
      };
      delete next.lookup170;
      store170(next);
    }
  };
  const remember170 = () => {
    const q = normalize79(t.value),
      mode = m.value;
    if (!q || mode === 'research' || question(q) && !option377(pair377(q))) return;
    const pair = mode === 'gene' ? scoped170(q) : mode === 'diseases' ? tagged313(q) : null;
    const known = exactDisease(q) || /^GSE$/i.test(q) || identifiers79(q).length || cached(q)?.some(x => norm(x.label) === norm(q) || x.meta.toUpperCase() === 'GENE · ' + key71(q)) || pair && (!pair.gene || geneHit(cached(pair.gene), pair.gene));
    if (known || mode === 'gene' && (Array.isArray(home390(q)) || list170(q) || option377(pair377(q)))) store170({
      ...history.state,
      lookup170: {
        q,
        mode
      }
    });
  };
  const open170 = url => {
    remember170();
    location.href = url;
  };
  const saved = history.state?.lookup170;
  if (saved && typeof saved.q === 'string' && ['gene', 'datasets', 'diseases'].includes(saved.mode)) {
    m.value = saved.mode;
    t.value = saved.q;
    hint42();
  }
  form.addEventListener('input', forget170);
  list.addEventListener('click', ev => {
    if (ev.target.closest('a')) remember170();
  });
  const questionText = q => /[?？]$/.test(q) || /^(how|why|which|where|what|does|is|show me)\s/i.test(q) || /哪些|表达|比较|区别|是否|相关|如何|怎样|为什么|上调|下调/.test(q);
  const question = q => {
    if (exactDisease(q) || !questionText(q)) return false;
    // "相关" occurs in official Chinese disease names as well as questions.
    if (!q.includes('相关')) return true;
    const scoped = scoped170(q);
    return !scoped?.d.disease?.includes('相关') || !!scoped.gene && !geneHit(cached(scoped.gene), scoped.gene);
  };
  function display(rows) {
    list.innerHTML = rows.slice(0, 8).map((x, i) => '<a id="hit69-' + i + '" role="option" aria-selected="false" tabindex="-1" href="' + e(x.url) + '"><span>' + e(x.label) + '</span><b>' + e(x.meta) + '</b></a>').join('');
    active = -1;
    list.hidden = !rows.length;
    t.setAttribute('aria-expanded', String(!list.hidden));
    t.removeAttribute('aria-activedescendant');
  }
  // A single shared identifier or a short list, optionally followed or
  // preceded by one complete disease/tissue selection. Ignore arbitrary prose.
  function home390(value) {
    if (value.length > 120 || exactDisease(value)) return;
    const clean = value.trim().replace(/\s+/g, ' ');
    const upper = key373(clean);
    if (!words390.some(word => upper.includes(word)) || question(clean)) return;
    function accepted(raw) {
      const request = resolve373(raw);
      if (!request || request.parts.length > 8) return;
      // A pair containing a whole family is still an underspecified research
      // question. Keep S377's handoff for those Chinese phrases.
      if (/[和与]/.test(raw) && request.parts.some(p => group373(p) && !group373(p).conflict390)) return;
      const pending = new Set();
      for (const part of request.parts) {
        if (group373(part)) continue;
        const gene = symbolList86(part);
        if (known377(gene)) continue;
        if (!/^[A-Z][A-Z0-9_.-]{1,47}$/.test(gene) || /^(?:IN|OR|AND|THE|PF[0-9]{3})$/.test(gene) || exactDisease(part) || identifiers79(part).length) return;
        pending.add(gene);
      }
      return {
        ...request,
        needs: [...pending]
      };
    }
    function make({
      group,
      parts,
      j,
      needs
    }, area) {
      const d = area?.d,
        dx = d?.disease_id,
        site = area?.site;
      const ids = site ? tags313[site][dx] : dx ? shared390.dx[dx] : all390;
      if (!ids?.length) return [site ? option313({
        d,
        site,
        gene: ''
      }, []) : diseaseOption(d)];
      if (needs.length) return {
        needs
      };
      const rows = group.conflict390 ? conflictRows390(group, ids) : options373(group, parts[j]);
      const mapped = parts.map(s => group373(s) ? s : symbolList86(s));
      return rows.flatMap(row => {
        const list = mapped.slice();
        const missing = group.conflict390 && !status390(row.label, ids).measured;
        const target = new URL(row.url, location.origin).searchParams.get('gene');
        if (!missing) list.splice(j, 1, ...target.split(','));
        if (list.length > 8) return [];
        const gene = list.join(',');
        // Keep unresolved choices in the Gene selector and never issue an
        // expression query for a substitute gene or for an empty project set.
        const focus86 = !resolve373(gene) && list.length > 1 ? list[0] : '';
        const label = [row.label, d?.ab, site].filter(Boolean).join(' · ');
        const url = ur('/gene', {
          gene,
          dx: dx || '',
          site320: site || '',
          ids: site ? ids.join(',') : '',
          focus86
        });
        return [{
          label,
          meta: row.meta,
          url
        }];
      });
    }
    if (group373(clean)) return options373(group373(clean), clean);
    for (let i = 1; i < clean.length; i++) {
      const l = clean[i - 1],
        r = clean[i];
      if (l === ' ' || !(r === ' ' || /[\u3400-\u9fff]/.test(l) !== /[\u3400-\u9fff]/.test(r))) continue;
      const a = clean.slice(0, i).trim(),
        b = clean.slice(i).trim();
      for (const [prefix, part, rest] of [[true, a, b], [false, b, a]]) {
        const request = accepted(part);
        if (!request) continue;
        const text = (prefix ? rest.replace(/^(?:在|in\s+)/i, '') : rest.replace(/的$/, '')).trim();
        if (!text) continue;
        const disease = exactDisease(text);
        if (disease && geneHit(cached(text), text)) continue;
        const area = disease ? {
          d: disease
        } : tagged313(text);
        if (area?.d && !area.gene) return make(request, area);
      }
    }
    const direct = accepted(clean);
    if (direct) return make(direct);
  }
  const words390 = [...groups373.keys()];
  function display390(rows, q, submit) {
    if (!rows.needs) return display(rows);
    const turn = seq;
    const current = () => turn === seq && document.activeElement === t && m.value === 'gene' && normalize79(t.value) === q;
    async function finish() {
      for (const gene of rows.needs) {
        if (!current()) return;
        if (!known377(gene)) await lookup(gene).catch(() => null);
        if (!current()) return;
        if (!known377(gene)) return display([ask377(q)]);
      }
      const result = home390(q);
      if (current()) display(Array.isArray(result) ? result : [ask377(q)]);
    }
    if (submit) return finish();
    timer = setTimeout(finish, 150);
  }
  function suggest() {
    close();
    const q = normalize79(t.value),
      mode = m.value;
    if (!q || composing || mode === 'research') return;
    if (mode !== 'diseases' && identifiers79(q).length > 1) {
      display([{
        label: 'View matching studies',
        meta: 'Dataset browser',
        url: ur('/datasets', {
          q
        })
      }]);
      return;
    }
    if (mode === 'diseases') {
      const scope = tagged313(q);
      if (scope && !scope.gene) return display([option313(scope)]);
    }
    const choice390 = mode === 'gene' && home390(q);
    if (choice390) return display390(choice390, q, false);
    const duo377 = mode === 'gene' && pair377(q);
    if (duo377) return suggest377(duo377, q);
    if (mode === 'gene' && mixed377(q)) return display([ask377(q)]);
    const knownList = mode === 'gene' && list170(q);
    if (knownList) return display([knownList]);
    if (/[,;，；]/.test(q)) return;
    if (mode === 'gene' && question(q)) {
      display([{
        label: 'Ask HiMOAgent',
        url: '/research#q=' + enc(q),
        meta: 'Question'
      }]);
      return;
    }
    const diseases = mode === 'datasets' ? [] : dxHits(q),
      dxRows = diseases.map(diseaseOption);
    const scoped = mode === 'gene' && !exactDisease(q) && scoped170(q);
    const show = data => {
      if (scoped) {
        const row = pairOption(scoped, data);
        return display(row ? [row] : []);
      }
      if (mode === 'datasets') return display(data.filter(x => /^\/(?:study|datasets|assay)\?/.test(x.url)));
      const exact = diseases.some(d => keyOf(d, q));
      display(exact ? [...dxRows, ...data] : [...data, ...dxRows]);
    };
    if (scoped?.site && !scoped.gene) return show([]);
    if (q.length < 2 || q.length > 55 && !scoped || mode === 'diseases') return display(dxRows);
    if (/^GSE$/i.test(q)) return display([{
      label: 'Browse GSE records',
      meta: 'Datasets',
      url: '/datasets?q=GSE&source=GEO'
    }]);
    const search = scoped ? scoped.gene : q;
    const rows = cached(search);
    if (rows || exactDisease(q) && mode === 'gene') return show(rows || []);
    display(dxRows);
    const s = seq;
    timer = setTimeout(async () => {
      try {
        const data = await lookup(search);
        if (s === seq && document.activeElement === t && active === -1) show(data);
      } catch {}
    }, 150);
  }
  t.addEventListener('compositionstart', () => {
    composing = true;
    close();
  });
  t.addEventListener('input', ev => {
    if (!ev.isComposing && !composing) suggest();
  });
  t.addEventListener('compositionend', () => {
    composing = false;
    if (document.activeElement === t) suggest();
  });
  t.onfocus = suggest;
  m.addEventListener('change', suggest);
  t.addEventListener('keydown', ev => {
    if (composing || ev.isComposing || ev.keyCode === 229) return;
    if (ev.key === 'Escape') return close();
    if (list.hidden) return;
    const a = Array.from(list.children);
    if (ev.key === 'Enter' && active >= 0) {
      ev.preventDefault();
      open170(a[active].href);
      return;
    }
    if (!['ArrowDown', 'ArrowUp'].includes(ev.key)) return;
    ev.preventDefault();
    active = active < 0 ? ev.key === 'ArrowDown' ? 0 : a.length - 1 : (active + (ev.key === 'ArrowDown' ? 1 : -1) + a.length) % a.length;
    a.forEach((item, i) => item.setAttribute('aria-selected', String(i === active)));
    t.setAttribute('aria-activedescendant', a[active].id);
    a[active].scrollIntoView({
      block: 'nearest'
    });
  });
  form.addEventListener('focusout', ev => {
    if (!form.contains(ev.relatedTarget)) close();
  });
  document.addEventListener('pointerdown', ev => {
    if (!form.contains(ev.target)) close();
  });
  form.onsubmit = async ev => {
    ev.preventDefault();
    if (composing) return;
    const v = normalize79(t.value),
      mode = m.value,
      s = ++seq;
    clearTimeout(timer);
    if (!v) {
      t.focus();
      return;
    }
    const choice390 = mode === 'gene' && home390(v);
    if (choice390) {
      t.focus();
      return display390(choice390, v, true);
    }
    const duo377 = mode === 'gene' && pair377(v);
    if (!duo377 && mode === 'gene' && mixed377(v)) {
      if (question(v)) return location.href = ask377(v).url;
      t.focus();
      display([ask377(v)]);
      return;
    }
    if (duo377) {
      const valid = () => s === seq && normalize79(t.value) === v && m.value === mode;
      const row = option377(duo377) || (await lookup377(duo377, valid).catch(() => null));
      if (!valid()) return;
      if (!row || row.empty) {
        t.focus();
        display([row || ask377(v)]);
        return;
      }
      return open170(row.url);
    }
    const d = exactDisease(v);
    if (mode === 'research' || mode === 'gene' && question(v)) return location.href = '/research#q=' + enc(v);
    if (mode !== 'diseases' && /^GSE$/i.test(v)) return open170('/datasets?q=GSE&source=GEO');
    if (mode !== 'datasets' && d) {
      const gene = mode === 'gene' && cached(v)?.find(x => x.meta === 'Gene' && norm(x.label) === norm(v));
      if (gene) {
        t.focus();
        display([diseaseOption(d), gene]);
        return;
      }
      return open170(ur('/datasets', {
        dx: d.disease_id
      }));
    }
    if (mode === 'diseases') {
      const scope = tagged313(v);
      if (scope && !scope.gene) return open170(option313(scope).url);
    }
    if (mode !== 'gene') return open170(ur('/' + mode, {
      q: v
    }));
    if (group373(v)) {
      t.focus();
      display(options373(group373(v), v));
      return;
    }
    const knownList = list170(v);
    if (knownList) return open170(knownList.url);
    if (resolve373(v)) {
      t.focus();
      display([ask377(v)]);
      return;
    }
    const studies = identifiers79(v);
    if (studies.length > 1) return open170(ur('/datasets', {
      q: v
    }));
    const scoped = scoped170(v);
    if (scoped?.site && !scoped.gene) return open170(pairOption(scoped, []).url);
    if ((v.length <= 55 || scoped) && !/[,;，；]/.test(v)) {
      const rows = await lookup(scoped ? scoped.gene : v).catch(() => []);
      if (s !== seq || normalize79(t.value) !== v || m.value !== mode) return;
      if (scoped) {
        const hit = pairOption(scoped, rows);
        if (scoped.site && (!geneHit(rows, scoped.gene) || !tags313[scoped.site][scoped.d.disease_id]?.length)) {
          t.focus();
          display([hit]);
          return;
        }
        if (hit) return open170(hit.url);
        return open170(ur('/gene', {
          gene: scoped.gene,
          dx: scoped.d.disease_id
        }));
      }
      const chosen = rows.find(x => norm(x.label) === norm(v) || x.meta.toUpperCase() === 'GENE · ' + key71(v)) || rows.find(x => x.meta === 'Program' && (/^[Pp][Ff]\d{3}$/.test(v) || v.length >= 4 && norm(x.label).includes(norm(v))));
      if (studies.length || /^\d{4,6}$/.test(v)) {
        const record = rows.find(t => /^\/(?:study|assay|datasets)\?/.test(t.url));
        if (record && (studies[0]?.startsWith('PMID:') || /^\d+$/.test(v) || /^HI\d{5}$/i.test(v) || /^((?:CELLxGENE|HCA)[-\s/]+)?[0-9a-f]{8}$/i.test(v) || record.url.startsWith('/datasets?'))) return open170(record.url);
        if (!chosen) return open170(ur('/datasets', {
          q: v
        }));
      }
      if (chosen) return open170(chosen.url);
    }
    const study = /^(GSE\d+|E-MTAB|GCST|PXD\d+|MSV\d+|ST00|MTBLS|HI\d{5})/i.test(v);
    open170(study ? ur('/datasets', {
      q: v
    }) : ur('/gene', {
      gene: symbolList86(v)
    }));
  };
}

// Match short disease abbreviations as codes, not substrings in every study title.
function fold68(value) {
  return String(value ?? '').trim().normalize('NFKD').replace(/[\u0300-\u036f]/g, '').toLowerCase().replace(/[’']/g, '');
}
function search68(term) {
  const q = fold68(term);
  const exact = cat.diseases.filter(d => d.n && d.ab && fold68(d.ab) === q).map(d => d.disease_id);
  return (codes, text) => !q || (exact.length ? exact.some(c => codes.includes(c)) : text.includes(q));
}
async function diseases30() {
  const studyMeta = (await get('/api/sc30?view=status')).rows;
  start30('Disease directory', '', '<div class="bar30"><label class="grow30">Disease<input type="search" id="term" placeholder="Search by name, abbreviation or MeSH ID"></label>' + sel('system', 'Organ system', opts(cat.systems.map((s, i) => [i, s]), 'All systems')) + b30('/diseases', 'Reset') + '</div><div id="list"></div>');
  const sys = $('select[name=system]'),
    term = $('#term');
  term.value = par.get('q') || '';
  sys.value = par.get('system') || '';
  function show() {
    const matches = search372(term.value, true);
    const next = ur('/diseases', {
      q: term.value.trim(),
      system: sys.value
    });
    if (next !== location.pathname + location.search) history.replaceState(null, '', next);
    $('#list').innerHTML = cat.systems.map((s, i) => {
      let ds = cat.diseases.filter(d => d.n && d.group === i && (!sys.value || sys.value == i) && matches([d.disease_id], fold68([d.label, d.disease, d.ab, d.mesh, 'MeSH ' + d.mesh, d.mh].join(' '))));
      return !ds.length ? '' : '<h2 class="dxheader">' + organ30(i) + a30('/datasets?system=' + i, s) + '</h2><div class="dxgrid">' + ds.map(d => {
        let a = cat.studies.filter(t => srow(t.id).codes.includes(d.disease_id)),
          n = a.reduce((v, s) => v + s.n, 0),
          samples = a.reduce((v, s) => v + studyMeta[s.id].samples, 0);
        const donor = a.filter(t => t.contrasts > 0).length;
        const quantity = (n, label) => fmt(n) + ' ' + label + (n === 1 ? '' : 's');
        const suffix = d.ab && fold68(d.ab) !== fold68(d.label) ? ' (' + d.ab + ')' : '';
        const link = (access, label) => a30(ur('/datasets', {
          dx: d.disease_id,
          access
        }), label);
        const mesh = d.mesh ? '<a title="' + e(d.mh) + '" href="https://meshb.nlm.nih.gov/record/ui?ui=' + enc(d.mesh) + '">MeSH ' + e(d.mesh) + '</a>' : mesh30(d);
        return '<article class="dx68"><h3>' + link('', d.label + suffix) + '</h3><div class="dxrefs68">' + mesh + (["01.01", "01.02", "01.03", "01.04", "01.05", "01.06", "01.07", "01.08", "01.11", "02.01", "02.02", "02.04", "02.06", "03.01", "03.02", "03.05", "04.01", "06.01", "06.02", "06.06", "07.01", "07.02", "07.04", "07.05", "08.01", "08.04", "08.09", "09.01"].includes(d.disease_id) ? a30(ur('/program-compare', {
          a: d.disease_id
        }), 'Compare programs') : '') + (a.length ? a30(ur('/gene', {
          dx: d.disease_id
        }), 'Gene expression') : '') + (donor ? link('donor', 'Donor contrasts (' + quantity(donor, 'project') + ')') : '') + '</div><p>' + link('', quantity(d.n, 'record')) + (a.length ? ' · ' + link('sc', quantity(a.length, 'atlas project')) : '') + (n ? ' · ' + fmt(n) + ' profiles' : '') + (samples ? ' · ' + quantity(samples, 'sample code') : '') + '</p><div>' + chips30(d) + '</div></article>';
      }).join('') + '</div>';
    }).join('') || '<p>No diseases match.</p>';
  }
  term.oninput = ev => {
    if (!ev.isComposing) show();
  };
  term.oncompositionend = sys.onchange = show;
  show();
}
// Resolve identifier lists before the ordinary title, disease and tissue search.
function normalize79(text) {
  return text.trim().replace(/[！-～]/g, ch => String.fromCharCode(ch.charCodeAt(0) - 0xfee0)).replace(/　/g, ' ').replace(/(^|[^a-z0-9])(GSE|GCST|PXD|PRJNA|PRJEB|PRJCA|OMIX|CRA|MTBLS|ST(?=\s*[-:]?\s*\d{6}(?!\d)))\s*[-‐‑–:]?\s*(\d+)(?![a-z0-9])/ig, (_, pre, p, n) => pre + p.toUpperCase() + n).replace(/(^|[^a-z0-9])E[\s‐‑–-]+(MTAB|MEXP|GEOD|GEAD)[\s‐‑–-]+(\d+)(?![a-z0-9])/ig, (_, pre, p, n) => pre + 'E-' + p.toUpperCase() + '-' + n).replace(/(^|[^a-z0-9])(?:PMID|PubMed(?:\s+ID)?|(?:https?:\/\/)?pubmed\.ncbi\.nlm\.nih\.gov\/)\s*[:#=]?\s*([0-9]{1,9})(?![a-z0-9])\/?/ig, (_, pre, n) => pre + 'PMID ' + n);
}
function identifiers79(text) {
  const q = normalize79(text);
  const tokens = q.replace(/PMID (\d+)/ig, 'PMID:$1').replace(/(?:CELLxGENE|HCA)[-\s/]+([A-F0-9]{8})(?![A-F0-9-])/ig, '$1').split(/[\s,;、]+/).filter(Boolean);
  if (!tokens.length || !tokens.every(v => /^(?:(?:PMID:)?\d{7,8}|PMID:\d{1,9}|(?:GSE|GCST|PXD|PRJNA|PRJEB|PRJCA|OMIX|CRA|MTBLS|ST|HI|S-BIAD|E-(?:GEAD|MTAB|MEXP|GEOD)-)\d+|[0-9a-f]{8}(?:(?:-[0-9a-f]{4}){3}-[0-9a-f]{12})?)$/i.test(v))) return [];
  return tokens.map(v => v.toUpperCase());
}
function identifierFilter79(rows) {
  const bycode = new Map(),
    pmids = new Map();
  function remember(index, key, row) {
    if (!index.has(key)) index.set(key, []);
    index.get(key).push(row);
  }
  for (const row of rows) {
    const code = row.project.split('/').at(-1).toUpperCase();
    remember(bycode, code, row);
    if (code.length === 36) remember(bycode, code.slice(0, 8), row);
    remember(bycode, 'HI' + String(row.idx + 1).padStart(5, '0'), row);
    for (const pmid of row.pmid) remember(pmids, pmid, row);
  }
  return raw => {
    const q = normalize79(raw),
      codes = identifiers79(q);
    const fallback = search372(q);
    if (!codes.length) {
      const exact = bycode.get(q.toUpperCase()) || /^\d{4,6}$/.test(q) && bycode.get('GSE' + q);
      return exact ? r => exact.includes(r) : r => fallback(r.codes, r.text);
    }
    const hit = new Set();
    for (const id of codes) {
      const exact = bycode.get(id) || pmids.get(id.replace(/^PMID:/, ''));
      if (!exact && codes.length === 1 && !/^PMID:|^\d{7,8}$/.test(id)) return r => fallback(r.codes, r.text);
      if (exact) for (const row of exact) hit.add(row);
    }
    return r => hit.has(r);
  };
}

// These keys are the full identifier of a public matrix, not the position of an assay in the list.
const sources271 = {
  "841": {
    "study": "GSE11307",
    "entries": [{
      "key": "m841_b96717659456",
      "kind": "qpcr",
      "gpl": "GPL6803",
      "note": "TaqMan RT-qPCR on a microfluidic card. The source reports normalization to 18S Ct."
    }]
  },
  "905": {
    "study": "GSE132006",
    "entries": [{
      "key": "m905_1db8e8746c90",
      "kind": "ncounter",
      "gpl": "GPL19965",
      "note": "PanCancer Immune Profiling Panel. The same assay was used for whole blood and PBMCs."
    }]
  },
  "953": {
    "study": "GSE144813",
    "entries": [{
      "key": "m953_41b2c020ea4b",
      "kind": "ncounter",
      "gpl": "GPL28122",
      "note": "Expression quantified with the nCounter Digital Analyzer."
    }]
  },
  "988": {
    "study": "GSE158326",
    "entries": [{
      "key": "m988_ff34fce20f96",
      "kind": "ncounter",
      "gpl": "GPL18649",
      "note": "nCounter assay with nSolver processing."
    }]
  },
  "1021": {
    "study": "GSE176510",
    "entries": [{
      "key": "m1021_afcb82c88f1b",
      "kind": "ncounter",
      "gpl": "GPL28577",
      "note": "Human Immunology Panel read on the nCounter Digital Analyzer."
    }]
  },
  "1057": {
    "study": "GSE200306",
    "entries": [{
      "key": "m1057_462d0abd6026",
      "kind": "ncounter",
      "gpl": "GPL21847",
      "note": "Direct transcript counts using the nCounter Digital Analyzer."
    }]
  },
  "1071": {
    "study": "GSE208220",
    "entries": [{
      "key": "m1071_04250eacb2e5",
      "kind": "ncounter",
      "gpl": "GPL21847",
      "note": "Human Immunology v2 CodeSet. Both the scan and processing protocols identify nCounter."
    }]
  },
  "1081": {
    "study": "GSE214820",
    "entries": [{
      "key": "m1081_aef225f2c4cf",
      "kind": "ncounter",
      "gpl": "GPL31258",
      "note": "Human Fibrosis v2.0 Panel."
    }]
  },
  "1096": {
    "study": "GSE229605",
    "entries": [{
      "key": "m1096_66f125fdac39",
      "kind": "ncounter",
      "gpl": "GPL33340",
      "note": "Custom NanoString panel. The GEO platform title explicitly identifies nCounter."
    }]
  },
  "1124": {
    "study": "GSE261305",
    "entries": [{
      "key": "m1124_2b72d79365e0",
      "kind": "ncounter",
      "gpl": "GPL25507",
      "note": "NanoString immune profiling panel processed with nSolver."
    }]
  },
  "1133": {
    "study": "GSE270312",
    "entries": [{
      "key": "m1133_8105a719a198",
      "kind": "ncounter",
      "gpl": "GPL34626",
      "note": "Measurement on the nCounter Digital Analyzer."
    }]
  },
  "1147": {
    "study": "GSE280220",
    "entries": [{
      "key": "m1147_3854ea540973",
      "kind": "ncounter",
      "gpl": "GPL19963",
      "note": "Human Immunology v2 panel with custom probes. The deposited values are log2 transformed."
    }]
  },
  "1151": {
    "study": "GSE287880",
    "entries": [{
      "key": "m1151_955e6f0a5519",
      "kind": "ncounter",
      "gpl": "GPL35323",
      "note": "nCounter v3.0a miRNA assay."
    }]
  },
  "1155": {
    "study": "GSE294059",
    "entries": [{
      "key": "m1155_b01ba4d96fcb",
      "kind": "rnaseq",
      "gpl": "GPL24676",
      "note": "Illumina NovaSeq 6000. The source provides gene counts. Expression plots use log2(CPM + 1)."
    }]
  },
  "1158": {
    "study": "GSE298999",
    "entries": [{
      "key": "m1158_f6d72c765a18",
      "kind": "ncounter",
      "gpl": "GPL34817",
      "note": "nCounter XT autoimmune profiling panel. The matrix retains the deposited normalized scale."
    }]
  },
  "1162": {
    "study": "GSE307405",
    "entries": [{
      "key": "m1162_88fd1d6ef2d8",
      "kind": "ncounter",
      "gpl": "GPL36225",
      "note": "Targeted gene expression measured on the nCounter platform."
    }]
  },
  "1167": {
    "study": "GSE313751",
    "entries": [{
      "key": "m1167_fc427af55794",
      "kind": "ncounter",
      "gpl": "GPL36421",
      "note": "Direct RNA hybridization with the nCounter system."
    }]
  },
  "1377": {
    "study": "GSE68306",
    "entries": [{
      "key": "m1377_ceeb1eb80bc4",
      "kind": "ncounter",
      "gpl": "GPL20111",
      "note": "miRNA assay using the nCounter system v1."
    }]
  },
  "1451": {
    "study": "GSE81279",
    "entries": [{
      "key": "m1451_d35f4c715264",
      "kind": "ncounter",
      "gpl": "GPL21847",
      "note": "Human Immunology Kit v2. This matrix contains transcript measurements, separate from the microbiome data."
    }]
  },
  "1464": {
    "study": "GSE85307",
    "entries": [{
      "key": "m1464_c35812cef2af",
      "kind": "qpcr",
      "gpl": "GPL19162",
      "note": "TaqMan miRNA assays. The deposited normalized Ct values have not been converted to expression fold changes."
    }, {
      "key": "m1464_05af3718bd7c",
      "kind": "chip",
      "gpl": "GPL6244",
      "note": "Affymetrix GeneChip. CEL files were processed with RMA on a log2 scale."
    }]
  }
};
const tools271 = {
  ncounter: 'NanoString nCounter',
  qpcr: 'TaqMan RT-qPCR',
  rnaseq: 'RNA-seq',
  chip: 'Affymetrix microarray'
};
function verified271(t) {
  const row = sources271[t.idx];
  return row && t.assay === 'Microarray' && t.project === 'GEO/' + row.study ? row.entries : null;
}
function assay271(t) {
  const refs = verified271(t);
  return refs ? refs.map(x => tools271[x.kind]).join(' + ') : t.assay;
}
function keywords271(t) {
  const refs = verified271(t);
  if (!refs) return '';
  return refs.map(x => [tools271[x.kind], x.gpl, {
    ncounter: 'Nano String',
    qpcr: 'rtqpcr rt-pcr real-time PCR',
    rnaseq: 'rnaseq RNA seq NovaSeq 6000'
  }[x.kind] || ''].join(' ')).join(' ');
}
function export271(t) {
  const refs = verified271(t) || [],
    combine = f => refs.map(f).join(' | ');
  return {
    matrix_technology: combine(x => tools271[x.kind]),
    technology_matrix: combine(x => x.key),
    technology_GPL: combine(x => x.gpl),
    technology_source: combine(x => 'https://www.ncbi.nlm.nih.gov/geo/query/acc.cgi?acc=' + x.gpl),
    matrix_link: combine(x => ur('/assay', {
      idx: t.idx,
      key: x.key
    }))
  };
}
function setup271(f) {
  const card = document.createElement('div');
  card.setAttribute('data-tech271', '');
  card.style.cssText = 'grid-column:1 / -1;min-width:0';
  card.innerHTML = sel('technology', 'Verified technology', opts(['ncounter', 'qpcr', 'rnaseq'].map(k => [k, tools271[k]]), 'All Microarray records'));
  f.append(card);
  const menu = f.elements.technology,
    p = par.get('technology') || '';
  menu.style.maxWidth = '100%';
  if (p && !par.get('assay')) f.elements.assay.value = 'Microarray';
  if (p && ![...menu.options].some(o => o.value === p)) menu.add(new Option('Unknown technology', p));
  menu.value = p;
  return () => {
    const on = f.elements.assay.value === 'Microarray';
    card.hidden = menu.disabled = !on;
    if (!on) menu.value = '';
  };
}
function dataset30() {
  const test79 = identifierFilter79(cat.rows);
  const single = cat.studies,
    dxopt = cat.diseases.filter(d => d.n).map(d => [d.disease_id, d.label]),
    d = dx[par.get('dx')];
  start30(d ? d.label : 'Dataset browser', '<div id="studyContext68"></div>', '<form id="f" class="filters30"><label class="wide">Search<input name="q" placeholder="Accession, disease, tissue, platform or PMID" type="search"></label>' + sel('system', 'System', opts(cat.systems.map((s, i) => [i, s]), 'All systems')) + sel('dx', 'Disease', opts(dxopt, 'All diseases')) + sel('assay', 'Assay', opts(cat.assays, 'All assays')) + sel('access', 'Available data', opts([['sc', 'All atlas projects'], ['cell', 'Single-cell RNA'], ['nucleus', 'Single-nucleus RNA'], ['spatial', 'Spatial workspace'], ['matrix', 'Molecular matrices'], ['results', 'Molecular tables'], ['clinical', 'Clinical groups'], ['healthy', 'Healthy group documented'], ['verified', 'Healthy vs disease · donor tests'], ['grouped', 'Atlas projects with multiple groups'], ['arms44', 'Molecular matrices with group comparisons'], ['trajectory', 'Prespecified trajectories'], ['order', 'Selectable pseudotime'], ['donor', 'Donor contrasts'], ['abundance', 'Donor abundance tests']], 'All records')) + sel('cell', 'Atlas cell type', opts(Object.keys(cat.lineages).sort(), 'All cell types')) + sel('tissue', 'Tissue', opts(unq(single.flatMap(t => t.tissue)), 'All atlas tissues')) + sel('arm', 'Study group', opts([['clinical42', 'Clinical metadata'], ['healthy42', 'Healthy group documented'], ['verified42', 'Healthy vs disease · donor tests'], ...unq(single.flatMap(t => t.arm)).map(v => [v, 'Source arm · ' + v])], 'All annotated groups')) + sel('design', 'Treatment & follow-up', opts([['Pre', 'Profile labels · pre'], ['Post', 'Profile labels · post'], ['treatment', 'Deposit · treatment'], ['time_or_followup', 'Deposit · follow-up'], ['response', 'Deposit · response'], ['drug_named', 'Deposit · named drug']], 'All designs')) + sel('species', 'Source species', opts([['human', 'Human record'], ['mixed', 'Mixed metadata'], ['unknown', 'Not reported']], 'All source records')) + sel('source', 'Data source', opts(unq(cat.rows.map(r => r.project.split('/')[0])), 'All sources')) + '</form>' + '<div class="bar30"><strong id="count" aria-live="polite"></strong><a class="b30" href="/v42/coverage.tsv">Group coverage TSV</a><select id="size" aria-label="Rows per page" style="width:85px">' + opts([10, 25, 50, 100]) + '</select><a class="b30" href="/datasets">Reset</a><button id="export">Export TSV</button><button id="compare" class="end30 primary" disabled>Compare</button><button id="clear">Clear selection</button></div><div id="picks68"></div><section id="list"></section><div class="spread" style="margin-top:14px"><span id="range"></span><div id="pages"></div></div>');
  const f = $('#f'),
    selected = new Set();
  let page = 0,
    sort = 'rank',
    direction = 1,
    rows = [],
    size = 10;
  val30(f);
  // Save table settings in the existing navigation entry. Never put the
  // selection into a copied URL, a new tab, or persistent app storage.
  const saved314 = history.state?.catalog314;
  const sorts314 = ['rank', 'number', 'name', 'assay', 'disease', 'donors', 'n', 'gsm', 'platform', 'pmid'];
  function known314(id) {
    const r = Number.isInteger(id) && cat.byId[id];
    return r && (r.sc != null || r.tables.length || products31[r.idx]);
  }
  const valid314 = saved314 && [10, 25, 50, 100].includes(saved314.size) && sorts314.includes(saved314.sort) && [1, -1].includes(saved314.direction) && Number.isSafeInteger(saved314.page) && saved314.page >= 0 && saved314.length === cat.rows.length && Array.isArray(saved314.ids) && saved314.ids.length <= 12 && saved314.ids.every(x => Array.isArray(x) && known314(x[0]) && cat.byId[x[0]].project === x[1]);
  if (valid314) {
    size = saved314.size;
    page = saved314.page;
    direction = saved314.direction;
    sort = saved314.sort;
    $('#size').value = String(size);
    for (const [id] of saved314.ids) selected.add(id);
  }
  function remember314(anchor = null) {
    const x = {
      size,
      page,
      direction,
      sort,
      ids: [...selected].map(id => [id, cat.byId[id].project]),
      length: cat.rows.length,
      anchor
    };
    try {
      history.replaceState({
        ...history.state,
        catalog314: x
      }, '');
    } catch {}
  }
  const box314 = $('#list');
  box314.addEventListener('click', ev => {
    const link = ev.target.closest('tbody a');
    if (!link || link.origin !== location.origin || link.target === '_blank' || ev.button || ev.metaKey || ev.ctrlKey || ev.shiftKey || ev.altKey) return;
    const tr = link.closest('tr');
    const at = Array.from(tr.querySelectorAll('a')).indexOf(link);
    remember314({
      id: +tr.querySelector('[data-id]').dataset.id,
      at,
      left: box314.querySelector('.scroll30').scrollLeft,
      y: Math.round(link.getBoundingClientRect().top)
    });
  });
  function resume314() {
    if (!valid314 || !saved314.anchor) return;
    const {
      id,
      at,
      left,
      y
    } = saved314.anchor;
    if (!Number.isInteger(id) || !Number.isInteger(at) || !Number.isFinite(left) || !Number.isFinite(y)) return;
    const tr = box314.querySelector('[data-id="' + id + '"]')?.closest('tr');
    const link = tr?.querySelectorAll('a')[at];
    if (!link || link.origin !== location.origin) return;
    const scroll = box314.querySelector('.scroll30');
    const restore = () => {
      if (!link.isConnected || document.activeElement !== document.body && document.activeElement !== link) return;
      scroll.scrollLeft = left;
      link.focus({
        preventScroll: true
      });
      const r = link.getBoundingClientRect();
      const target = Math.max(82, Math.min(y, innerHeight - 56));
      window.scrollBy({
        top: r.top - target,
        behavior: 'instant'
      });
      if (r.left < 0 || r.right > innerWidth) link.scrollIntoView({
        block: 'nearest',
        inline: 'nearest',
        behavior: 'instant'
      });
    };
    requestAnimationFrame(restore);
  }
  const more = el('details', '<summary>More filters</summary><div class="secondary68"></div>', 'more68');
  for (const k of ['arm', 'design', 'species', 'source']) more.lastElementChild.append(f.elements[k].parentElement);
  f.append(more);
  const sync271 = setup271(f);
  more.open = all('select', more).some(x => x.value);
  function context68() {
    sync271();
    const sys = f.elements.system.value,
      picker = f.elements.dx;
    for (const o of picker.options) o.hidden = o.disabled = !!(sys && o.value && dx[o.value]?.group != sys);
    if (picker.selectedOptions[0]?.disabled) picker.value = '';
    const disease = dx[picker.value],
      header = disease?.label || 'Dataset browser';
    text30('.band30 h1', header);
    document.title = header + ' | HiMOHub';
    $('#studyContext68').innerHTML = disease ? mesh30(disease) : '';
    const n = all('select', more).filter(x => x.value).length;
    more.firstElementChild.textContent = 'More filters' + (n ? ' (' + n + ')' : '');
    const next = ur('/datasets', Object.fromEntries(new FormData(f)));
    if (next !== location.pathname + location.search) history.replaceState(null, '', next);
  }
  for (let t of cat.rows) {
    t.info = single[t.sc];
    t.title = t.title || t.project;
    t.name = shortid(t.project);
    t.rank = t.sc != null ? 1 : products31[t.idx]?.sp ? 2 : products31[t.idx] || t.tables.length ? 3 : 4;
    t.n = t.info?.n || 0;
    t.donors = t.info?.donors || 0;
    t.disease = dnames(t);
    t.number = 'HI' + String(t.idx + 1).padStart(5, '0');
    t.deposit = deposits30[t.assay]?.[t.project];
    t.assayLabel271 = assay271(t);
    t.text = fold68([t.name, keywords271(t), t.deposit?.[0] || '', t.number, t.title, t.project, t.assay, t.disease, ...t.codes.map(c => dx[c]?.disease + ' ' + dx[c]?.ab), ...t.pmid, ...t.platform, ...(t.info?.tissue || []), ...(t.info?.clinical42?.terms || [])].join(' '));
  }
  function draw() {
    const p = Object.fromEntries(new FormData(f));
    const matches = test79(p.q);
    rows = cat.rows.filter(t => {
      const a = t.info;
      if (p.technology && !verified271(t)?.some(x => x.kind === p.technology && x.kind !== "chip")) return false;
      if (!matches(t) || p.system && !t.codes.some(c => dx[c]?.group == p.system) || p.dx && !t.codes.includes(p.dx) || p.assay && p.assay !== t.assay || p.source && t.project.split('/')[0] !== p.source) return false;
      if (p.cell && !a?.lineage.includes(p.cell) || p.arm && !(p.arm === 'clinical42' ? a?.clinical42?.clinical : p.arm === 'healthy42' ? a?.clinical42?.healthy : p.arm === 'verified42' ? a?.clinical42?.verified : a?.arm.includes(p.arm)) || p.tissue && !a?.tissue.includes(p.tissue) || p.design && !(t.design.includes(p.design) || a?.treatment.includes(p.design))) return false;
      if (p.species && p.species !== (!t.species ? 'unknown' : /^(Homo sapiens)$/.test(t.species) ? 'human' : 'mixed')) return false;
      return !p.access || {
        sc: !!a,
        arms44: !!t.contrast44,
        cell: a?.modality.includes('cell'),
        nucleus: a?.modality.includes('nucleus'),
        clinical: a?.clinical42?.clinical,
        healthy: !!a?.clinical42?.healthy,
        verified: !!a?.clinical42?.verified,
        trajectory: !!a?.fixed44,
        order: !!a?.paths44,
        grouped: a?.clinical42?.multiple,
        donor: a?.contrasts > 0,
        abundance: a?.clinical42?.abundance,
        results: t.tables.length > 0,
        matrix: products31[t.idx]?.mx || products31[t.idx]?.bk,
        spatial: products31[t.idx]?.sp
      }[p.access];
    });
    const order271 = sort === 'assay' ? 'assayLabel271' : sort;
    rows.sort((a, b) => direction * (typeof a[sort] === 'number' ? a[sort] - b[sort] : String(a[order271] || '').localeCompare(String(b[order271] || ''))) || a.idx - b.idx);
    text30('#count', fmt(rows.length) + ' of ' + fmt(cat.rows.length) + ' records');
    page = Math.min(page, Math.max(0, Math.ceil(rows.length / size) - 1));
    let start = page * size,
      seen = rows.slice(start, start + size);
    const heads = {
      number: 'ID',
      name: 'Dataset',
      assay: 'Assay',
      disease: 'Disease',
      donors: 'Donor codes',
      n: 'Profiles',
      gsm: 'GSMs',
      platform: 'Platform',
      pmid: 'PMID'
    };
    $('#list').innerHTML = !rows.length ? '<p>No matching datasets. <a href="/datasets">Reset filters</a></p>' : '<div class="scroll30"><table class="grid30"><thead><tr><th></th>' + Object.entries(heads).map(([k, v]) => '<th><button data-sort="' + k + '">' + v + (sort === k ? direction < 0 ? ' ↓' : ' ↑' : ' ↕') + '</button></th>').join('') + '<th>Data</th></tr></thead><tbody>' + seen.map(r => {
      let a = r.info,
        s = products31[r.idx]?.sp,
        u = s ? ur('/spatial', {
          project: r.project
        }) : projectURL(r),
        assay = a ? a.modality.map(x => x === 'cell' ? 'scRNA' : 'snRNA').join(' + ') : r.assayLabel271;
      return '<tr><td><input aria-label="Select ' + e(r.name) + '" type="checkbox" data-id="' + r.idx + '" ' + (selected.has(r.idx) ? 'checked' : '') + (a || r.tables.length || s || products31[r.idx] ? '' : ' disabled') + '></td><td>' + a30(u, r.number) + '</td><td class="small30" title="' + e(r.title) + '">' + a30(u, r.name, 'acc30') + (a ? '<br>' + e(a.tissue.slice(0, 2).join(', ')) : '') + '</td><td>' + e(assay) + (verified271(r) ? '<br><small>Microarray registry</small>' : '') + '</td><td>' + e(r.disease) + '</td><td>' + fmt(a?.donors || null) + '</td><td>' + fmt(a?.n) + '</td><td>' + fmt(r.gsm) + '</td><td class="small30">' + (e(r.platform.join(', ')) || '—') + '</td><td>' + (pmids(r) || '—') + '</td><td>' + a30(u, a ? 'Explore' : s ? 'Map' : products31[r.idx] ? 'Analyze' : r.tables.length ? r.tables.length + ' tables' : r.deposit?.[0] || 'Record') + (a ? '<br>' + a30(studyURL(a.id, {
        tab: 'composition'
      }), a.clinical42.multiple ? 'Groups' : 'Composition') + (a.contrasts || a.clinical42.multiple ? '<br>' + a30(studyURL(a.id, {
        tab: 'genes'
      }), 'Compare groups') : '') : r.contrast44 ? '<br>' + a30(openContrast44(r), 'Compare groups') : '') + '</td></tr>';
    }).join('') + '</tbody></table></div>';
    $('#pages').innerHTML = pager30(rows.length, page, size);
    text30('#range', rows.length ? start + 1 + '–' + Math.min(start + size, rows.length) + ' · ' + new Set(rows.map(t => t.project)).size + ' distinct projects' : '');
    for (let u of all('[data-page]')) u.onclick = () => {
      page = +u.dataset.page;
      draw();
      $('#list').scrollIntoView({
        block: 'start'
      });
    };
    for (let u of all('[data-sort]')) u.onclick = () => {
      direction = sort === u.dataset.sort ? -direction : ['donors', 'n', 'gsm'].includes(u.dataset.sort) ? -1 : 1;
      sort = u.dataset.sort;
      page = 0;
      draw();
    };
    for (let u of all('[data-id]')) u.onchange = () => {
      if (u.checked && selected.size >= 12) {
        u.checked = false;
        return;
      }
      u.checked ? selected.add(+u.dataset.id) : selected.delete(+u.dataset.id);
      count();
    };
    count();
  }
  function count() {
    const n = selected.size,
      picks = $('#picks68');
    text30('#compare', n ? 'Compare (' + n + ')' : 'Compare');
    $('#compare').disabled = n < 2;
    $('#clear').hidden = !n;
    $('#export').disabled = !rows.length;
    remember314();
    picks.innerHTML = [...selected].map(index => {
      const t = cat.byId[index],
        label = shortid(t.project) + ' · ' + t.assayLabel271;
      return '<button type="button" aria-label="Remove ' + e(label) + '" data-drop="' + index + '">' + e(label) + ' ×</button>';
    }).join('') + (n === 12 ? '<strong role="status">12 selected · limit reached</strong>' : '');
    for (const b of all('[data-drop]', picks)) b.onclick = () => {
      selected.delete(+b.dataset.drop);
      draw();
    };
  }
  $('#clear').onclick = () => {
    selected.clear();
    draw();
  };
  $('#size').onchange = ev => {
    size = +ev.target.value;
    page = 0;
    draw();
  };
  f.oninput = ev => {
    if (!ev.isComposing) {
      page = 0;
      context68();
      draw();
    }
  };
  f.oncompositionend = f.oninput;
  f.onsubmit = ev => ev.preventDefault();
  $('#export').onclick = () => saveRows('HiMOHub_datasets', rows.map(t => ({
    id: t.number,
    project: t.project,
    title: t.title,
    assay: t.assay,
    disease: t.disease,
    profiles: t.n || '',
    donor_codes: t.donors || '',
    grouping: t.info?.clinical42?.label,
    groups: t.info?.clinical42?.groups,
    clinical: t.info?.clinical42?.clinical,
    healthy_group: t.info?.clinical42?.healthy,
    healthy_donor_test: t.info?.clinical42?.verified,
    donor_contrasts: t.info?.contrasts,
    gsm: t.gsm,
    pmid: t.pmid,
    platform: t.platform,
    url: t.url,
    ...export271(t)
  })));
  $('#compare').onclick = () => location.href = ur('/compare', {
    rows: [...selected].join(',')
  });
  context68();
  draw();
  resume314();
}
const deposits30 = {};
