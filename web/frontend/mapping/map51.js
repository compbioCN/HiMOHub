'use strict';

const $ = id => document.getElementById(id),
  esc = s => String(s ?? '—').replace(/[&<>"']/g, k => '&#' + k.charCodeAt(0) + ';'),
  fmt = n => n == null ? '—' : Number(n).toLocaleString('en-US', {
    maximumFractionDigits: 4
  });
$('hamburger').onclick = () => $('hamburger').setAttribute('aria-expanded', $('links').classList.toggle('open'));
function matchTitle(status) {
  return {
    'Matched': 'Subtype match',
    'Ambiguous subtype': 'Cell type match',
    'Ambiguous class': 'Projection only',
    'Insufficient markers': 'Too few markers',
    'Low similarity': 'Below similarity threshold'
  }[status] || status;
}
let file,
  job,
  data,
  background,
  coords,
  selected = '',
  program = -1,
  tab = 'cells';
function message(s, bad = false) {
  $('message51').className = bad ? 'error' : '';
  $('message51').textContent = s;
}
function buttons() {
  $('file51').disabled = $('demo51').disabled = !!job;
  $('agree51').disabled = !!job || !file;
  $('run51').disabled = !!job || !file || !$('agree51').checked;
}
// Per-run controls, held only in this page. The disease panel compares a
// precomputed class average. Its scope is deliberately separate from the plot.
function start114() {
  return {
    only: false,
    search: '',
    status: '',
    offset: 0,
    disease: null
  };
}
let scope114 = start114();
function keep114(active) {
  for (const link of document.querySelectorAll('.demo51 a[href^="/study?"], .switch51 a[href="/workspace"]')) {
    if (active) {
      link.target = '_blank';
      link.rel = 'noopener noreferrer';
    } else if (link.target === '_blank') {
      link.removeAttribute('target');
      link.removeAttribute('rel');
    }
  }
}
function result114(m) {
  keep114(true);
  const excluded = m.genes - m.uniqueGenes;
  if (excluded > 0) {
    const note = document.createElement('span');
    note.id = 'symbols114';
    note.textContent = fmt(m.uniqueGenes) + ' unique gene symbols · ' + fmt(excluded) + ' rows with repeated symbols excluded from matching and scoring';
    $('stats51').append(note);
  }
}
const references114 = {
  "Interferon response": ["PF004", 54, 14, 0],
  "Mitotic cell cycle": ["PF006", 48, 6, 0],
  "S100 inflammatory response": ["PF011", 52, 14, 0],
  "Vascular inflammatory response": ["PF068", 55, 9, 0],
  "Cellular stress response": ["PF021", 37, 4, 0],
  "Immediate early inflammatory response": ["PF001", 48, 9, 2],
  "OSM and HBEGF expression": ["PF075", 51, 6, 0],
  "CHI3L2-associated response": ["PF036", 47, 8, 0],
  "Cytotoxic lymphocyte activity": ["PF009", 51, 4, 2],
  "IL4I1 and IDO1 expression": ["PF085", 43, 8, 0],
  "Scavenger receptor expression": ["PF071", 48, 6, 0],
  "Lymphoid chemokine expression": ["PF045", 44, 9, 0],
  "Complement and matrix remodeling": ["PF014", 48, 7, 0],
  "GPNMB-associated lipid remodeling": ["PF070", 50, 5, 1],
  "Hyaluronan turnover": ["PF079", 43, 6, 0],
  "Epithelial stress response": ["PF007", 25, 4, 0],
  "IL1R2-associated myeloid response": ["PF016", 49, 4, 1],
  "PLVAP-associated vascular identity": ["PF084", 48, 6, 0],
  "PKHD1L1-associated vascular identity": ["PF039", 39, 3, 1],
  "VEGFA and AREG expression": ["PF081", 47, 3, 0],
  "BRIP1 and CENPK expression": ["PF065", 40, 2, 0],
  "FOLR2-associated macrophage identity": ["PF077", 51, 4, 0],
  "Chitinase and metalloproteinase expression": ["PF078", 45, 3, 0],
  "CHI3L1-associated matrix turnover": ["PF019", 35, 4, 0],
  "CXCL13 and IL21 expression": ["PF017", 37, 1, 0],
  "H2AC11-associated histone expression": ["PF040", 15, 2, 0],
  "MLPH and FER1L6 expression": ["PF055", 44, 0, 1],
  "Fibrillar collagen expression": ["PF074", 47, 4, 1],
  "UTY and LRRN3 expression": ["PF035", 23, 0, 0],
  "IGF1 and FGF10 expression": ["PF034", 27, 1, 1],
  "HLA-DQA2 and FIBCD1 expression": ["PF033", 37, 2, 1],
  "FYB1 and LTB expression": ["PF032", 31, 2, 1],
  "UTY and ZFY expression": ["PF010", 3, 0, 0],
  "Plasmacytoid dendritic cell identity": ["PF020", 42, 3, 3],
  "Motile cilia assembly": ["PF022", 8, 1, 0],
  "Intestinal epithelial secretion": ["PF002", 38, 1, 0],
  "Intestinal nutrient absorption": ["PF024", 31, 1, 0],
  "Enteroendocrine secretion": ["PF025", 37, 1, 1],
  "L1TD1 and CA2 expression": ["PF026", 34, 2, 0],
  "CPVL and NRG3 expression": ["PF023", 34, 1, 0],
  "DPEP2 and RADIL expression": ["PF072", 45, 0, 0],
  "SDR16C5 and PERP expression": ["PF069", 33, 2, 0],
  "HMGA2-AS1 and VEGFC expression": ["PF063", 7, 0, 0],
  "LINC00463 and SIM2 expression": ["PF066", 3, 0, 0],
  "CPAMD8 and CYP4F12 expression": ["PF057", 13, 0, 0],
  "Mural cell contractility": ["PF059", 10, 0, 0],
  "Perivascular matrix organization": ["PF060", 43, 3, 1],
  "EYA4 and MCOLN2 expression": ["PF061", 39, 0, 0],
  "FABP4-associated lipid handling": ["PF056", 22, 2, 0],
  "NXPH4 and HRK expression": ["PF054", 39, 0, 1],
  "TOX2 and SLCO4C1 expression": ["PF053", 43, 1, 0],
  "Lymphatic endothelial identity": ["PF048", 45, 2, 1],
  "SLC4A10 and IL23R expression": ["PF049", 41, 0, 2],
  "TMIGD2 and LRRN3 expression": ["PF050", 40, 1, 3],
  "Hair keratin expression": ["PF051", 29, 1, 0],
  "ABCA6 and ADTRP expression": ["PF052", 50, 1, 1],
  "CD1 antigen presentation": ["PF037", 34, 2, 1],
  "Glandular secretion": ["PF043", 33, 1, 1],
  "ITLN2 and ANKRD1 expression": ["PF042", 35, 1, 0],
  "IgG4 and IgE expression": ["PF038", 3, 0, 0],
  "LGR6 and KCNJ16 expression": ["PF046", 3, 0, 0],
  "CRH and SST neuropeptide expression": ["PF047", 3, 0, 0],
  "CST6 and PDLIM3 expression": ["PF044", 39, 3, 3],
  "CES1 and LAG3 expression": ["PF027", 36, 0, 2],
  "ADAM12 and IL23R expression": ["PF028", 44, 2, 2],
  "Epidermal cornification": ["PF029", 25, 1, 0],
  "RFLNB-associated epithelial identity": ["PF030", 35, 1, 2],
  "Tuft cell differentiation": ["PF031", 23, 1, 1],
  "H3C2-associated histone expression": ["PF076", 19, 2, 0],
  "HLA-DQA2 and DSP expression": ["PF073", 22, 0, 0],
  "AFF3 and SHISA3 expression": ["PF083", 34, 1, 0],
  "Heat shock response": ["PF080", 30, 2, 0],
  "Colonic epithelial identity": ["PF082", 41, 1, 1],
  "EEF1G and NME2 expression": ["PF008", 25, 0, 1],
  "USP9Y and UTY expression": ["PF005", 14, 0, 0],
  "Platelet granule expression": ["PF012", 39, 2, 1],
  "Immunoglobulin expression": ["PF003", 4, 1, 0]
};
function public114(name) {
  const rec = references114[name];
  if (!rec) return '<div id="public114">No public bulk comparison for this program.</div>';
  const [code, n, up, down] = rec;
  return '<div id="public114"><a href="/program-compare?program=' + encodeURIComponent(code) + '" target="_blank" rel="noopener noreferrer">Public bulk RNA &amp; microarray ↗</a> · ' + n + ' disease–tissue tests · ' + up + ' higher, ' + down + ' lower vs study references (BH q &lt; 0.05)</div>';
}
function save114(p, chosen) {
  const tsv = row => row.map(v => v == null ? '' : typeof v === 'number' ? v : String(v).replace(/[\t\r\n]/g, ' ').replace(/^(\s*[=+\-@])/, "'$1")).join('\t') + '\n';
  const header = ['cell_id', 'nearest_cell_type', 'match_level', 'placed', 'program', 'matched_genes', 'total_genes', 'score', 'status', 'units'];
  const rows = chosen.map(c => {
    const v = data.scores[c.row][program];
    const status = Number.isFinite(v) ? 'Scored' : !p.available ? 'Insufficient gene coverage' : 'No expression variation';
    return tsv([c.id, c.type, matchTitle(c.status), Number.isFinite(c.x) && Number.isFinite(c.y) ? 1 : 0, p.name, p.matched, p.total, v, status, 'Mean log1p counts per 10000']);
  });
  download(new Blob([tsv(header), ...rows], {
    type: 'text/tab-separated-values'
  }), 'selected_program.tsv');
}
function describe114(chosen, proj, max, side) {
  const p = data.programs[program];
  const scored = chosen.filter(c => Number.isFinite(data.scores[c.row][program]));
  const visible = proj.filter(c => Number.isFinite(c.value));
  const count = scored.length;
  const status = count ? fmt(count) + '/' + fmt(chosen.length) + ' selected cells scored · mean ' + fmt(scored.reduce((sum, c) => sum + data.scores[c.row][program], 0) / count) : !chosen.length ? 'No cells match this selection.' : !p.available ? 'Not scored · ' + p.matched + '/' + p.total + ' genes · requires ' + Math.ceil(.8 * p.total) + ' program genes and 100 unique genes overall.' : 'Not scored · no expression variation in selected cells.';
  const caption = visible.length ? max ? '0 <span class="scale51"></span> ' + fmt(max) + ' · mean log expression' : 'Zero expression in placed cells' : count ? 'No scored cells have coordinates.' : '';
  $('png51').disabled = !visible.length || !background;
  side.innerHTML = '<div id="program114" role="status"><b>' + esc(status) + '</b><div>' + caption + '</div></div>' + '<button type="button" id="filtered114"' + (chosen.length ? '' : ' disabled') + '>Selected cells TSV</button>' + public114(p.name) + table(['Program', 'Genes', 'Scored', 'Mean'], data.programs.map((t, i) => {
    let n = 0,
      sum = 0;
    for (const c of chosen) {
      const v = data.scores[c.row][i];
      if (Number.isFinite(v)) {
        n++;
        sum += v;
      }
    }
    return ['<button data-pg="' + i + '" aria-pressed="' + (i === program) + '">' + esc(t.name) + '</button>', fmt(t.matched) + ' / ' + fmt(t.total), fmt(n), n ? fmt(sum / n) : '—'];
  })) + '<p>Means include scored cells without coordinates. A dash indicates no score.</p>';
  $('filtered114').onclick = () => save114(p, chosen);
  for (const b of side.querySelectorAll('[data-pg]')) b.onclick = () => {
    const scroll = side.querySelector('.scroll51').scrollTop;
    program = +b.dataset.pg;
    $('pg51').value = program;
    draw();
    $('side51').querySelector('.scroll51').scrollTop = scroll;
    $('side51').querySelector('[data-pg="' + program + '"]').focus({
      preventScroll: true
    });
  };
}

// Read only the short HDF5 signature or the ZIP directory before enabling consent.
// The server independently verifies the actual data and every file limit.
let intake201 = 0;
async function checkFile201(f) {
  if (!/\.zip$/i.test(f.name)) {
    const b = new DataView(await f.slice(0, 8).arrayBuffer());
    return b.byteLength === 8 && b.getUint32(0) === 0x89484446 && b.getUint32(4) === 0x0d0a1a0a ? '' : 'hdf';
  }
  const end = new DataView(await f.slice(-22).arrayBuffer());
  if (end.byteLength !== 22 || end.getUint32(0, true) !== 0x06054b50 || end.getUint32(4, true) || end.getUint16(20, true)) return 'badzip';
  const n = end.getUint16(10, true),
    length = end.getUint32(12, true),
    offset = end.getUint32(16, true);
  if (n < 1 || n > 12 || n !== end.getUint16(8, true) || length > 65536 || offset + length !== f.size - 22) return 'badzip';
  const dir = new DataView(await f.slice(offset, offset + length).arrayBuffer());
  const folders = new Set(),
    files = new Set(),
    decode = new TextDecoder();
  let start = 0,
    wrong = false,
    table = false;
  for (let i = 0; i < n; i++) {
    const u16 = k => dir.getUint16(start + k, true);
    if (start + 46 > length || dir.getUint32(start, true) !== 0x02014b50) return 'badzip';
    const len = u16(28),
      next = start + 46 + len + u16(30) + u16(32);
    if (next > length || !len || u16(8) & 1 || ![0, 8].includes(u16(10))) return 'badzip';
    const path = decode.decode(new Uint8Array(dir.buffer, start + 46, len));
    const size = dir.getUint32(start + 24, true);
    const folder = path.endsWith('/'),
      mode = dir.getUint32(start + 38, true) >>> 16 & 0xf000;
    const parts = path.replace(/\/$/, '').split('/');
    if (Array.from(path).length > 512 || parts.length > 6 || parts.some(x => !x || x === '.' || x === '..') || /[\\:\x00-\x1f\x7f]/.test(path)) return 'badzip';
    if (mode && mode !== (folder ? 0x4000 : 0x8000) || folder && size) return 'badzip';
    start = next;
    if (folder) continue;
    const k = path.lastIndexOf('/'),
      name = path.slice(k + 1).replace(/\.gz$/, '').replace(/^genes\.tsv$/, 'features.tsv');
    const standard = ['matrix.mtx', 'features.tsv', 'barcodes.tsv'].includes(name);
    if (!standard && /\.(csv|tsv)$/i.test(name)) table = true;
    if (!standard || files.has(name) || !size || size > 512 * 1024 * 1024) wrong = true;
    folders.add(path.slice(0, k + 1));
    files.add(name);
  }
  if (table && !files.has('matrix.mtx')) return 'tablezip';
  return !wrong && start === length && folders.size === 1 && files.size === 3 ? '' : 'badzip';
}
function tableType201(inputs) {
  const names = Array.from(inputs, f => f.name);
  if (names.some(n => /\.mtx(\.gz)?$/i.test(n)) || names.every(n => /^(features|barcodes|genes)\.tsv(\.gz)?$/i.test(n))) return 'tenx';
  if (names.every(n => /\.(csv|tsv|txt)(\.gz)?$/i.test(n))) return names.some(n => /\.gz$/i.test(n)) ? 'compressed' : 'csv';
  return names.length > 1 ? 'many' : /\.rds$/i.test(names[0]) ? 'rds' : 'other';
}
function reset() {
  ++intake201;
  state148 = null;
  scope114 = start114();
  keep114(false);
  if ($('inputError69')) $('inputError69').hidden = true;
  if (job) job.abort();
  job = null;
  file = null;
  data = null;
  selected = '';
  program = -1;
  $('file51').value = '';
  $('agree51').checked = false;
  $('out51').hidden = true;
  $('panel51').innerHTML = '';
  $('stats51').innerHTML = '';
  $('filename51').textContent = 'Choose or drop a human expression matrix';
  message('');
  buttons();
}
async function choose(f) {
  if (!f || job) return;
  reset();
  if (!/\.(h5ad|h5seurat|h5|zip)$/i.test(f.name)) return explain69(tableType201([f]));
  if (f.size > 128 * 1024 * 1024 || f.size === 0) return message('Select a nonempty file up to 128 MiB.', true);
  const id = intake201;
  let why;
  try {
    why = await checkFile201(f);
  } catch {
    why = 'unreadable';
  }
  if (id !== intake201 || job) return;
  if (why) return explain69(why);
  file = f;
  $('filename51').textContent = f.name + ' · ' + (f.size / 1048576).toFixed(2) + ' MiB';
  buttons();
}
$('file51').onchange = e => choices69(e.target.files);
$('drop51').ondragover = e => e.preventDefault();
$('drop51').ondrop = e => {
  e.preventDefault();
  choices69(e.dataTransfer.files);
};
$('agree51').onchange = buttons;
$('reset51').onclick = reset;
$('demo51').onclick = () => {
  reset();
  run(true);
};
$('run51').onclick = () => run(false);
async function run(demo) {
  if (!demo && (!file || !$('agree51').checked)) return;
  const ctl = new AbortController();
  job = ctl;
  buttons();
  scope114 = start114();
  data = null;
  program = -1;
  selected = '';
  $('out51').hidden = true;
  message(demo ? 'Loading the public example…' : 'Matching cells and scoring programs…');
  try {
    const r = demo ? await fetch('/v30/example157-eeb06069c3bcfc61.js', {
      signal: ctl.signal,
      mode: 'same-origin',
      credentials: 'omit',
      redirect: 'error',
      referrerPolicy: 'no-referrer'
    }) : await fetch('/api/map51', {
      method: 'POST',
      headers: {
        'Content-Type': 'application/octet-stream',
        'X-HiMOHub-Consent': 'map-deidentified',
        'X-HiMOHub-Format': file.name.split('.').pop().toLowerCase()
      },
      body: file,
      signal: ctl.signal
    });
    if (demo && !r.ok) throw Error('Example unavailable. Try again.');
    const payload = await r.json();
    const d = demo ? payload[0] : payload;
    if (demo && (!d?.meta || d.meta.cells !== d.cells?.length || d.meta.programs !== d.programs?.filter(p => p.scored).length || d.programs?.length !== 85 || d.scores?.length !== d.cells.length)) throw Error('Example unavailable. Try again.');
    if (ctl !== job) return;
    if (!r.ok) throw Error(d.error || 'Check matrix format.');
    data = d;
    const m = d.meta;
    message(demo ? 'Precomputed example from the reference atlas' : m.format + ' · ' + m.source + ' · ' + m.scale);
    $('stats51').innerHTML = [[m.cells, 'cells or nuclei'], [m.genes, 'genes'], [m.shared, 'shared markers'], [m.mapped, 'projected'], [m.classResolved, 'cell type matches'], [m.confident, 'subtype matches'], [d.programs.filter(x => x.mean != null).length, 'programs scored']].map(([v, k]) => '<span><b>' + fmt(v) + '</b> ' + k + '</span>').join('');
    state148 = {
      pairs: new Map(),
      opened: false,
      demo: !!demo
    };
    result114(m);
    $('out51').hidden = false;
    view('cells');
    $('message51').scrollIntoView({
      block: 'start',
      behavior: 'smooth'
    });
  } catch (e) {
    if (ctl === job) message(e.message || 'Could not complete mapping.', true);
  } finally {
    if (ctl === job) {
      job = null;
      buttons();
    }
  }
}
const download = (b, name) => {
  let a = document.createElement('a');
  a.download = 'HiMOHub_' + name;
  a.href = URL.createObjectURL(b);
  a.click();
  setTimeout(() => URL.revokeObjectURL(a.href), 3000);
};
// Only public class-reference projects from the frozen atlas.
const catalog168 = {
  "0": ["CELLxGENE/56bbabcb-3968-4206-8e0b-4a7d6bda5195", "single-cell RNA sequencing of healthy control, ulcerative colitis, and primary sclerosing cholangitis concomitant with ulcerative colitis colonic mucosa", "sc_9e4900927a0ff81fc752", "https://cellxgene.cziscience.com/collections/75e35754-bd21-4562-a4f8-39eaa4dfce36"],
  "1": ["CELLxGENE/8fbed309-d3d4-441b-b3ff-e2dcbcec2d35", "Anomalous Epithelial Variations and Ectopic Inflammatory Response in Chronic Obstructive Pulmonary Disease", "sc_de107e441d3d3e5fc5f7", "https://cellxgene.cziscience.com/collections/dc4cd1f7-667a-4c29-ae77-9401b9700d7f"],
  "2": ["CELLxGENE/b61a921b-7fa3-4b42-b455-aaaf32447920", "A Unique Cellular Organization of Human Distal Airways and Its Disarray in Chronic Obstructive Pulmonary Disease", "sc_ea244de8810ec1198e50", "https://cellxgene.cziscience.com/collections/4f30b962-d49b-4624-a233-64f048cf8632"],
  "4": ["CELLxGENE/a199ca73-035d-44e2-9893-4c493151db21", "CITEseq of JDM PBMCs", "sc_3866bb31069a95ca6faa", "https://cellxgene.cziscience.com/collections/c672834e-c3e3-49cb-81a5-4c844be4a975"],
  "5": ["HCA/cdabcf0b-7602-4abf-9afb-3b410e545703", "A blood atlas of COVID-19 defines hallmarks of disease severity and specificity", "sc_17e9f4e21bf9a9ec38cf", "https://explore.data.humancellatlas.org/projects/cdabcf0b-7602-4abf-9afb-3b410e545703"],
  "6": ["CELLxGENE/9fcb0b73-c734-40a5-be9c-ace7eea401c9", "An Integrated Single Cell Meta-atlas of Human Periodontitis", "sc_d8bd0796a17f830000f0", "https://cellxgene.cziscience.com/collections/71f4bccf-53d4-4c12-9e80-e73bfb89e398"],
  "9": ["CELLxGENE/fe7aae33-6f7c-41a5-8d29-9996a9ddf1ab", "All cells from human cardiac tissue with myocarditis and healthy controls", "sc_c46a06fa5c1bfc6a1012", "https://cellxgene.cziscience.com/collections/328d71f0-0ed7-4518-966f-be6bd0797324"],
  "10": ["CELLxGENE/0e5c75da-7bc9-4a2c-83fc-ef1e378bd5f9", "IBDverse multitissue atlasing cohort", "sc_1fd70461a2174d4bbc87", "https://cellxgene.cziscience.com/collections/7f7fdf50-aa0e-4a6f-979c-53655cac9d5d"],
  "11": ["CELLxGENE/789ad837-9bf5-436c-9b60-9f1153546e4c", "altra all samples", "sc_9c2a1b2ac963b9ac29fb", "https://cellxgene.cziscience.com/collections/3a518635-c062-4c66-a9bd-c4581a5e3c63"],
  "12": ["CELLxGENE/9bfecd44-e6b5-4072-9b64-cb7f0a117f88", "IBD and HC 10x Single-cell transcriptomics data", "sc_cb6789a1e9fd845ec26d", "https://cellxgene.cziscience.com/collections/7c7bd6c2-925b-4034-baab-620ef1b760e1"],
  "13": ["CELLxGENE/b0ef440b-e303-4ad2-ada8-ce13336280ba", "Multi-modal skin atlas identifies a multicellular immune-stromal community associated with altered cornification and specific T cell expansion in atopic dermatitis (Atopic Dermatitis Atlas)", "sc_5e8fcc7c552aca0e360c", "https://cellxgene.cziscience.com/collections/5e143645-177c-45b6-952d-48770e29a54b"],
  "14": ["CELLxGENE/a1b9c51e-a408-4f7f-bccb-abefe20ae2a5", "临床及病理均诊断AD与两者均阴性者；组织学验证8名AD/11名对照。", "sc_12b310c9bce498084418", "https://cellxgene.cziscience.com/collections/fcb3d1c1-03d2-41ac-8229-458e072b7a1c"],
  "15": ["CELLxGENE/df1edb87-e512-43ae-b5f4-cb179cfc2bb4", "scRNA-seq for GZMK+CD8+ T cells Target A Specific Acinar Cell Type in Sjögren’s Disease", "sc_b27f1ebe2634c9746de4", "https://cellxgene.cziscience.com/collections/21bbfaec-6958-46bc-b1cd-1535752f6304"],
  "16": ["CELLxGENE/e365d9c0-f30c-48b5-9839-f93ee12f9013", "EBV and multiple sclerosis: B cells with EBER1 PCR-augmented EBV detection", "sc_0c02dbda06b75edd1991", "https://cellxgene.cziscience.com/collections/4f99649a-2021-47a3-9908-2b83c546cbc9"],
  "17": ["CELLxGENE/218acb0f-9f2f-4f76-b90b-15a4b7c7f629", "multiplexed scRNA-seq of 1.2 million PBMCs from adult lupus samples", "sc_2e05244392d55d156aa4", "https://cellxgene.cziscience.com/collections/436154da-bcf1-4130-9c8b-120ff9a888f2"],
  "18": ["CELLxGENE/5e9d9956-b1f8-4b59-9c67-91d13b47c8bd", "IBDverse multitissue atlasing cohort", "sc_1fd70461a2174d4bbc87", "https://cellxgene.cziscience.com/collections/1c705b89-f7cf-4730-a84b-1c56e007da67"],
  "19": ["CELLxGENE/a37f857c-779f-464e-9310-3db43a1811e7", "TI immune", "sc_3250ea29174b41621baa", "https://cellxgene.cziscience.com/collections/5c868b6f-62c5-4532-9d7f-a346ad4b50a7"],
  "20": ["CELLxGENE/0f4865d5-8000-4f68-8ac7-f5efea9e5e70", "TI stromal", "sc_3250ea29174b41621baa", "https://cellxgene.cziscience.com/collections/5c868b6f-62c5-4532-9d7f-a346ad4b50a7"],
  "21": ["CELLxGENE/fe4b89d5-461e-440c-a5a8-621b37b122c0", "TI epithelial", "sc_3250ea29174b41621baa", "https://cellxgene.cziscience.com/collections/5c868b6f-62c5-4532-9d7f-a346ad4b50a7"],
  "22": ["CELLxGENE/6cf3634d-e911-44ad-bf52-c747a9af3c01", "colon stromal", "sc_042068a3886732e7700b", "https://cellxgene.cziscience.com/collections/5c868b6f-62c5-4532-9d7f-a346ad4b50a7"],
  "23": ["CELLxGENE/5ce42b38-d867-487f-9b40-e8bb00b21d0b", "colon epithelial", "sc_63459afa4b49b4b49cce", "https://cellxgene.cziscience.com/collections/5c868b6f-62c5-4532-9d7f-a346ad4b50a7"],
  "24": ["CELLxGENE/518d9049-2a76-44f8-8abc-1e2b59ab5ba1", "colon immune", "sc_88ebe7fc2140492b9e8c", "https://cellxgene.cziscience.com/collections/5c868b6f-62c5-4532-9d7f-a346ad4b50a7"],
  "25": ["CELLxGENE/37a17b78-4864-4a42-b67b-31c00962795a", "MSSM_Cohort", "sc_90272ebf229147f8cc3f", "https://cellxgene.cziscience.com/collections/84ce6837-548d-4a1f-919f-0bc0d9a3952f"],
  "26": ["CELLxGENE/5c97eeeb-7e52-44b3-b010-b832b1f5424c", "HBCC_Cohort", "sc_22d6ec7bf6e1c7c036fe", "https://cellxgene.cziscience.com/collections/84ce6837-548d-4a1f-919f-0bc0d9a3952f"],
  "27": ["CELLxGENE/b796f27e-e191-4f2d-b40c-e6ac58163b4e", "adult human skin cells of health and psoriasis vulgaris", "sc_30ccbdd9b0439d350aba", "https://cellxgene.cziscience.com/collections/b1fd6a09-eb76-44ca-822d-68318548094c"],
  "28": ["CELLxGENE/8e47ed12-c658-4252-b126-381df8d52a3d", "Paediatric Human Gut (4-14y)", "sc_b3b29be9786932c28c16", "https://cellxgene.cziscience.com/collections/17481d16-ee44-49e5-bcf0-28c0780d8c4a"],
  "29": ["GEO/GSE212837", "An autocrine signaling circuit in hepatic stellate cells underlies advanced fibrosis in non-alcoholic steatohepatitis", "sc_81ecddc45d9609fa0827", "https://www.ncbi.nlm.nih.gov/geo/query/acc.cgi?acc=GSE212837"],
  "30": ["CELLxGENE/3d8d8c97-9c3b-4743-881d-40a5f42fa560", "Myeloid Cells", "sc_dc15d9c43b4e13b9d10a", "https://cellxgene.cziscience.com/collections/6c147b03-08e4-4bb7-afb7-2bcc0a814b65"],
  "31": ["CELLxGENE/f2b69d9b-9f75-4a76-8c50-e44774680a7d", "T Cells", "sc_88667baac2251eb3e6b0", "https://cellxgene.cziscience.com/collections/6c147b03-08e4-4bb7-afb7-2bcc0a814b65"],
  "32": ["CELLxGENE/ee782eb7-51c5-4742-ad1c-fb52ebea9719", "B Cells", "sc_f077efa430ee5cbee4b8", "https://cellxgene.cziscience.com/collections/6c147b03-08e4-4bb7-afb7-2bcc0a814b65"],
  "35": ["CELLxGENE/72955cdb-bd92-4135-aa52-21f33f9640db", "plaque atlas", "sc_f88f8e50a0d1c2e3a57e", "https://cellxgene.cziscience.com/collections/db70986c-7d91-49fe-a399-a4730be394ac"],
  "36": ["CELLxGENE/d18736c3-6292-4379-919a-d6d973204c87", "Single-cell RNA-seq analysis reveals cell subsets and gene signatures associated with Rheumatoid Arthritis Disease Activity", "sc_40d8dc7e27ec0047cd7d", "https://cellxgene.cziscience.com/collections/e1a9ca56-f2ee-435d-980a-4f49ab7a952b"],
  "38": ["CELLxGENE/2dc198e1-e0a6-4e88-b7a3-4b66be7e4a4a", "学龄前儿童CF与非CF对照，共45份支气管肺泡灌洗；含有/无CFTR调节剂组。", "sc_5b74f9aa407a26fa9a23", "https://cellxgene.cziscience.com/collections/30704a65-1b50-409b-9cf6-1f26bf644c99"],
  "39": ["CELLxGENE/dc30c3ec-46d6-4cd8-8ec1-b544a3d0f503", "Oligodendrocytes in MS", "sc_282cf77389ac26874d11", "https://cellxgene.cziscience.com/collections/16c1e722-96ae-4bf6-b408-cd7f8918484f"],
  "41": ["CELLxGENE/9f222629-9e39-47d0-b83f-e08d610c7479", "An integrated cell atlas of the human lung in health and disease (full)", "sc_ebfe473e6f29d3c9900c", "https://cellxgene.cziscience.com/collections/6f6d381a-7701-4781-935c-db10d30de293"],
  "44": ["CELLxGENE/19053a82-9c89-4fb8-bd19-d7b1800b0b7b", "Extended+ - 18485 genes", "sc_d16062d4661957c4b079", "https://cellxgene.cziscience.com/collections/f11cb29c-b546-4738-9bd8-66ea621a7bd5"],
  "68": ["GEO/GSE282122", "A longitudinal single-cell atlas of anti-tumour necrosis factor treatment in inflammatory bowel disease", "sc_8d44e4602e29e0b5ba58", "https://www.ncbi.nlm.nih.gov/geo/query/acc.cgi?acc=GSE282122"],
  "248": ["GEO/GSE228421", "Using single-cell transcriptomics to characterise early mechanisms of psoriasis resolution", "sc_b1554bff4e3455312523", "https://www.ncbi.nlm.nih.gov/geo/query/acc.cgi?acc=GSE228421"],
  "250": ["GEO/GSE292979", "Characterisation of a pathogenic non-migratory fibroblast population in systemic sclerosis skin [scRNA-Seq]", "sc_86373dacfcaa4152bee1", "https://www.ncbi.nlm.nih.gov/geo/query/acc.cgi?acc=GSE292979"],
  "253": ["GEO/GSE175453", "A Novel Single Cell RNA-seq Analysis of Circulating Immune Cells in Late Sepsis", "sc_a8fef895a1ee82e492ed", "https://www.ncbi.nlm.nih.gov/geo/query/acc.cgi?acc=GSE175453"],
  "254": ["GEO/GSE296117", "A single-cell RNA-seq dataset of synovial fluid from rheumatoid arthritis treated with TNF-α/JAK inhibitor", "sc_7d0e9a24d7db65726aa1", "https://www.ncbi.nlm.nih.gov/geo/query/acc.cgi?acc=GSE296117"],
  "257": ["HCA/5bd01deb-01ee-4611-8efd-cf0ec5f56ac4", "Classification of human chronic inflammatory skin disease based on single-cell immune profiling", "sc_101c4ce63c4e82c72605", "https://explore.data.humancellatlas.org/projects/5bd01deb-01ee-4611-8efd-cf0ec5f56ac4"],
  "258": ["DDBJ GEA/E-GEAD-887", "Elucidation of disease state by multi-layered omics analysis", "sc_849e3112c7c292170c70", "https://ddbj.nig.ac.jp/search/entry/gea/E-GEAD-887"],
  "259": ["GEO/GSE267033", "Single-cell landscape of peripheral immune cells in MAFLD/MASH [scRNA-seq]", "sc_e56769b9f7fb903457d0", "https://www.ncbi.nlm.nih.gov/geo/query/acc.cgi?acc=GSE267033"]
};
function ids168(value) {
  if (!Array.isArray(value)) value = String(value ?? '').split('|');
  return [...new Set(value.filter(k => String(k) !== '' && Object.hasOwn(catalog168, k)).map(Number))];
}
function project168(id) {
  const [project, title, block, url] = catalog168[id];
  const [archive, accession] = project.split('/');
  const compact = /^(CELLxGENE|HCA)$/.test(archive) ? archive + ' ' + accession.slice(0, 8) + '…' : accession;
  return {
    study_id: id,
    project,
    accession,
    title,
    source_group: block,
    study_page: '/study?id=' + id,
    public_url: url,
    compact
  };
}
function link168(id, long = false) {
  const p = project168(id);
  return '<a class="access168" data-study="' + id + '" href="' + p.study_page + '" target="_blank" rel="noopener noreferrer" referrerpolicy="no-referrer" title="' + esc(p.title + ' · ' + p.project + ' · Study ' + id) + '" aria-label="' + esc(p.project + ' · ' + p.title) + '">' + esc(long ? p.project : p.compact) + '</a>';
}
function links168(ids, separator = ', ') {
  const idsHere = ids168(ids);
  return idsHere.length ? idsHere.map(id => link168(id)).join(separator) : 'none';
}
function sourceLabel168(ids, withTitle = false) {
  const list = ids168(ids),
    names = [...new Set(list.map(i => project168(i).title))];
  return links168(list, withTitle ? '<span class="plus168"> + </span>' : ' + ') + (withTitle ? '<span class="title168" title="' + esc(names.join(' · ')) + '">' + esc(names.join(' · ')) + '</span>' : '');
}
function projectColumns168(ids, prefix = '', complete = false) {
  const rows = ids168(ids).map(project168);
  const values = k => rows.map(r => r[k]).join('|');
  const fields = {
    [prefix + 'projects']: values('project'),
    [prefix + 'study_pages']: values('study_page')
  };
  if (complete) Object.assign(fields, {
    [prefix + 'project_titles']: values('title'),
    [prefix + 'source_groups']: values('source_group'),
    [prefix + 'public_urls']: values('public_url')
  });
  return fields;
}
function records168(panel, a, b, state) {
  const grouped = new Map();
  const rows = ids168([...a.studyIds, ...b.studyIds]).map(id => {
    const p = project168(id);
    if (!grouped.has(p.source_group)) grouped.set(p.source_group, []);
    const arm = [a.studyIds.includes(id) ? 'A' : '', b.studyIds.includes(id) ? 'B' : ''].filter(Boolean).join(' + ');
    const row = {
      cell_type: a.type,
      disease_A: a.disease,
      disease_B: b.disease,
      reference: arm,
      ...p
    };
    grouped.get(p.source_group).push(row);
    return row;
  });
  const detail = document.createElement('details');
  detail.id = 'records168';
  detail.innerHTML = '<summary>Reference projects (' + rows.length + ') · ' + grouped.size + ' source groups</summary><div></div>';
  panel.after(detail);
  function render() {
    if (!detail.open || detail.lastElementChild.childNodes.length) return;
    const item = r => '<div><b>' + r.reference + '</b> ' + link168(r.study_id, true) + ' · Study ' + r.study_id + '<div>' + esc(r.title) + '</div></div>';
    detail.lastElementChild.innerHTML = '<button type="button">Project records TSV</button><div class="projectlist168">' + [...grouped.values()].map(g => '<section>' + g.map(item).join('') + '</section>').join('') + '</div>';
    detail.querySelector('button').onclick = () => {
      const keys = Object.keys(rows[0]);
      const clean = v => String(v).replace(/[\t\n\r]/g, ' ').replace(/^(\s*[=+@-])/, "'$1");
      const tsv = [keys.join('\t'), ...rows.map(r => keys.map(k => clean(r[k])).join('\t'))].join('\n') + '\n';
      download(new Blob([tsv], {
        type: 'text/tab-separated-values'
      }), 'reference_projects.tsv');
    };
  }
  detail.ontoggle = () => {
    if (detail.isConnected && state === state148) {
      state.open168 = detail.open;
      render();
    }
  };
  if (state.open168) {
    detail.open = true;
    render();
  }
}
function save(k) {
  if (!data) return;
  if (k === 'json') return download(new Blob([JSON.stringify(data)], {
    type: 'application/json'
  }), 'mapping.json');
  const tsv = row => row.map(v => v == null ? '' : typeof v === 'number' ? v : String(v).replace(/[\t\r\n]/g, ' ').replace(/^(\s*[=+\-@])/, "'$1")).join('\t') + '\n';
  const r = k === 'diseases' ? data[k].map(r => ({
      ...r,
      ...projectColumns168(r.studyIds, 'reference_', true)
    })) : data[k],
    keys = k === 'scores' ? ['cell_id', ...data.programs.map(p => p.name)] : r.length ? Object.keys(r[0]) : [];
  if (!keys.length) return;
  download(new Blob([tsv(keys), ...r.map((x, i) => tsv(k === 'scores' ? [data.cells[i].id, ...x] : keys.map(h => x[h])))], {
    type: 'text/tab-separated-values'
  }), k + '.tsv');
}
for (let b of document.querySelectorAll('[data-export]')) b.onclick = () => save(b.dataset.export);
for (let b of document.querySelectorAll('[data-view]')) b.onclick = () => view(b.dataset.view);
function table(h, rows) {
  return '<div class="scroll51"><table><thead><tr>' + h.map(t => '<th>' + esc(t) + '</th>').join('') + '</tr></thead><tbody>' + rows.map(r => '<tr>' + r.map(s => '<td>' + s + '</td>').join('') + '</tr>').join('') + '</tbody></table></div>';
}
const option = (v, n, a) => '<option value="' + esc(v) + '"' + (v === a ? ' selected' : '') + '>' + esc(n) + '</option>';
function view(v) {
  tab = v;
  document.querySelector('[data-export="diseases"]').disabled = !data.diseases.length;
  for (let b of document.querySelectorAll('[data-view]')) b.setAttribute('aria-pressed', b.dataset.view === v);
  const z = $('panel51'),
    types = data.types.filter(t => t.type);
  if (v === 'annotation') {
    let limit = scope114.offset;
    z.innerHTML = '<div class="filter51"><input type="search" id="search51" placeholder="Cell ID, class or subtype" aria-label="Find cells"><select id="flag51" aria-label="Match status"><option value="">All matches</option>' + [...new Set(data.cells.map(c => c.status))].map(s => option(s, matchTitle(s))).join('') + '</select><span id="total51"></span><button id="prev51">Previous</button><button id="next51">Next</button></div><div id="rows51"></div>';
    $('search51').value = scope114.search;
    $('flag51').value = scope114.status;
    const display = () => {
      scope114.offset = limit;
      scope114.search = $('search51').value;
      scope114.status = $('flag51').value;
      const f = $('search51').value.trim().toLowerCase(),
        s = $('flag51').value,
        rows = data.cells.filter(c => (!s || s === c.status) && (!f || [c.id, c.type, c.subtype, c.cluster].join(' ').toLowerCase().includes(f)));
      $('prev51').disabled = !limit;
      $('next51').disabled = limit + 100 >= rows.length;
      $('total51').textContent = rows.length ? limit + 1 + '–' + Math.min(limit + 100, rows.length) + ' of ' + fmt(rows.length) : 'No matches';
      $('rows51').innerHTML = table(['Cell', 'Nearest cell type', 'Nearest subtype', 'Cluster', 'Match level', 'Similarity', 'Gap', 'Detected genes', 'Markers'], rows.slice(limit, limit + 100).map(c => [...[c.id, c.type, c.subtype, c.cluster, matchTitle(c.status)].map(esc), ...[c.similarity, c.gap, c.detected, c.markers].map(fmt)]));
    };
    $('prev51').onclick = () => {
      limit -= 100;
      display();
    };
    $('next51').onclick = () => {
      limit += 100;
      display();
    };
    $('search51').oninput = $('flag51').onchange = () => {
      limit = 0;
      display();
    };
    display();
    return;
  }
  const ds = v === 'diseases';
  const choices = ds ? [...new Set(data.diseases.map(x => x.type))] : types.map(x => x.type);
  if (ds && !choices.length) {
    z.innerHTML = '<p>No class has sufficient overlap with the disease references. Check cell type matches and program coverage.</p>';
    return;
  }
  if (ds && scope114.disease === null) scope114.disease = selected || choices[0];
  if (ds && !choices.includes(scope114.disease)) choices.unshift(scope114.disease);
  if (!ds && !choices.includes(selected)) selected = '';
  if (v === 'programs' && program < 0) program = Math.max(0, data.programs.findIndex(p => p.mean != null));
  z.innerHTML = '<div class="filter51"><label>Cell class <select id="type51">' + (ds ? '' : option('', 'All classes', selected)) + choices.map(t => option(t, t, ds ? scope114.disease : selected)).join('') + '</select></label>' + (v === 'programs' ? '<label>Program <select id="pg51">' + data.programs.map((p, i) => option(i, p.name, program)).join('') + '</select></label>' : '') + (ds ? '' : '<label><input type="checkbox" id="only51"> Subtype matches only</label><button id="png51">Download PNG</button>') + '</div><div id="figure51"></div>';
  $('type51').onchange = e => {
    if (ds) scope114.disease = e.target.value;else {
      selected = e.target.value;
      scope114.disease = null;
    }
    draw();
  };
  if (!ds) {
    $('only51').checked = scope114.only;
    $('only51').onchange = e => {
      scope114.only = e.target.checked;
      draw();
    };
    $('png51').onclick = () => $('plot51').toBlob(b => download(b, 'projection.png'));
  }
  if ($('pg51')) $('pg51').onchange = e => {
    program = +e.target.value;
    draw();
  };
  draw();
}
// Attribute a cosine difference to the same common programs used by engine51.
function components148(result, refs, type, arms) {
  const [release, names, byType] = refs;
  const fail = () => {
    throw Error('The displayed similarity could not be reproduced.');
  };
  if (release !== 'HiMOHub_148' || !Object.hasOwn(byType, type) || names.length !== result.programs.length || names.some((name, i) => result.programs[i].name !== name)) fail();
  const [positions, means] = byType[type];
  const keep = positions.map((i, j) => ({
    i,
    j
  })).filter(({
    i
  }) => result.programs[i].available);
  const ids = [];
  result.cells.forEach((c, i) => {
    if (c.type === type && (c.status === 'Matched' || c.status === 'Ambiguous subtype')) ids.push(i);
  });
  if (!ids.length || keep.length < 30 || arms.length !== Object.keys(means).length) fail();
  const normalize = values => {
    if (values.some(n => !Number.isFinite(n) || n < 0)) fail();
    const total = values.reduce((a, b) => a + b, 0);
    if (!(total > 0)) fail();
    return values.map(x => Math.sqrt(x / total));
  };
  const average = keep.map(({
    i
  }) => {
    let v = 0;
    for (const id of ids) {
      const x = result.scores[id][i];
      if (!Number.isFinite(x) || x < 0) fail();
      v += x;
    }
    return v / ids.length;
  });
  const query = normalize(average);
  const vectors = new Map();
  for (const arm of arms) {
    if (arm.type !== type || arm.n !== ids.length || arm.programs !== keep.length || !Object.hasOwn(means, arm.code) || !Number.isFinite(arm.similarity)) fail();
    const raw = keep.map(({
      j
    }) => means[arm.code][j]);
    const scaled = normalize(raw);
    const parts = scaled.map((x, k) => x * query[k]);
    const total = parts.reduce((x, y) => x + y, 0);
    // API cells have seven decimal places, reported similarities have six.
    if (Math.abs(total - arm.similarity) > 1e-6) fail();
    vectors.set(arm.code, {
      arm,
      raw,
      scaled,
      parts,
      total
    });
  }
  if (vectors.size !== arms.length) fail();
  return {
    query,
    average,
    names: keep.map(({
      i
    }) => names[i]),
    vectors
  };
}
function compare148(summary, left, right) {
  const a = summary.vectors.get(left),
    b = summary.vectors.get(right);
  if (!a || !b || a === b) throw Error('Choose two references.');
  const common = a.arm.studyIds.filter(id => b.arm.studyIds.includes(id));
  const rows = summary.names.map((name, i) => ({
    cell_type: a.arm.type,
    query_cells: a.arm.n,
    shared_programs: a.arm.programs,
    disease_A: a.arm.disease,
    code_A: left,
    disease_B: b.arm.disease,
    code_B: right,
    similarity_A: a.arm.similarity,
    similarity_B: b.arm.similarity,
    disease_A_study_ids: a.arm.studyIds.join('|'),
    disease_B_study_ids: b.arm.studyIds.join('|'),
    shared_study_ids: common.join('|'),
    program: name,
    query_mean: summary.average[i],
    reference_A_mean: a.raw[i],
    reference_B_mean: b.raw[i],
    query_normalized: summary.query[i],
    A_normalized: a.scaled[i],
    B_normalized: b.scaled[i],
    contribution_A: a.parts[i],
    contribution_B: b.parts[i],
    difference_A_minus_B: a.parts[i] - b.parts[i]
  })).sort((x, y) => Math.abs(y.difference_A_minus_B) - Math.abs(x.difference_A_minus_B));
  return {
    a: a.arm,
    b: b.arm,
    common,
    rows
  };
}
// Reweight only the selected references, with the reference mapping class-wide program mask.
// Work on the intersection of the original class mask and both retained arms.
// The original full-mask scores stay in the existing report.
function pair160(summary, a, b, A, B) {
  const keep = [],
    lost = [];
  summary.names.forEach((name, i) => {
    if (A.values[i] === null || B.values[i] === null) lost.push(name);else keep.push(i);
  });
  const n = keep.length;
  const partial = {
    n,
    keep,
    lost
  };
  if (n < 30) return {
    ...partial,
    reason: 'At least 30 common programs are required.'
  };
  function normalize(values) {
    const total = keep.reduce((v, i) => v + values[i], 0);
    return total > 0 ? keep.map(i => Math.sqrt(values[i] / total)) : null;
  }
  const query = normalize(summary.average);
  if (!query) return {
    ...partial,
    reason: 'No positive query activity in the retained programs.'
  };
  function compare(left, right) {
    const x = normalize(left),
      y = normalize(right);
    if (!x || !y) return null;
    const termsA = x.map((v, i) => v * query[i]),
      termsB = y.map((v, i) => v * query[i]);
    const sum = values => Math.min(1, values.reduce((u, v) => u + v, 0));
    const scoreA = sum(termsA),
      scoreB = sum(termsB);
    return {
      scoreA,
      scoreB,
      gap: scoreA - scoreB,
      termsA,
      termsB
    };
  }
  const before = compare(summary.vectors.get(a.code).raw, summary.vectors.get(b.code).raw);
  const after = compare(A.values, B.values);
  if (!before || !after) return {
    ...partial,
    reason: 'No positive reference activity in the retained programs.'
  };
  return {
    ...partial,
    before,
    after,
    change: after.gap - before.gap
  };
}
function pairedTable160(t) {
  const {
    n,
    lost,
    reason,
    before,
    after,
    change
  } = t.paired;
  const fmt = x => (Math.abs(x) < .0000005 ? 0 : x).toFixed(6).replace('-', '−');
  const line = (label, w) => '<tr><th scope="row">' + label + '</th><td>' + fmt(w.scoreA) + '</td><td>' + fmt(w.scoreB) + '</td><td>' + fmt(w.gap) + '</td></tr>';
  const values = reason ? '<p>' + esc(reason) + '</p>' : '<table aria-label="Same ' + n + ' programs before and after exclusion"><thead><tr><th scope="col">Exclusion</th><th scope="col">A</th><th scope="col">B</th><th scope="col">A − B</th></tr></thead><tbody>' + line('Before', before) + line('After', after) + '</tbody></table>' + '<div>Change in A − B on these ' + n + ' programs · <b>' + fmt(change) + '</b></div>';
  return '<section class="paired160"><strong>' + esc(t.label) + ' excluded · ' + n + ' of ' + (n + lost.length) + ' programs</strong>' + '<div>Sources left (A / B) · ' + t.A.kept.length + ' / ' + t.B.kept.length + '</div>' + values + '<details><summary>' + lost.length + ' omitted program' + (lost.length === 1 ? '' : 's') + '</summary><ul>' + lost.map(name => '<li>' + esc(name) + '</li>').join('') + '</ul></details></section>';
}
function export160(rows, x, t, summary, a, b) {
  const p = t.paired;
  const before = summary.vectors.get(a.code).raw,
    other = summary.vectors.get(b.code).raw;
  const indices = new Map(p.keep.map((v, k) => [v, k]));
  const same = {
    paired_programs: p.n,
    paired_before_A: p.before?.scoreA,
    paired_before_B: p.before?.scoreB,
    paired_before_A_minus_B: p.before?.gap,
    paired_after_A: p.after?.scoreA,
    paired_after_B: p.after?.scoreB,
    paired_after_A_minus_B: p.after?.gap,
    paired_change_A_minus_B: p.change
  };
  summary.names.forEach((name, i) => {
    const j = indices.get(i),
      inPair = j !== undefined;
    rows.push({
      ...x,
      ...same,
      program: name,
      paired_included: inPair ? 'yes' : 'no',
      query_mean: summary.average[i],
      original_reference_A: before[i],
      original_reference_B: other[i],
      new_reference_A: t.A.values[i],
      new_reference_B: t.B.values[i],
      paired_before_term_A: p.before?.termsA[j],
      paired_before_term_B: p.before?.termsB[j],
      paired_after_term_A: p.after?.termsA[j],
      paired_after_term_B: p.after?.termsB[j],
      status: !inPair ? 'Omitted from both scores' : p.reason || 'Computed on retained programs'
    });
  });
}
function sensitivity153(summary, a, b, demo, catalog, declared = [], each = false) {
  const [release, example, classes] = catalog;
  const check = ok => {
    if (!ok) throw Error('Reference mismatch');
  };
  check(release === 'HiMOHub_153' && a.type === b.type && a.code !== b.code && Object.hasOwn(classes, a.type));
  const [names, groups] = classes[a.type];
  const ix = summary.names.map(name => names.indexOf(name));
  check(ix.every(i => i >= 0) && ix.length === a.programs && ix.length === b.programs && ix.length >= 30);
  const sum = x => x.reduce((v, w) => v + w, 0);
  function mean(rows) {
    return ix.map(i => {
      const values = rows.map(r => r[3][i]).filter(v => v !== null);
      check(values.every(x => Number.isFinite(x) && x >= 0));
      return values.length ? sum(values) / values.length : null;
    });
  }
  const ids = rows => rows.flatMap(r => r[1]).sort((i, j) => i - j);
  const profiles = rows => sum(rows.map(r => r[2]));
  function arm(r) {
    const rows = groups[r.code],
      raw = summary.vectors.get(r.code).raw;
    check(rows.length === r.sources && new Set(rows.map(x => x[0])).size === rows.length && profiles(rows) === r.profiles);
    check(ids(rows).join(',') === [...r.studyIds].sort((x, y) => x - y).join(','));
    if (rows.some(x => x[3] !== null)) {
      check(rows.every(x => Array.isArray(x[3]) && x[3].length === names.length));
      check(mean(rows).every((v, i) => v !== null && Math.abs(v - raw[i]) <= 1e-12));
    }
    return rows;
  }
  const ar = arm(a),
    br = arm(b);
  const shared = ar.map(r => r[0]).filter(k => br.some(r => r[0] === k));
  const hasExample = demo && [...ar, ...br].some(r => r[0] === example);
  function reduced(rows, code, omit) {
    const kept = rows.filter(r => !omit.includes(r[0]));
    const excluded = rows.filter(r => omit.includes(r[0]));
    return {
      kept: kept.map(r => r[0]),
      ids: ids(kept),
      excluded: ids(excluded),
      profiles: profiles(kept),
      values: excluded.length ? mean(kept) : summary.vectors.get(code).raw
    };
  }
  function run(label, omit) {
    const A = reduced(ar, a.code, omit),
      B = reduced(br, b.code, omit);
    const base = {
      label,
      omit,
      A,
      B
    };
    const empty = [!A.kept.length ? 'A' : '', !B.kept.length ? 'B' : ''].filter(Boolean);
    if (empty.length) return {
      ...base,
      reason: 'No source left for ' + empty.join(' or ')
    };
    const n = A.values.filter((x, i) => x !== null && B.values[i] !== null).length;
    // A direct before/after comparison requires the original common dimensions.
    if (n !== ix.length) return {
      ...base,
      paired: pair160(summary, a, b, A, B),
      reason: n + ' of ' + ix.length + ' programs retained' + (n < 30 ? ' (minimum 30)' : '')
    };
    if (!sum(A.values) || !sum(B.values)) return {
      ...base,
      reason: 'No positive activity after exclusion'
    };
    for (const r of [A, B]) {
      const total = sum(r.values);
      r.terms = r.values.map((v, i) => summary.query[i] * Math.sqrt(v / total));
      r.similarity = Math.min(1, sum(r.terms));
    }
    return {
      ...base,
      reason: '',
      gap: A.similarity - B.similarity
    };
  }
  if (each) {
    const keys = [...new Set([...ar, ...br].map(row => row[0]))];
    return {
      shared,
      tests: keys.map(k => run('One source', [k]))
    };
  }
  const tests = [];
  if (shared.length) tests.push(run('Shared sources', shared));
  if (hasExample && !shared.includes(example)) tests.push(run(shared.length ? 'Shared + example source' : 'Example source', [...shared, example]));
  if (!demo && declared.length) {
    check(declared.every(k => [...ar, ...br].some(r => r[0] === k)));
    const append = (label, keys) => {
      if (!tests.some(t => t.omit.length === keys.length && keys.every(k => t.omit.includes(k)))) tests.push(run(label, keys));
    };
    append('Declared sources', declared);
    append('Shared + declared', [...new Set([...shared, ...declared])]);
  }
  return {
    shared,
    tests
  };
}
// Reuse the class-wide original mask and the matched-mask calculations.
// This is a separate sensitivity check starting from the original references.
function influence163(summary, a, b, demo, catalog) {
  const {
    tests
  } = sensitivity153(summary, a, b, demo, catalog, [], true);
  const originalA = summary.vectors.get(a.code).total,
    originalB = summary.vectors.get(b.code).total;
  const threshold = 1e-6;
  const direction = x => Math.abs(x) <= threshold ? 0 : Math.sign(x);
  const rows = tests.map(t => {
    const ids = [...new Set([...t.A.excluded, ...t.B.excluded])].sort((x, y) => x - y);
    const p = t.paired;
    const reason = p ? p.reason : t.reason;
    const before = p ? p.before : {
      scoreA: originalA,
      scoreB: originalB,
      gap: originalA - originalB
    };
    const after = p ? p.after : {
      scoreA: t.A.similarity,
      scoreB: t.B.similarity,
      gap: t.gap
    };
    const pair = reason ? 0 : direction(before.gap) * direction(after.gap);
    const result = reason ? 'Unavailable' : pair < 0 ? 'Reversed' : pair === 0 ? 'Near tie' : 'Unchanged';
    return {
      cell_type: a.type,
      query_cells: a.n,
      disease_A: a.disease,
      code_A: a.code,
      disease_B: b.disease,
      code_B: b.code,
      source_block: t.omit[0],
      studies: ids.join('|'),
      example_source: demo ? catalog[1] === t.omit[0] ? 'yes' : 'no' : '',
      removed_studies_A: t.A.excluded.join('|'),
      removed_studies_B: t.B.excluded.join('|'),
      retained_studies_A: t.A.ids.join('|'),
      retained_studies_B: t.B.ids.join('|'),
      retained_sources_A: t.A.kept.length,
      retained_sources_B: t.B.kept.length,
      profiles_A: t.A.profiles,
      profiles_B: t.B.profiles,
      original_programs: a.programs,
      original_A: a.similarity,
      original_B: b.similarity,
      paired_programs: p ? p.n : reason ? null : a.programs,
      omitted_programs: p ? p.lost.join('|') : '',
      before_A: reason ? null : before.scoreA,
      before_B: reason ? null : before.scoreB,
      before_A_minus_B: reason ? null : before.gap,
      after_A: reason ? null : after.scoreA,
      after_B: reason ? null : after.scoreB,
      after_A_minus_B: reason ? null : after.gap,
      change_A_minus_B: reason ? null : after.gap - before.gap,
      tie_tolerance: threshold,
      reason: reason || '',
      result
    };
  });
  const order = ['Reversed', 'Unchanged', 'Near tie', 'Unavailable'];
  rows.sort((x, y) => order.indexOf(x.result) - order.indexOf(y.result) || parseInt(x.studies, 10) - parseInt(y.studies, 10));
  const count = key => rows.filter(r => r.result === key).length;
  const changed = count('Reversed'),
    ordered = changed + count('Unchanged');
  return {
    rows,
    changed,
    ordered,
    ties: count('Near tie'),
    unavailable: count('Unavailable')
  };
}
function show163(frame, summary, a, b, state, source) {
  const panel = document.createElement('section');
  panel.id = 'influence163';
  frame.insertBefore(panel, frame.children[1]);
  records168(panel, a, b, state);
  let data;
  try {
    data = influence163(summary, a, b, state.demo, source);
  } catch {
    panel.textContent = 'Single-source comparisons unavailable for this reference version.';
    return;
  }
  const {
    rows,
    changed,
    ordered,
    ties,
    unavailable
  } = data;
  const studies = r => sourceLabel168(r.studies);
  const fmt = v => v == null ? '—' : (Math.abs(v) < .0000005 ? 0 : v).toFixed(6).replace('-', '−');
  const switched = rows.filter(r => r.result === 'Reversed');
  const label = ordered ? changed ? 'The closer reference switched in ' + changed + ' of ' + ordered + ' single-source checks.' : 'The closer reference stayed the same in ' + ordered + ' single-source check' + (ordered === 1 ? '' : 's') + '.' : 'No clear ranking after single-source removal.';
  const flips = switched.length ? ' ' + switched.slice(0, 3).map(studies).join(' · ') + (changed > 3 ? ' · +' + (changed - 3) + ' more' : '') + '.' : '';
  const counts = [ties ? ties + ' near ' + (ties === 1 ? 'tie' : 'ties') : '', unavailable ? unavailable + ' unavailable' : ''].filter(Boolean).join(' · ');
  panel.innerHTML = '<div role="status"><strong>' + esc(label) + '</strong>' + flips + (counts ? ' ' + counts + '.' : '') + '</div>' + '<details><summary>Individual sources (' + rows.length + ')</summary><div></div></details>';
  const detail = panel.lastElementChild;
  function reveal() {
    if (!detail.open || detail.lastElementChild.childNodes.length) return;
    const row = r => {
      const id = sourceLabel168(r.studies, true) + (r.example_source === 'yes' ? ' (example)' : '');
      const side = r.removed_studies_A ? r.removed_studies_B ? 'A + B' : 'A' : 'B';
      const result = r.reason ? esc(r.reason) : esc(r.result);
      return '<tr><th scope="row">' + id + '</th><td>' + side + '</td><td>' + (r.paired_programs ?? '—') + '</td><td>' + fmt(r.before_A_minus_B) + '</td><td>' + fmt(r.after_A_minus_B) + '</td><td>' + (r.result === 'Reversed' ? '<strong>' + result + '</strong>' : result) + '</td></tr>';
    };
    detail.lastElementChild.innerHTML = '<div class="scroll163" tabindex="0" role="region" aria-label="One source removed from the original references at a time"><table><thead><tr><th scope="col">Source</th><th scope="col">Removed from</th><th scope="col">Programs</th><th scope="col">Before · A − B</th><th scope="col">After · A − B</th><th scope="col">Rank</th></tr></thead><tbody>' + rows.map(row).join('') + '</tbody></table></div>' + '<p>Each check removes one source from the original references, on both sides if shared. A source groups studies and may contain many donors. Both gaps use the same programs within a row. Near ties (absolute gap ≤ 0.000001) and unavailable checks are counted separately.</p>' + '<button type="button">Source ranking TSV</button>';
    detail.querySelector('button').onclick = () => {
      const trace = data.rows.map(r => ({
        ...r,
        ...projectColumns168(r.studies, 'removed_', true),
        ...projectColumns168(r.retained_studies_A, 'retained_A_'),
        ...projectColumns168(r.retained_studies_B, 'retained_B_')
      }));
      const keys = Object.keys(trace[0]);
      const safe = x => typeof x === 'number' ? String(x) : String(x ?? '').replace(/[\n\r\t]/g, ' ').replace(/^(\s*[=+@-])/, "'$1");
      const text = [keys.join('\t'), ...trace.map(r => keys.map(k => safe(r[k])).join('\t'))].join('\n') + '\n';
      download(new Blob([text], {
        type: 'text/tab-separated-values'
      }), 'source_ranking.tsv');
    };
  }
  detail.ontoggle = () => {
    if (frame.isConnected && state === state148) {
      state.open163 = detail.open;
      reveal();
    }
  };
  if (state.open163) {
    detail.open = true;
    reveal();
  }
}
function match156(text, source, extra, a, b) {
  const [release, projects, blocks, aliases, more] = extra;
  if (release !== 'HiMOHub_156' || source[0] !== 'HiMOHub_153' || projects.length !== 260 || blocks.length !== 260) throw Error('Release');
  const [names, arms] = source[2][a.type];
  const known = new Map(projects.map((id, i) => [id.toUpperCase(), [i, false]]));
  for (const [key, id] of Object.entries(aliases)) known.set(key.toUpperCase(), [id, true]);
  const armsHere = {};
  for (const code of [a.code, b.code]) {
    armsHere[code] = arms[code].map(([block, ids, n, v], i) => {
      if (ids.some(id => blocks[id] !== block)) throw Error('Source mismatch');
      const full = v ?? more[a.type]?.[code]?.[i] ?? null;
      if (arms[code].length > 1 && !full) throw Error('Missing profile');
      return [block, ids, n, full];
    });
  }
  const catalog = [source[0], source[1], {
    [a.type]: [names, armsHere]
  }];
  const tokens = text.trim().toUpperCase().replace(/\bSTUDY[ \t]+(?=\d)/g, 'STUDY').replace(/\bDDBJ[ \t]+GEA\//g, 'DDBJ_GEA/').split(/[\s,;，；、]+/u).filter(Boolean);
  const direct = [],
    related = [],
    outside = [],
    unknown = [],
    omit = new Set(),
    seen = new Set();
  const rows = [];
  for (const token of tokens) {
    const key = token.replace(/^DDBJ_GEA\//, 'DDBJ GEA/').replace(/^GSE(?=\d)/, 'GEO/GSE');
    if (seen.has(key)) continue;
    seen.add(key);
    const n = /^STUDY(0|[1-9]\d{0,2})$/.exec(key);
    const hit = n && Number(n[1]) < projects.length ? [Number(n[1]), false] : known.get(key);
    const display = key.replace(/^GEO\//, '').replace(/^STUDY(?=\d)/, 'Study ');
    if (!hit) {
      unknown.push(display);
      continue;
    }
    const [id, alias] = hit,
      block = blocks[id];
    const sides = [a, b].map(r => armsHere[r.code].find(row => row[0] === block)?.[1] || []);
    const used = sides.flat();
    const hits = sides.map((ids, i) => ids.length ? i ? 'B' : 'A' : '').filter(Boolean).join(' + ');
    const exact = used.includes(id) && !alias;
    const label = (n ? display : alias ? display : projects[id].replace(/^GEO\//, '')) + (hits ? ' → ' + hits : '');
    if (!hits) outside.push(label);else {
      omit.add(block);
      if (exact) direct.push(label);else related.push(label + ' (Study ' + [...new Set(used)].join(', ') + ')');
    }
    rows.push({
      entered: display,
      project: projects[id],
      id,
      block,
      kind: alias ? 'Linked release' : 'Atlas project',
      reference_A: sides[0].join('|'),
      reference_B: sides[1].join('|'),
      status: !hits ? 'No source in pair' : exact ? 'Project match' : 'Source group match'
    });
  }
  return {
    catalog,
    omit: [...omit],
    direct,
    related,
    outside,
    unknown,
    rows
  };
}
function fields156(m) {
  return {
    declared_atlas_ids: [...new Set(m.rows.map(r => r.id))].join('|'),
    declared_matched_sources: m.omit.join('|'),
    unconfirmed_count: m.unknown.length
  };
}
let registry156 = null;
function controls156(body, state, source, a, b, current, draw) {
  const pane = document.createElement('div');
  pane.id = 'check156';
  pane.innerHTML = '<div><label for="entry156">Public study IDs (optional)</label><input type="search" id="entry156" autocomplete="off" maxlength="4096" spellcheck="false" autocorrect="off" placeholder="GSE282122, Study 10" aria-describedby="report156"><button type="button">Check &amp; exclude</button><button type="button">Clear</button></div><section role="status" id="report156"></section>';
  body.before(pane);
  const input = pane.querySelector('input'),
    [run, clear] = pane.querySelectorAll('button'),
    report = pane.querySelector('section');
  let ticket = 0;
  function edit() {
    ticket++;
    state.entry156 = input.value;
    state.applied156 = false;
    report.textContent = '';
    run.disabled = !input.value.trim();
    clear.disabled = !input.value;
    draw(source, null);
  }
  async function apply() {
    const text = input.value.trim();
    if (!text) return;
    const task = ++ticket;
    state.applied156 = true;
    run.disabled = true;
    report.textContent = 'Checking local source groups…';
    try {
      if (!registry156) registry156 = fetch('/v30/projects163.js', {
        mode: 'same-origin',
        credentials: 'omit',
        redirect: 'error',
        referrerPolicy: 'no-referrer'
      }).then(r => {
        if (!r.ok) throw Error();
        return r.json();
      }).catch(e => {
        registry156 = null;
        throw e;
      });
      const extra = await registry156;
      if (!current() || ticket !== task) return;
      const m = match156(text, source, extra, a, b);
      const line = (label, values) => values.length ? '<div><b>' + label + '</b> · ' + values.map(esc).join(', ') + '</div>' : '';
      const duplicate = m.omit.length && [a, b].every(r => m.omit.every(k => m.catalog[2][a.type][1][r.code].some(row => row[0] === k)));
      const inBoth = m.catalog[2][a.type][1][a.code].filter(x => m.catalog[2][b.type][1][b.code].some(y => x[0] === y[0])).length;
      report.innerHTML = line('Project match', m.direct) + line('Same source group', m.related) + line('Outside this pair', m.outside) + line('Unconfirmed · not used', m.unknown) + (m.unknown.length && m.omit.length ? '<div>Only confirmed source groups were removed.</div>' : '') + (m.omit.length ? duplicate && m.omit.length === inBoth ? '<div>The declared and shared sources are the same.</div>' : '' : '<div>No confirmed source to remove. Participant overlap is unknown.</div>') + (m.rows.length ? '<button type="button">Project matches TSV</button>' : '');
      draw(m.catalog, m);
      if (m.rows.length) report.querySelector('button').onclick = () => {
        const rows = m.rows.map(r => ({
          cell_type: a.type,
          disease_A: a.disease,
          disease_B: b.disease,
          ...r,
          study_page: '/study?id=' + r.id,
          ...projectColumns168(r.reference_A, 'A_'),
          ...projectColumns168(r.reference_B, 'B_'),
          unconfirmed_count: m.unknown.length
        }));
        const keys = Object.keys(rows[0]);
        const text = [keys.join('\t'), ...rows.map(r => keys.map(k => r[k]).join('\t'))].join('\n') + '\n';
        download(new Blob([text], {
          type: 'text/tab-separated-values'
        }), 'project_matches.tsv');
      };
    } catch {
      if (!current() || task !== ticket) return;
      report.textContent = 'Project index unavailable. Try again.';
      state.applied156 = false;
      draw(source, null);
    } finally {
      if (current() && ticket === task) run.disabled = false;
    }
  }
  input.value = state.entry156 || '';
  run.disabled = !input.value.trim();
  clear.disabled = !input.value;
  input.oninput = edit;
  // A single-line input otherwise joins lines when pasting a spreadsheet column.
  input.onpaste = e => {
    const raw = e.clipboardData?.getData('text/plain') || '';
    if (!/[\n\r\t]/.test(raw)) return;
    e.preventDefault();
    const start = input.selectionStart,
      end = input.selectionEnd;
    const room = input.maxLength - input.value.length + end - start;
    const text = raw.trim().replace(/[\r\n\t]+/g, ', ');
    if (text.length > room) {
      report.textContent = 'Paste fewer IDs. Limit 4,096 characters.';
      return;
    }
    input.setRangeText(text, start, end, 'end');
    edit();
  };
  input.onkeydown = e => {
    if (e.key === 'Enter') {
      e.preventDefault();
      if (!run.disabled) apply();
    }
  };
  run.onclick = apply;
  clear.onclick = () => {
    input.value = '';
    edit();
    input.focus();
  };
  if (state.applied156) apply();
}
let sourcePromise153 = null;
function panel153(summary, a, b, state) {
  const slot = $('slot153');
  slot.innerHTML = '<details><summary>Check sensitivity to shared sources</summary><div class="check153" aria-live="polite"></div></details>';
  const frame = slot.firstElementChild,
    body = frame.lastElementChild;
  let initialized = false;
  const current = () => frame.isConnected && state === state148;
  async function start() {
    if (initialized || !current()) return;
    initialized = true;
    body.textContent = 'Loading study sources…';
    let source;
    try {
      if (!sourcePromise153) sourcePromise153 = fetch('/v30/sources163.js', {
        mode: 'same-origin',
        credentials: 'omit',
        redirect: 'error',
        referrerPolicy: 'no-referrer'
      }).then(r => {
        if (!r.ok) throw Error();
        return r.json();
      }).catch(err => {
        sourcePromise153 = null;
        throw err;
      });
      source = await sourcePromise153;
    } catch {
      if (!current()) return;
      body.innerHTML = 'Study sources unavailable. <button type="button">Retry</button>';
      body.firstElementChild.onclick = () => {
        initialized = false;
        start();
      };
      return;
    }
    if (!current()) return;
    function drawCheck(catalog, match) {
      let result;
      try {
        result = sensitivity153(summary, a, b, state.demo, catalog, match?.omit);
      } catch {
        body.textContent = 'Study sources do not match this reference version. Original scores shown above.';
        return;
      }
      const {
        shared,
        tests
      } = result;
      const head = shared.length ? shared.length + ' shared source' + (shared.length === 1 ? '' : 's') + ' · ' + a.n + ' query cells · ' + a.programs + ' programs' : 'No recorded source shared by A and B.';
      body.innerHTML = '<strong>' + head + '</strong>';
      const heading = $('effect148').querySelector('.labels148 span');
      if (heading) heading.textContent = tests.some(t => t.paired) ? 'Original · ' + a.programs + ' programs' : 'Program';
      if (!tests.length) return;
      const value = n => n.toFixed(6).replace('-', '−');
      const row = t => {
        const numbers = t.reason ? '<span class="empty153">' + esc(t.reason) + '</span>' : '<span>' + value(t.A.similarity) + '</span><span>' + value(t.B.similarity) + '</span><strong>' + value(t.gap) + '</strong>';
        return '<div class="row153"><b>' + t.label + '</b>' + numbers + '<span>' + t.A.kept.length + ' / ' + t.B.kept.length + '</span></div>';
      };
      const full = tests.filter(t => !t.paired),
        paired = tests.filter(t => t.paired);
      body.innerHTML += (full.length ? '<div class="grid153"><div class="row153 header153"><b>Excluded</b><b>A</b><b>B</b><b>A − B</b><b>Sources left<br>A / B</b></div>' + full.map(row).join('') + '</div>' : '') + (paired.length ? '<div class="baseline160">Original · ' + a.programs + ' programs · A ' + value(a.similarity) + ' · B ' + value(b.similarity) + '</div>' + paired.map(pairedTable160).join('') : '') + '<div class="foot153"><button type="button">Source check TSV</button><details><summary>Studies and method</summary>' + tests.map(t => '<p><b>' + t.label + '</b> · A removed ' + links168(t.A.excluded) + ' · B removed ' + links168(t.B.excluded) + '</p>').join('') + '<p>Each source combines its contributing studies. The retained sources have equal weight per available program. Query cells stay fixed. If coverage falls, both scores are recalculated on the same retained programs, including normalization of the query. Values are reconstructed from the reported program scores. Study sources can share participants.</p></details></div>';
      body.querySelector('button').onclick = () => {
        const rows = [];
        for (const t of tests) {
          const x = {
            ...(match ? fields156(match) : {}),
            ...projectColumns168(t.A.excluded, 'removed_A_'),
            ...projectColumns168(t.B.excluded, 'removed_B_'),
            ...projectColumns168(t.A.ids, 'retained_A_'),
            ...projectColumns168(t.B.ids, 'retained_B_'),
            cell_type: a.type,
            query_cells: a.n,
            programs: a.programs,
            disease_A: a.disease,
            code_A: a.code,
            disease_B: b.disease,
            code_B: b.code,
            original_A: a.similarity,
            original_B: b.similarity,
            excluded: t.label,
            removed_source_ids: t.omit.join('|'),
            retained_sources_A: t.A.kept.join('|'),
            retained_sources_B: t.B.kept.join('|'),
            removed_studies_A: t.A.excluded.join('|'),
            removed_studies_B: t.B.excluded.join('|'),
            retained_studies_A: t.A.ids.join('|'),
            retained_studies_B: t.B.ids.join('|'),
            profiles_A: t.A.profiles,
            profiles_B: t.B.profiles,
            recomputed_A: t.A.similarity,
            recomputed_B: t.B.similarity,
            recomputed_A_minus_B: t.gap
          };
          if (t.paired) export160(rows, x, t, summary, a, b);else if (t.reason) rows.push({
            ...x,
            status: t.reason
          });else summary.names.forEach((name, i) => rows.push({
            ...x,
            program: name,
            query_mean: summary.average[i],
            new_reference_A: t.A.values[i],
            new_reference_B: t.B.values[i],
            term_A: t.A.terms[i],
            term_B: t.B.terms[i],
            status: 'Computed'
          }));
        }
        const columns = new Set(rows.flatMap(r => Object.keys(r)));
        columns.delete('status');
        const keys = [...columns, 'status'];
        const safe = x => typeof x === 'number' ? String(x) : String(x ?? '').replace(/[\n\r\t]/g, ' ').replace(/^(\s*[=+@-])/, "'$1");
        const tsv = [keys.join('\t'), ...rows.map(r => keys.map(k => safe(r[k])).join('\t'))].join('\n') + '\n';
        download(new Blob([tsv], {
          type: 'text/tab-separated-values'
        }), 'source_sensitivity.tsv');
      };
    }
    drawCheck(source, null);
    show163(frame, summary, a, b, state, source);
    if (!state.demo) controls156(body, state, source, a, b, current, drawCheck);
  }
  frame.ontoggle = () => {
    if (current()) {
      state.open153 = frame.open;
      if (frame.open) start();
    }
  };
  if (state.open153) {
    frame.open = true;
    start();
  }
}
let state148 = null,
  load148 = null;
function explain148(root, arms) {
  if (arms.length < 2 || !state148) return;
  const state = state148,
    type = arms[0].type;
  const frame = document.createElement('details');
  frame.id = 'explain148';
  frame.innerHTML = '<summary>Compare program contributions</summary><div class="body148"></div>';
  root.insertBefore(frame, root.querySelector('.scroll51'));
  const body = frame.lastElementChild;
  const current = () => frame.isConnected && state === state148;
  let initialized = false;
  async function start() {
    if (initialized || !current()) return;
    initialized = true;
    body.textContent = 'Loading reference profiles…';
    let ref;
    try {
      if (!load148) load148 = fetch('/v30/reference148.js', {
        mode: 'same-origin',
        credentials: 'omit',
        redirect: 'error',
        referrerPolicy: 'no-referrer'
      }).then(r => {
        if (!r.ok) throw Error();
        return r.json();
      }).catch(err => {
        load148 = null;
        throw err;
      });
      ref = await load148;
    } catch {
      if (!current()) return;
      body.innerHTML = 'Could not load reference profiles. <button type="button">Retry</button>';
      body.firstElementChild.onclick = () => {
        initialized = false;
        start();
      };
      return;
    }
    if (!current()) return;
    let summary;
    try {
      summary = components148(data, ref, type, arms);
    } catch {
      body.textContent = 'The program values do not reproduce the reported similarities. The original scores remain below.';
      return;
    }
    const pair = state.pairs.get(type) || [arms[0].code, arms[1].code];
    state.pairs.set(type, pair);
    const choose = (label, index) => '<label>' + label + ' <select id="ref148' + index + '">' + arms.map(d => option(d.code, d.disease, pair[index])).join('') + '</select></label>';
    body.innerHTML = '<div class="filter51">' + choose('A', 0) + '<button type="button" id="swap148" aria-label="Swap references">⇄</button>' + choose('B', 1) + '<button type="button" id="save148">All contributions TSV</button></div><div id="gap148" role="status"></div><div id="slot153"></div><div id="effect148"></div>' + '<details class="how148"><summary>How to read the difference</summary>Each bar is one program’s contribution to cosine A minus cosine B. The query is the class mean across all cell type and subtype matches, including measured zeros. The same programs must be available in the query and every disease reference in this class. Each vector is square-rooted and normalized to unit length. Multiply each query component by the corresponding reference component and subtract B from A. The sum recovers the gap up to rounding. This describes similarity, without testing differential expression. The TSV includes all shared programs and project IDs.</details>';
    function show() {
      const {
        a,
        b,
        common,
        rows
      } = compare148(summary, ...pair);
      const gap = a.similarity - b.similarity;
      const signed = v => v === 0 ? '0' : (v > 0 ? '+' : '−') + (Math.abs(v) < .0001 ? Math.abs(v).toExponential(2) : Math.abs(v).toFixed(6));
      const info = $('gap148');
      info.innerHTML = '<strong>' + esc(a.disease) + ' ' + a.similarity.toFixed(6) + ' − ' + esc(b.disease) + ' ' + b.similarity.toFixed(6) + ' = ' + signed(gap) + '</strong>' + '<div>' + rows.length + ' shared programs · ' + common.length + ' shared reference project' + (common.length === 1 ? '' : 's') + (state.demo && (a.studyIds.includes(0) || b.studyIds.includes(0)) ? ' · Example project also in ' + [a, b].map((r, i) => r.studyIds.includes(0) ? i ? 'B' : 'A' : '').filter(Boolean).join(' and ') : '') + '</div>';
      const peak = Math.abs(rows[0].difference_A_minus_B) || 1;
      const item = r => {
        const v = r.difference_A_minus_B;
        return '<li><span>' + esc(r.program) + '</span><span class="extent148"><i class="' + (v >= 0 ? 'up148' : 'down148') + '" style="width:' + Math.abs(50 * v / peak) + '%"></i></span><b>' + signed(v) + '</b></li>';
      };
      $('effect148').innerHTML = '<div class="labels148"><span>Program</span><span>← B &nbsp;&nbsp; A →</span><span>A − B</span></div>' + '<ol>' + rows.slice(0, 6).map(item).join('') + '</ol><details class="rest148"><summary>Remaining programs (' + (rows.length - 6) + ')</summary><ol>' + rows.slice(6).map(item).join('') + '</ol></details>';
      panel153(summary, a, b, state);
      $('save148').onclick = () => {
        const meta = {
          ...projectColumns168(a.studyIds, 'A_'),
          ...projectColumns168(b.studyIds, 'B_')
        };
        const trace = rows.map(r => ({
          ...r,
          ...meta
        }));
        const keys = Object.keys(trace[0]);
        const cell = x => typeof x === 'number' ? String(x) : String(x).replace(/[\t\n\r]/g, ' ').replace(/^(\s*[=+@-])/, "'$1");
        const text = [keys.join('\t'), ...trace.map(row => keys.map(k => cell(row[k])).join('\t'))].join('\n') + '\n';
        download(new Blob([text], {
          type: 'text/tab-separated-values'
        }), 'similarity_contributions.tsv');
      };
    }
    function update(i, value) {
      if (value === pair[1 - i]) pair.reverse();else pair[i] = value;
      for (const j of [0, 1]) $('ref148' + j).value = pair[j];
      show();
    }
    for (const i of [0, 1]) $('ref148' + i).onchange = e => update(i, e.target.value);
    $('swap148').onclick = () => update(0, pair[1]);
    show();
  }
  frame.ontoggle = () => {
    if (current()) {
      state.opened = frame.open;
      if (frame.open) start();
    }
  };
  if (state.opened) {
    frame.open = true;
    start();
  }
}
function draw() {
  const root = $('figure51');
  if (tab === 'diseases') {
    const a = data.diseases.filter(t => t.type === scope114.disease).sort((a, b) => b.similarity - a.similarity);
    if (!a.length) {
      root.textContent = 'No disease reference comparison for ' + scope114.disease + '. Choose another cell class.';
      return;
    }
    root.innerHTML = '<p>All cell type and subtype matches in this class · ' + fmt(a[0].n) + (a[0].n === 1 ? ' query cell' : ' query cells') + '. Projection filters do not change this comparison.</p><p>Expression resemblance to disease cohorts within this cell class. Scores are descriptive, not diagnostic probabilities.</p>' + table(['Disease', 'Cosine similarity', 'Query cells', 'Programs', 'Reference donors¹', 'Profiles', 'Reference projects'], a.map(t => [esc(t.disease), '<span class="track51"><i style="width:' + Math.max(0, t.similarity * 100) + '%"></i></span>' + fmt(t.similarity), fmt(t.n), fmt(t.programs), fmt(t.donors), fmt(t.profiles), '<div class="projects168">' + links168(t.studyIds) + '</div>'])) + '<p>¹ Donor codes are specific to each project. Reference coverage differs by cell class.</p>';
    explain148(root, a);
    return;
  }
  const only = $('only51').checked,
    chosen = data.cells.map((c, i) => ({
      ...c,
      row: i
    })).filter(c => (!selected || c.type === selected) && (!only || c.status === 'Matched')),
    proj = chosen.filter(c => Number.isFinite(c.x) && Number.isFinite(c.y));
  const pr = tab === 'programs';
  root.innerHTML = '<div class="join51"><div><h3 id="maphead51"></h3><canvas id="plot51" width="1300" height="940" aria-label="UMAP of reference profiles with projected cells"></canvas><div id="hint51" role="status"></div></div><div id="side51"></div></div>';
  const title = pr ? data.programs[program]?.name || 'No program meets the coverage threshold' : 'Reference projection';
  $('maphead51').textContent = title + ' · ' + fmt(proj.length) + ' of ' + fmt(chosen.length) + ' placed';
  let max = 0;
  for (let c of proj) {
    c.value = pr ? data.scores[c.row][program] : null;
    max = Math.max(max, c.value || 0);
  }
  let side = $('side51');
  if (pr) {
    describe114(chosen, proj, max, side);
  } else {
    $('png51').disabled = !proj.length || !background;
    const stats = new Map();
    for (const c of proj) {
      if (!stats.has(c.type)) stats.set(c.type, [0, 0]);
      let a = stats.get(c.type);
      a[0]++;
      a[1] += +(c.status === 'Matched');
    }
    side.innerHTML = table(['Nearest cell type', 'Projected', 'Subtype matches'], [...stats].sort((a, b) => b[1][0] - a[1][0]).map(([t, ns]) => ['<span class="key51" style="background:' + color(t) + '"></span>' + esc(t), ...ns.map(fmt)])) + '<p>Filled points show subtype matches. Open circles show other projected cells.</p>';
  }
  paint($('plot51'), proj, title, max);
}
function color(t) {
  return data?.types.find(x => x.type === t)?.color || '#276D9F';
}
function paint(el, rows, title, max) {
  if (!background) return;
  const ctx = el.getContext('2d'),
    w = el.width,
    h = el.height,
    prev = !rows;
  ctx.fillStyle = 'white';
  ctx.fillRect(0, 0, w, h);
  let [l, r, b, t] = coords;
  let scale = Math.min(w * .91 / (r - l), h * .86 / (t - b)),
    X = x => (x - (r + l) / 2) * scale + w / 2,
    Y = y => ((b + t) / 2 - y) * scale + h / 2;
  for (let [x, y, k] of background.points) {
    ctx.fillStyle = prev ? background.colors[k] : '#c6d5e480';
    ctx.fillRect(X(x), Y(y), prev ? 1.9 : 3, prev ? 1.9 : 3);
  }
  if (prev) return;
  ctx.fillStyle = '#112540';
  ctx.font = 'bold 24px Arial';
  ctx.fillText(title, 16, 30);
  ctx.strokeStyle = '#122741';
  ctx.lineWidth = 2.5;
  ctx.beginPath();
  const o = h - 48;
  ctx.moveTo(55, o - 90);
  ctx.lineTo(55, o);
  ctx.lineTo(145, o);
  ctx.moveTo(48, o - 80);
  ctx.lineTo(55, o - 90);
  ctx.lineTo(62, o - 80);
  ctx.moveTo(135, o - 7);
  ctx.lineTo(145, o);
  ctx.lineTo(135, o + 7);
  ctx.stroke();
  ctx.font = '20px Arial';
  ctx.fillText('UMAP 1', 63, o + 26);
  ctx.save();
  ctx.translate(39, o - 5);
  ctx.rotate(-Math.PI / 2);
  ctx.fillText('UMAP 2', 0, 0);
  ctx.restore();
  for (let c of rows) {
    let a = max ? Math.sqrt((c.value || 0) / max) : 0;
    let col = tab === 'cells' ? color(c.type) : c.value == null ? '#abb2bf' : 'rgb(' + [234 - 214 * a, 242 - 158 * a, 250 - 110 * a].map(Math.round) + ')';
    ctx.strokeStyle = c.status === 'Matched' ? '#18344f' : col;
    ctx.lineWidth = c.status === 'Matched' ? 1.4 : 3;
    ctx.beginPath();
    ctx.arc(X(c.x), Y(c.y), rows.length > 1800 ? 3.5 : 7.5, 0, Math.PI * 2);
    if (c.status === 'Matched') {
      ctx.fillStyle = col;
      ctx.fill();
    }
    ctx.stroke();
  }
  el.onclick = el.onpointermove = e => {
    let rect = el.getBoundingClientRect(),
      x = (e.clientX - rect.left) * w / rect.width,
      y = (e.clientY - rect.top) * h / rect.height;
    let hit = null,
      d = 28 ** 2;
    for (let c of rows) {
      let u = (X(c.x) - x) ** 2 + (Y(c.y) - y) ** 2;
      if (u < d) {
        d = u;
        hit = c;
      }
    }
    $('hint51').textContent = hit ? [hit.id, hit.type, 'Nearest subtype ' + hit.subtype, matchTitle(hit.status), 'Similarity ' + fmt(hit.similarity), ...(tab === 'programs' ? ['Score ' + fmt(hit.value)] : [])].join(' · ') : '';
  };
}
fetch('/mapping/atlas.json').then(r => r.json()).then(d => {
  background = d;
  coords = d.points.reduce(([l, r, b, t], [x, y]) => [Math.min(x, l), Math.max(r, x), Math.min(y, b), Math.max(t, y)], [Infinity, -Infinity, Infinity, -Infinity]);
  paint($('atlas51'));
  if (data && $('plot51')) draw();
}).catch(() => message('Reference preview unavailable. Reload before mapping.', true));
(() => {
  const nav = document.querySelector('.switch51');
  if (!nav) return;
  nav.classList.add('location69');
  nav.setAttribute('aria-label', 'Upload and analysis modes');
  for (const [route, description] of [['/workspace', 'CSV, TSV · In this browser'], ['/mapping', 'H5AD, Seurat, 10x · On the server']]) {
    const link = nav.querySelector('a[href="' + route + '"]');
    if (!link) continue;
    const note = document.createElement('span');
    link.setAttribute('aria-label', link.textContent.trim());
    note.id = route === '/workspace' ? 'browserMode69' : 'serverMode69';
    link.setAttribute('aria-describedby', note.id);
    note.textContent = description;
    link.append(note);
  }
})();

// The server accepts one supported, de-identified matrix only after explicit consent.
function choices69(files) {
  if (!files?.length || job) return;
  if (files.length === 1) {
    choose(files[0]);
    return;
  }
  reset();
  explain69(tableType201(files));
}
function reveal69(which) {
  const panel = which === 'rds' ? $('rds69') : $('input51');
  panel.open = true;
  panel.scrollIntoView({
    block: 'nearest'
  });
}
function explain69(why) {
  const text = {
    csv: 'For a CSV or TSV matrix and optional groups, use ',
    compressed: 'Decompress the table first, then use ',
    tablezip: 'This ZIP contains tables. Extract the matrix and groups, then use ',
    hdf: 'This file does not have an HDF5 header. Choose H5AD, h5Seurat or 10x H5.',
    badzip: 'Choose a 10x ZIP with matrix.mtx, features.tsv (or genes.tsv) and barcodes.tsv together in one folder.',
    unreadable: 'The file could not be checked locally. Choose it again.',
    rds: 'Convert the trusted Seurat RDS to a 10x ZIP on your computer.',
    tenx: 'Put matrix.mtx, features.tsv (or genes.tsv) and barcodes.tsv together in one 10x ZIP. Gzip is supported for each file.',
    many: 'Choose one H5AD, h5Seurat, 10x H5 or 10x ZIP.',
    other: 'Choose H5AD, h5Seurat, 10x H5 or 10x ZIP.'
  };
  const note = $('inputError69');
  note.textContent = text[why];
  note.hidden = false;
  if (['csv', 'compressed', 'tablezip'].includes(why)) {
    const link = document.createElement('a');
    link.href = '/workspace';
    link.textContent = 'Matrix analysis in this browser';
    note.append(link);
  }
  if (why === 'rds' || why === 'tenx') reveal69(why);
}
;
(() => {
  const description = $('input51'),
    examples = document.querySelector('.intake51 .links51');
  const rds = examples.querySelector('[href="/mapping/demo.rds"]');
  const converter = description.querySelector('[href="/mapping/seurat_to_10x.R"]');
  const rCmd = $('cmd51'),
    note = converter.closest('p');
  description.querySelector('summary').textContent = 'File requirements and data handling';
  const seurat = document.createElement('details');
  seurat.id = 'rds69';
  seurat.innerHTML = '<summary>Seurat RDS · Convert locally to 10x ZIP</summary>';
  const downloads = document.createElement('div');
  downloads.className = 'links51';
  rds.textContent = 'Example RDS';
  const script = converter.cloneNode(true);
  script.textContent = 'R converter';
  downloads.append(rds, script);
  note.textContent = 'Use a trusted Seurat object with RNA counts. Run the script locally with SeuratObject, Matrix and zip installed. Upload only the resulting de-identified ZIP.';
  seurat.append(downloads, note, rCmd);
  const privacy = document.createElement('p');
  privacy.textContent = 'Exclude identifiable clinical metadata, integrated assay values and scaled residuals. Convert trusted RDS files locally.';
  description.querySelector('p').after(privacy);
  examples.after(seurat);
  const info = $('drop51').nextElementSibling;
  info.textContent = 'H5AD, h5Seurat, 10x H5 or 10x ZIP · 128 MiB · up to 20,000 cells';
  const error = document.createElement('div');
  error.id = 'inputError69';
  error.hidden = true;
  error.setAttribute('role', 'alert');
  info.after(error);
  // Preserve the consent gate even when the user navigates back from a different mode.
  $('agree51').checked = false;
  buttons();
  const openFromLink = () => {
    if (location.hash === '#rds69') reveal69('rds');
    if (location.hash === '#input51') reveal69('tenx');
  };
  openFromLink();
  window.addEventListener('hashchange', openFromLink);
})();
