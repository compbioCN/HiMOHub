'use strict';

const $ = s => document.querySelector(s),
  el = (tag, html = '', cls = '') => {
    let x = document.createElement(tag);
    x.innerHTML = html;
    x.className = cls;
    return x;
  };
const e = x => String(x ?? '').replaceAll('&', '&amp;').replaceAll('<', '&lt;').replaceAll('>', '&gt;').replaceAll('"', '&quot;');
const fmt = x => typeof x === 'number' ? x.toLocaleString('en-US', {
  maximumFractionDigits: 4
}) : String(x ?? '');
const disp = x => typeof x === 'number' || /^-?\d+\.\d{5,}(e[-+]\d+)?$/.test(x) ? Math.abs(+x) > 0 && Math.abs(+x) < .0001 ? Number(x).toExponential(2) : fmt(+x) : x;
const get = async u => {
  const r = await fetch(u);
  if (!r.ok) throw Error(await r.text());
  return r.json();
};
const data = async k => (await get('/api/table?id=' + k)).rows;
const main = $('#view'),
  use = (dest, html) => {
    dest.innerHTML = html;
  };
const options = items => items.map(([v, t]) => '<option value="' + e(v) + '">' + e(t) + '</option>').join('');
const menu = {
  analysis: ['Study results', 'Browse project-specific analyses and their underlying cohorts.'],
  evidence: ['Molecular evidence', 'Search a gene across analyses. Each study retains its original measurement scale.'],
  landscape: ['Program landscape', 'Browse the 85 programs by cell class, named subtype and tissue.'],
  assays: ['Molecular datasets', 'Select a project to view independent molecular analyses, or browse the full registry.'],
  home: ['Home', ''],
  datasets: ['Dataset browser', 'Filter all registrations by disease, tissue, assay or inclusion status.'],
  expression: ['Expression browser', 'Compare genes across projects and cell classes or within each named subtype.'],
  networks: ['Multicellular programs', 'Explore coordinated expression and subtype abundance across source groups.'],
  stats: ['Statistics', 'Explore the data available for each system and assay.'],
  docs: ['Documentation', 'Data structure, analysis units and API examples.'],
  atlas: ['Cell atlas', 'Explore all 23,031,807 named cells and nuclei by lineage, subtype and assay.'],
  findings: ['Discoveries', 'Cross-disease signals, paired tissues and treatment responses.', {
    replicated: 'Repeated genes',
    family_repeats: 'Cell programs',
    environments: 'Spatial regions',
    tissue_tests: 'Bulk replication',
    tissue_fits: 'Tissue estimates',
    platforms: 'Assay overlap',
    references: 'Reference groups',
    biopsy: 'Histology',
    local_gradient: 'Matched sites',
    tx_reversal: 'Reversal',
    within_person: 'Composition'
  }],
  tables: ['Source data', 'Explore and export analysis tables.'],
  disease: ['Disease explorer', 'Registry coverage and complete project identifiers. A registration may have no donor model.', {
    disease: 'Diseases',
    registry: 'Projects',
    models: 'Donor models'
  }],
  states: ['Cell states', 'Review continuous programs separately from cell identities. Differences use the within-study SD.', {
    programs: 'Cell programs',
    genesets: 'Genes',
    compare: 'Periodontitis and CD',
    coupling: 'Coordination',
    abundance: 'Composition',
    contrib: 'RNA contributions',
    severity: 'Ileal CXCL9',
    sensitivity: 'Sensitivity'
  }],
  gene: ['Donor contrasts', 'Selected primary models. Search all 1,804 donor models under Evidence.'],
  spatial: ['Spatial explorer', 'Navigate a lupus nephritis tissue field, matched spatial genes and program estimates.', {
    coordinates: 'Kidney field',
    spatial: 'Cross-platform',
    renal: 'Regional effects',
    niches: 'Programs',
    protein_imaging: 'Imaging'
  }],
  omics: ['Multi-omics', 'Explore regulatory signals, proteins, metabolites and microbial evidence in their source units.', {
    bulk: 'Bulk modules',
    omit: 'Omit largest',
    cohort_effects: 'Source estimates',
    bridges: 'Overlap',
    genetics: 'Genetics',
    qtl: 'QTL',
    chromatin: 'ATAC',
    accessibility: 'RNA vs ATAC',
    methylation: 'CpGs',
    antibodies: 'CITE',
    flow: 'Flow',
    repertoires: 'Clones',
    lipids: 'Lipids',
    metabolites: 'Metabolites',
    microbes: 'Microbes'
  }],
  tx: ['Treatment explorer', 'Follow paired designs and longitudinal readouts. The skin score contrasts use secukinumab versus placebo.', {
    pairs: 'Paired designs',
    treatment: 'Skin contrasts',
    blood: 'Skin and blood'
  }],
  bio: ['Biomarker explorer', 'Inspect tissue, serum and blood associations and their limits across studies.', {
    protein: 'Serum proteins',
    histology: 'Histology',
    centres: 'Prediction',
    ibdverse: 'Paired tissues',
    qpcr: 'RT-qPCR'
  }],
  agent: ['Research assistant', 'Run a supported question or a direct command. A deterministic research tool with no remote model.'],
  download: ['Download & API', 'Use the local read-only API or download the same evidence tables used by this site.']
};
let familyLabels = {};
const describe = x => String(x ?? '').replace(/PF[0-9]{3}/g, id => familyLabels[id] || id);
let catalog,
  epoch = 0,
  genePick = '',
  familyPick = '';
function build() {
  const families = catalog.tables.find(r => r.dataset === 'families');
  if (families) {
    menu.findings[2] = {
      pan_tissue: 'Pan-inflammatory programs',
      tissue_updates: 'Tissue remodeling',
      site_recurrence: 'Program by site',
      cross_lineage: 'Disjoint signatures',
      triplets: 'Three lineages',
      early_arms: 'Early response',
      axes: 'Patient axes',
      external_axes: 'Transfer',
      mixtures: 'Patient groups',
      blood_axes: 'Blood',
      mucosa_axes: 'Mucosa and serum',
      ...menu.findings[2]
    };
    menu.states[1] = 'View 85 consensus families across 258 named subtypes, then inspect donor contrasts and source exclusions.';
    menu.states[2] = {
      families: 'Program families',
      source_votes: 'Gene support',
      family_genes: 'Program genes',
      family_scores: 'Subtype scores',
      family_effects: 'Projections',
      family_votes: 'Fold genes',
      family_refit: 'Graph refits',
      ...menu.states[2]
    };
  }
  let nav = $('#menu');
  if (nav) {
    for (let [id, arr] of Object.entries(menu)) {
      if (id === 'home') continue;
      if (['atlas', 'tx', 'agent'].includes(id)) nav.append(el('small', {
        atlas: 'Atlas',
        tx: 'Translation',
        agent: 'Tools'
      }[id]));
      let a = el('a', arr[0]);
      a.href = '#' + id;
      nav.append(a);
    }
    for (let id of ['stats', 'docs']) nav.append(nav.querySelector('a[href="#' + id + '"]'));
  }
  window.addEventListener('hashchange', render);
  render();
}
async function render() {
  let [id, query = ''] = location.hash.slice(1).split('?');
  id = id || 'home';
  // Old bookmarks with a data key still open the corresponding analysis.
  if (id === 'figures') {
    const legacyKey = new URLSearchParams(query).get('fig');
    id = Object.hasOwn(sourceTopics18, legacyKey) ? 'tables' : 'download';
    if (id === 'download') query = '';
    history.replaceState(null, '', '#' + id + (query ? '?' + query : ''));
  }
  if (!Object.hasOwn(menu, id)) {
    location.hash = 'home';
    return;
  }
  document.body.classList.toggle('landing', id === 'home');
  document.body.classList.toggle('wide14', ['datasets', 'landscape', 'assays', 'analysis', 'evidence'].includes(id));
  const par = new URLSearchParams(query);
  document.querySelectorAll('#mainlinks a').forEach(a => a.classList.toggle('sel', a.hash === '#' + id));
  epoch++;
  document.querySelectorAll('#menu a').forEach(a => a.classList.toggle('current', a.hash === '#' + id));
  const pageName = {
    atlas: 'Cell Atlas',
    landscape: 'Program landscape',
    states: 'Program families'
  }[id] || menu[id][0];
  use($('#title'), '<h1>' + pageName + '</h1>');
  window.hub58?.classic(id, par);
  window.scrollTo(0, 0);
  use(main, '');
  if (id === 'atlas' && window.atlasOverview58 && ['types', 'subtypes', 'markers', 'composition'].includes(par.get('tab'))) return window.atlasOverview58(par.get('tab'), par, epoch);
  if (id === 'analysis' || id === 'evidence') return overview15(id, par, epoch);
  if (id === 'landscape') return landscape14(par, epoch);
  if (id === 'assays') return assays14(par, epoch);
  if (['home', 'datasets', 'expression', 'networks', 'stats', 'docs'].includes(id)) return hub(id, par, epoch);
  if (id === 'gene' && par.has('gene')) genePick = par.get('gene');
  if (id === 'tables') return sourceTables18(par);
  if (id === 'atlas') return atlas(par);
  if (id === 'gene' || id === 'agent') return research(id);
  if (id === 'download') return downloads();
  let tabs = el('div', '', 'tabs'),
    pane = el('div');
  main.append(tabs, pane);
  for (const [k, label] of Object.entries(menu[id][2])) {
    let b = el('button', label, 'tab');
    tabs.append(b);
    b.dataset.key = k;
    b.onclick = async () => {
      history.replaceState(null, '', '#' + id + '?tab=' + enc(k));
      if (id === 'states') window.hub58?.classic(id, new URLSearchParams({
        tab: k
      }));
      const req = ++epoch;
      tabs.querySelectorAll('button').forEach(t => t.classList.toggle('active', t === b));
      use(pane, 'Loading…');
      let rows = await data(k);
      if (req !== epoch) return;
      use(pane, '');
      if (k === 'families') return familyWorkspace(pane, rows, req);
      if (familyNotes[k]) pane.append(el('article', '<p>' + familyNotes[k] + '</p>'));
      if (k === 'coordinates') spatial(pane, rows);
      pane.append(table(rows, '/api/download?id=' + k, label, k));
    };
  }
  ;
  (Array.from(tabs.children).find(c => c.dataset.key === par.get('tab')) || tabs.firstChild).click();
}
function table(rows, url, name = '', key = '') {
  let box = el('article', '<div class="mapbar"><h2>' + e(describe(name)) + '</h2><span class="count"></span></div><div class="bar"><input class="grow" aria-label="Filter table" placeholder="Filter these rows"><button>Previous</button><button>Next</button><a class="btn" download href="' + e(url) + '">Full TSV ↓</a></div><div class="table"></div>');
  let page = 0,
    tx = box.querySelector('input'),
    wrap = box.querySelector('.table'),
    [back, next] = box.querySelectorAll('button');
  function show() {
    let list = tx.value ? rows.filter(r => (Object.values(r).join(' ') + ' ' + describe(Object.values(r).join(' '))).toLowerCase().includes(tx.value.toLowerCase())) : rows;
    let keys = Object.keys(rows[0] || {}),
      n = list.length,
      start = page * 50;
    box.querySelector('.count').textContent = n ? fmt(start + 1) + '–' + fmt(Math.min(start + 50, n)) + ' of ' + fmt(n) : '0 matches';
    back.disabled = page === 0;
    next.disabled = start + 50 >= n;
    let cells = r => '<tr>' + keys.map(k => k === 'signature' && /^PF[0-9]{3}$/.test(r[k]) ? '<td><button class="pfgoto" data-key="' + e(r[k]) + '">' + e(describe(r[k])) + '</button></td>' : '<td title="' + e(describe(r[k])) + '">' + e(describe(disp(r[k]))) + '</td>').join('') + '</tr>';
    use(wrap, '<table><thead><tr>' + keys.map(k => '<th>' + e(k) + '</th>').join('') + '</tr></thead><tbody>' + list.slice(start, start + 50).map(cells).join('') + '</tbody></table>');
    wrap.scrollTop = 0;
    wrap.querySelectorAll('.pfgoto').forEach(btn => btn.onclick = () => {
      familyPick = btn.dataset.key;
      if (location.hash === '#states') document.querySelector('.tabs button').click();else location.hash = 'states';
      window.scrollTo(0, 0);
    });
  }
  tx.oninput = () => {
    page = 0;
    show();
  };
  back.onclick = () => {
    page--;
    show();
  };
  next.onclick = () => {
    page++;
    show();
  };
  show();
  if (key) {
    let item = catalog.tables.find(d => d.dataset === key);
    box.append(el('details', '<summary>Source and checksum</summary><pre>' + e(item.source) + '\nSHA-256  ' + e(item.sha256) + '</pre>'));
  }
  return box;
}
function spatial(pane, rows) {
  let panel = el('article', '<div class="split"><canvas width="960" height="800"></canvas><div><h2>Glomerular field · GSE294965</h2><div class="bar"><select id="channel" aria-label="Spatial channel"></select></div><p id="explain"></p><p>Each dot is a segmented cell in the selected lupus nephritis field. Positions are in micrometres. This single image illustrates localization.</p></div></div>');
  pane.append(panel);
  let c = panel.querySelector('canvas'),
    ctx = c.getContext('2d'),
    s = $('#channel');
  s.innerHTML = options(['region', 'type', 'C1QB', 'C1QC', 'FCER1G', 'TYROBP', 'LAPTM5'].map(k => [k, k]));
  let xs = rows.map(r => +r.x),
    ys = rows.map(r => +r.y),
    dx = Math.min(...xs),
    dy = Math.min(...ys),
    scale = Math.min(890 / (Math.max(...xs) - dx), 720 / (Math.max(...ys) - dy));
  function paint() {
    ctx.clearRect(0, 0, c.width, c.height);
    let k = s.value,
      num = !['region', 'type'].includes(k),
      levels = [...new Set(rows.map(r => r[k]))].sort(),
      pal = ['#276D9F', '#EA945A', '#60A897', '#726BAE', '#E05F48', '#987145', '#8AB6D6', '#ACD48A', '#DA87C3', '#6A563C'];
    rows.forEach(r => {
      ctx.beginPath();
      ctx.fillStyle = num ? +r[k] === 0 ? '#dfebf0' : +r[k] === 1 ? '#e8ab4d' : '#cf4734' : pal[levels.indexOf(r[k]) % pal.length];
      ctx.arc((+r.x - dx) * scale + 25, (+r.y - dy) * scale + 20, 5.4, 0, Math.PI * 2);
      ctx.fill();
    });
    ctx.fillStyle = '#142b39';
    ctx.fillRect(30, 760, 100 * scale, 5);
    ctx.font = '22px Arial';
    ctx.fillText('100 µm', 30, 790);
    let ls = num ? ['0', '1', '2+'] : levels,
      ps = num ? ['#dfebf0', '#e8ab4d', '#cf4734'] : pal;
    use($('#explain'), ls.map((v, i) => '<span style="color:' + ps[i] + '">●</span> ' + e(v) + '  ').join(' &nbsp; ') + '<br>' + fmt(rows.length) + ' cells<br><br>');
  }
  s.onchange = paint;
  paint();
}
function downloads() {
  main.append(dataFiles18());
  main.append(el('article', '<h2>Read-only endpoints</h2><pre>/api/catalog\n/api/table?id=programs&dx=02.01\n/api/ask?q=gene%20CXCL9\n/api/ask?q=drop%20largest%200102_Blood_12\n/api/ask?q=shared%2008.01%2002.01\n/api/download?id=models</pre><p>Keys and SHA-256 digests are available in the <a href="/api/catalog">JSON catalog</a>. Gene and program results are also downloadable from the corresponding views.</p>'));
  let box = el('article', '<div class="bar"><h2>Data tables</h2><input type="search" aria-label="Filter data tables" placeholder="Find a table"></div><div class="table"><table><thead><tr><th>Table</th><th>Rows</th><th>Fields</th><th>Source filename</th><th>Export</th></tr></thead><tbody>' + catalog.tables.map(r => '<tr><td>' + e(r.dataset) + '</td><td>' + fmt(+r.rows) + '</td><td>' + r.fields + '</td><td>' + e(r.filename) + '</td><td><a download href="/api/download?id=' + r.dataset + '">TSV ↓</a></td></tr>').join('') + '</tbody></table></div>');
  main.append(box);
  const filter = box.querySelector('input');
  filter.oninput = () => {
    const q = filter.value.trim().toLowerCase();
    box.querySelectorAll('tbody tr').forEach(row => {
      row.hidden = !row.textContent.toLowerCase().includes(q);
    });
  };
}
async function research(id) {
  const isGene = id === 'gene',
    token = epoch;
  const list = isGene ? await data('disease') : await data('bulk');
  if (token !== epoch) return;
  const examples = isGene ? ['CXCL9', 'MZB1', 'C1QC', 'DUOX2', 'IFIT3', 'ISG15'] : ['Blood vs tissue cytotoxicity', 'Blood vs tissue cytotoxicity omit 02.01', 'IL1R2 blood and ileum', 'Myeloid and epithelial programs', 'CHI3L2 PASI', 'Patient subtypes', 'IFN coupling', 'program Interferon response', 'program ICAM1', 'pan inflammation', 'coordinated programs', 'patient axes', 'serum proteins', 'IFN coupling omit largest', 'gut sites CA2', 'recur STAT1 MonoMac', 'recur PLAC8 MonoMac omit 01.02', 'PLD4 在浆细胞中是否跨病种重复？', 'Which inflammatory programs are shared between periodontitis and Crohn’s disease?', 'Which cell types contribute to increased CXCL9 expression?', 'Does the association remain significant after excluding the largest cohort?', 'Where was 0102_Blood_12 derived?', 'Opposite effects for 0102_Blood_12', 'Pairs in A12', 'Protein CXCL9', 'Spatial C1QC', '牙周炎与克罗恩病共享哪些炎症程序？'];
  let selector = isGene ? [['', 'All diseases'], ...list.filter(r => +r.models).map(r => [r.disease_id, r.label])] : list.map(r => [r.module, r.module + ' · ' + r.top_gene]);
  let box = el('article', '<div class="bar"><input id="question" aria-label="Query" class="grow" value="' + e(isGene ? 'CXCL9' : examples[0]) + '"><button class="primary" id="go">Run query</button></div><div class="bar"><label>' + (isGene ? 'Condition' : 'Module for follow-up') + '<select id="ctx">' + options(selector) + '</select></label></div><div id="eg" class="' + (isGene ? 'bar' : 'samples') + '"></div>');
  let output = el('div');
  main.append(box, output);
  let ctx = $('#ctx'),
    input = $('#question');
  if (!isGene) ctx.value = '0102_Blood_12';else if (genePick) {
    input.value = genePick;
    genePick = '';
  }
  for (let t of examples) {
    let b = el('button', e(t));
    b.onclick = () => {
      input.value = t;
      run();
    };
    $('#eg').append(b);
  }
  let seq = 0;
  async function run() {
    let current = ++seq,
      question = input.value.trim();
    if (isGene) question = 'gene ' + question + ' ' + ctx.value;
    let params = new URLSearchParams({
      q: question,
      module: ctx.value
    });
    use(output, 'Loading evidence…');
    const a = await get('/api/ask?' + params);
    if (current !== seq || token !== epoch) return;
    let text = a.status.replaceAll('_', ' '),
      v = a.value,
      rows = a.evidence;
    if (a.status === 'ok') {
      if (a.route === 'gene') text = v + ' eligible contrasts across ' + a.sources.length + ' projects';else if (a.route === 'contribution') {
        let sel = rows.filter(r => +r.total_lo > 0);
        sel.sort((x, y) => +y.cases + +y.ref - (+x.cases + +x.ref));
        let c = sel.find(r => r.p === '0e5c75_ileum') || sel[0];
        text = v.positive_contexts + ' of ' + v.contexts + ' contrasts have positive total intervals';
        if (c) {
          let top = sel.filter(r => r.p === c.p && r.dx === c.dx).sort((x, y) => y.effect - x.effect)[0];
          text += ' · ' + top.tissue + ' (' + top.p + '), ' + top.lineage + ' contributes ' + disp(+top.effect) + ' of ' + disp(+top.total) + ' CPM';
        }
        rows = rows.map(r => ({
          gene: r.gene,
          study: r.p,
          lineage: r.lineage,
          contribution: r.effect,
          lo: r.lo,
          hi: r.hi,
          mix: r.mix,
          state: r.state,
          total: r.total,
          ...r
        }));
      } else if (a.route === 'shared') text = v.directional + ' of ' + v.tested + ' contrasts agree in sign · ' + v.supported + ' pass joint BH correction';else if (['largest', 'mean', 'omit'].includes(a.route)) text = (a.excluded ? 'Removed ' + a.excluded.project + ' · ' : '') + v[0] + ' sources · ' + v[1].toFixed(2) + ' SD (95% CI ' + v[2].toFixed(2) + ' to ' + v[3].toFixed(2) + ')';else if (a.route === 'pairs') text = v[0] + ' pairs · ' + v[1] + ' · ' + v[2];else if (Array.isArray(v)) text = v.join(', ') || 'No opposite direction observed';else text = String(v);
    }
    let block = el('article', '<span class="chip">' + e(a.route) + '</span><div id="reply">' + e(describe(text)) + '</div><p>' + e(describe(a.note || '')) + '</p><details><summary>' + fmt(a.sources.length) + ' sources · provenance and version</summary><pre>' + e(JSON.stringify({
      sources: a.sources,
      inputs: a.inputs,
      version: a.atlas_version || a.release,
      excluded: a.excluded,
      baseline: a.baseline
    }, null, 2)) + '</pre></details><a href="/api/ask?' + e(params) + '">Full JSON response</a>');
    output.replaceChildren(block);
    if (rows.length) output.append(table(rows, '/api/result?' + params, 'Evidence'));
  }
  $('#go').onclick = run;
  ctx.onchange = run;
  input.onkeydown = ev => {
    if (ev.key === 'Enter') run();
  };
  run();
}
window.addEventListener('unhandledrejection', ev => use(main, '<article>Could not retrieve the selected data. ' + e(ev.reason?.message) + '</article>'));
const familyNotes = {
  pan_tissue: 'Each row is one consensus program. Replication requires at least two source groups per diagnosis and site. The cross-system test asks whether increases recur across three disease systems and two anatomical compartments.',
  early_arms: 'Exploratory comparison of same-arm and cross-arm correlations among epithelial, myeloid and T cells. The paired unit is a source group.',
  triplets: 'Mean of the three correlations for epithelial, myeloid and T cells in complete donor records. This statistic tests average coordination.',
  axes: 'The weights were learned in lupus blood and frozen for projection into four additional diseases. These are continuous scores.',
  mixtures: 'Held-out mean log-likelihood change relative to a single component. A positive value favors a mixture in the specified source.',
  mucosa_axes: 'Tissue projections in IBDome. Estimates are combined across Crohn disease and ulcerative colitis. Rows include both positive and null findings.',
  source_votes: 'One vote per gene per source group. Rank ties use reciprocal rank weights, followed by gene symbol.',
  family_genes: 'Consensus gene sets are shown in voting order. A leading gene is an identifier, not a tested driver.',
  family_scores: 'Cell-weighted mean expression of the measured genes in a family. Each profile needs at least 80% gene coverage. A blank score denotes no eligible profile. Scored is the number of profiles used.',
  family_effects: 'Donor contrasts in SD units, with nominal 95% intervals and BH q across the 15,904 source-excluded tests. The source group was excluded from gene voting. Graph membership remained fixed. Rows can share donors.',
  family_votes: 'The actual gene list for each eligible family after removing the tested source group from voting. Join to Projections by signature and block. Some lists have no estimable test.',
  family_refit: 'Separate robustness check for 40 families with at least three source groups. The network was rebuilt after omitting a source group (block) or disease (dx). Jaccard measures overlap of the original gene set with its closest rebuilt match.'
};
async function familyWorkspace(pane, items, req) {
  const header = el('article', '<div class="mapbar"><h2>Program browser</h2><a href="#landscape">Compare programs</a><a href="/api/download?id=families">All 85 families ↓</a></div><div class="bar"><label>Program <select id="fid"></select></label><label>Subtype <select id="fsub"></select></label><label>Condition <select id="fdx"></select></label></div><div id="fg"></div>');
  const view = el('div'),
    tables = el('div');
  const all = el('details', '<summary>Search all 85 families by gene symbol, tissue or lineage</summary>', 'fdir');
  all.append(table(items, '/api/download?id=families', 'All families', 'families'));
  pane.append(all, header, view, tables);
  const family = $('#fid'),
    sub = $('#fsub'),
    dx = $('#fdx');
  family.innerHTML = options(items.map(r => [r.signature, r.name + ' · ' + r.lead]));
  family.value = familyPick || 'PF004';
  familyPick = '';
  let seq = 0;
  async function refresh() {
    const local = ++seq,
      id = family.value,
      row = items.find(r => r.signature === id);
    const suffix = '&signature=' + id;
    use($('#fg'), '<div class="bar"><span class="chip">' + e(row.genes.split('|').length) + ' genes</span><span>' + e(row.blocks) + ' source groups</span><span>' + e(row.scored_clusters) + ' scored subtypes</span><span>' + e(row.effects) + ' contrasts</span><a href="/api/download?id=family_genes' + suffix + '">Gene set ↓</a></div><div class="bar gset">' + row.genes.split('|').map(g => '<button>' + e(g) + '</button>').join('') + '</div>');
    $('#fg').insertAdjacentHTML('afterbegin', '<section class="pcard"><h2>' + e(row.name) + '</h2><p>' + e(row.theme) + ' · ' + e(row.representatives.replaceAll('|', ' · ')) + '</p><details><summary>How were the genes chosen?</summary><p>We fitted consensus NMF within source strata and cell identities. We linked reproducible factors with similar loadings across studies. Each source group contributed at most one vote per gene in each family. Genes with votes from two or more sources were ranked by votes and then by loading rank.</p></details></section>');
    document.querySelectorAll('.gset button').forEach(t => t.onclick = () => {
      genePick = t.textContent;
      location.hash = 'gene';
    });
    use(view, 'Loading scores…');
    use(tables, '');
    const fetchset = async k => (await get('/api/table?id=' + k + suffix)).rows;
    const [scores, proj, refits] = await Promise.all(['family_scores', 'family_effects', 'family_refit'].map(fetchset));
    if (req !== epoch || local !== seq) return;
    const sorted = scores.slice().sort((a, b) => a.cluster.localeCompare(b.cluster));
    const oldSub = sub.value,
      oldDx = dx.value;
    sub.innerHTML = options([['', 'All subtypes'], ...sorted.map(r => [r.cluster, r.cluster + ' · ' + r.name])]);
    dx.innerHTML = options([['', 'All conditions'], ...Array.from(new Map(proj.map(v => [v.dx, v.disease]))).sort()]);
    if (sorted.some(v => v.cluster === oldSub)) sub.value = oldSub;
    if (proj.some(v => v.dx === oldDx)) dx.value = oldDx;
    function draw() {
      if (req !== epoch || local !== seq) return;
      const c = sub.value,
        d = dx.value;
      const filter = suffix + (c ? '&cluster=' + encodeURIComponent(c) : '');
      const subset = scores.filter(r => !c || c === r.cluster).sort((a, b) => b.mean_score - a.mean_score);
      const effects = proj.filter(r => (!c || c === r.cluster) && (!d || d === r.dx));
      const max = Math.max(...scores.map(v => +v.mean_score), .001);
      const tip = el('article', '<div class="mapbar"><h2>Subtype activity</h2><a href="/api/download?id=family_scores' + filter + '">Scores ↓</a></div><p>' + (!c ? 'Top 10 by mean score. Choose a row to inspect its donor contrasts. ' : 'Selected subtype. ') + 'The condition filter applies only to contrasts.</p>');
      const rank = el('div', '', 'frank');
      for (let r of subset.slice(0, 10)) {
        let b = el('button', '<span><strong>' + e(r.cluster) + '</strong> · ' + e(r.name) + '</span><span class="ftrack"><i style="width:' + 100 * (+r.mean_score / max) + '%;background:' + e(r.color) + '"></i></span><strong>' + (r.mean_score === '' ? 'Missing' : Number(r.mean_score).toFixed(3)) + '</strong><span>' + fmt(+r.scored) + ' / ' + fmt(+r.profiles) + '</span>');
        b.onclick = () => {
          sub.value = c ? '' : r.cluster;
          draw();
        };
        rank.append(b);
      }
      tip.append(rank, el('p', 'Bars show mean scores. Counts give scored / available profiles. At least 80% of family genes must be measured.'));
      view.replaceChildren(tip);
      tables.replaceChildren();
      let block = el('article', '<div class="mapbar"><h2>Donor contrasts</h2><span class="chip">' + effects.length + ' estimates</span></div><p>' + familyNotes.family_effects + '</p>');
      if (effects.length) {
        const graph = el('div', '', 'forest');
        block.append(el('h3', 'Smallest q values · case minus reference'), graph);
        const top = effects.slice(0, 6),
          bound = Math.max(.1, ...top.flatMap(r => [Math.abs(+r.lo), Math.abs(+r.hi)]));
        for (let r of top) {
          const left = (+r.lo + bound) * 50 / bound,
            span = (+r.hi - r.lo) * 50 / bound,
            cent = (+r.beta + bound) * 50 / bound;
          let btn = el('div', '<span>' + e(r.dx) + ' · ' + e(r.cluster) + ' · ' + e(r.p) + '</span><span class="ftrack"><b></b><i style="left:' + left + '%;width:' + span + '%"></i><em style="left:' + cent + '%"></em></span><strong>' + Number(r.beta).toFixed(2) + ' (' + Number(r.lo).toFixed(2) + ', ' + Number(r.hi).toFixed(2) + ')</strong><span>' + e(r.case) + ' / ' + e(r.ref) + '</span>');
          graph.append(btn);
        }
        block.append(el('p', 'Common axis centered on zero · effect (95% CI) · case / reference donors'));
      } else block.append(el('p', 'No eligible donor contrasts for this selection. Descriptive scores may still be available.'));
      tables.append(block);
      if (effects.length) tables.append(table(effects, '/api/download?id=family_effects' + filter + (d ? '&dx=' + d : ''), describe(id) + ' · donor estimates', 'family_effects'));
      if (refits.length) {
        tables.append(el('article', '<h2>Gene set reproducibility</h2><p>' + familyNotes.family_refit + '</p>'));
        tables.append(table(refits, '/api/download?id=family_refit' + suffix, describe(id) + ' · refits', 'family_refit'));
      }
      tables.append(table(subset, '/api/download?id=family_scores' + filter, describe(id) + ' · cell scores', 'family_scores'));
    }
    sub.onchange = dx.onchange = draw;
    draw();
  }
  family.onchange = refresh;
  await refresh();
}
const enc = encodeURIComponent;
let cache12;
const shortID = x => x.includes('/') && x.length > 27 ? x.slice(0, x.indexOf('/') + 9) + '…' : x;
const geneLink = g => '<a href="#expression?gene=' + enc(g) + '">' + e(g) + '</a>';
const lineNames = {
  T: 'T cells',
  MonoMac: 'Monocytes / macrophages',
  B: 'B cells',
  Endothelial: 'Endothelial cells',
  Epithelial: 'Epithelial cells',
  Fibroblast: 'Fibroblasts',
  NK: 'NK cells',
  Plasma: 'Plasma cells',
  DC: 'Dendritic cells',
  Mural: 'Mural cells',
  Neuron: 'Neurons',
  OPC: 'Oligodendrocyte precursors'
};
const cap = k => lineNames[k] || k;
const shapes = ['M17 5q9 0 9 10l-1 9q-2 3-11 1L12 9q0-4 5-4Z M14 30q5-3 12 1l2 15-10 1Z M10 25q10 5 19 1 M36 19v17m-4-14 4-3 4 3m-8 11 4 3 4-3', 'M25 6v10q2 4 8 1 8-4 9 6c2 13-7 19-17 16s-10-3-12 3H7q-1-10 8-11c8-2 6-7 4-10L18 6Z M30 23q5-4 7 0 M16 36q18 6 20-5', 'M21 17Q13 9 8 24Q-3 48 18 39Q22 37 21 28Z M27 17Q36 9 40 25Q50 48 30 39Q26 37 27 28Z M22 4v13l-8 11m12-24v13l8 11 M15 26l-4-1m22 1 4-1', 'M23 9c-5-6-12-2-12 4-6 2-8 9-4 13q-5 9 6 12c2 7 10 5 10-2Z M26 9c5-6 12-2 12 4 6 2 8 9 4 13q5 9-6 12c-2 7-10 5-10-2Z M12 14q6 0 5 7m6 5q-9-5-11 4m20-11q-1-5 5-5m-5 14q7 0 6 6M18 34q0 4-4 4', 'M20 18Q9 9 6 22q-2 10 19 22 22-14 17-24-5-10-14-2Q19 7 16 8l-3 4Z M19 15Q16 5 26 6t6 10m-5-5V4M23 4v6m11 1 5-5 M15 24l7 3 2 9m-2-9 5-4', 'M5 20 28 12l10 6v17L17 44 5 36Z M5 20l12 7 26-9 M5 25l12 7 26-9 M5 31l12 7 26-9M17 27v17M25 25l-3-17m11 14L30 4', 'M14 9Q4 12 5 26q3 14 12 8 5-3 1-10-3-3 1-6 5-9-5-9Z M34 9q10 3 9 17-3 14-12 8-5-3-1-10 3-3-1-6-5-9 5-9Z M15 21q7 1 7 9v12M33 21q-7 1-7 9v12', 'M12 8Q5 9 8 21q3 6 4 16c2 8 6 7 7 0 3-16 7-16 10 0q3 12 7-1 0-8 4-16Q45 4 32 8Q26 11 12 8Z M15 14q6 3 14 0', 'M23 5Q8 22 8 29q1 14 16 14t16-14Q40 22 23 5Z M15 29q0 8 10 8M22 23q2-7 7-2t-1 8q-8 1-6-6Z'];
function glyph(i) {
  const c = '#345994';
  return '<svg viewBox="0 0 52 52" aria-hidden="true"><circle cx="26" cy="26" r="26" fill="' + c + '" opacity=".09"/><path d="' + shapes[i] + '" transform="translate(5.5 5.5)scale(.85)" stroke="' + c + '" fill="' + c + '" fill-opacity=".17" stroke-width="2" stroke-linejoin="round" stroke-linecap="round"/></svg>';
}
function home(r) {
  const sys = ['Immunity & rheumatology', 'Gastrointestinal & liver', 'Respiratory tract', 'Nervous system', 'Heart & metabolism', 'Skin', 'Kidney & reproductive', 'Oral & maxillofacial', 'Systemic inflammation'];
  const links = r.systems.map((n, i) => '<section>' + glyph(i) + '<div><h3><a href="#datasets?group=' + i + '">' + sys[i] + '</a></h3>' + r.codes.filter(d => d.group === i).map(d => '<a class="dx" href="#datasets?dx=' + d.disease_id + '" title="' + e(d.label) + ' · ' + d.entries + ' registrations · ' + d.included + ' atlas projects">' + e(d.label) + ' <span>' + d.entries + '</span></a>').join('') + '</div></section>').join('');
  use(main, '<div class="herobox"><div class="intro"><div class="over">HiMOHub</div><h1>Human inflammation multi-omics atlas</h1><p>Trace a gene from its cellular source to tissue, molecular and treatment evidence across 60 diseases.</p><form id="quick"><input aria-label="Search a gene, disease or accession" list="hits" autocomplete="off" placeholder="Gene, disease or accession" id="term" required><datalist id="hits"></datalist><button>Explore →</button></form><div class="suggest">Try ' + geneLink('IFIT1') + ' ' + geneLink('CA2') + ' <a href="#datasets?dx=08.01">Periodontitis</a> <a href="#networks">IFN coordination</a></div></div></div><div id="counts">' + [['atlas', '23,031,807', 'Cells and nuclei'], ['datasets?status=atlas', '260', 'Atlas projects'], ['states', '258', 'Named subtypes'], ['networks', '85', 'Program families'], ['datasets', '3,151', 'Assay registrations']].map(z => '<a href="#' + z[0] + '"><b>' + z[1] + '</b>' + z[2] + '</a>').join('') + '</div><div class="homewrap"><div class="homehead"><h2>Browse by disease</h2><span>Numbers count registrations · <a href="#stats">View coverage ↗</a></span></div><div id="organs">' + links + '</div><div class="quicknav"><a href="#spatial">Spatial explorer</a><a href="#tx">Treatment</a><a href="#bio">Biomarkers</a><a href="#tables">Source data</a><a href="#download">Downloads & API</a></div></div>');
  home14(r);
  const input = $('#term'),
    list = $('#hits');
  input.oninput = async () => {
    const v = input.value.trim();
    if (!v) {
      list.innerHTML = '';
      return;
    }
    const choices = r.codes.filter(z => [z.label.toLowerCase(), z.disease].some(t => t.includes(v.toLowerCase()))).map(d => d.label).slice(0, 6);
    const g = await get('/api/suggest?q=' + enc(v));
    if (input.value.trim() !== v) return;
    list.innerHTML = options(choices.concat(g).map(t => [t, t]));
  };
  $('#quick').onsubmit = async ev => {
    ev.preventDefault();
    const v = input.value.trim().toLowerCase();
    if (!v) return;
    let d = r.codes.find(z => z.label.toLowerCase() === v || z.disease === v || z.disease_id === v);
    let alias = {
      ra: '01.01',
      sle: '01.02',
      as: '01.03',
      sjd: '01.04',
      cd: '02.01',
      uc: '02.02',
      ms: '04.01',
      copd: '03.02',
      ipf: '03.03',
      ln: '07.02',
      pso: '06.01'
    };
    if (d || Object.hasOwn(alias, v) && !(await get('/api/suggest?q=' + enc(v))).some(x => x.toLowerCase() === v)) location.hash = 'datasets?dx=' + (d?.disease_id || alias[v]);else if (r.rows.some(x => x.project.toLowerCase() === v || x.project.split('/').pop().toLowerCase() === v)) location.hash = 'datasets?q=' + enc(v);else if ((await get('/api/suggest?q=' + enc(v))).some(t => t.toLowerCase() === v) || v.includes(',')) location.hash = 'expression?gene=' + enc(v.toUpperCase());else location.hash = 'datasets?q=' + enc(v);
  };
}
function bars(entries, color = () => '#527dac', kind = '') {
  const max = Math.max(...entries.map(a => a[1]), 1);
  return '<div class="bars12">' + entries.map(([k, n, u]) => '<div><span>' + (u ? '<a href="' + e(u) + '">' + e(k) + '</a>' : e(k)) + '</span><i><b style="width:' + n / max * 100 + '%;background:' + color(k) + '"></b></i><strong>' + fmt(n) + '</strong></div>').join('') + '</div>';
}
function csvButton(btn, fn, rows) {
  btn.onclick = () => {
    let vals = rows();
    if (!vals.length) return;
    let f = t => String(t ?? '').replace(/[\r\n\t]/g, ' '),
      txt = [Object.keys(vals[0]), ...vals.map(x => Object.values(x))].map(a => a.map(f).join('\t')).join('\n');
    let a = document.createElement('a');
    a.href = URL.createObjectURL(new Blob([txt], {
      type: 'text/tab-separated-values'
    }));
    a.download = fn + '.tsv';
    a.click();
    setTimeout(() => URL.revokeObjectURL(a.href), 5000);
  };
}
function studies(r, par) {
  let id = par.get('id');
  if (id !== null && r.rows[id]) return study(r, r.rows[id], par);
  use(main, '<article><div class="bar"><input id="dsq" aria-label="Search datasets" class="grow" placeholder="Disease, accession, tissue or title"><select aria-label="System" id="sg">' + options([['', 'All systems'], ...r.systems.map((x, i) => [i, x])]) + '</select><select aria-label="Disease" id="dx"></select><select aria-label="Assay" id="assay">' + options([['', 'All assays'], ...r.assays.map(a => [a, a])]) + '</select><select aria-label="Status" id="stat"><option value="">All registrations</option><option value="atlas">Project UMAP</option><option value="cell">Single-cell projects</option><option value="nucleus">Single-nucleus projects</option><option value="extra">Feature & region data</option><option value="tables">Molecular tables</option><option value="compare">Formal comparison</option><option value="desc">Descriptive summary</option><option value="genetics">Genetic summary</option><option value="info">Metadata only</option><option value="donor">Donor contrasts</option></select></div><div class="bar"><b class="grow" id="found"></b><button id="first">Reset</button><button id="prev">Previous</button><button id="next">Next</button><button id="saveds">Filtered TSV ↓</button><a class="btn" href="/latest/Study_directory_17.xlsx">Study index ↓</a></div><div class="table dslist"></div></article>');
  const sg = $('#sg'),
    dx = $('#dx'),
    ass = $('#assay'),
    st = $('#stat'),
    q = $('#dsq');
  function menuDX() {
    dx.innerHTML = options([['', 'All diseases'], ...r.codes.filter(d => sg.value === '' || d.group == sg.value).map(d => [d.disease_id, d.label])]);
  }
  sg.value = par.get('group') || '';
  menuDX();
  dx.value = par.get('dx') || '';
  ass.value = par.get('assay') || '';
  st.value = par.get('status') || '';
  q.value = par.get('q') || '';
  let active = [],
    page = +(par.get('page') || 0);
  function draw(n = 0) {
    active = r.rows.filter(t => (!st.value || (st.value === 'atlas' ? t.status === 'Named atlas' : st.value === 'tables' ? t.tables.length : st.value === 'compare' ? t.result_type === 'Comparison' : st.value === 'desc' ? t.result_type === 'Descriptive summary' : st.value === 'genetics' ? t.result_type === 'Genetic summary' : st.value === 'extra' ? t.fileSummary : st.value === 'info' ? !t.study && !t.tables.length && !t.fileSummary : st.value === 'cell' ? t.study?.tech.cell : st.value === 'nucleus' ? t.study?.tech.nucleus : t.donorDE)) && (!dx.value || t.codes.includes(dx.value)) && (sg.value === '' || t.codes.some(k => r.labels[k].group == sg.value)) && (!ass.value || t.assay === ass.value) && t.text.includes(q.value.trim().toLowerCase()));
    page = Math.max(0, Math.min(n, Math.ceil(active.length / 25) - 1)) || 0;
    const vals = new URLSearchParams();
    for (let [k, v] of Object.entries({
      group: sg.value,
      dx: dx.value,
      assay: ass.value,
      status: st.value,
      q: q.value.trim(),
      page
    })) if (v) vals.set(k, v);
    history.replaceState(null, '', '#datasets' + (vals.size ? '?' + vals : ''));
    $('#found').textContent = fmt(active.length) + ' registrations · ' + fmt(new Set(active.map(t => t.project)).size) + ' project IDs · Page ' + (page + 1);
    $('#prev').disabled = !page;
    $('#next').disabled = (page + 1) * 25 >= active.length;
    $('.dslist').innerHTML = '<table><thead><tr><th>Project / study</th><th>Disease</th><th>Assay</th><th>Cell profiles</th><th>Status</th></tr></thead><tbody>' + active.slice(page * 25, page * 25 + 25).map(t => '<tr><td><a href="#datasets?id=' + t.idx + '">' + e(t.project) + '</a><small>' + e(t.title) + '</small></td><td>' + e(t.label) + '</td><td>' + e(t.assay) + '</td><td>' + fmt(t.study?.n || '–') + '</td><td>' + e(t.study ? t.donorDE ? 'Project UMAP + DE' : 'Project UMAP' : t.tables.length ? t.result_type + ' (' + t.tables.length + ')' : t.fileSummary ? 'Feature & region data (' + t.fileSummary + ')' : 'Metadata only') + '</td></tr>').join('') + '</tbody></table>';
    if (!active.length) $('.dslist').innerHTML = '<p>No matching registrations. Check the symbol or reset filters.</p>';
  }
  sg.onchange = () => {
    menuDX();
    draw();
  };
  for (let c of [dx, ass, st]) c.onchange = () => draw();
  q.oninput = () => draw();
  $('#first').onclick = () => {
    sg.value = q.value = ass.value = st.value = '';
    menuDX();
    draw();
  };
  $('#prev').onclick = () => draw(page - 1);
  $('#next').onclick = () => draw(page + 1);
  csvButton($('#saveds'), 'HiMOHub_projects', () => active.map(t => ({
    project: t.project,
    assay: t.assay,
    disease: t.label,
    status: t.fileSummary ? 'Feature & region data' : t.result_type,
    title: t.title,
    profiles: t.study?.n || '',
    url: t.url
  })));
  draw(page);
}
function study(r, t, par) {
  const m = t.study;
  const head = '<article><div class="kicker"><a href="#datasets">Datasets</a> / ' + e(t.assay) + ' / ' + e(t.project) + '</div><h2>' + e(t.title) + '</h2><p>' + e(t.label) + ' · ' + e(t.fileSummary ? 'Feature & region data' : t.result_type) + '</p><div class="bar">' + (/^https?:\/\//i.test(t.url) ? '<a class="btn" href="' + e(t.url) + '" target="_blank" rel="noopener">Source ↗</a>' : '') + '<a class="btn" href="#datasets?dx=' + t.codes[0] + '">Related registrations</a><a class="btn" href="#omics">Multi-omics results</a></div></article>';
  if (m || t.tables.length) {
    use(main, head + '<div id="local14"></div><div id="detail14"></div>');
    const area = $('#local14'),
      tail = $('#detail14');
    const show = m ? single14(area, t, r, par) : assay14(area, t.tables);
    if (!m) {
      const more = el('div');
      area.after(more);
      extras15(t, more);
    }
    Promise.resolve(show).catch(x => area.textContent = x.message);
    if (m) {
      const targets = r.cl.filter(x => m.cluster[x.cluster]).map(x => ({
        subtype: x.name,
        profiles: m.cluster[x.cluster],
        lineage: x.lineage,
        cluster: x.cluster,
        markers: x.markers
      }));
      const view = el('details', '<summary>Atlas annotations and associated comparisons</summary><div class="bar"><button id="subtsv">Subtype TSV ↓</button><a href="#expression?gene=IFIT1&project=' + enc(m.project) + '">Compare expression across studies</a></div><div id="modelrows"></div>');
      tail.append(view);
      csvButton($('#subtsv'), 'HiMOHub_subtypes_' + m.id, () => targets);
      const box = $('#modelrows');
      associated(t, box);
      if (m.models) get('/api/table?id=models&project=' + enc(m.project)).then(z => box.append(table(z.rows, '/api/download?id=models&project=' + enc(m.project), 'Donor contrasts')));
    }
    return;
  }
  if (!m) {
    use(main, head + '<article><h2>Registration details</h2><p>' + e(t.project) + ' · ' + e(t.assay) + '</p><p>No quantitative table is linked to this registration. <a href="#assays?q=' + enc(t.project) + '">Check this accession in other assays</a>.</p><div id="additional"></div></article>');
    const b = $('#additional');
    extras15(t, b);
    associated(t, b.parentNode);
    data('registry').then(v => b.append(table(v.filter(x => x.project === t.project), '/api/download?id=registry&project=' + enc(t.project), 'Source metadata')));
    return;
  }
}
function heat12(dest, rows, label, makeLink = () => null) {
  if (!rows.length) {
    dest.textContent = 'No measurements match these filters.';
    return;
  }
  const genes = [...new Set(rows.map(z => z.gene))],
    values = new Map();
  for (let x of rows) {
    let key = x.project + '|' + x.lineage + '|' + x.cluster;
    if (!values.has(key)) values.set(key, {});
    values.get(key)[x.gene] = x;
  }
  const mx = Math.max(.001, ...rows.map(r => r.mean || 0));
  let vv = Array.from(values.values()).sort((a, b) => (b[genes[0]].mean ?? -1) - (a[genes[0]].mean ?? -1));
  const fill = x => {
    let scale = x.mean / mx;
    return '<td title="' + e(x.gene) + ' · ' + fmt(x.detected) + ' / ' + fmt(x.measured) + ' detected" style="background:' + (x.mean === null ? '#eee' : 'rgba(35,108,154,' + (.03 + .95 * Math.sqrt(scale)) + ')') + ';color:' + (scale > .34 ? 'white' : '#122e44') + '">' + (x.mean === null ? 'NA' : x.mean < .001 && x.mean > 0 ? '&lt;0.001' : x.mean.toFixed(3)) + '</td>';
  };
  dest.innerHTML = '<div class="bar"><b>' + fmt(vv.length) + ' groups</b> · Mean log-normalized expression <span>0</span><span class="cbr"></span><span>' + fmt(mx) + '</span></div><div class="table matrix"><table><thead><tr><th>Group</th>' + genes.map(x => '<th>' + e(x) + '</th>').join('') + '<th>Profiles</th></tr></thead><tbody>' + vv.map(rec => {
    let x = rec[genes[0]],
      path = makeLink(x);
    return '<tr><td>' + (path ? '<a href="' + path + '">' + e(label(x)) + '</a>' : e(label(x))) + '</td>' + genes.map(g => fill(rec[g])).join('') + '<td>' + fmt(x.profiles) + '</td></tr>';
  }).join('') + '</tbody></table></div><p>Colors use a square root scale. NA means the gene was not measured. Point to a value to see the detection count and measurement denominator.</p>';
}
async function expression(r, par, token) {
  const syms = (par.get('gene') || 'IFIT1, STAT1, ISG15').trim();
  const lin = par.get('lineage') || '',
    pr = par.get('project') || '',
    lev = par.get('level') || 'project',
    dx = par.get('dx') || '';
  use(main, '<article><div class="bar"><input class="grow" id="symbols" aria-label="Genes" placeholder="Enter up to eight gene symbols" list="genenames"><datalist id="genenames"></datalist><select id="level" aria-label="Grouping"><option value="project">Project × class</option><option value="cluster">Atlas subtypes</option></select><button id="loadExp">Compare</button></div><div class="bar"><select aria-label="Disease" id="exdx">' + options([['', 'All diseases'], ...r.codes.filter(d => d.included).map(d => [d.disease_id, d.label])]) + '</select><select id="pr" aria-label="Project"></select><select id="exlin" aria-label="Cell class">' + options([['', 'All classes'], ...Object.keys(r.labs).sort().map(x => [x, cap(x)])]) + '</select></div><div class="suggest">Explore ' + geneLink('CXCL9') + ' ' + geneLink('MZB1') + ' ' + geneLink('CA2') + ' <a href="#expression?level=cluster&gene=IFIT1,IFI44L">IFIT1 and IFI44L by subtype</a></div></article><article id="load">Loading expression…</article>');
  const input = $('#symbols'),
    pick = $('#pr'),
    ex = $('#exdx'),
    exlin = $('#exlin'),
    lvl = $('#level'),
    area = $('#load');
  input.value = syms;
  ex.value = dx;
  lvl.value = lev;
  exlin.value = lin;
  function refresh() {
    let list = r.rows.filter(z => z.study && (!ex.value || z.codes.includes(ex.value)));
    pick.innerHTML = options([['', 'All projects'], ...list.map(t => [t.project, t.project])]);
    pick.disabled = ex.disabled = lvl.value === 'cluster';
  }
  refresh();
  pick.value = pr;
  ex.onchange = refresh;
  lvl.onchange = refresh;
  input.oninput = async () => {
    let g = await get('/api/suggest?q=' + enc(input.value));
    $('#genenames') && ($('#genenames').innerHTML = options(g.map(x => [x, x])));
  };
  $('#loadExp').onclick = () => {
    const h = new URLSearchParams({
      gene: input.value,
      project: pick.disabled ? '' : pick.value,
      level: lvl.value,
      lineage: exlin.value,
      dx: ex.disabled ? '' : ex.value
    }).toString();
    location.hash = 'expression?' + h;
  };
  input.onkeydown = ev => {
    if (ev.key === 'Enter') $('#loadExp').click();
  };
  const params = new URLSearchParams({
    gene: syms,
    project: lev === 'cluster' ? '' : pr,
    level: lev,
    lineage: lin
  });
  let rows;
  try {
    rows = await get('/api/expression?' + params);
  } catch (err) {
    area.textContent = err.message;
    return;
  }
  if (epoch !== token) return;
  if (dx && lev !== 'cluster') rows = rows.filter(x => r.byid.get(x.project)?.codes.includes(dx));
  area.innerHTML = '<div class="bar"><a id="contrast" class="btn">Donor contrasts ↗</a><button id="saveexp">Download filtered TSV ↓</button></div><div id="matrix12"></div>';
  $('#contrast').href = '#gene?gene=' + enc(syms.split(/[\s,]+/)[0]);
  csvButton($('#saveexp'), 'HiMOHub_expression', () => rows);
  if (rows.length && lev === 'project' && !pr && !lin) {
    const box = el('article');
    area.before(box);
    classmap(r, box, rows);
  }
  heat12($('#matrix12'), rows, x => x.cluster ? x.cluster + ' · ' + x.name : shortID(x.project) + ' · ' + cap(x.lineage), x => x.project ? '#datasets?id=' + r.byid.get(x.project)?.idx : null);
}
function statistics(r) {
  let all = r.rows;
  const per = r.systems.map((n, i) => [n, all.filter(z => z.codes.some(c => r.labels[c].group === i)).length, '#datasets?group=' + i]);
  const lab = r.assays.map(k => [k, all.filter(z => z.assay === k).length, '#datasets?assay=' + enc(k)]).sort((x, y) => y[1] - x[1]);
  use(main, '<div class="twenty"><div><article><h2>Registrations by system</h2>' + bars(per, () => '#318478') + '<p>Records with several system labels contribute once to each relevant system.</p></article><article><h2>Cell classes · profiles</h2>' + bars(Object.keys(r.labs).map(k => [cap(k), r.cl.filter(x => x.lineage === k).reduce((a, v) => a + Number(v.n), 0), '#expression?level=cluster&lineage=' + enc(k)]).sort((a, b) => b[1] - a[1]), k => r.color[k]) + '</article></div><div><article><h2>Registrations by assay</h2>' + bars(lab) + '<p>3,151 registrations cover 3,142 project identifiers.</p></article><article><h2>Atlas inclusion</h2>' + bars([['Named profiles', 23031807], ['Linked donor codes', 15801573], ['Linked and counted', 15742936]]) + '<p>Counts are profiles. The same donor can contribute to several groups.</p></article></div></div>');
}
async function networks(r, token) {
  let div = el('div', '', 'tabs'),
    area = el('div'),
    hold = el('div');
  main.append(div, area, hold);
  let opts = {
    network: 'Expression coupling',
    network_genes: 'Disjoint signatures',
    network_sources: 'Source estimates',
    communities: 'Communities',
    abundance_pairs: 'Subtype shares',
    abundance_sources: 'Share estimates',
    ifn_deltas: 'IFN adjustment',
    ifn_subsets: 'Subset removal',
    ifn_composition: 'Across sources',
    rewiring: 'Disease shifts',
    network_loso: 'Omit source',
    network_lodo: 'Omit disease'
  };
  let req = 0;
  for (const [id, label] of Object.entries(opts)) {
    let b = el('button', label, 'tab');
    div.append(b);
    b.onclick = async () => {
      let s = ++req;
      div.querySelectorAll('button').forEach(x => x.classList.toggle('active', x === b));
      area.innerHTML = '';
      hold.textContent = 'Loading…';
      let a = await data(id);
      if (epoch !== token || s !== req) return;
      if (id === 'network') {
        const shared = a.filter(x => +x.q < .05);
        area.innerHTML = '<article><div class="bar"><h2 class="grow">Cross-disease expression coupling</h2><select id="focus">' + options([['PF004', 'Interferon response'], ...Array.from(new Set(shared.flatMap(z => z.edge.split('__').map(t => t.split('_')[1])))).sort().filter(z => z !== 'PF004').map(x => [x, describe(x)])]) + '</select><a href="#states" class="btn">All 85 families</a></div><div id="links12"></div><p>51 of 4,392 pairs meet the cross-disease recurrence criterion at BH q &lt; 0.05. Each mark shows a median partial correlation across sources. Select a pair for source estimates.</p></article>';
        function update() {
          let pf = $('#focus').value,
            z = shared.filter(t => t.edge.includes(pf)).sort((x, y) => y.median - x.median);
          $('#links12').innerHTML = '<div class="edges"><div><b>Cell classes and programs</b><b>−1　　　　 0　　　　 +1</b><b>Median</b><b>Sources</b><b>BH q</b></div>' + z.map(t => '<div><button data-id="' + e(t.edge) + '">' + e(describe(t.edge.replace('__', ' ↔ ').replaceAll('_', ' '))) + '</button><i><b style="background:' + (t.median > 0 ? '#227b77' : '#bc6448') + ';width:' + Math.abs(t.median) * 50 + '%;left:' + Math.min(50, 50 + 50 * t.median) + '%"></b></i><b>' + (+t.median).toFixed(3) + '</b><span>' + e(t.sources) + '</span><span>' + Number(t.q).toPrecision(2) + '</span></div>').join('') + '</div>';
          for (let x of area.querySelectorAll('[data-id]')) x.onclick = async () => {
            let id = x.dataset.id;
            await div.children[2].onclick();
            let txt = hold.querySelector('input');
            if (txt) {
              txt.value = describe(id);
              txt.oninput();
            }
          };
        }
        $('#focus').onchange = update;
        update();
      }
      if (id === 'abundance_pairs' || id.startsWith('ifn_')) area.innerHTML = '<article><h2>IFIT1-positive monocytes and T cells</h2><p>Subtype shares covary within their parent classes in nine sources (median partial r = 0.672). After excluding both subtypes from the expression sums and adjusting for their original shares, the median PF004 correlation is 0.560 (q = 0.000195). Source estimates cover 443 donor codes.</p><p><a href="#expression?level=cluster&gene=IFIT1,IFI44L">View gene profiles</a> · <a href="#tables?fig=F7">Circulating immunity</a></p></article>';
      hold.replaceChildren(table(a, '/api/download?id=' + id, label, id));
    };
  }
  div.firstChild.click();
}
function docs() {
  showDocs14();
}
async function hub(id, par, token) {
  if (!cache12) cache12 = Promise.all([get('/api/registry'), get('/api/studies'), data('atlas'), molIndex()]).then(([r, a, c, o]) => {
    r.labels = Object.fromEntries(r.codes.map(z => [z.disease_id, z]));
    r.cl = c;
    r.sizes = {};
    for (let u of c) r.sizes[u.lineage] = (r.sizes[u.lineage] || 0) + Number(u.n);
    r.labs = Object.fromEntries(c.map(z => [z.lineage, z.color]));
    r.color = Object.fromEntries(c.map(z => [cap(z.lineage), z.color]));
    const by = new Map(a.map(z => [z.project, z]));
    r.byid = new Map();
    for (let t of r.rows) {
      t.tables = (o.links[t.idx] || []).map(k => o.bykey.get(k));
      t.study = t.status === 'Named atlas' ? by.get(t.project) : null;
      if (t.study) r.byid.set(t.project, t);
      t.label = t.codes.map(k => r.labels[k].label).join(', ');
      t.text = [t.label, t.assay, t.project, t.title, t.codes.join(' '), t.codes.map(k => r.labels[k].disease).join(' '), Object.keys(t.study?.tissue || {}).join(' '), t.tables.map(v => v.site).join(' ')].join(' ').toLowerCase();
    }
    return r;
  });
  let r = await cache12;
  if (token !== epoch) return;
  if (!r.ext15 && id === 'datasets') {
    const z = await load15();
    if (token !== epoch) return;
    for (const t of z.rows) r.rows[t.idx].donorDE = t.genes;
    for (const t of z.extra) r.rows[t.idx].fileSummary = t.n;
    r.ext15 = true;
  }
  ;
  ({
    home,
    datasets: studies,
    expression,
    stats: statistics,
    networks: r => networks(r, token),
    docs
  })[id](r, par, token);
}
Object.assign(menu.omics[2], {
  spatial_triangle: 'Spatial coupling',
  ibd_direction: 'Colon vs ileum',
  ibd_sources: 'IBD genes'
});
Object.assign(menu.tx[2], {
  psoriasis_pair: 'Skin programs',
  gut_therapy: 'IBD intervention'
});
Object.assign(menu.bio[2], {
  gut_external: 'Tissue validation',
  gut_programs: 'Histology programs',
  gut_activity: 'Activity contrast'
});
Object.assign(menu.findings[2], {
  r14_pan: 'Shared programs',
  r14_cells: 'Cell types',
  r14_tissue: 'Replication',
  r14_joint: 'Blood and tissue',
  r14_cross: 'Cross-lineage',
  r14_early: 'Early response',
  r14_track: 'Paired cells',
  r14_gene: 'Gene vs program',
  r14_models: 'Phenotypes',
  r14_axis: 'Continuous axes',
  r14_lineage: 'Lineage differences',
  r14_track_models: 'Paired programs'
});
Object.assign(menu.tx[2], {
  r14_skin: 'PASI',
  r14_gap: 'Skin vs blood',
  r14_response: 'Replication by drug',
  r14_validation: 'External response',
  r14_medication: 'Placebo controls',
  r14_cochange: 'Paired program changes',
  r14_program_validation: 'External programs'
});
Promise.all([get('/api/catalog'), data('families')]).then(([c, f]) => {
  catalog = c;
  familyLabels = Object.fromEntries(f.map(r => [r.signature, r.name]));
  build();
});
function associated(t, where) {
  const entries = Object.entries(t.analyses || {});
  if (!entries.length) return;
  const box = el('article', '<h2>Project results</h2><div class="tabs"></div>'),
    space = el('div');
  where.after(box, space);
  let turn = 0;
  for (const [id, [name, n]] of entries) {
    const btn = el('button', e(name) + ' · ' + n, 'tab');
    box.querySelector('.tabs').append(btn);
    btn.onclick = async () => {
      const req = ++turn;
      box.querySelectorAll('.tab').forEach(b => b.classList.toggle('active', b === btn));
      const q = '?id=' + id + '&project=' + enc(t.project),
        resp = await get('/api/table' + q);
      if (req !== turn) return;
      space.replaceChildren(table(resp.rows, '/api/download' + q, name, id));
    };
  }
  box.querySelector('.tab').click();
}
function classmap(r, pane, rows) {
  const genes = [...new Set(rows.map(x => x.gene))];
  pane.innerHTML = '<div class="bar"><h2 class="grow">Expression by project and cell class</h2><select id="mapgene" aria-label="Heatmap gene">' + options(genes.map(z => [z, z])) + '</select><select id="mapvalue" aria-label="Heatmap statistic"><option value="mean">Mean expression</option><option value="percent">Detected (%)</option></select></div><div id="classtable"></div>';
  function draw() {
    const k = $('#mapvalue').value,
      s = $('#mapgene').value,
      rr = rows.filter(x => x.gene === s);
    const line = Array.from(new Set(rr.map(z => z.lineage))).sort((a, b) => r.sizes[b] - r.sizes[a]);
    const proj = Array.from(new Set(rr.map(z => z.project))).sort((a, b) => r.byid.get(a).label.localeCompare(r.byid.get(b).label));
    const vmax = k === 'percent' ? 100 : Math.max(.0001, ...rr.map(x => x.mean || 0)),
      lookup = new Map(rr.map(z => [z.project + '#' + z.lineage, z]));
    let html = '<div class="bar">0 <span class="cbr"></span>' + fmt(vmax) + ' <i class="hatch"></i> Not measured · Blank cells indicate absent classes</div><div id="readout">Select a tile to inspect its measured profiles.</div><div class="genegrid table"><table><thead><tr><th>Project</th>' + line.map(x => '<th><span title="' + e(cap(x)) + '">' + e(cap(x)) + '</span></th>').join('') + '</tr></thead><tbody>';
    for (let project of proj) {
      let row = r.byid.get(project);
      html += '<tr><td title="' + e(row.label) + ' · ' + e(project) + '"><a href="#datasets?id=' + row.idx + '">' + e(shortID(project)) + '</a><small>' + e(row.label) + '</small></td>';
      for (let cls of line) {
        let z = lookup.get(project + '#' + cls);
        if (!z) {
          html += '<td></td>';
          continue;
        }
        const title = shortID(project) + ' · ' + cap(cls) + ' · ' + s + ' · ' + (z.mean === null ? 'Not measured' : 'mean ' + fmt(z.mean) + ' · ' + fmt(z.detected) + ' / ' + fmt(z.measured) + ' (' + fmt(z.percent) + '%)');
        html += '<td><button aria-label="' + e(title) + '" title="' + e(title) + '" ' + (z.mean === null ? 'class="hatch"' : 'style="background:rgba(31,102,156,' + (.07 + .91 * Math.sqrt(z[k] / vmax)) + ')"') + '></button></td>';
      }
      html += '</tr>';
    }
    $('#classtable').innerHTML = html + '</tbody></table></div>';
    const tt = $('.genegrid');
    tt.onfocusin = tt.onpointerover = tt.onclick = ev => {
      if (ev.target.matches('button')) $('#readout').textContent = ev.target.title;
    };
  }
  $('#mapgene').onchange = $('#mapvalue').onchange = draw;
  draw();
}
