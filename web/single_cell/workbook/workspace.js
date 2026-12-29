'use strict';

let molecular14, mapCache14;
function molIndex() {
  if (!molecular14) molecular14 = get('/api/omics14?view=index').then(z => {
    z.bykey = new Map(z.tables.map(v => [v.key, v]));
    return z;
  });
  return molecular14;
}
function home14(r) {
  const quick = $('#quick'),
    organs = $('#organs'),
    links = $('.quicknav');
  const body = el('div', '<div class="lead14"><div class="heroLine"><h1>Human Inflammation Multi-Omics Hub</h1></div><p>Explore 23,031,807 single-cell and single-nucleus profiles across 260 projects. Compare cell states and molecular findings across tissues, treatments and 60 inflammatory conditions.</p><div id="searchslot"></div><div class="hint14">Examples <a href="#expression?gene=CHI3L2">CHI3L2</a> <a href="#datasets?dx=08.01">Periodontitis</a> <a href="#datasets?q=GSE201827">GSE201827</a> <a href="#landscape?q=Interferon">Interferon response</a></div></div>', 'intro14');
  use(main, '');
  main.append(body);
  quick.querySelector('button').textContent = 'Explore';
  $('#searchslot').append(quick);
  const wrapper = el('section', '<div class="pick14"><a href="#datasets?status=cell">Single-cell <b>238</b></a><a href="#datasets?status=nucleus">Single-nucleus <b>24</b></a><a href="#landscape">Transcriptional programs <b>85</b></a><a href="#datasets">Assay registrations <b>3,151</b></a></div><div id="grid14"><a class="anatomy" href="#atlas" title="Explore the cell atlas"><img src="/anatomy.png" alt="Human tissues"></a></div><div class="leg14">Numbers beside diseases count registrations. Two projects contain both cells and nuclei.</div>', 'browse14');
  main.append(wrapper);
  $('#grid14').append(organs);
  for (let v of organs.querySelectorAll('.dx span')) v.textContent = ' (' + v.textContent.trim() + ')';
  links.insertAdjacentHTML('afterbegin', '<a href="#findings">Discoveries</a><a href="#networks">Coordinated programs</a>');
  wrapper.append(links);
  welcome15(body, wrapper);
  main.append(el('footer', '<b>HiMOHub</b> &nbsp; Human inflammation atlas &nbsp; · &nbsp; <a href="#docs">Methods and source data</a>'));
}
function error14(dest, x) {
  dest.textContent = 'Could not load the requested data. ' + x.message;
}
async function assays14(par, token) {
  if (par.has('program')) return cross17(par, token);
  const o = await molIndex();
  if (token !== epoch) return;
  const k = par.get('key'),
    s = o.bykey.get(k);
  if (s) {
    let tabs = o.tables.filter(v => v.project === s.project);
    tabs = [s, ...tabs.filter(x => x.key != k)];
    use(main, '<div class="bar"><a href="#assays">All molecular studies</a> / <b>' + e(s.project) + '</b><a href="#datasets?q=' + enc(s.project) + '">Registry</a></div><div id="mol14"></div>');
    const holder = $('#mol14');
    try {
      await assay14(holder, tabs);
    } catch (x) {
      error14(holder, x);
    }
    return;
  }
  const unique = v => Array.from(new Set(v)).sort();
  const groupLabels = {
    bulk: 'Recomputed bulk',
    legacy: 'Source contrast',
    genetics: 'Genetics',
    meth: 'CpG analysis',
    extra: 'Extended assays',
    profiles: 'Expression summary'
  };
  let projects = unique(o.tables.map(v => v.project));
  use(main, '<article class="browser14"><div class="bar"><input id="query14" class="grow" type="search" aria-label="Project search" placeholder="Project ID, tissue, contrast or disease"><select id="kind14" aria-label="Assay">' + options([['', 'All methods'], ...unique(o.tables.map(v => v.assay)).map(t => [t, t])]) + '</select><select id="origin14" aria-label="Analysis type">' + options([['', 'All analyses'], ...unique(o.tables.map(v => v.source)).map(t => [t, groupLabels[t] || t])]) + '</select></div><div class="bar"><a class="btn" href="#assays?program=Interferon+response">Program enrichment</a><b id="metric14" class="grow"></b><button id="prev14">Previous</button><button id="next14">Next</button><button id="csv14">Filtered TSV ↓</button></div><div class="table" id="rows14"></div></article>');
  const reg = await get('/api/registry');
  if (token !== epoch) return;
  const label = Object.fromEntries(reg.codes.map(t => [t.disease_id, t.label])),
    q = $('#query14'),
    kind = $('#kind14'),
    origin = $('#origin14');
  q.value = par.get('q') || '';
  kind.value = par.get('assay') || '';
  origin.value = par.get('source') || '';
  let pg = 0,
    picked = [];
  function draw(n) {
    const term = q.value.toLowerCase().trim();
    picked = o.tables.filter(v => (!kind.value || kind.value === v.assay) && (!origin.value || origin.value === v.source) && [v.project, v.assay, v.site, v.name, label[v.disease], v.key].join(' ').toLowerCase().includes(term));
    pg = Math.min(Math.max(0, n), Math.max(0, Math.ceil(picked.length / 24) - 1)) || 0;
    const p = new URLSearchParams();
    for (let [a, b] of Object.entries({
      q: q.value,
      assay: kind.value,
      source: origin.value,
      page: pg
    })) if (b) p.set(a, b);
    history.replaceState(null, '', '#assays' + (p.size ? '?' + p : ''));
    $('#metric14').textContent = fmt(new Set(picked.map(v => v.project)).size) + ' projects · ' + fmt(picked.length) + ' result tables · Page ' + (pg + 1);
    $('#prev14').disabled = pg === 0;
    $('#next14').disabled = (pg + 1) * 24 >= picked.length;
    $('#rows14').innerHTML = '<table><thead><tr><th>Project</th><th>Assay</th><th>Compartment</th><th>Analysis</th><th>Features</th><th>Result</th></tr></thead><tbody>' + picked.slice(pg * 24, pg * 24 + 24).map(v => '<tr><td><a href="#assays?key=' + enc(v.key) + '">' + e(v.project) + '</a><small>' + e(label[v.disease] || '') + '</small></td><td>' + e(v.assay) + '</td><td>' + e(v.site) + '</td><td>' + e(v.name) + '<small>' + e(groupLabels[v.source] || v.source) + '</small></td><td>' + fmt(v.rows) + '</td><td><a href="#assays?key=' + enc(v.key) + '">View</a></td></tr>').join('') + '</tbody></table>' + (!picked.length ? '<p>No matching results.</p>' : '');
  }
  q.oninput = kind.onchange = origin.onchange = () => draw(0);
  $('#prev14').onclick = () => draw(pg - 1);
  $('#next14').onclick = () => draw(pg + 1);
  csvButton($('#csv14'), 'HiMOHub_molecular_index', () => picked.map(t => ({
    project: t.project,
    method: t.assay,
    contrast: t.name,
    site: t.site,
    origin: t.source,
    features: t.rows,
    key: t.key
  })));
  draw(+(par.get('page') || 0));
}
async function landscape14(par, token) {
  const m = await (mapCache14 ??= get('/api/landscape'));
  if (token !== epoch) return;
  use(main, '<article id="heat14"><div class="bar"><input class="grow" type="search" aria-label="Filter programs" placeholder="Program name, gene or theme" id="mq"><select id="ml" aria-label="Data layer"><option value="classesScore">33 cell classes</option><option value="subtypes">176 named subtypes</option><option value="site">56 disease–site comparisons</option></select><button id="mc">Clear</button><a class="btn" href="/maps/landscape.xlsx">Download XLSX</a></div><div id="mapSummary"></div><div id="legend14"></div><div id="matrix14"></div><div class="hover14" hidden></div></article>');
  const box = $('#matrix14'),
    q = $('#mq'),
    mode = $('#ml'),
    note = $('#mapSummary'),
    tip = $('.hover14');
  q.value = par.get('q') || '';
  if (['classesScore', 'subtypes', 'site'].includes(par.get('layer'))) mode.value = par.get('layer');
  function draw() {
    let sub = mode.value === 'subtypes',
      bulk = mode.value === 'site',
      width = sub ? 22 : bulk ? 21 : 29;
    const cols = sub ? m.clusters.map(x => x[1]) : bulk ? m.tissues : m.classes;
    const ids = m.labels.map((_, i) => i).filter(i => (m.labels[i] + ' ' + m.genes[i] + ' ' + m.allGenes[i] + ' ' + m.themes[i]).toLowerCase().includes(q.value.toLowerCase().trim()));
    const mx = bulk ? 6 : 2,
      grid = m[mode.value];
    const color = t => {
      if (t == null) return '#d7dfe6';
      const stop = t >= 0 ? [177, 43, 66] : [32, 87, 141],
        p = Math.min(1, Math.abs(t) / mx);
      return 'rgb(' + stop.map(v => Math.round(255 * (1 - p) + v * p)).join(',') + ')';
    };
    note.textContent = ids.length + ' programs · ' + (bulk ? 'q < 0.05' : 'Row scores standardized across ' + (sub ? 'subtypes' : 'cell classes'));
    $('#legend14').innerHTML = (bulk ? 'Signed −log₁₀ q' : 'Row z score') + ' &nbsp; −' + mx + ' <i></i> ' + mx + ' &nbsp; <em></em> Unavailable';
    box.innerHTML = '';
    if (!ids.length) {
      box.textContent = 'No matching programs.';
      return;
    }
    const gridBox = el('div', '', 'matrixGrid');
    gridBox.style.setProperty('--cw14', width + 'px');
    gridBox.style.width = 299 + cols.length * width + 'px';
    const header = el('div', '<b>Program</b>' + cols.map((t, j) => '<span style="border-bottom:4px solid ' + (sub ? e(m.clusters[j][4]) : 'transparent') + '">' + e(t) + '</span>').join(''), 'mh14');
    if (sub) {
      header.style.height = '255px';
      header.querySelectorAll('span').forEach((el, j) => {
        el.title = cols[j];
        Object.assign(el.style, {
          maxHeight: '247px',
          overflow: 'hidden',
          textOverflow: 'ellipsis',
          fontSize: '12px'
        });
      });
    }
    gridBox.append(header);
    for (let i of ids) {
      let row = el('div', '', 'mr14');
      row.innerHTML = '<b title="' + e(m.labels[i]) + '">' + e(m.labels[i]) + '</b>' + grid[i].map((v, j) => '<span data-i="' + i + '" data-j="' + j + '" style="background:' + color(v) + '"></span>').join('');
      gridBox.append(row);
    }
    box.append(gridBox);
    box.onpointermove = ev => {
      const i = ev.target.dataset.i,
        j = ev.target.dataset.j;
      if (i == null) {
        tip.hidden = true;
        return;
      }
      let val = grid[i][j];
      let label = cols[j];
      tip.innerHTML = '<b>' + e(m.labels[i]) + '</b><br>' + e(label) + '<br>' + e(m.genes[i].replaceAll('|', ', ')) + '<br>' + (val === null ? 'No estimate' : bulk ? 'Replication q = ' + disp(m.siteQ[i][j]) : 'z = ' + Number(val).toFixed(3) + (sub ? ' · ' + fmt(m.cover[i][j]) + ' scored profiles' : '')) + '<br>Discovery source groups · ' + m.sources[i];
      tip.hidden = false;
      tip.style.left = Math.max(5, Math.min(innerWidth - tip.offsetWidth - 10, ev.clientX + 14)) + 'px';
      tip.style.top = Math.max(5, Math.min(innerHeight - tip.offsetHeight - 10, ev.clientY + 14)) + 'px';
    };
    box.onpointerleave = box.onscroll = () => tip.hidden = true;
  }
  q.oninput = mode.onchange = draw;
  $('#mc').onclick = () => {
    q.value = '';
    draw();
  };
  draw();
}
function showDocs14() {
  use(main, `<article class="manual"><h2>Project analysis</h2>
 <p>Use <a href="#datasets?status=atlas">Dataset</a> to open one of 260 independently processed single-cell or single-nucleus studies. Each project has its own expression matrix, variable genes, PCA, cell neighborhoods, Leiden partition and UMAP. In larger projects, up to 20,000 project-specific landmarks define the graph, with projection of other profiles using ten neighbors. The display uses up to 30,000 fixed points. Group summaries and markers use all eligible profiles in the project. Atlas cell types and subtypes use individual profile labels. Project cell types pool Leiden clusters with the same dominant atlas type.</p>
 <p>Marker analyses compare each named group with the remaining profiles in the same project. Patient-level contrasts are shown separately. A mixed study is counted in both modality filters.</p>
 <h2>Study results</h2><p><a href="#analysis">Filter projects by completed analysis</a>. Proportions and expression contrasts use donors. Check the study arms and paired design before comparing effects. Volcano plots use −log₁₀(P) on the vertical axis. Color by raw P (default cutoff 0.05) for exploration or by BH q for multiple-testing correction. Inferred regulator scores use target expression. Pseudotime is relative to the labelled root of a connected lineage within a study. It does not measure elapsed time or prove a transition.</p>
 <h2>Evidence by gene</h2><p><a href="#evidence?gene=STAT1">Search by gene symbol</a> to retrieve original tables. The median of matching rows is an index for browsing. Units are assay-specific. Program ranks summarize genes within one table. The <a href="#analysis?show=extra">file summaries</a> describe available measurements and are separate from fitted models.</p>
 <h2>Molecular datasets</h2><p>For a feature-level plot or a table, choose a project in <a href="#assays">Multi-omics</a>. Recomputed bulk contrasts, original project effects and genetic summaries can refer to the same project. Each table retains its measurement scale. Original q values are retained where available. Within-contrast BH values are labeled q_recomputed. SNP summaries use the source association statistic. Only projects with matched assay and accession are linked directly in the registry.</p>
 <p><a href="/latest/Study_directory_17.xlsx">Download the project directory</a> with accession, registry assay, available results, source URLs and unresolved records.</p>
 <h2>Programs</h2><p>The <a href="#landscape">program landscape</a> displays all 85 signatures. Missing measurements are shaded. The label CHI3L2-associated response refers to the earlier astrocyte inflammatory response gene set. A score in tissue does not identify its cell of origin.</p>
 <h2>Offline processing and live queries</h2><p>Study maps, marker tables, molecular tests, recurrence models and cross-study contrasts are computed offline. Gene coloring, program overlays, distribution plots, multi-gene summaries and feature filters use local indexed data at query time. Query tools search the resulting tables and can recompute the sign test for the tissue and blood comparison, including after omitting a disease.</p>
 <h2>Gene sets and enrichment</h2><p><a href="#datasets?id=19&plot=signature&group=lineage&gene=STAT1,IFIT1,ISG15">Gene set</a> computes mean expression across 2 to 8 genes in each profile with all genes measured. Pearson correlation uses the first two genes. Groups of fewer than three profiles and constant genes have no correlation estimate. <a href="#datasets?id=19&plot=enrich">Enrichment</a> reports precomputed overlaps of donor differential gene lists with the 85 atlas programs. Both directions are tested separately and adjusted together within a model.</p>
 <h2>Feature and genomic interval search</h2><p>File summaries retain the submitted identifiers. Use an exact label, such as a probe ID, in the study browser. Signal tracks report mean coverage and BED files report overlaps per window. Start is inclusive and end is exclusive. An interval may overlap consecutive windows. Equal start and end positions are treated as one-base points at the supplied position. Variant summaries use submitted chromosome and base_pair_location values. Check the genome build and coordinate convention in the original study before combining files.</p>
 <h2>Within-study analyses</h2>
<p><a href="#analysis?show=groups">Sample groups</a> splits each of the 260 studies by tissue, condition, reference, inflammation, treatment and technology where available. Select a cell type or subtype, enter up to eight gene symbols or pick a measured program. Donor medians require at least three eligible donor codes. The parent population is the denominator for subtype fractions.</p>
<p><a href="#analysis?show=pairs">Matched donors</a> compares sample groups from the same project and technology. Choose a pair of groups to see changes in cell composition and program activity. Open Test genes or a program to compute a new paired contrast for a cell type or subtype. The resulting q values cover that query only. Check the group labels for sampling site and time. Paired identifiers alone cannot establish simultaneous sampling. BH q covers the entire comparison, global q all 17,035 tests.</p>
<p>In <a href="#assays?key=b1">Feature list and enrichment</a>, enter exact labels separated by commas. For eligible tables, compare upregulated and downregulated gene sets against measured program genes.</p>
<h2>Cellular sources across tissues</h2>
<p>Choose a program in <a href="#tables?fig=F2&amp;family=Early+response">Program families</a> to see its genes and the studies supporting each gene. <a href="#tables?fig=S76&amp;source=S100+response">Compare cellular sources</a> estimates the share of program RNA contributed by each cell class in a tissue. The share depends on both cell abundance and expression.</p>
<h2>Comparing tissues and treatment responses</h2>
<p>Compare <a href="#tables?fig=F3&amp;groups=Both">blood and tissue profiles</a>, examine <a href="#tables?fig=F4&amp;table=Regional_adjusted">regional differences within individuals</a> or inspect <a href="#tables?fig=S77&amp;table=Source27_paired">paired treatment changes</a>.</p>
<h2>Source data</h2>
<p>Choose a topic and analysis in <a href="#tables">Source data</a>. Filter rows by gene, program or study and export the selection. Use <a href="#download">Download &amp; API</a> for workbooks, full tables and programmatic access.</p>
 <h2>API examples</h2><p><a href="/api/results16?view=paper&amp;fig=S50">Paired treatment results</a> · <a href="/api/results16?view=paper&fig=F4">Regional comparisons</a> · <a href="/api/results16?view=features&idx=1841">CpG summaries</a></p><p><a href="/api/study14?id=13&amp;view=info">Study metadata</a> · <a href="/api/study14?id=13&amp;view=expression&amp;group=lineage&amp;gene=CD3D,CD4">Grouped gene expression</a> · <a href="/api/omics14?view=table&amp;key=b1&amp;q=TNF">Molecular results</a> · <a href="/api/landscape">Program matrix</a> · <a href="#download">Downloads</a></p></article>`);
}
