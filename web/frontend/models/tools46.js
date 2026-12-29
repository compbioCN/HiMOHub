'use strict';

window.himo46 = (() => {
  const palette = HimoPalette;
  const nav = [['analysis', 'Study analyses', '/analysis'], ['comp', 'Group comparisons', '/comparisons'], ['rna', 'Spatial RNA', '/spatial'], ['protein', 'Spatial protein', '/spatial-protein'], ['omics', 'Molecular assays', '/tools'], ['replication', 'Program evidence', '/replication'], ['evidence', 'Study coverage', '/evidence']];
  const menu = active => window.hub58 ? window.hub58.section(active) : '<nav class="nav46" aria-label="Analysis tools">' + nav.map(([k, t, p]) => a30(p, t, k === active ? 'current' : '')).join('') + (active === 'download' ? a30('/documentation#api', 'API documentation') : '') + '</nav>';
  const title = (text, tab, info, html) => start30(text, menu(tab) + info, '<div class="h46">' + html + '</div>');
  const nf = v => v == null ? '—' : typeof v !== 'number' ? String(v) : !v ? '0' : Math.abs(v) < .001 ? v.toExponential(2) : fmt(+v.toPrecision(4));
  const link = (url, text) => /^https?:\/\//.test(url) ? a30(url, text) : '';
  const metrics = entries => '<dl class="metrics46">' + entries.map(([k, v]) => `<div><dt>${e(k)}</dt><dd>${e(v)}</dd></div>`).join('') + '</dl>';
  const sid = x => String(x).replace(/^专题资源\//, '').replace(/^GEO\//, '');
  const compURL = x => x.link + '&' + new URLSearchParams({
    mode: 'contrast',
    field: x.field,
    a: x.a,
    b: x.b,
    selected: x.key
  });
  const toolURL = (view, dataset) => ur('/tools', {
    view,
    dataset
  });
  async function links(t, where) {
    if (!where) return;
    const additions = [];
    const name = sid(t.project);
    if ((window.replicated48 || []).includes(name)) additions.push(b30(ur('/replication', {
      project: name
    }), 'Program evidence'));
    if (['GSE234713', 'GSE283625', 'GSE314158'].includes(name)) additions.push(b30(ur('/spatial-protein', {
      project: name
    }), 'Spatial protein', 'primary'));
    if (t.contrast44) additions.push(b30(ur('/comparisons', {
      idx: t.idx
    }), 'All group comparisons'));
    const tools = cat.special46?.[t.idx] || [];
    for (const c of tools) additions.push(b30(toolURL(c.view, c.id), c.title, 'primary'));
    if (additions.length) where.insertAdjacentHTML('beforeend', '<div class="row30 links46">' + additions.join('') + '</div>');
  }
  function bars(elm, entries, key, label, fn) {
    const vals = entries.filter(x => Number.isFinite(x[key])).slice(0, 14);
    if (!vals.length) return;
    const lo = Math.min(0, ...vals.map(x => x[key])),
      hi = Math.max(0, ...vals.map(x => x[key]));
    const margin = Math.min(305, Math.max(112, Math.max(...vals.map(r => String(r[label]).length)) * 7.5 + 21));
    const X = v => margin + (v - lo * 1.04) * (624 - margin) / ((hi - lo) * 1.04 || 1),
      Y = j => 16 + 24 * j;
    const end = Y(vals.length) - 12;
    let svg = lo < 0 && hi > 0 ? line30(X(0), 1, X(0), end, '#73879a') : '';
    vals.forEach((r, j) => {
      const v = r[key],
        n = String(r[label] ?? ''),
        y = Y(j);
      svg += `<g><title>${e(n)}</title>${tx30(margin - 9, y, tip30(n, 39), 'end')}</g>` + rect30(Math.min(X(0), X(v)), y - 11, Math.abs(X(v) - X(0)), 13, v < 0 ? palette.red : palette.blue, n + ' · ' + nf(v), window.plotFrame61.bar) + tx30(634, y, nf(v));
    });
    svg += window.plotFrame61.svg(margin, 1, 624 - margin, end - 1);
    plot30(elm, svg30(716, end + 3, svg), fn);
  }
  async function omics() {
    const {
      tools
    } = await get('/api/omics46?view=meta');
    const tool = tools.find(x => x.view === par.get('view')) || tools[0];
    const names = Object.fromEntries(tools.map(t => [t.view, t.title]));
    title('Molecular assays', 'omics', '', nav30(tools.map(t => [t.view, t.title, toolURL(t.view)]), tool.view) + `<p>${e(tool.description)}</p><form id="oq46" class="filters46">${sel('dataset', 'Study and contrast', options(tool.datasets.map(t => [t.id, t.label])))}
    <label id="f46"><span>Filter</span><select name="filter"></select></label>
    <label>Find in results<input type="search" maxlength="120" name="search"></label>
    <button class="primary">Search</button></form><div id="result" aria-live="polite"></div>`);
    const form = $('#oq46'),
      {
        dataset,
        filter,
        search
      } = form.elements,
      out = $('#result');
    val30(form);
    let seq = 0;
    async function update(offset = 0, initial = false) {
      let id = ++seq;
      const q = {
        view: tool.view,
        dataset: dataset.value,
        filter: initial ? par.get('filter') || '' : filter.value,
        search: search.value.trim(),
        offset,
        limit: 20
      };
      out.textContent = 'Loading measurements…';
      try {
        const z = await get(ur('/api/omics46', q));
        if (id !== seq) return;
        history.replaceState(null, '', ur('/tools', {
          ...q,
          limit: null,
          offset: offset || null
        }));
        $('#f46').hidden = !z.filters?.length;
        $('#f46 span').textContent = z.filterLabel || 'Filter';
        filter.innerHTML = opts((z.filters || []).filter(v => v !== ''), 'All');
        filter.value = q.filter;
        search.placeholder = z.placeholder || 'Search';
        const d = z.dataset,
          map = Object.fromEntries(z.columns.map(c => [c.key, c.label])),
          plot = z.plot;
        const url = d.idx != null ? cat.byId[d.idx] : null;
        out.innerHTML = `<div class="line46"><h2>${e(z.title || names[tool.view])}</h2>${url ? a30(projectURL(url), sid(d.project)) : e(sid(d.project))} ${link(d.url, 'Source record')}<span></span>${z.total ? b30(ur('/api/omics46/download', {
          ...q,
          limit: null,
          offset: null
        }), 'Download filtered TSV') : ''}</div>
      <div class="pair46"><article><h3>${e(plot.title)}</h3><div id="obars46"></div></article>
       <article class="method46"><h3>Analysis</h3><p>${e(z.method)}</p><p>${e(z.caution)}</p><p>${e(z.source)}</p></article></div>
      <div class="line46"><strong>${fmt(z.total)} matching rows</strong><span></span>${pager30(z.total, Math.floor(offset / 20), 20)}</div>
      ${z.total ? table30(map, z.rows) : '<p>No results match this selection. Clear the filter or search term.</p>'}`;
        bars($('#obars46'), z.rows, plot.value, plot.label, tool.view);
        for (const b of all('[data-page]', out)) b.onclick = () => update(Number(b.dataset.page) * 20);
      } catch (err) {
        if (seq === id) err30(out, err);
      }
    }
    form.onsubmit = ev => {
      ev.preventDefault();
      update();
    };
    filter.onchange = () => update();
    dataset.onchange = () => {
      filter.innerHTML = '';
      search.value = '';
      update();
    };
    await update(Math.max(0, parseInt(par.get('offset')) || 0), true);
  }
  async function comparisons() {
    const rows = await get('/v46/contrasts.json'),
      wanted = par.get('idx');
    const initial = wanted ? rows.filter(r => r.idx === Number(wanted)) : rows;
    const optionsFor = (key, vals) => opts(unq(vals.map(r => r[key])), 'All');
    title('Group comparisons', 'comp', `<p>${fmt(rows.length)} group pairs across ${fmt(new Set(rows.map(r => r.idx)).size)} study records. Differences are group 1 minus group 2.</p>`, `<div class="line46"><h2>${wanted && initial.length ? e(sid(initial[0].project)) : 'Study comparisons'}</h2>${wanted ? a30('/comparisons', 'All studies') : ''}<span></span>${b30('/v46/contrasts.tsv', 'Comparison index')}</div>
    <form id="cq46" class="filters46">${sel('assay', 'Assay', optionsFor('assay', initial))}${sel('group', 'Compare by', optionsFor('field', initial))}
    ${sel('design', 'Design', options([['', 'All'], ['paired', 'Complete pairs'], ['donor', 'Independent donor codes'], ['column', 'Sample-level estimates']]))}
    ${sel('tested', 'Result', options([['', 'All'], ['valid', 'Testable rows'], ['ora', 'Enrichment available'], ['none', 'No testable rows']]))}</form>
    <label class="distinct46"><input type="checkbox" id="collapse46"> Show one comparison per distinct design</label><div id="csum46"></div><details><summary>Counting samples and designs</summary>Unlinked measurements can include technical replicates. Distinct designs count each sample partition once per matrix.</details><div id="ctab46"></div>`);
    const form = $('#cq46');
    val30(form);
    const show = () => {
      const {
        assay,
        group,
        design,
        tested
      } = Object.fromEntries(new FormData(form));
      let vals = initial.filter(x => (!assay || x.assay === assay) && (!group || x.field === group) && (!design || design === (x.paired ? 'paired' : x.missing ? 'column' : 'donor')) && (!tested || (tested === 'none' ? !x.tested : tested === 'valid' ? x.tested : x.ora_libs)));
      if ($('#collapse46').checked) {
        const marked = new Set();
        vals = vals.filter(v => !marked.has(v.design) && marked.add(v.design));
      }
      const n = fn => fmt(vals.filter(fn).length);
      $('#csum46').innerHTML = metrics([['Group pairs', fmt(vals.length)], ['Distinct designs', fmt(new Set(vals.map(x => x.design)).size)], ['Paired', n(x => x.paired)], ['Enrichment available', n(x => x.ora_libs)]]);
      pages30($('#ctab46'), vals, {
        project: 'Project',
        assay: 'Assay',
        field: 'Compare by',
        a: 'Group 1',
        b: 'Group 2',
        n1: 'N₁',
        n2: 'N₂',
        paired: 'Units',
        tested: 'Tested',
        hits: 'q < 0.05',
        open: 'Results'
      }, {
        a: t => e(window.clean48(t.a)),
        b: t => e(window.clean48(t.b)),
        project: t => a30(t.link, shortid(t.project)),
        paired: t => t.paired ? 'Pairs' : [3148, 1787].includes(+t.idx) ? 'Samples' : +t.idx === 1803 ? 'Specimens' : [1837, 1838, 2160].includes(+t.idx) ? 'Libraries' : +t.idx === 1431 ? 'Arrays' : t.missing ? 'Measurements' : 'Donors',
        open: t => t.tested ? a30(compURL(t), 'Open') : 'No variance or too few values'
      }, 'Group_comparisons', 12);
    };
    form.onchange = show;
    $('#collapse46').onchange = show;
    show();
  }
  async function evidence() {
    const {
      assays,
      records,
      donors
    } = await get('/v46/evidence.json');
    const clinical = await get('/v46/studies.json');
    const current = par.get('tab') || 'assays';
    title('Study coverage', 'evidence', '<p>One project can contribute several assays. A project ID can refer to part of a cohort or to a collection of studies.</p>', nav30([['assays', 'By assay', '/evidence'], ['study', 'Atlas sources', '/evidence?tab=study'], ['cells', 'Clinical groups', '/evidence?tab=cells'], ['models', 'Donor comparisons', '/evidence?tab=models']], current) + `<div class="line46"><h2>${['models', 'cells'].includes(current) ? 'Cell and nucleus studies' : 'Manuscript and portal'}</h2><span></span>${['models', 'cells'].includes(current) ? b30('/v46/clinical_groups.zip', 'Clinical groups ZIP') : ''}${b30('/v46/coverage46.xlsx', 'Download workbook')}</div><div id="etab46"></div>`);
    let root = $('#etab46');
    if (current === 'assays') {
      root.innerHTML = metrics([['Manuscript records', '624'], ['Project IDs', '621'], ['Portal records', fmt(cat.rows.length)], ['Project IDs', fmt(new Set(cat.rows.map(x => x.project)).size)]]) + `<p>Supplementary Tables 4 and 7 list the study registrations and additional methylation analyses. Here, the manuscript column counts the project and assay combinations used in quantitative analyses. The portal catalogue groups each record by its primary assay. For 610 records, the accession and assay match. Six additional measurements share an accession with another assay. Eight sources were used separately.</p>
   ${table30({
        assay: 'Assay',
        paper: 'Manuscript',
        visible: 'Portal catalogue',
        direct: 'Direct match',
        linked: 'Other assay',
        external: 'Separate source',
        matrix_or_map: 'Matrix or map',
        result_only: 'Summary only'
      }, assays, {
        assay: r => r.paper ? a30(ur('/evidence', {
          tab: 'study',
          assay: r.assay
        }), r.assay) : e(r.assay),
        visible: r => r.protein_views ? a30('/spatial-protein', '0 · 3 linked views') : r.visible ? a30(ur('/datasets', {
          assay: r.assay
        }), fmt(r.visible)) : '0'
      })}
    <p>${a30('/spatial-protein', 'Spatial protein')} measurements are linked to three spatial RNA records. Their fields are available independently without duplicating project IDs. Matrix and summary counts describe the portal catalogue.</p>`;
    } else if (current === 'models') {
      root.innerHTML = '<div class="bar30">' + b30('/analysis?tool=models', 'Find RNA references', 'references243') + '<span>Browse fitted populations and donor counts</span></div>' + metrics([['Projects', fmt(new Set(donors.map(d => d.id)).size)], ['Donor contrasts', fmt(donors.length)], ['Paired contrasts', fmt(donors.filter(d => +d.paired).length)], ['Population models', fmt(donors.reduce((s, d) => s + Number(d.models), 0))]]) + `<p>Each row compares the first group with the reference in one tissue and assay. N counts donor codes before population-specific filtering. The same participants can appear in multiple rows. Study controls can include other diagnoses.</p>
     <form id="dmod46" class="bar30">${sel('design', 'Design', options([['', 'All'], ['1', 'Paired'], ['0', 'Independent groups']]))}${sel('assay', 'Assay', options([['', 'All'], ['cell', 'scRNA'], ['nucleus', 'snRNA']]))}${sel('set', 'Coverage', options([['', 'All contrasts'], ['1', 'New comparisons'], ['0', 'Previous comparisons']]))}</form>
     <div id="modelrows46"></div>`;
      const form = $('#dmod46');
      val30(form);
      form.onchange = () => {
        const {
          design,
          assay,
          set
        } = Object.fromEntries(new FormData(form));
        pages30($('#modelrows46'), donors.filter(x => (!design || x.paired === design) && (!assay || x.modality === assay) && (!set || x.added === set)), {
          project: 'Project',
          case: 'Group 1',
          reference: 'Reference',
          tissue: 'Tissue',
          modality: 'Assay',
          case_donors: 'N₁',
          reference_donors: 'N₂',
          paired: 'Design',
          models: 'Models',
          open: 'Results'
        }, {
          project: r => studyLink(+r.id, {
            tab: 'composition'
          }),
          modality: r => r.modality === 'cell' ? 'scRNA' : 'snRNA',
          paired: r => +r.paired ? 'Paired' : 'Independent',
          open: r => a30(r.open, 'Compare')
        }, 'Donor_comparisons', 12);
      };
      form.onchange();
    } else if (current === 'cells') {
      const count = k => fmt(clinical.filter(t => t[k]).length);
      root.innerHTML = metrics([['Projects', fmt(clinical.length)], ['Clinical groups', count('grouped')], ['With donor DE', count('de')], ['With abundance tests', count('abundance')]]) + '<p>The manuscript linked 15,801,573 profiles to donors. Updated annotations link 16,668,227 of the same 23,031,807 profiles. Donor inference also requires independent biological replicates, an eligible contrast and enough expression profiles in a comparable tissue and cell population. In 91 grouped projects donor codes could not be linked. Another 19 lack comparable groups, sufficient replication or tissue information. Only 56 projects explicitly identify a healthy group.</p><details class="more46"><summary>How donor IDs are counted</summary><p>The original 3,643 donor codes include 75 that occur in two projects and 39 in three. Counting each code once per project gives 3,796 entries. The current portal adds 141 local codes across 16 projects. These 3,937 entries can include the same person more than once.</p></details><div id="elist46"></div>';
      pages30($('#elist46'), clinical, {
        project: 'Project',
        profiles: 'Profiles',
        donors: 'Donor IDs',
        grouped: 'Clinical groups',
        contrasts: 'Contrasts',
        models: 'Models',
        reason: 'Design notes'
      }, {
        project: r => studyLink(r.id, {
          tab: r.de ? 'genes' : 'groups'
        }),
        grouped: r => r.grouped ? 'Yes' : '—'
      }, 'Clinical_designs', 15);
    } else {
      root.innerHTML = `<form class="bar30" id="match46">${sel('assay', 'Assay', opts(assays.filter(r => r.paper).map(r => r.assay), 'All'))}${sel('match', 'Match', opts(['Direct match', 'Other assay', 'Separate source'], 'All'))}</form><div id="elist46"></div>`;
      const form = $('#match46');
      val30(form);
      form.onchange = () => {
        const {
          assay,
          match
        } = Object.fromEntries(new FormData(form));
        pages30($('#elist46'), records.filter(x => (!assay || x.assay === assay) && (!match || x.match === match)), {
          project: 'Project',
          assay: 'Manuscript assay',
          registered: 'Catalogue assay',
          match: 'Match',
          evidence: 'Analysis',
          source: 'Record'
        }, {
          project: r => r.open ? a30(r.open, shortid(r.project)) : e(shortid(r.project)),
          source: r => link(r.source, 'Source')
        }, 'Study_sources', 12);
      };
      form.onchange();
    }
  }
  function renderMaps(z, study) {
    const f = z.field,
      pts = z.points,
      label = z.target,
      dual = ['Other', 'CD45 high', label + ' high', 'Both high'];
    const cols = ['#dbe5ef', palette.blue, palette.yellow, palette.red];
    const xs = pts.map(p => p[0]),
      ys = pts.map(p => p[1]),
      l = Math.min(...xs),
      t = Math.min(...ys);
    const scale = 374 / Math.max(Math.max(...xs) - l, Math.max(...ys) - t, 1);
    const ox = 200 - scale * (Math.max(...xs) - l) / 2,
      oy = 200 - scale * (Math.max(...ys) - t) / 2;
    const coords = pts.map(([x, y]) => [ox + scale * (x - l), oy + scale * (y - t)]);
    const tip = $('#pTip46'),
      canvases = all('#maps46 canvas');
    const rad = pts.length < 1400 ? 3 : pts.length < 4000 ? 2 : 1.55;
    function draw(j, index = -1) {
      const cv = canvases[j],
        c = cv.getContext('2d');
      c.setTransform(2, 0, 0, 2, 0, 0);
      c.fillStyle = '#fff';
      c.fillRect(0, 0, 400, 400);
      for (let i = 0; i < pts.length; i++) {
        const v = pts[i][4 + j],
          [x, y] = coords[i];
        c.fillStyle = j === 2 ? cols[v] : palette.mix(v > 0 ? '#f7f6f3' : '#f5f7fa', v > 0 ? palette.red : palette.blue, Math.min(1, Math.abs(v) * .5));
        c.beginPath();
        c.arc(x, y, rad, 0, 2 * Math.PI);
        c.fill();
      }
      if (index >= 0) {
        const [x, y] = coords[index];
        c.strokeStyle = '#0b142e';
        c.lineWidth = 1.7;
        c.beginPath();
        c.arc(x, y, rad + 4, 0, 2 * Math.PI);
        c.stroke();
      }
    }
    const hint = 'Point to a cell to read both log₂ fluorescence values at the same position.';
    tip.textContent = hint;
    let last = -1;
    function show(i) {
      if (i === last) return;
      last = i;
      tip.textContent = i === -1 ? hint : `x ${nf(pts[i][0])}   ·   y ${nf(pts[i][1])}   ·   CD45 ${nf(pts[i][2])}   ·   ${label} ${nf(pts[i][3])}   ·   ${dual[pts[i][6]]}`;
      canvases.forEach((c, j) => draw(j, i));
    }
    canvases.forEach((cv, j) => {
      draw(j);
      cv.onpointerleave = () => show(-1);
      cv.onpointermove = ev => {
        const b = cv.getBoundingClientRect(),
          x = 400 * (ev.clientX - b.left) / b.width,
          y = 400 * (ev.clientY - b.top) / b.height;
        let ix = -1,
          best = 90;
        coords.forEach(([a, b], i) => {
          let d = (a - x) ** 2 + (b - y) ** 2;
          if (d < best) {
            best = d;
            ix = i;
          }
        });
        show(ix);
      };
    });
    $('#pExport46').onclick = () => {
      const cv = document.createElement('canvas');
      cv.width = 2480;
      cv.height = 990;
      const c = cv.getContext('2d');
      c.fillStyle = 'white';
      c.fillRect(0, 0, cv.width, cv.height);
      c.fillStyle = 'black';
      c.font = 'bold 32px Arial';
      c.fillText(`${z.project}   ·   ${f.group}   ·   #${f.record}   ·   Field ${f.fov}   ·   ${fmt(f.cells)} cells`, 30, 42);
      c.font = '28px Arial';
      canvases.forEach((canvas, j) => {
        c.fillText(canvas.getAttribute('aria-label'), 30 + j * 816, 100);
        c.drawImage(canvas, 20 + j * 816, 108);
      });
      for (let x of [40, 856]) {
        const g = c.createLinearGradient(x, 0, x + 430, 0);
        g.addColorStop(0, palette.blue);
        g.addColorStop(.5, '#f6f7f8');
        g.addColorStop(1, palette.red);
        c.fillStyle = g;
        c.fillRect(x, 918, 430, 16);
        c.fillStyle = 'black';
        c.fillText('−2', x, 968);
        c.fillText('0', x + 208, 968);
        c.fillText('+2 SD', x + 391, 968);
      }
      dual.forEach((t, i) => {
        let x = 1670 + i % 2 * 364,
          y = 910 + Math.floor(i / 2) * 42;
        c.fillStyle = cols[i];
        c.fillRect(x, y, 24, 24);
        c.fillStyle = 'black';
        c.fillText(t, x + 35, y + 24);
      });
      cv.toBlob(blob => dl(f.id + '_' + label + '.png', blob, 'image/png'));
    };
  }
  async function protein() {
    const meta = await get('/api/spatial46?view=meta');
    title('Spatial protein', 'protein', `<p>CosMx fluorescence · ${fmt(meta.totals.cells)} segmented cells in ${meta.totals.fields} fields across ${meta.totals.projects} studies</p>`, `<form id="pf46" class="filters46">${sel('project', 'Study', options(meta.projects.map(s => [s.project, s.title + ' · ' + s.project])))}
    ${sel('target', 'Partner of CD45', '')}${sel('record', 'Specimen group', '')}${sel('field', 'Field of view', '')}</form>
    <div id="pResults46" aria-live="polite"></div>`);
    let serial = 0,
      cache;
    const form = $('#pf46'),
      {
        project,
        target,
        field,
        record
      } = form.elements,
      out = $('#pResults46');
    const groups = z => unq(z.fields.map(r => r.group));
    function populate(z) {
      field.innerHTML = options(z.fields.filter(v => v.group === record.value).map(v => [v.id, `#${v.record} · FOV ${v.fov} · ${fmt(v.cells)} cells`]));
    }
    async function update(q) {
      const ticket = ++serial;
      out.textContent = 'Loading field…';
      try {
        const z = await get(ur('/api/spatial46', q));
        if (ticket !== serial) return;
        cache = z;
        const f = z.field,
          s = z.summary,
          st = z.projects.find(t => t.project === z.project),
          p = z.target;
        history.replaceState(null, '', ur('/spatial-protein', {
          project: z.project,
          target: p,
          field: f.id
        }));
        project.value = z.project;
        target.innerHTML = opts(st.targets);
        target.value = p;
        record.innerHTML = opts(groups(z));
        record.value = f.group;
        populate(z);
        field.value = f.id;
        out.innerHTML = `<div class="line46"><h2>${e(f.group)} · #${f.record} · Field ${f.fov}</h2><strong>${fmt(f.cells)} cells</strong>
     <span></span>${link(st.url, 'GEO')}${link(st.paper_url, 'Article')}${link(f.url, 'Source file')}${a30('/assay?idx=' + st.idx, 'Spatial RNA')}<button id="pExport46">Download PNG</button></div>
     <section id="maps46">${['CD45', p, 'Co-localization'].map((t, j) => `<article><h3>${e(t)}</h3><canvas width="800" height="800" aria-label="${e(t)}"></canvas>
     ${j === 2 ? `<div class="colors46">${['Other', 'CD45 high', p + ' high', 'Both high'].map((name, k) => `<span><i style="background:${['#dbe5ef', palette.blue, palette.yellow, palette.red][k]}"></i>${e(name)}</span>`).join('')}</div>` : '<div class="grad46"><span>−2</span><span>0</span><span>+2 SD</span></div>'}</article>`).join('')}</section>
     <p id="pTip46"></p>
     <div class="two46"><article><h3>Same cell · selected field</h3>
     ${metrics([['Spearman ρ', nf(f.rho)], ['Both high', fmt(f.both)], ['Expected', nf(f.expected)]])}
     <p>High denotes the top quartile of each signal within this field. Expected counts assume independent signals.</p>
     <h3>Neighbor signal · selected field</h3>${table30({
          name: 'Neighbor rank',
          h: 'CD45 high',
          l: 'CD45 low',
          d: 'Difference'
        }, [{
          name: '1–6',
          h: f.near_high,
          l: f.near_low,
          d: f.near
        }, {
          name: '19–24',
          h: f.far_high,
          l: f.far_low,
          d: f.far
        }])}</article>
     <article><h3>Near minus far · full study</h3><p>${st.units} ${e(st.unit)}s · ${fmt(st.fields)} fields · ${fmt(st.cells)} cells</p>
     <div id="nbars46"></div><p>Mean difference <b>${nf(s.delta)}</b> (95% CI ${nf(s.lo)} to ${nf(s.hi)}) · P = ${nf(s.p)} · BH q = ${nf(s.q)}</p></article></div>
     <details class="more46"><summary>Methods and interpretation</summary>${Object.values(z.methods).map(t => `<p>${e(t)}</p>`).join('')}</details>
     <h2>Specimens in this study</h2><div id="pspec46"></div>
     <h3>Downloads for all three studies</h3><div class="row30">${[['summary_protein.tsv', 'Study tests'], ['units.tsv', 'Analysis units'], ['specimens.tsv', 'Specimens'], ['fields.tsv', 'Fields'], ['cells.tsv.gz', 'Coordinates and signals'], ['sources.tsv', 'Sources']].map(([k, t]) => b30('/v46/' + k, t)).join('')}</div>`;
        renderMaps(z, st);
        const units = z.analysis_units.map(x => ({
          ...x,
          label: st.unit[0].toUpperCase() + st.unit.slice(1) + ' ' + x.record
        }));
        bars($('#nbars46'), units, 'delta', 'label', z.project + '_' + p + '_neighborhood');
        pages30($('#pspec46'), z.units, {
          record: 'Unit',
          group: 'Group',
          fields: 'Fields',
          cells: 'Cells',
          near: 'Near',
          far: 'Far',
          delta: 'Near − far',
          rho: 'Mean ρ',
          both_fraction: 'Both high (fraction)'
        }, {}, z.project + '_' + p + '_specimens', 15);
      } catch (err) {
        if (ticket === serial) err30(out, err);
      }
    }
    form.onsubmit = ev => ev.preventDefault();
    project.onchange = () => update({
      project: project.value
    });
    field.onchange = target.onchange = () => update({
      project: project.value,
      target: target.value,
      field: field.value
    });
    record.onchange = () => {
      populate(cache);
      field.onchange();
    };
    await update({
      project: par.get('project'),
      target: par.get('target'),
      field: par.get('field')
    });
  }
  return {
    menu,
    links,
    open: () => ({
      '/spatial-protein': protein,
      '/comparisons': comparisons,
      '/replication': () => window.programEvidence48(title),
      '/tools': omics,
      '/evidence': evidence
    })[path]()
  };
})();
