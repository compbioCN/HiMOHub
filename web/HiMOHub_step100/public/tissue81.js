'use strict';

window.tissue81 = async function () {
  const sites = ['Skin', 'Gut', 'Colon', 'Rectum', 'Ileum', 'Blood', 'PBMC', 'Lung', 'Airway', 'Gingiva', 'Periodontium', 'Oral mucosa', 'Synovium', 'Synovial fluid', 'Brain', 'Kidney', 'Liver'];
  const filters = {
    all: 'All samples',
    inflamed: 'Inflamed',
    lesional: 'Lesional',
    mucosa: 'Mucosa',
    inflamed_mucosa: 'Inflamed mucosa'
  };
  const inputSites = par.has('sites') ? par.get('sites').split(',').map(s => s.trim()) : ['Skin', 'Gut'];
  if (inputSites.includes('Muscle')) sites.push('Muscle');
  const selected = [...new Set(inputSites.filter(v => sites.includes(v)))];
  const fullExample = !['gene', 'sites', 'level', 'population', 'filter'].some(k => par.has(k));
  const gene = par.get('gene') ?? (fullExample ? 'IL7R' : '');
  const level = par.get('level') ?? 'lineage',
    filter = par.get('filter') ?? 'all';
  const pop = par.get('population') ?? (fullExample ? 'T cells' : '');
  let expand83 = par.get('subt83') === '1';
  const from85 = (() => {
    const source = par.get('from70');
    if (!source?.startsWith('/program-compare?') || source.length > 2100) return '';
    const dest = new URL(source, location.origin);
    return dest.origin === location.origin && dest.pathname === '/program-compare' ? dest.pathname + dest.search : '';
  })();
  const urlFor = (q, site, expanded = false) => ur('/analysis', {
    tool: 'tissue',
    from70: from85,
    ...q,
    site81: site,
    subt83: expanded && q.level === 'lineage' ? '1' : ''
  });
  const example = (gene, population, sites, filter = 'all') => a30(urlFor({
    gene,
    level: 'lineage',
    population,
    sites,
    filter
  }), gene + ' · ' + population);
  start30('Expression by tissue', (from85 ? a30(from85, '← Program comparison', 'back85') + ' · ' : '') + a30('/analysis', '← Study analyses'), '<div class="tissue81"><form id="t81form"><div class="inputs81">' + '<label>Gene' + sym30('gene', gene, 'One gene symbol') + '</label>' + sel('level', 'Annotation', opts([['lineage', 'Cell type'], ['subtype', 'Cell subtype']])) + sel('population', 'Population', '') + sel('filter', 'Sample labels', opts(Object.entries(filters))) + '</div>' + '<div class="sites81"><details id="t81sites"><summary>Tissues <span></span></summary>' + '<fieldset><legend>Select up to four tissues</legend>' + sites.map(s => '<label><input name="site" type="checkbox" value="' + e(s) + '"><span>' + e(s) + '</span></label>').join('') + '<button type="button" class="clear81">Clear</button></fieldset></details>' + '<button class="primary" type="submit">Compare</button></div></form>' + '<details class="examples81"><summary>Examples</summary><div class="bar30">' + example('IL7R', 'T cells', 'Skin,Gut') + example('S100A8', 'Monocytes / macrophages', 'Blood,Lung,Skin') + example('MUC2', 'Epithelial cells', 'Colon,Ileum') + '</div></details>' + '<div id="t81status" role="status"></div><div id="t81results"></div></div>');
  const f = $('#t81form'),
    field = f.elements,
    group = field.population,
    chooser = $('#t81sites');
  const out = $('#t81results'),
    status = $('#t81status');
  const names = k => Object.keys(k === 'lineage' ? cat.lineages : cat.subtypes).sort((a, b) => a.localeCompare(b));
  function populations(v = '') {
    const values = names(field.level.value);
    group.innerHTML = opts(values, 'Choose a population');
    group.value = values.includes(v) ? v : '';
  }
  field.level.value = level;
  field.filter.value = filter;
  populations(pop);
  field.gene.maxLength = 64;
  $('.examples81').open = matchMedia('(min-width: 820px)').matches;
  chooser.open = matchMedia('(min-width: 820px)').matches;
  const checks = all('input[name="site"]', f);
  function redraw() {
    for (const c of checks) {
      c.checked = selected.includes(c.value);
      c.disabled = !c.checked && selected.length >= 4;
    }
    chooser.querySelector('summary span').textContent = selected.length ? selected.join(' · ') : 'Choose 1–4';
  }
  redraw();
  let request = null,
    sequence = 0;
  function values() {
    return {
      gene: field.gene.value.trim().toUpperCase(),
      sites: selected.join(','),
      population: group.value,
      level: field.level.value,
      filter: field.filter.value
    };
  }
  function reset() {
    sequence++;
    request?.abort();
    window.View71?.clear();
    out.replaceChildren();
    status.textContent = '';
  }
  function edit() {
    reset();
    history.replaceState(null, '', urlFor(values()));
  }
  f.oninput = event => {
    const target = event.target;
    if (target.name === 'site') {
      if (target.checked && !selected.includes(target.value)) selected.push(target.value);
      if (!target.checked && selected.includes(target.value)) selected.splice(selected.indexOf(target.value), 1);
      redraw();
    }
    if (target.name === 'level') {
      const previous = group.value;
      populations(target.value === 'lineage' ? cat.subtypes[previous] : '');
    }
    edit();
  };
  $('.clear81').onclick = () => {
    selected.length = 0;
    redraw();
    edit();
    checks[0].focus();
  };
  function error(message, element) {
    status.textContent = message;
    status.className = 'error30';
    element?.focus();
  }
  async function run(site) {
    reset();
    const q = values(),
      turn = sequence;
    if (!q.gene || q.gene.length > 64 || /[,，;；\s]/.test(q.gene)) return error('Enter one atlas gene symbol.', field.gene);
    if (!q.level) return error('Choose a cell type or subtype annotation.', field.level);
    if (!q.population) return error('Choose a population for this annotation.', group);
    if (!q.filter) return error('Choose a sample label.', field.filter);
    if (!selected.length || selected.length > 4) {
      chooser.open = true;
      return error('Choose one to four distinct tissues.', chooser.querySelector('summary'));
    }
    history.replaceState(null, '', urlFor(q, site));
    request = new AbortController();
    status.className = '';
    status.textContent = 'Reading tissue-specific counts…';
    try {
      const response = await fetch(ur('/api/tissue81', q), {
        signal: request.signal
      });
      if (!response.ok) throw Error(response.status === 400 ? 'Check the atlas gene, population and tissue labels.' : 'The tissue query could not be completed. Please retry.');
      const data = await response.json();
      if (turn !== sequence) return;
      if (data.gene.toUpperCase() !== q.gene || data.sites.join(',') !== q.sites || data.population !== q.population || data.level !== q.level || !!data.inflamed !== q.filter.startsWith('inflamed') || !!data.mucosa !== q.filter.includes('mucosa') || !!data.lesional !== (q.filter === 'lesional')) {
        throw Error('The returned tissue selection has changed. Please retry.');
      }
      field.gene.value = data.gene;
      status.textContent = '';
      if (innerWidth < 820) chooser.open = false;
      render(data, q, site, turn);
    } catch (err) {
      if (sequence === turn) {
        out.replaceChildren();
        window.View71?.clear();
        error(err.message);
      }
    }
  }
  f.onsubmit = event => {
    event.preventDefault();
    run();
  };
  const pct = x => x == null ? '—' : x > 0 && x < .01 ? '<0.01%' : x > 99.99 && x < 100 ? '>99.99%' : x.toFixed(2) + '%';
  const projectLabel = x => x.startsWith('HCA/') ? 'HCA ' + x.slice(4, 12) : shortid(x);
  const count = (n, d) => fmt(n) + ' / ' + fmt(d);
  const missing = v => !v.projects ? 'No matching project' : !v.with_population ? 'Population absent' : !v.measured ? 'Gene not measured' : '';
  const projectState = r => !r.profiles ? 'Population absent' : !r.measured ? 'Gene not measured' : '';
  function strip(region, site) {
    const s = region.summary;
    if (!s.measured) return '<strong class="no81">' + e(missing(s)) + '</strong>';
    const x = p => 7 + 2.9 * p;
    const dots = region.rows.filter(r => r.measured).sort((a, b) => a.pct - b.pct);
    const lanes = [-20, -20, -20, -20, -20, -20, -20];
    const [lo, hi] = s.iqr_pct,
      m = s.median_project_pct;
    const desc = site + ' · ' + s.measured_projects + ' measured projects · median ' + pct(m) + ', IQR ' + pct(lo) + ' to ' + pct(hi);
    return '<svg role="img" aria-label="' + e(desc) + '" viewBox="0 0 304 69"><title>' + e(desc) + '</title>' + [0, 25, 50, 75, 100].map(p => '<path stroke="#d0dce8" d="M' + x(p) + ' 3v48"/><text x="' + x(p) + '" y="65" text-anchor="' + (!p ? 'start' : p === 100 ? 'end' : 'middle') + '">' + p + '%</text>').join('') + dots.map(r => {
      const pos = x(r.pct);
      let j = lanes.findIndex(left => pos - left > 6);
      if (j < 0) j = lanes.indexOf(Math.min(...lanes));
      lanes[j] = pos;
      return '<circle cx="' + pos + '" cy="' + (23 + [0, -6, 6, -12, 12, -18, 18][j]) + '" r="2.7"><title>' + e(projectLabel(r.project) + ' · ' + pct(r.pct) + ' · ' + count(r.detected, r.measured)) + '</title></circle>';
    }).join('') + '<path stroke="#177867" stroke-width="5" d="M' + x(lo) + ' 47H' + x(hi) + '"/>' + '<path stroke="#102841" stroke-width="3" d="M' + x(m) + ' 41v12"/></svg>';
  }
  function box(d, site) {
    const region = d.regions[site],
      s = region.summary;
    const labels = [['Measured projects', fmt(s.measured_projects) + ' of ' + fmt(s.projects)], ['Source groups', fmt(s.measured_sources)], ['Population size', fmt(s.profiles)]];
    return '<section class="strip81" data-region81="' + e(site) + '"><h3>' + e(site) + '</h3>' + '<div><span>Project median</span><strong>' + e(pct(s.median_project_pct)) + '</strong>' + (s.iqr_pct ? '<span>IQR ' + e(s.iqr_pct.map(pct).join('–')) + '</span>' : '') + '</div>' + '<div class="plot81">' + strip(region, site) + '</div>' + '<div><span>Pooled detection</span><strong>' + e(pct(s.pooled_pct)) + '</strong>' + '<span>' + (s.measured ? count(s.detected, s.measured) : '0 measured') + '</span></div>' + '<dl>' + labels.map(([name, val]) => '<dt>' + name + '</dt><dd>' + val + '</dd>').join('') + '</dl></section>';
  }
  function exportRows(d, q, summary) {
    return d.sites.flatMap(site => {
      const region = d.regions[site],
        s = region.summary;
      const fields = {
        gene: d.gene,
        level: q.level,
        population: q.population,
        filter: q.filter,
        site
      };
      if (summary) return [{
        ...fields,
        matched_projects: s.projects,
        with_population: s.with_population,
        measured_projects: s.measured_projects,
        measured_source_groups: s.measured_sources,
        median_project_pct: s.median_project_pct,
        q1_pct: s.iqr_pct?.[0],
        q3_pct: s.iqr_pct?.[1],
        projects_ge20: s.projects_ge20,
        median_pct_ge20: s.median_pct_ge20,
        pooled_pct: s.pooled_pct,
        detected: s.measured ? s.detected : null,
        measured: s.measured,
        population_profiles: s.profiles,
        matched_profiles: region.tissue_profiles,
        status: missing(s)
      }];
      return region.rows.map(r => ({
        ...fields,
        project_id: r.id,
        project: r.project,
        source_group: r.source,
        pct: r.pct,
        detected: r.measured ? r.detected : null,
        measured: r.measured,
        population_profiles: r.profiles,
        matched_profiles: r.tissue_profiles,
        project_profiles: r.all_profiles,
        population_tissue_counts: JSON.stringify(r.tissue_labels),
        tissue_annotation: r.tissue_source,
        sample_annotations: r.phenotype_sources.join('|'),
        status: projectState(r),
        whole_project_umap: r.url
      }));
    });
  }
  function subtypePane83(atlas, q, overlap, current, signal) {
    const before = out.querySelector('.methods81');
    const sites = atlas.sites;
    if (q.level === 'subtype') {
      const parent = cat.subtypes[q.population];
      if (parent) {
        const url = urlFor({
          ...q,
          level: 'lineage',
          population: parent
        }, '', true);
        before.before(el('div', a30(url, 'Compare subtypes · ' + parent), 'parent83'));
      }
      return;
    }
    const section = el('details', '<summary>Subtype composition and detection</summary><div id="t83body"></div>', 'subtypes83');
    section.id = 't83';
    before.before(section);
    const body = section.querySelector('#t83body');
    const live = () => current() && !signal.aborted && section.isConnected;
    let active = false,
      loaded = false;
    section.open = expand83;
    section.ontoggle = () => {
      if (!live()) return;
      expand83 = section.open;
      const here = urlFor(q, new URL(location.href).searchParams.get('site81'), expand83);
      history.replaceState(null, '', here);
      for (const a of all('#t81projects a', out)) {
        const href = new URL(a.href);
        href.searchParams.set('from81', here);
        a.href = href.pathname + href.search;
      }
      if (expand83) load();
    };
    if (expand83) load();
    function verify(data) {
      const require = value => {
        if (!value) throw Error('Subtype counts do not match the displayed population. Run the comparison again.');
      };
      require(data.level === 'subtype' && data.population === atlas.population && data.gene === atlas.gene && JSON.stringify(data.sites) === JSON.stringify(sites) && ['inflamed', 'mucosa', 'lesional'].every(k => data[k] === atlas[k]));
      const union = new Set();
      for (const site of sites) {
        const original = atlas.regions[site].summary,
          region = data.regions[site];
        const counts = Object.entries(region.subtypes);
        for (const field of ['profiles', 'measured', 'detected']) {
          require(region.summary[field] === original[field]);
          require(counts.reduce((total, [, s]) => total + s[field], 0) === original[field]);
        }
        for (const [name, s] of counts) {
          require(Object.hasOwn(cat.subtypes, name) && cat.subtypes[name] === q.population);
          require(['profiles', 'measured', 'detected', 'projects', 'measured_projects', 'measured_sources'].every(k => Number.isSafeInteger(s[k]) && s[k] >= 0));
          require(s.profiles > 0 && s.detected <= s.measured && s.measured <= s.profiles && s.measured_sources <= s.measured_projects && s.measured_projects <= s.projects && s.projects <= original.with_population);
          if (s.measured) {
            require(s.measured_projects > 0 && s.measured_sources > 0 && Number.isFinite(s.pooled_pct) && Math.abs(s.pooled_pct - 100 * s.detected / s.measured) < .000001);
            require(Number.isFinite(s.median_project_pct) && s.median_project_pct >= 0 && s.median_project_pct <= 100 && Array.isArray(s.iqr_pct));
          } else require(s.measured_projects === 0 && s.pooled_pct === null && s.median_project_pct === null);
          require(Number.isSafeInteger(s.projects_ge20) && s.projects_ge20 >= 0 && s.projects_ge20 <= s.measured_projects);
          require(s.projects_ge20 ? Number.isFinite(s.median_pct_ge20) && s.median_pct_ge20 >= 0 && s.median_pct_ge20 <= 100 : s.median_pct_ge20 === null);
          union.add(name);
        }
      }
      return [...union];
    }
    async function load() {
      if (active || loaded || !live()) return;
      active = true;
      body.innerHTML = '<p role="status">Reading subtype counts…</p>';
      try {
        const response = await fetch(ur('/api/subtypes83', q), {
          signal
        });
        if (!response.ok) throw Error('Subtype counts are unavailable for this selection.');
        const data = await response.json();
        if (!live()) return;
        const labels = verify(data);
        if (!labels.length) {
          body.innerHTML = '<p>No ' + e(q.population) + ' profiles match the selected tissues and sample labels.</p>';
        } else show(data, labels);
        loaded = true;
      } catch (err) {
        if (!live()) return;
        body.innerHTML = '<p role="alert">' + e(err.message) + '</p><button type="button">Retry</button>';
        body.querySelector('button').onclick = load;
      } finally {
        active = false;
      }
    }
    function show(data, labels) {
      function row(site, label) {
        const r = data.regions[site],
          parent = r.summary.profiles;
        const v = Object.hasOwn(r.subtypes, label) ? r.subtypes[label] : null;
        const profiles = v?.profiles ?? 0,
          measured = v?.measured ?? 0;
        const status = !r.summary.projects ? 'No matching project' : !parent ? 'Population absent' : !profiles ? 'Subtype absent' : !measured ? 'Gene not measured' : '';
        return {
          site,
          label,
          v,
          parent,
          profiles,
          measured,
          status,
          share: parent ? 100 * profiles / parent : null
        };
      }
      const rows = labels.map(label => ({
        label,
        entries: sites.map(site => row(site, label))
      }));
      const defaultSite = sites.findIndex(site => data.regions[site].summary.profiles > 0);
      let order = defaultSite,
        metric = 'share',
        mode = 'pooled_pct';
      const target = label => urlFor({
        ...q,
        population: label,
        level: 'subtype'
      });
      body.innerHTML = '<div id="t83adjust"></div><div class="tools83"><label>Order by<select id="t83sort">' + options([['share', 'Subtype share'], ['detection', 'Detection'], ['name', 'Subtype name']]) + '</select></label>' + '<label>Tissue<select id="t83site">' + options(sites.map((s, i) => [i, s])) + '</select></label>' + '<label>Detection<select id="t83mode">' + options([['pooled_pct', 'Pooled profiles'], ['median_project_pct', 'Project median'], ['median_pct_ge20', 'Median · ≥20 measured per project']]) + '</select></label>' + '<button id="t83save" type="button">Subtype TSV</button></div>' + '<p class="key83"><span><i></i>Share of ' + e(q.population) + ' in each tissue</span> <span id="t83legend"></span></p>' + '<div id="t83table"></div>';
      window.standard83?.($('#t83adjust'), data, atlas, q, signal, live);
      const selector = $('#t83site'),
        table = $('#t83table');
      selector.value = String(order);
      function sorted() {
        const score = entry => metric === 'share' ? entry.share : entry.v?.[mode];
        return rows.slice().sort((a, b) => (metric === 'name' ? 0 : (score(b.entries[order]) ?? -1) - (score(a.entries[order]) ?? -1)) || a.label.localeCompare(b.label));
      }
      function bar(value, note, key) {
        return '<div class="bar83 ' + key + '"><span><span class="hidden83">' + (key === 'share83' ? 'Subtype share' : e(atlas.gene) + ' detection') + '</span><b>' + e(pct(value)) + '</b><span>' + e(note) + '</span></span>' + '<div><i style="width:' + value + '%"></i></div></div>';
      }
      function cell(entry) {
        const {
          site,
          parent,
          profiles,
          v,
          share,
          status
        } = entry;
        const first = parent ? bar(share, count(profiles, parent), 'share83') : '';
        const reason = status || (mode === 'median_pct_ge20' && !v.projects_ge20 ? 'No eligible project' : '');
        let note = '';
        if (!reason) {
          const plural = (n, what) => fmt(n) + ' ' + what + (n === 1 ? '' : 's');
          note = mode === 'median_project_pct' ? plural(v.measured_projects, 'project') + ' · ' + plural(v.measured_sources, 'source') : mode === 'median_pct_ge20' ? fmt(v.projects_ge20) + ' of ' + plural(v.measured_projects, 'project') : count(v.detected, v.measured);
        }
        const last = reason ? '<span class="absent83">' + e(reason) + '</span>' : bar(v[mode], note, 'rate83');
        return '<td data-site="' + e(site) + '"><strong class="site83">' + e(site) + '</strong>' + first + last + '</td>';
      }
      function draw() {
        selector.disabled = metric === 'name';
        const second = mode === 'pooled_pct' ? 'Detected / measured' : mode === 'median_project_pct' ? 'Median detection across measured projects' : 'Median detection in projects with ≥20 measured subtype profiles';
        $('#t83legend').innerHTML = '<i></i>' + e(atlas.gene) + ' · ' + second;
        table.innerHTML = '<table><thead><tr><th scope="col">Named subtype</th>' + sites.map((site, i) => '<th scope="col">' + e(site) + (metric !== 'name' && i === order ? ' ↓' : '') + '</th>').join('') + '</tr></thead><tbody>' + sorted().map(r => '<tr><th scope="row">' + a30(target(r.label), r.label) + '</th>' + r.entries.map(cell).join('') + '</tr>').join('') + '</tbody></table>';
      }
      $('#t83mode').onchange = ev => {
        mode = ev.target.value;
        draw();
      };
      $('#t83sort').onchange = ev => {
        metric = ev.target.value;
        draw();
      };
      selector.onchange = () => {
        order = Number(selector.value);
        draw();
      };
      $('#t83save').onclick = () => {
        const records = sorted().flatMap(r => r.entries.map(({
          site,
          label,
          v,
          profiles,
          parent,
          measured,
          share,
          status
        }) => ({
          gene: atlas.gene,
          filter: q.filter,
          site,
          lineage: q.population,
          subtype: label,
          lineage_profiles: parent,
          subtype_profiles: profiles,
          share_pct: share == null ? null : Number(share.toFixed(6)),
          detected: measured ? v.detected : null,
          measured,
          pooled_pct: v?.pooled_pct,
          median_project_pct: v?.median_project_pct,
          q1_pct: v?.iqr_pct?.[0],
          q3_pct: v?.iqr_pct?.[1],
          projects_with_subtype: v?.projects ?? 0,
          measured_projects: v?.measured_projects ?? 0,
          measured_source_groups: v?.measured_sources ?? 0,
          projects_ge20: v?.projects_ge20 ?? 0,
          median_pct_ge20: v?.median_pct_ge20,
          status,
          overlapping_sites: overlap ? 'yes' : 'no',
          subtype_view: target(label)
        })));
        saveRows(atlas.gene + '_subtype_comparison', records);
      };
      draw();
    }
  }

  // Leave out the same source group from both tissues, across all its projects.
  // Always re-pool the released integer counts. Missing measurements carry no weight.
  function sensitivity99(d, q, projects, current) {
    const pairs = [];
    for (const [i, left] of d.sites.entries()) {
      const a = d.regions[left];
      for (const right of d.sites.slice(i + 1)) {
        const b = d.regions[right];
        if (!a.summary.measured || !b.summary.measured) continue;
        if (Object.keys(a.tissue_labels).some(k => Object.hasOwn(b.tissue_labels, k))) continue;
        pairs.push([left, right]);
      }
    }
    if (!pairs.length) return;
    const node = document.createElement('details');
    node.id = 'influence99';
    node.innerHTML = '<summary>Source sensitivity <span></span></summary><div class="body99"></div>';
    const body = node.querySelector('.body99');
    const caption = node.querySelector('summary span');
    const intro = document.createElement('div');
    intro.className = 'controls99';
    if (pairs.length > 1) {
      intro.innerHTML = '<label>Non-overlapping tissues <select id="pair99">' + pairs.map(([a, b], i) => '<option value="' + i + '">' + e(a) + ' − ' + e(b) + '</option>').join('') + '</select></label>';
      intro.querySelector('select').onchange = ev => renderPair(pairs[+ev.target.value]);
    }
    const save = document.createElement('button');
    save.type = 'button';
    save.textContent = 'Sensitivity TSV';
    save.id = 'save99';
    intro.append(save);
    const panel = document.createElement('div');
    body.append(intro, panel);
    out.querySelector('.methods81').before(node);
    const signed = x => x == null ? '—' : x === 0 ? '0.00' : (x < 0 ? '−' : '+') + (Math.abs(x) < .005 ? Math.abs(x).toPrecision(2) : Math.abs(x).toFixed(2));
    const ratio = ({
      hits,
      n
    }) => n ? 100 * hits / n : null;
    const tally = rows => rows.reduce((t, r) => ({
      hits: t.hits + r.detected,
      n: t.n + r.measured
    }), {
      hits: 0,
      n: 0
    });
    // At atlas scale the products are exact safe integers. Only round at display.
    const diff = ([a, b]) => a.n && b.n ? 100 * (a.hits * b.n - b.hits * a.n) / (a.n * b.n) : null;
    function pairData(sites) {
      const sources = new Map();
      const totals = sites.map((site, i) => {
        const {
          rows,
          summary: s
        } = d.regions[site];
        if (rows.some(r => !Number.isSafeInteger(r.measured) || r.measured < 0 || r.measured === 0 && r.detected)) return null;
        const measured = rows.filter(r => r.measured > 0);
        const ids = new Set();
        for (const r of measured) {
          if (!Number.isSafeInteger(r.detected) || r.detected < 0 || r.detected > r.measured || !Number.isSafeInteger(r.id) || ids.has(r.id) || typeof r.source !== 'string' || !r.source) return null;
          ids.add(r.id);
          if (!sources.has(r.source)) sources.set(r.source, [[], []]);
          sources.get(r.source)[i].push(r);
        }
        const v = tally(measured);
        if (!v.n || v.n > 23031807 || v.hits !== s.detected || v.n !== s.measured || ids.size !== s.measured_projects || new Set(measured.map(r => r.source)).size !== s.measured_sources) return null;
        return v;
      });
      if (totals.includes(null)) return null;
      const original = diff(totals);
      const rows = Array.from(sources, ([source, omitted]) => {
        const after = totals.map((t, i) => {
          const x = tally(omitted[i]);
          return {
            hits: t.hits - x.hits,
            n: t.n - x.n
          };
        });
        const delta = diff(after);
        const change = delta === null ? null : delta - original;
        const status = delta === null ? 'No denominator' : delta === 0 ? 'Equal rates' : original === 0 ? 'Baseline tied' : Math.sign(delta) !== Math.sign(original) ? 'Reversed' : 'Same direction';
        return {
          source,
          omitted,
          after,
          delta,
          change,
          status
        };
      });
      rows.sort((a, b) => (b.change != null) - (a.change != null) || Math.abs(b.change) - Math.abs(a.change) || a.source.localeCompare(b.source));
      return {
        rows,
        totals,
        original
      };
    }
    function renderPair(sites) {
      const model = pairData(sites);
      const pair = sites.join(' − ');
      caption.textContent = pair;
      save.disabled = true;
      save.onclick = null;
      panel.replaceChildren();
      if (!model) {
        panel.textContent = 'Project counts do not match the displayed totals. Run the comparison again.';
        return;
      }
      const {
        rows,
        totals,
        original
      } = model;
      const valid = rows.filter(r => r.delta !== null);
      const flipped = valid.filter(r => r.status === 'Reversed');
      const ties = valid.filter(r => r.delta === 0).length;
      const values = valid.map(r => r.delta);
      const single = sites.filter(site => d.regions[site].summary.measured_sources === 1);
      const summary = !valid.length ? 'No comparison remains' : original === 0 ? 'Equal baseline rates' : (flipped.length ? 'Direction reversed in ' + flipped.length + ' of ' + valid.length : 'No reversals in ' + valid.length) + (valid.length === 1 ? ' check' : ' checks');
      caption.textContent = pair + ' · Pooled detection Δ ' + signed(original) + ' pp · ' + summary + (single.length ? ' · One source for ' + single.join(' and ') : '');
      caption.classList.toggle('flip99', Boolean(flipped.length || single.length));
      function populate() {
        const concise = values.length ? 'Range after exclusion ' + signed(Math.min(...values)) + ' to ' + signed(Math.max(...values)) + ' pp' : '';
        let info = '<p class="brief99">' + e([concise, valid.length + ' of ' + rows.length + ' ' + (rows.length === 1 ? 'source group' : 'source groups') + ' evaluable', ties ? ties + ' tied' : ''].filter(Boolean).join(' · ')) + '</p>';
        info += '<p>Each check removes all measured projects from one source group across both tissues. Δ is pooled detection in ' + e(sites[0]) + ' minus ' + e(sites[1]) + ' in percentage points.</p>';
        if (valid.length < rows.length) info += '<p>A check needs measured profiles in both tissues after exclusion.</p>';
        const exportRows = () => rows.map(r => {
          const entries = {
            gene: d.gene,
            level: q.level,
            population: q.population,
            filter: q.filter,
            omitted_source_group: r.source
          };
          for (const [i, key] of ['first', 'second'].entries()) {
            const old = totals[i],
              now = r.after[i];
            entries[key + '_tissue'] = sites[i];
            entries[key + '_excluded_project_ids'] = r.omitted[i].map(x => x.id).join('|');
            entries[key + '_excluded_projects'] = r.omitted[i].map(x => x.project).join('|');
            entries[key + '_baseline_detected'] = old.hits;
            entries[key + '_baseline_measured'] = old.n;
            entries[key + '_baseline_pct'] = ratio(old);
            entries[key + '_remaining_detected'] = now.n ? now.hits : null;
            entries[key + '_remaining_measured'] = now.n;
            entries[key + '_remaining_pct'] = ratio(now);
          }
          return {
            ...entries,
            baseline_first_minus_second_pp: original,
            remaining_first_minus_second_pp: r.delta,
            change_pp: r.change,
            status: r.status
          };
        });
        save.disabled = false;
        save.onclick = () => {
          if (current()) saveRows(d.gene + '_source_sensitivity_' + sites.join('_'), exportRows());
        };
        const group = r => r.omitted.map((list, i) => list.length ? '<div><span>' + e(sites[i]) + '</span> ' + list.map(x => '<button type="button" data-show99="' + x.id + '" data-site99="' + i + '" title="' + e(x.project) + '" aria-label="Show ' + e(sites[i]) + ' evidence for ' + e(x.project) + '">' + e(projectLabel(x.project)) + '</button>').join(' ') + '</div>' : '').join('');
        const rates = pair => pair.map((r, i) => '<td data-heading="' + e(sites[i]) + '"><strong>' + e(pct(ratio(r))) + '</strong>' + (r.n ? '<span>' + count(r.hits, r.n) + '</span>' : '') + '</td>').join('');
        function cells(r) {
          return '<tr data-status99="' + r.status + '"><th scope="row">' + group(r) + '</th>' + rates(r.after) + '<td data-heading="Δ (pp)"><strong>' + e(signed(r.delta)) + '</strong>' + (r.status === 'Same direction' ? '' : '<span>' + e(r.status) + '</span>') + '</td></tr>';
        }
        const table = '<div class="scroll99" tabindex="0" role="region" aria-label="Pooled detection after excluding one source group">' + '<table><thead><tr><th scope="col">Projects omitted together</th>' + sites.map(t => '<th scope="col">' + e(t) + '</th>').join('') + '<th scope="col">Δ (pp)</th></tr></thead><tbody><tr class="ref99"><th scope="row">All sources</th>' + rates(totals) + '<td data-heading="Δ (pp)"><strong>' + e(signed(original)) + '</strong></td></tr>' + rows.map(cells).join('') + '</tbody></table></div>';
        panel.innerHTML = info + table;
        panel.onclick = event => {
          const b = event.target.closest('button[data-show99]');
          if (!b || !current()) return;
          projects(sites[Number(b.dataset.site99)]);
          const row = out.querySelector('#t81projects tr[data-project81="' + b.dataset.show99 + '"]');
          if (!row) return;
          row.classList.add('focus99');
          const back = document.createElement('button');
          back.type = 'button';
          back.textContent = '↑ Source sensitivity';
          back.className = 'back99';
          row.querySelector('th').append(back);
          back.onclick = () => {
            row.classList.remove('focus99');
            back.remove();
            node.open = true;
            const target = b.isConnected ? b : node.querySelector('summary');
            target.focus({
              preventScroll: true
            });
            target.scrollIntoView({
              block: 'center'
            });
          };
          back.focus({
            preventScroll: true
          });
          row.scrollIntoView({
            block: 'center'
          });
        };
      }
      if (node.open) populate();else node.ontoggle = () => {
        if (node.open && current()) {
          node.ontoggle = null;
          populate();
        }
      };
    }
    renderPair(pairs[0]);
  }
  function render(d, q, site, turn) {
    const scope = {
      kind: 'tissue',
      ...q
    };
    const cap = d.gene + ' · ' + d.population + ' · ' + d.sites.join(', ') + ' · ' + filters[q.filter];
    const sections = d.sites.map(site => d.regions[site]);
    const n = sections.reduce((total, s) => total + s.rows.length, 0);
    const mixed = sections.some(s => s.mixed_tissues.length) || q.filter !== 'all';
    const overlap = d.sites.some((s, i) => d.sites.slice(i + 1).some(t => Object.keys(d.regions[s].tissue_labels).some(k => k in d.regions[t].tissue_labels)));
    out.innerHTML = '<div class="title81"><h2>' + e(d.gene + ' detection · ' + d.population + ' · ' + filters[q.filter]) + '</h2>' + '<div><button id="t81summary">Summary TSV</button><button id="t81save" ' + (n ? '' : 'disabled') + '>Projects TSV</button>' + '<button id="t81ask">Ask HiMOAgent</button></div></div>' + '<p>Dots show projects and bars show interquartile ranges. Pooled detection is the fraction of measured profiles with expression above zero.</p>' + d.sites.map(site => box(d, site)).join('') + (overlap ? '<p><b>Overlapping tissues.</b> Some tissue labels occur in more than one selection. Compare the rates separately.</p>' : '') + '<details class="methods81"><summary>Coverage and sensitivity</summary><p>Each measured project has equal weight in the median. Several projects can share a source group. Pooled rates weight each measured cell or nucleus equally.</p>' + (q.filter !== 'all' ? '<p>Sample filters use explicit tissue or sample labels. Unlabelled samples are excluded.</p>' : '') + table30({
      site: 'Tissue',
      present: 'Projects with population',
      n: 'Projects with ≥20 measured',
      median: 'Median for ≥20 measured',
      largest: 'Largest project share'
    }, d.sites.map(site => {
      const s = d.regions[site].summary;
      return {
        site,
        present: count(s.with_population, s.projects),
        n: s.projects_ge20,
        median: pct(s.median_pct_ge20),
        largest: pct(s.largest_project?.[2])
      };
    })) + '</details>' + (n ? '<div class="title81"><h2>Project evidence</h2><div id="t81tabs">' + d.sites.map(t => '<button data-site81="' + e(t) + '">' + e(t) + ' (' + d.regions[t].rows.length + ')</button>').join('') + '</div></div>' + (mixed ? '<p>UMAP opens the full project. Counts below use only the selected tissue and sample labels.</p>' : '') + '<div id="t81projects"></div>' : '');
    $('#t81summary').onclick = () => saveRows(d.gene + '_tissue_summary', exportRows(d, q, true));
    $('#t81save').onclick = () => saveRows(d.gene + '_tissue_projects', exportRows(d, q, false));
    $('#t81ask').onclick = () => window.askTissue81();
    const current = () => sequence === turn && JSON.stringify(values()) === JSON.stringify(q);
    window.View71?.set(out, scope, cap, current);
    function projects(t) {
      const pane = $('#t81projects');
      const here = urlFor(q, t === d.sites[0] ? '' : t, expand83);
      history.replaceState(null, '', here);
      if (!pane) return;
      const rows = d.regions[t].rows.slice().sort((a, b) => b.measured - a.measured || b.profiles - a.profiles || a.id - b.id);
      for (const btn of all('[data-site81]', out)) {
        btn.setAttribute('aria-pressed', String(btn.dataset.site81 === t));
        btn.onclick = () => projects(btn.dataset.site81);
      }
      if (!rows.length) {
        pane.innerHTML = '<p>No matching project for ' + e(t) + '.</p>';
        return;
      }
      const related = d.regions[t].summary.repeated_projects_by_source;
      pane.innerHTML = '<table><thead><tr>' + ['Project', 'Tissue labels in population', 'Population size', 'Detected / measured', 'Detection', 'Map'].map(s => '<th>' + s + '</th>').join('') + '</tr></thead><tbody>' + rows.map(r => {
        const map = new URL(r.url, location.origin);
        if (map.origin !== location.origin || map.pathname !== '/study' || map.searchParams.get('id') !== String(r.id)) throw Error('Invalid study link.');
        map.searchParams.set('from81', here);
        const label = projectLabel(r.project);
        const shared = related.find(ids => ids.includes(r.id));
        const links = shared ? '<details class="share81"><summary>Shared source</summary>' + shared.filter(key => key !== r.id).map(key => e(projectLabel(rows.find(row => row.id === key).project))).join(', ') + '</details>' : '';
        return '<tr data-project81="' + e(r.id) + '"><th scope="row" title="' + e(r.project) + '">' + e(label) + links + '</th><td>' + e(r.tissues.join(', ') || '—') + '</td>' + '<td data-label="Population size">' + fmt(r.profiles) + '</td><td data-label="Detected / measured">' + (r.measured ? count(r.detected, r.measured) : e(projectState(r))) + '</td><td data-label="Detection">' + e(pct(r.pct)) + '</td>' + '<td><a href="' + e(map.pathname + map.search) + '" aria-label="' + e('Open full project UMAP for ' + label) + '">UMAP</a></td></tr>';
      }).join('') + '</tbody></table>';
    }
    projects(d.sites.includes(site) ? site : d.sites[0]);
    sensitivity99(d, q, projects, current);
    subtypePane83(d, q, overlap, current, request.signal);
  }
  if (inputSites.length !== selected.length || selected.length > 4 || ['gene', 'level', 'sites', 'filter', 'population'].some(k => par.getAll(k).length > 1)) {
    chooser.open = true;
    return error('Check the link and choose one to four distinct tissues.');
  }
  if (!field.level.value || !field.filter.value || pop && !group.value) return error('Check the linked annotation, population or sample label.');
  if (field.gene.value && group.value) await run(par.get('site81'));
};
window.standard83 = function (node, data, atlas, q, signal, live) {
  const model = data.comparison;
  if (!model || !node || !live()) return;
  const [left, right] = data.sites;
  const sites = data.sites;
  const el = (name, text, parent = node) => {
    const x = document.createElement(name);
    x.textContent = text;
    parent.append(x);
    return x;
  };
  if (model.reason) {
    if (model.reason === 'no_common') el('p', 'No subtype was measured in both tissues.');
    return;
  }
  const f = v => v == null ? '—' : v > 0 && v < .01 ? '<0.01%' : v < 100 && v > 99.99 ? '>99.99%' : v.toFixed(2) + '%';
  const diff = v => v == null ? '—' : v === 0 ? '0.00' : (v > 0 ? '+' : '−') + (Math.abs(v) < .01 ? '<0.01' : Math.abs(v).toFixed(2));
  const n = v => v.toLocaleString('en-US');
  const both = model.summary,
    delta = model.first_minus_second;
  for (const site of sites) {
    const t = both[site];
    if (!t || t.measured !== atlas.regions[site].summary.measured || !(t.common_measured > 0 && t.common_measured <= t.measured)) throw Error('Check the shared subtype denominators.');
  }
  const head = el('div', '');
  head.className = 'head83';
  el('h3', 'Detection at a common subtype composition', head);
  const ask = el('button', 'Ask HiMOAgent', head);
  ask.type = 'button';
  ask.id = 't83ask';
  ask.onclick = () => window.askAdjusted83();
  const download = el('button', 'Weights TSV', head);
  download.type = 'button';
  download.id = 't83weights';
  const div = el('div', '');
  div.className = 'stdgrid83';
  div.setAttribute('role', 'table');
  div.setAttribute('aria-label', 'Detection on shared subtypes');
  const row = (name, values, type = '') => {
    const block = el('div', '', div);
    block.className = type;
    block.setAttribute('role', 'row');
    for (const [i, str] of [name, ...values].entries()) {
      const cell = el('div', str, block);
      cell.setAttribute('role', type === 'col83' ? 'columnheader' : i ? 'cell' : 'rowheader');
    }
  };
  row('Shared subtypes', [left, right, 'Δ (pp)'], 'col83');
  const show = (name, k, type = '') => row(name, [...sites.map(s => f(both[s][k + '_pct'])), diff(delta[k + '_pp'])], type);
  show('Observed', 'common_crude');
  show('Standardized', 'standardized', 'highlight83');
  if (model.weak_support_count) show('≥20 per tissue', 'sensitivity_min20');
  const sizes = sites.map(s => s + ' ' + n(both[s].common_measured) + '/' + n(both[s].measured) + ' (' + f(both[s].common_measured_fraction_pct) + ')');
  const note = el('p', model.common + ' of ' + model.union + ' subtypes measured in both tissues. Coverage · ' + sizes.join(' · ') + '.');
  note.className = 'coverage83';
  if (model.weak_support_count) {
    el('p', model.weak_support_count + ' shared subtype' + (model.weak_support_count === 1 ? ' has' : 's have') + ' fewer than 20 measurements in at least one tissue (' + f(model.weak_support_weight_pct) + ' of the weight). ' + (model.min20 ? 'The last row keeps ' + model.min20 + ' subtypes.' : 'No subtype met the threshold in both tissues.'));
  }
  const info = el('details', '');
  el('summary', 'How the rates are compared', info);
  el('p', 'Δ is ' + left + ' minus ' + right + ' in percentage points. Observed rates pool measured profiles in the shared subtypes only. Standardized rates weight each subtype by its share of measured profiles pooled across both tissues. The ≥20 restriction uses counts across projects within each tissue and recalculates the weights. These are descriptive rates across studies and donors.', info);
  download.onclick = () => {
    if (!live()) return;
    const rows = [];
    for (const part of model.weights) {
      for (const site of sites) {
        const x = data.regions[site].subtypes[part.label];
        const r = both[site];
        const status = !x ? 'absent' : !x.measured ? 'not measured' : part.common ? 'shared' : 'one tissue';
        rows.push({
          gene: data.gene,
          population: data.population,
          filter: q.filter,
          tissue: site,
          subtype: part.label,
          status,
          profiles: x?.profiles ?? 0,
          measured: x?.measured ?? 0,
          detected: x?.measured ? x.detected : '',
          detection_pct: x?.pooled_pct ?? '',
          weight_pct: part.weight_pct ?? '',
          weight_min20_pct: part.weight_min20_pct ?? '',
          profile_weight_pct: part.profile_weight_pct ?? '',
          common_measured: r.common_measured,
          tissue_measured: r.measured,
          observed_shared_pct: r.common_crude_pct,
          standardized_pct: r.standardized_pct,
          min20_pct: r.sensitivity_min20_pct ?? '',
          profile_weighted_pct: r.sensitivity_profile_weight_pct
        });
      }
    }
    saveRows(data.gene + '_standardization_' + left + '_' + right, rows);
  };
};
