'use strict';

window.overlap141 = async function () {
  const o = await get('/api/overlap141');
  const choices = o.diseases.map(d => [d.short, d.short + ' · ' + d.label]);
  const find = u => o.diseases.find(d => d.code === u || d.short === u)?.short;
  const field = (n, lab, items, wide = false) => '<label' + (wide ? ' class="ovwide"' : '') + '>' + lab + '<select name="' + n + '">' + options(items) + '</select></label>';
  const sets = [['atlas', 'Atlas projects'], ['control', 'Donor models · study controls'], ['healthy', 'Donor models · healthy controls']];
  const group = [['all', 'All cells combined'], ['class', 'Cell type'], ['subtype', 'Subtype']];
  start30('Study overlap', a30('/analysis', '← Study analyses'), '<div class="ov141">' + '<form id="form141"><div class="ovrow">' + field('left', 'Disease 1', choices) + field('right', 'Disease 2', choices) + field('category', 'Study selection', sets, true) + field('site', 'Tissue', []) + '</div>' + '<div class="ovrow" id="models141">' + field('level', 'Population', group) + field('cell', 'Cell type or subtype', [], true) + '<label>Tested gene<input name="gene" type="search" placeholder="Optional" maxlength="60" autocomplete="off"></label></div>' + '<div class="ovbuttons"><button type="submit" class="b30">Compare</button><button type="button" id="swap141">Swap diseases</button>' + '<button id="example141" type="button">UC &amp; CD · T cells</button><button id="example144" type="button">IL7R · Exclude shared sources</button></div></form>' + '<div role="alert" id="err141"></div><div role="status" id="busy141"></div><section id="results141"></section></div>');
  const form = document.getElementById('form141');
  const {
    left,
    right,
    category,
    site,
    level,
    cell,
    gene
  } = form.elements;
  const models = document.getElementById('models141'),
    out = document.getElementById('results141');
  const error = document.getElementById('err141'),
    busy = document.getElementById('busy141');
  const atlas = () => category.value === 'atlas';
  let active = null;
  const cancel = () => {
    active?.abort();
    active = null;
    out.replaceChildren();
    error.textContent = '';
    busy.textContent = '';
  };
  const setOpts = (el, vals, current) => {
    el.innerHTML = options(vals);
    if (vals.some(([k]) => k === current)) el.value = current;
  };
  function syncCells(prior = cell.value) {
    const disabled = level.disabled || level.value === 'all';
    cell.disabled = disabled;
    cell.closest('label').hidden = disabled;
    setOpts(cell, disabled ? [] : (o.cells[level.value] || []).map(v => [v, v]), prior);
  }
  function sync(prior = site.value, previous = cell.value) {
    models.hidden = level.disabled = gene.disabled = atlas();
    setOpts(site, [['', 'All tissues'], ...(atlas() ? o.atlas_sites : o.model_sites).map(v => [v, v.replaceAll('_', ' ')])], prior);
    syncCells(previous);
  }
  const snapshot = () => ({
    left: left.value,
    right: right.value,
    category: category.value,
    site: site.value,
    level: atlas() ? 'all' : level.value,
    cell: cell.disabled ? '' : cell.value,
    gene: atlas() ? '' : gene.value.trim().toUpperCase()
  });
  function restore(params) {
    cancel();
    const raw = Object.fromEntries(params);
    left.value = find(raw.left || 'UC') || '';
    right.value = find(raw.right || 'CD') || '';
    category.value = raw.category || 'atlas';
    level.value = raw.level || 'all';
    gene.value = raw.gene || '';
    sync(raw.site || '', raw.cell || '');
    const bad = Array.from(params.keys()).some(k => params.getAll(k).length > 1) || !left.value || !right.value || !category.value || !level.value || raw.site && site.value !== raw.site || raw.cell && cell.value !== raw.cell || level.value !== 'all' && !raw.cell || atlas() && (level.value !== 'all' || raw.gene);
    if (bad) {
      error.textContent = 'Check the selected diseases, tissue and population before comparing.';
      return;
    }
    compare(false);
  }
  async function compare(push) {
    cancel();
    const q = snapshot();
    if (!q.left || !q.right || !q.category || !q.level || q.left === q.right) {
      error.textContent = 'Select two different diseases and a study selection.';
      return;
    }
    if (q.gene && !/^[A-Z0-9_.-]{1,60}$/.test(q.gene)) {
      error.textContent = 'Enter one gene symbol.';
      return;
    }
    const request = active = new AbortController();
    busy.textContent = 'Checking studies…';
    try {
      const res = await fetch(ur('/api/overlap141', q), {
        signal: request.signal
      });
      if (!res.ok) throw Error(res.status === 400 ? (await res.text()).slice(0, 150) : 'Could not load study sources.');
      const data = await res.json();
      if (active !== request) return;
      const dest = ur('/analysis', {
        tool: 'overlap',
        ...q
      });
      if (push && location.pathname + location.search !== dest) history.pushState(null, '', dest);
      draw(data, q, dest);
    } catch (err) {
      if (active === request) error.textContent = err.message;
    } finally {
      if (active === request) {
        active = null;
        busy.textContent = '';
      }
    }
  }
  function trace196(data, q, condition, labels) {
    const names = {
      left: q.left,
      right: q.right
    };
    const shared = new Set(data.shared_source_ids);
    const tested = new Set(data.tested_shared_source_ids);
    const bySource = new Map();
    for (const row of data.rows) {
      if (!bySource.has(row.source)) bySource.set(row.source, {
        source: row.source,
        left: [],
        right: []
      });
      bySource.get(row.source)[row.side].push(row);
    }
    const sides = ['left', 'right'];
    const distinct = xs => Array.from(new Set(xs));
    const groups = Array.from(bySource.values());
    const bucket = {
      both: 0,
      left: 0,
      right: 0,
      neither: 0
    };
    const check196 = ok => {
      if (!ok) throw Error('Could not reconcile the source and model records.');
    };
    for (const g of groups) {
      g.excluded = shared.has(g.source);
      const eligible = !!(g.left.length && g.right.length);
      const rep = side => g[side].find(r => r.representative);
      const left = rep('left'),
        right = rep('right');
      g.tests = left ? right ? 'both' : 'left' : right ? 'right' : 'neither';
      check196(eligible === g.excluded && tested.has(g.source) === (g.tests === 'both'));
      for (const side of sides) {
        const rows = g[side];
        check196(rows.every(r => r.excluded === eligible && (!r.representative || r.tested)) && rows.filter(r => r.representative).length === Number(rows.some(r => r.tested)));
      }
      const rightIds = new Set(g.right.map(r => r.id));
      g.same = distinct(g.left.filter(r => rightIds.has(r.id)).map(r => r.project));
      const mixed = distinct([...g.left, ...g.right].map(r => r.project)).length > g.same.length;
      g.reason = eligible ? g.same.length ? mixed ? 'Shared ID and other projects' : 'Same project' : 'Different projects, same source' : names[g.left.length ? 'left' : 'right'] + ' models only';
      g.decision = eligible ? 'Excluded' : g.tests === 'neither' ? 'No gene test' : 'Retained';
      if (eligible) bucket[g.tests]++;
    }
    check196(groups.filter(g => g.excluded).length === shared.size && bucket.both === tested.size);
    for (const side of sides) {
      const reps = data.rows.filter(r => r.side === side && r.representative);
      check196(reps.length === data[side].before.sources && reps.filter(r => !r.excluded).length === data[side].after.sources);
    }
    groups.sort((a, b) => Number(b.excluded) - Number(a.excluded) || Number(a.tests === 'both') - Number(b.tests === 'both') || a.source.localeCompare(b.source));
    const note = el('p', '', 'reason196');
    const split = [['both', 'both diseases'], ['left', q.left + ' only'], ['right', q.right + ' only'], ['neither', 'neither disease']].filter(([k]) => bucket[k]).map(([k, t]) => bucket[k] + ' in ' + t).join(' · ');
    note.textContent = shared.size ? 'Excluded ' + shared.size + ' source ' + (shared.size === 1 ? 'group' : 'groups') + ' with models for both diseases. Tests for ' + q.gene + ' · ' + split + '.' : 'No source group had eligible models for both diseases.';
    const detail = el('details', '<summary>Source decisions · ' + groups.length + ' ' + (groups.length === 1 ? 'group' : 'groups') + '</summary>', 'trace196');
    const btn = el('button', 'Source decisions TSV');
    btn.type = 'button';
    btn.dataset.impact = 'decisions';
    const caption = el('p', 'One representative model counts per disease and tested source. Links show case and reference group sizes from each model. Shared sources are excluded before checking gene availability.');
    detail.append(caption, btn);
    const namesFor = rs => distinct(rs.map(r => r.project)).join(' | ');
    const passes = r => r ? condition.value === 'all' ? true : r[condition.value] : null;
    btn.onclick = () => saveRows('HiMOHub_' + q.gene + '_' + q.left + '_' + q.right + '_source_decisions', groups.map(g => {
      const line = {
        ...data.scope,
        source: g.source,
        decision: g.decision,
        reason: g.reason,
        excluded: g.excluded,
        shared_projects: g.same.join(' | '),
        tested_in: g.tests,
        selected_cutoff: labels[condition.value]
      };
      for (const side of sides) {
        const rs = g[side],
          r = rs.find(x => x.representative);
        const arm = {
          disease: names[side],
          projects: namesFor(rs),
          tested_projects: namesFor(rs.filter(x => x.tested)),
          eligible_models: rs.length,
          tested_models: rs.filter(x => x.tested).length,
          status: r ? 'tested' : rs.length ? 'not_tested' : 'no_model',
          representative_key: r?.key,
          model_urls: rs.map(x => x.model_url).join(' | '),
          representative_url: r?.model_url,
          case: r?.case,
          reference: r?.ref,
          n_case: r?.n_case,
          n_reference: r?.n_ref,
          paired: r?.paired,
          effect: r?.effect,
          lo: r?.lo,
          hi: r?.hi,
          p: r?.p,
          q: r?.q,
          passes: passes(r),
          included_before: !!r,
          included_after: !!r && !g.excluded
        };
        for (const [k, v] of Object.entries(arm)) line[side + '_' + k] = v;
      }
      return line;
    }));
    const render = () => {
      if (!detail.open) return;
      detail.querySelector('.rows196')?.remove();
      const list = el('div', '', 'rows196');
      for (const g of groups) {
        const row = el('div', '', 'source196');
        row.dataset.source = g.source;
        row.dataset.decision = g.decision;
        row.dataset.tests = g.tests;
        const key = el('div', '<b>' + e(g.decision) + '</b> · ' + e(g.reason) + '<code>' + e(g.source) + '</code>', 'key196');
        row.append(key);
        for (const side of sides) {
          const part = el('div', '<strong>' + e(names[side]) + '</strong>', 'arm196');
          part.dataset.side = side;
          if (!g[side].length) part.append(el('div', 'No eligible model'));
          for (const r of g[side]) {
            const state = r.representative ? 'Representative' : r.tested ? 'Other test' : 'Not tested';
            const item = el('div', '', 'model196');
            item.dataset.project = String(r.id);
            item.dataset.state = state;
            const label = shortid(r.project) + ' · ' + r.site.replaceAll('_', ' ') + ' · ' + r.n_case + ' vs ' + r.n_ref + ' ↗';
            const cut = passes(r);
            const arrow = r.effect > 0 ? '↑' : r.effect < 0 ? '↓' : '=';
            const check = condition.value === 'all' ? '' : cut == null ? ' · Value unavailable' : cut ? ' · ' + labels[condition.value] : ' · Outside cutoff';
            item.innerHTML = a30(r.model_url, label) + '<div>' + e(state + (r.representative ? ' ' + arrow + check : '')) + '</div>';
            item.querySelector('a').title = r.project + ' · ' + r.case + ' vs ' + r.ref + ' · ' + r.key;
            part.append(item);
          }
          row.append(part);
        }
        list.append(row);
      }
      detail.append(list);
    };
    condition.addEventListener('change', render);
    detail.ontoggle = render;
    return {
      note,
      detail
    };
  }
  function sourceImpact(data, q) {
    const sec = el('section', '', 'impact144');
    sec.id = 'impact144';
    const name = side => side === 'left' ? q.left : q.right;
    const terms = {
      not_tested: 'No test for this gene',
      all_excluded: 'All sources excluded',
      no_model: 'No eligible model'
    };
    const stages = [['before', 'All'], ['after', 'Retained']];
    const sides = ['left', 'right'];
    const unique = data.shared_source_ids.length,
      tested = data.tested_shared_source_ids.length;
    const labels = sides.map(side => name(side) + ' ' + data[side].before.sources + ' → ' + data[side].after.sources).join('　');
    const note = unique === 0 ? 'No sources overlap in this model selection.' : 'Excluded ' + unique + ' shared source ' + (unique === 1 ? 'group' : 'groups') + ' before checking gene coverage. ' + tested + ' tested ' + q.gene + ' in both diseases.';
    const head = el('div', '<h2>' + e(q.gene) + ' · Excluding shared study sources</h2>' + '<p><strong>Tested sources　' + e(labels) + '</strong></p>', 'impacthead144');
    const method = el('details', '<summary>Source selection</summary><p>' + e(note) + '</p><p>' + 'One model per disease and tested source, chosen by reference group, evidence tier, sample size and model ID. Direction is relative to the original study reference. P and BH q are from the original models. Counts are descriptive. No model was refitted.</p>');
    const condition = el('select');
    condition.setAttribute('aria-label', 'Evidence cutoff');
    condition.innerHTML = options([['q05', 'BH q < 0.05'], ['p05', 'Nominal P < 0.05'], ['all', 'All tested effects']]);
    const control = el('div', '', 'ovbuttons');
    control.append(condition);
    const grid = el('table', '', 'ovgrid');
    grid.setAttribute('aria-label', 'Direction by study source');
    const modelList = el('details', '<summary>Source effects and 95% confidence intervals</summary>');
    const empty = el('p', '', 'ovtip');
    const show = n => n == null ? '—' : Number(n.toPrecision(3)).toString();
    const hits = el('div', '', 'kept144');
    const labels144 = {
      q05: 'BH q < 0.05',
      p05: 'P < 0.05',
      all: 'All tested effects'
    };
    const paint = () => {
      const cutoff = condition.value;
      let text = '<thead><tr><th scope="col">Disease</th><th scope="col">Sources</th><th scope="col">Tested</th><th scope="col">Higher</th><th scope="col">Lower</th></tr></thead><tbody>';
      for (const side of sides) for (const [k, t] of stages) {
        const r = data[side][k];
        const count = key => r[key + (cutoff === 'all' ? '' : '_' + cutoff)];
        const row = terms[r.status] ? '<td colspan="3">' + terms[r.status] + '</td>' : '<td>' + r.sources + '</td><td class="higher144">' + count('positive') + '</td><td class="lower144">' + count('negative') + '</td>';
        text += '<tr data-stage="' + k + '" data-side="' + side + '"><th scope="row">' + e(name(side)) + '</th><td>' + t + '</td>' + row + '</tr>';
      }
      grid.innerHTML = text + '</tbody>';
      const survivors = data.rows.filter(r => r.representative && !r.excluded && (cutoff === 'all' || r[cutoff] === true));
      hits.replaceChildren();
      if (survivors.length) {
        const list = el('div');
        list.append(el('strong', cutoff === 'all' ? 'Retained estimates' : 'Retained · ' + e(labels144[cutoff])));
        const groups = new Map();
        for (const r of survivors) {
          const k = name(r.side) + ' · ' + r.site.replaceAll('_', ' ') + ' ' + (r.effect > 0 ? '↑' : r.effect < 0 ? '↓' : '=');
          groups.set(k, (groups.get(k) || 0) + 1);
        }
        for (const [k, v] of groups) list.append(el('span', e(k) + ' ' + v));
        hits.append(list);
      }
      const msgs = [];
      const excluded = sides.filter(k => data[k].after.status === 'all_excluded');
      if (excluded.length) msgs.push('No eligible source remains for ' + excluded.map(name).join(' or ') + '.');
      if (cutoff === 'p05') msgs.push('Nominal P is unadjusted for multiple testing.');
      if (cutoff !== 'all' && sides.some(k => data[k].before['missing_' + cutoff[0]])) msgs.push('Tests without a reported value are omitted from directional counts.');
      empty.textContent = msgs.join(' ');
      empty.hidden = !msgs.length;
    };
    condition.onchange = paint;
    const exportButton = (slug, title, rows) => {
      const b = el('button', title + ' TSV');
      b.type = 'button';
      b.dataset.impact = slug;
      b.onclick = () => saveRows('HiMOHub_' + q.gene + '_' + q.left + '_' + q.right + '_' + slug, rows().map(row => ({
        ...data.scope,
        selected_cutoff: labels144[condition.value],
        ...row
      })));
      control.append(b);
    };
    exportButton('summary', 'Before &amp; after', () => sides.flatMap(side => stages.map(([stage]) => {
      const r = data[side][stage];
      return {
        side,
        dx: data[side].code,
        stage,
        shared_source_ids: data.shared_source_ids.join(' | '),
        tested_shared_source_ids: data.tested_shared_source_ids.join(' | '),
        ...Object.fromEntries(Object.entries(r).map(([k, v]) => [k, Array.isArray(v) ? v.join(' | ') : v]))
      };
    })));
    if (data.rows.length) exportButton('effects', 'Source tests', () => data.rows);
    const reps = data.rows.filter(r => r.representative);
    modelList.ontoggle = () => {
      if (!modelList.open || modelList.querySelector('.effects144')) return;
      const content = el('div', '', 'effects144');
      const limit = Math.max(.01, ...reps.flatMap(r => [r.effect, r.lo, r.hi].filter(Number.isFinite).map(Math.abs)));
      const pos = x => 50 + 48 * x / limit;
      content.append(el('div', '<b>Case − reference</b><span>Model effect · ±' + limit.toPrecision(3) + '</span><b>Effect [95% CI]</b>', 'effect144 axis144'));
      for (const row of reps) {
        const bar = el('div', '', 'effect144');
        const hasCI = Number.isFinite(row.lo) && Number.isFinite(row.hi);
        const x = pos(row.effect);
        const dot = '<i class="zero144"></i>' + (hasCI ? '<i class="interval144" style="left:' + pos(row.lo) + '%;width:' + (pos(row.hi) - pos(row.lo)) + '%"></i>' : '') + '<i class="point144" style="left:' + x + '%"></i>';
        const state = row.excluded ? 'Excluded' : 'Retained';
        bar.innerHTML = '<div><strong>' + e(name(row.side)) + ' · ' + state + '</strong> · ' + a30(row.model_url, shortid(row.project) + ' ↗') + '<br>' + e(row.case + ' (' + row.n_case + ') − ' + row.ref + ' (' + row.n_ref + ') · ' + row.tissue) + '</div>' + '<span aria-hidden="true" class="plot144 ' + (row.effect > 0 ? 'higher144' : row.effect < 0 ? 'lower144' : '') + '">' + dot + '</span>' + '<div><b>' + show(row.effect) + '</b>' + (hasCI ? ' [' + show(row.lo) + ', ' + show(row.hi) + ']' : '') + '<br>P ' + show(row.p) + ' · BH q ' + show(row.q) + '</div>';
        content.append(bar);
      }
      modelList.append(content);
    };
    const trace = trace196(data, q, condition, labels144);
    if (data.rows.length) head.append(trace.note);
    sec.append(head, control, grid, hits, empty);
    if (reps.length) sec.append(modelList);
    if (data.rows.length) sec.append(trace.detail);
    sec.append(method);
    out.append(sec);
    paint();
  }
  function draw(d, q, dest) {
    const labels = {
      left: q.left,
      right: q.right,
      both: 'Both'
    };
    const gap = d.status !== 'ok';
    const phrase = (n, what) => n + ' ' + what + (n === 1 ? '' : 's');
    const counts = ['left', 'right', 'shared', 'union'];
    const heading = q.gene ? gap ? 'No ' + q.gene + ' test for ' + [q.left, q.right].filter((v, i) => !d[counts[i]].projects).join(' or ') : phrase(d.shared.sources, 'source group') + ' tested ' + q.gene + ' in both diseases' : gap ? 'No matching ' + (atlas() ? 'projects' : 'models') + ' for ' + [q.left, q.right].filter((v, i) => !d[counts[i]].projects).join(' or ') : phrase(d.shared.sources, 'shared source group') + ' across ' + phrase(d.union.projects, 'distinct project');
    const metric = (k, name) => '<tr><th scope="row">' + name + '</th>' + counts.map(side => '<td>' + d[side][k] + '</td>').join('') + '</tr>';
    const intro = atlas() ? 'Atlas projects use study-level disease tags.' : 'Models follow the case diagnosis' + (q.gene ? ' and must have tested ' + e(q.gene) : '') + '. Selection is independent of significance.';
    const distinct196 = d.groups.filter(g => g.side === 'both' && !g.ids.some(id => d.shared_project_ids.includes(id))).length;
    const extra196 = distinct196 ? ' ' + (distinct196 === 1 ? 'One shared source has' : distinct196 + ' shared sources have') + ' different project IDs for each disease.' : '';
    const details = q.gene ? '' : gap ? '' : d.shared.sources ? 'Each study counts once per disease.' : 'No source group was shared in this selection.';
    out.innerHTML = '<h2>' + e(heading) + '</h2><table class="ovgrid" aria-label="Study overlap"><thead><tr><th>Unit</th><th>' + e(q.left) + '</th><th>' + e(q.right) + '</th><th>Shared</th><th>Total</th></tr></thead><tbody>' + metric('projects', 'Projects') + metric('sources', 'Sources') + '</tbody></table>' + (!atlas() ? '<p><b>Models</b>　' + e(q.left) + ' ' + d.left.models + '　' + e(q.right) + ' ' + d.right.models + '</p>' : '') + '<p class="ovtip">' + intro + ' ' + details + extra196 + ' Source counts cannot establish donor independence.</p>' + '<div class="ovbuttons">' + a30(dest, 'Comparison link', 'b30') + (d.rows.length ? '<button type="button" data-export="projects">Projects TSV</button>' + (!atlas() ? '<button type="button" data-export="models">Models TSV</button>' : '') : '') + '</div>';
    if (d.sensitivity) sourceImpact(d.sensitivity, q);
    if (!d.rows.length) return;
    if (q.gene) out.append(el('h3', 'Projects with a ' + e(q.gene) + ' test', 'list196'));
    const lookup = new Map(d.rows.map(r => [r.id, r]));
    const flagged = new Set(d.linked_pairs.filter(p => p.cross_source && p.spans_sides).flatMap(p => p.ids));
    const groups = d.groups.map(g => ({
      ...g,
      rows: g.ids.map(i => lookup.get(i))
    })).sort((a, b) => Number(b.side === 'both') - Number(a.side === 'both') || b.ids.length - a.ids.length || a.rows[0].project.localeCompare(b.rows[0].project));
    const controls = el('div', '', 'ovfilters'),
      list = el('div', '', 'ovlist');
    const filters = [['all', 'All'], ['both', 'Shared sources'], ['left', q.left + ' only'], ['right', q.right + ' only']];
    if (q.gene) {
      filters[1][1] = 'Tested in both';
      filters[2][1] = q.left + ' test only';
      filters[3][1] = q.right + ' test only';
    }
    if (distinct196) filters.splice(2, 0, ['distinct', 'Different project IDs']);
    const excluded196 = new Set(d.sensitivity?.shared_source_ids || []);
    const relation196 = g => g.side !== 'both' ? '' : g.rows.some(r => r.side === 'both') ? g.rows.every(r => r.side === 'both') ? 'Same project ID' : 'Shared ID and other projects' : 'Different project IDs';
    if (flagged.size) filters.push(['check', 'Check donor overlap']);
    controls.innerHTML = filters.map(([k, v]) => '<button type="button" data-group="' + e(k) + '">' + e(v) + '</button>').join('') + '<output></output><input type="search" aria-label="Find a project or source" placeholder="Project or source ID">';
    out.append(controls, list);
    const term = controls.querySelector('input');
    let filter = 'all',
      shown = [];
    const drawGroups = () => {
      const search = term.value.trim().toLowerCase();
      shown = groups.filter(g => (filter === 'all' || filter === g.side || filter === 'distinct' && relation196(g) === 'Different project IDs' || filter === 'check' && g.ids.some(i => flagged.has(i))) && (!search || [g.source, ...g.rows.map(r => r.project)].some(v => v.toLowerCase().includes(search))));
      controls.querySelectorAll('button').forEach(b => b.setAttribute('aria-pressed', String(b.dataset.group === filter)));
      controls.querySelector('output').textContent = phrase(shown.length, 'source');
      out.querySelectorAll('[data-export]').forEach(b => {
        b.disabled = shown.length === 0;
        const n = shown.reduce((acc, g) => acc + (b.dataset.export === 'models' ? g.rows.reduce((a, r) => a + r.models.length, 0) : g.rows.length), 0);
        b.textContent = (b.dataset.export === 'models' ? 'Models' : 'Projects') + ' TSV (' + n + ')';
      });
      list.innerHTML = filter === 'check' ? '<p>These projects share donor codes across source groups in the full project index. A code match alone does not establish identity or overlap in these models.</p>' : '';
      if (!shown.length) list.append(el('p', 'No matching source groups.'));
      for (const g of shown) {
        const row = el('details'),
          project = g.rows[0].project;
        row.dataset.source = g.source;
        const extra = g.ids.length - 1;
        const title = extra === 1 ? g.rows.map(r => shortid(r.project)).join(' · ') : shortid(project) + (extra ? ' + ' + extra : '');
        const relation = relation196(g);
        const badge = g.side === 'both' ? q.left + ' & ' + q.right + ' · ' + relation : labels[g.side] + (q.gene ? ' test only' : ' only');
        const decision = excluded196.has(g.source) ? ' · Excluded' : '';
        row.innerHTML = '<summary><b>' + e(title) + '</b><span>' + e(badge + decision) + (g.cross_database ? ' · Multiple repositories' : '') + '</span></summary>';
        const source = el('div', '<strong>Source group</strong><div>' + e(g.source) + '</div>', 'ovline');
        row.append(source);
        for (const r of g.rows) {
          const label = r.side === 'both' ? q.left + ' & ' + q.right : labels[r.side];
          const mods = r.models?.map(m => '<li>' + a30(m.url, m.case + ' − ' + m.ref + ' · ' + m.site.replaceAll('_', ' ') + ' · ' + m.label + ' ↗') + '</li>').join('');
          row.append(el('div', '<strong>' + e(label) + '</strong><div>' + a30(r.url, r.project + ' ↗') + (mods ? '<ul>' + mods + '</ul>' : '') + '</div>', 'ovline'));
        }
        list.append(row);
      }
    };
    controls.onclick = ev => {
      if (ev.target.dataset.group) {
        filter = ev.target.dataset.group;
        drawGroups();
      }
    };
    term.oninput = drawGroups;
    out.querySelector('[data-export=projects]').onclick = () => saveRows('HiMOHub_' + q.left + '_' + q.right + '_projects', shown.flatMap(g => g.rows.map(r => ({
      ...d.scope,
      project: r.project,
      id: r.id,
      project_side: r.side,
      source: r.source,
      source_side: r.source_side,
      project_relation: relation196(g),
      excluded_before_gene_filter: q.gene ? excluded196.has(g.source) : '',
      cross_database: g.cross_database,
      url: r.url
    }))));
    const exportModels = out.querySelector('[data-export=models]');
    if (exportModels) exportModels.onclick = () => saveRows('HiMOHub_' + q.left + '_' + q.right + '_models', shown.flatMap(g => g.rows.flatMap(r => r.models.map(m => ({
      ...d.scope,
      project: r.project,
      id: r.id,
      source: r.source,
      source_side: r.source_side,
      project_relation: relation196(g),
      excluded_before_gene_filter: q.gene ? excluded196.has(g.source) : '',
      ...m
    })))));
    drawGroups();
  }
  form.onsubmit = ev => {
    ev.preventDefault();
    compare(true);
  };
  form.addEventListener('input', ev => {
    cancel();
    if (ev.target === category) sync();
    if (ev.target === level) syncCells();
  });
  form.querySelector('#swap141').onclick = () => {
    const tmp = left.value;
    left.value = right.value;
    right.value = tmp;
    compare(true);
  };
  form.querySelector('#example141').onclick = () => {
    left.value = 'UC';
    right.value = 'CD';
    category.value = 'control';
    level.value = 'class';
    gene.value = '';
    sync('', 'T cells');
    compare(true);
  };
  form.querySelector('#example144').onclick = () => {
    left.value = 'UC';
    right.value = 'CD';
    category.value = 'control';
    level.value = 'class';
    gene.value = 'IL7R';
    sync('', 'T cells');
    compare(true);
  };
  window.addEventListener('popstate', () => restore(new URLSearchParams(location.search)));
  restore(new URLSearchParams(location.search));
};
