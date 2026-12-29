const css380 = "#side380{min-width:0;margin:10px 0 20px}\n#side380 .bar30{margin:0 0 10px;align-items:flex-end}\n#side380 label,#side380 select{max-width:100%;min-width:0}\n#side380 .choice380{flex:1 1 210px;max-width:min(100%,300px)}\n#side380 .choice380 select{width:100%}\n#side380 .list380{overflow:auto;max-height:min(60vh,560px);border:1px solid #b8cde2;border-radius:4px;scrollbar-gutter:stable}\n#side380 table{width:100%;min-width:0;table-layout:fixed;border-collapse:separate;border-spacing:0;font-size:14px;line-height:1.3;font-variant-numeric:tabular-nums}\n#side380 tr>*{padding:8px 14px;text-align:left;white-space:normal;overflow-wrap:anywhere;border-bottom:1px solid #dbe5f0;vertical-align:middle}\n#side380 tr>:first-child{width:31%}\n#side380 thead th{position:sticky;top:0;z-index:1;background:#eaf2fa;color:#123457}\n#side380 thead span{display:block;font-size:13px;font-weight:400}\n#side380 tbody th{background:transparent;font-weight:500}\n#side380 tbody tr:hover{background:#f2f8fd}\n#side380 .values380{display:flex;justify-content:space-between;gap:0 8px;flex-wrap:wrap}\n#side380 .values380 span{font-size:13px}\n#side380 .line380{display:block;margin-top:4px;height:4px;background:#e0ebf4;border-radius:1px}\n#side380 i{display:block;height:100%;background:#1965a5}\n#side380 td+td i{background:#087d7e}\n#side380 .missing380{font-size:13px;font-style:italic}\n#side380 .acc30{white-space:normal;overflow-wrap:anywhere}\n@media(max-width:640px){\n #side380 .list380{scrollbar-gutter:auto}\n #side380 tr>*{padding:7px 5px;font-size:13px}\n #side380 tr>:first-child{width:33%}\n #side380 .values380{display:block}\n #side380 .values380 span,#side380 thead span{display:block;font-size:12px}\n #side380 .bar30{gap:7px}\n #side380 .choice380{flex-basis:130px}\n #side380 .bar30 :is(button,a,select){font-size:13px;padding:7px}\n}\n#side380 .jump380{display:inline;text-align:left;padding:0;border:0;background:none;color:#125a93;white-space:normal;cursor:pointer;font-size:inherit;font-weight:inherit}\n#side380 .jump380:hover,#side380 .jump380:focus-visible{text-decoration:underline}\n@media(max-width:640px){\n #side380 .bar30:has(.choice380){display:grid;grid-template-columns:1fr 1fr 1fr;column-gap:5px}\n #side380 .choice380{grid-area:1 / 2 / 2 / 4;max-width:100%}\n #side380 .bar30 label:nth-child(2){grid-area:1 / 1}\n #side380 .bar30 label:nth-child(4){grid-area:2 / 1 / 3 / 3}\n #side380 .bar30:has(.choice380) #close380{grid-area:2 / 3}\n #side380 .bar30:has(.choice380) #save380{grid-area:3 / 1}\n #side380 .bar30:has(.choice380) .b30{grid-area:3 / 2 / 4 / 4;text-align:center}\n #side380 .bar30 select{width:100%;padding-right:20px;text-overflow:ellipsis}\n}\n";
// Read the very same expression rows as the dot plot. Do not join on
// accession strings, which are not unique across assays in some projects.
function index380(rows, count, genes, included, lineage) {
  const index = new Map();
  if (rows.length !== count || new Set(genes).size !== 2) throw Error('Incomplete response');
  for (const r of rows) {
    const {
      id,
      population,
      gene,
      measured,
      detected,
      profiles,
      mean,
      pct
    } = r;
    if (included && !included.has(id) || !population || !cat.studies[id] || !genes.includes(gene) || ![measured, detected, profiles].every(Number.isSafeInteger) || profiles <= 0 || detected < 0 || measured < detected || measured > profiles || measured && (!Number.isFinite(mean) || mean < 0 || !Number.isFinite(pct) || pct < 0 || pct > 100)) throw Error('Invalid measurement');
    if (!index.has(id)) index.set(id, new Map());
    const project = index.get(id);
    if (!project.has(population)) project.set(population, new Map());
    const cell = project.get(population);
    if (cell.has(gene)) throw Error('Repeated annotation');
    cell.set(gene, r);
  }
  for (const [id, project] of index) {
    let total = 0;
    for (const cell of project.values()) {
      if (cell.size !== 2 || cell.get(genes[0]).profiles !== cell.get(genes[1]).profiles) throw Error('Unpaired measurement');
      total += cell.get(genes[0]).profiles;
    }
    if (!lineage && total !== cat.studies[id].n) throw Error('Missing profiles');
  }
  if (included) for (const id of included) {
    if (!index.has(id) && (!lineage || cat.studies[id].lineage.includes(lineage))) throw Error('Missing dataset');
  }
  return index;
}
function status380(r) {
  return !r ? 'no_matching_annotation' : !r.measured ? 'gene_unmeasured' : !r.detected ? 'measured_zero_detected' : 'detected';
}
// This uses the selected profiles, not a sample of points from a UMAP.
async function verified385(data, order, g, level) {
  const links = new Map(),
    supported = ['project', 'lineage', 'subtype'].includes(level);
  const find = (id, pop) => links.get(id)?.get(pop);
  const result = {
    badge(id, pop) {
      const item = find(id, pop);
      if (!item) return '';
      if (!item.n) return '<span class="none385">No joint measurements</span>';
      const label = 'Jointly measured ' + fmt(item.n);
      return '<button class="dual385" type="button" title="Open co-detection and correlation" data-href="' + e(item.url) + '" aria-label="' + e(label + ' · ' + g + ' · ' + pop + ' · ' + shortid(srow(id).project) + ' · Open co-detection') + '">' + label + '&nbsp;→</button>';
    },
    record(id, pop) {
      const info = find(id, pop);
      return {
        jointly_measured: info?.n,
        joint_link: info?.url
      };
    }
  };
  if (!supported) return result;
  const ids = order.filter(id => [...data.get(id).values()].some(cell => [...cell.values()].every(r => r.measured > 0)));
  if (!ids.length) return result;
  let meta;
  try {
    meta = await api('dual385', {
      gene: g,
      ids: ids.join(','),
      level
    });
  } catch {
    return result;
  }
  if (meta?.gene !== g || meta.level !== level || !meta.studies) return result;
  const group = level === 'project' ? 'lineage' : level,
    [x, y] = g.split(',');
  for (const id of ids) {
    const rows = meta.studies[id];
    if (!Array.isArray(rows) || new Set(rows.map(t => t?.[0])).size !== rows.length) continue;
    const map = new Map();
    for (const [j, item] of rows.entries()) {
      if (!Array.isArray(item) || item.length !== 5) continue;
      const [pop, profiles, mx, my, n] = item,
        cell = data.get(id).get(pop);
      const rx = cell?.get(x),
        ry = cell?.get(y);
      if (!rx || !ry || !mx || !my || rx.profiles !== profiles || ry.profiles !== profiles || rx.measured !== mx || ry.measured !== my || !Number.isSafeInteger(n) || n < Math.max(0, mx + my - profiles) || n > Math.min(mx, my)) continue;
      const index = level === 'project' ? 0 : j + 1;
      if (level === 'lineage' && cat.studies[id].lineage[j] !== pop) continue;
      if (level === 'project' && (pop !== 'All profiles' || rows.length !== 1)) continue;
      const match385 = JSON.stringify([id, group, index, x, y, pop, profiles, mx, my, rx.detected, ry.detected, n]);
      const url = n ? studyURL(id, {
        tab: 'pair',
        group,
        index,
        gene: g,
        match385
      }) : '';
      map.set(pop, {
        n,
        url
      });
    }
    links.set(id, map);
  }
  return result;
}
export async function create({
  rows,
  count,
  g,
  a,
  order,
  cols,
  view,
  tag,
  included,
  f,
  clean,
  button,
  update
}) {
  const genes = g.split(','),
    lineage = ['lineage', 'subtype'].includes(a.level) ? a.lineage : '';
  if (!genes.every(x => /^[A-Za-z0-9_.-]{1,48}$/.test(x)) || a.ids && !a.ids.split(',').every(id => /^\d+$/.test(id) && cat.studies[id])) throw Error('Invalid project or gene');
  if (lineage && rows.some(t => (a.level === 'lineage' ? t.population : cat.subtypes[t.population]) !== lineage)) throw Error('Lineage mismatch');
  if (!included) {
    // Use the existing project-level scope even when a selected lineage
    // removes every expression row from one of the matching projects.
    const chosen = new Set(a.ids.split(',').filter(Boolean).map(Number));
    included = new Set(cat.studies.filter(t => (!chosen.size || chosen.has(t.id)) && (!a.dx || srow(t.id).codes.includes(a.dx)) && (!a.tech || t.modality.includes(a.tech)) && (!a.has || t.lineage.includes(a.has))).map(t => t.id));
  }
  const data = index380(rows, count, genes, included, lineage),
    ids = [...included].sort((x, y) => x - y);
  const links385 = await verified385(data, order, g, a.level);
  const peak = rows.reduce((v, r) => Math.max(v, r.mean || 0), 0) || 1;
  const controls = $('#controls'),
    plot = $('#plot'),
    note = $('#table>p');
  const original = [controls, plot, note].map(el => [el, el.style.display]);
  const projectMode = a.level === 'project',
    label = projectMode ? 'Dataset' : f.elements.level.selectedOptions[0].textContent;
  const keys = ['side380', 'pick380', 'metric380'];
  const axis = par.get('side380'),
    pick = par.get('pick380');
  if (axis && (keys.some(k => par.getAll(k).length > 1) || !['1', 'population', 'project'].includes(axis) || par.has('metric380') && !['mean', 'pct'].includes(par.get('metric380')) || projectMode && (axis === 'project' || pick) || pick && !(axis === 'project' ? ids.map(String) : axis === 'population' ? cols : []).includes(pick))) {
    const u = new URL(location.href);
    for (const key of keys) {
      par.delete(key);
      u.searchParams.delete(key);
    }
    history.replaceState(history.state, '', u.pathname + u.search + u.hash);
    throw Error('Invalid comparison link');
  }
  const container = el('section', '<div class="bar30"></div><div class="list380" tabindex="0"></div>');
  container.id = 'side380';
  container.hidden = true;
  container.setAttribute('aria-label', 'Expression by dataset and population');
  controls.before(container);
  button.setAttribute('aria-controls', container.id);
  const css = el('style');
  css.textContent = css380 + '#side380 .dual385{display:block;max-width:100%;text-align:left;margin-top:3px;border:0;padding:1px 0;color:#085877;font-size:13px;white-space:normal;background:none;line-height:1.3}\n#side380 .dual385:hover,#side380 .dual385:focus-visible{text-decoration:underline}\n#side380 .draft385 .dual385{display:none}\n#side380 .none385{display:block;font-size:13px;margin-top:3px}\n@media(max-width:640px){#side380 :is(.dual385,.none385){font-size:12px}}\n';
  document.head.append(css);
  const bar = container.firstElementChild,
    list = container.lastElementChild;
  bar.innerHTML = '<button type="button" id="close380">Single gene</button>' + (projectMode ? '' : sel('side380', 'Rows', opts([['project', label], ['population', 'Dataset']])) + '<label class="choice380"><span></span><select name="pick380"></select></label>') + sel('metric380', 'Measure', opts([['mean', 'Mean expression'], ['pct', 'Detection (%)']])) + '<button type="button" id="save380">Paired TSV</button>';
  const source = controls.querySelector('a[href*="expression.tsv"]').cloneNode(true);
  source.classList.remove('primary');
  bar.append(source);
  const output = $('#save380'),
    by = bar.querySelector('[name=side380]'),
    choice = bar.querySelector('[name=pick380]'),
    measure = bar.querySelector('[name=metric380]');
  const defaultAxis = cols.length === 1 || projectMode ? 'population' : 'project';
  const fields = ['dx', 'tech', 'level', 'has', 'lineage'];
  const current = () => ({
    side380: by?.value || 'population',
    pick380: choice?.value || '',
    metric380: measure.value
  });
  function carry(next) {
    if (container.hidden) return;
    if (fields.every(k => (next[k] || '') === (a[k] || '')) && (next.ids || '') === a.ids) Object.assign(next, current());else Object.assign(next, {
      side380: '1',
      metric380: measure.value
    });
  }
  list.addEventListener('click', ev => {
    const link = ev.target.closest('.dual385');
    if (!link) return;
    sync();
    if (output.disabled) return;
    try {
      history.replaceState({
        ...history.state,
        dual385: {
          link: link.dataset.href,
          top: list.scrollTop
        }
      }, '');
    } catch {}
    location.href = link.dataset.href;
  });
  function sync() {
    output.disabled = clean(f.elements.gene.value) !== g || fields.some(k => f.elements[k].value !== a[k]);
    list.classList.toggle('draft385', output.disabled);
  }
  f.addEventListener('input', sync);
  function persist() {
    const u = new URL(location.href),
      state = container.hidden ? {} : current();
    for (const key of keys) for (const params of [u.searchParams, par]) {
      if (state[key]) params.set(key, state[key]);else params.delete(key);
    }
    history.replaceState(history.state, '', u.pathname + u.search + u.hash);
    button.setAttribute('aria-expanded', String(!container.hidden));
    update();
  }
  function choose(pick) {
    if (!choice) return;
    const project = by.value === 'project';
    choice.previousElementSibling.textContent = project ? 'Dataset' : label;
    choice.innerHTML = opts(project ? ids.map(id => [id, shortid(srow(id).project) + ' · ' + id]) : cols);
    if (pick && [...choice.options].some(t => t.value === pick)) choice.value = pick;else choice.value = project ? String(order[0]) : cols[0];
  }
  function render() {
    const {
      side380: axis,
      pick380: pick,
      metric380: metric
    } = current();
    const fixed = axis === 'project',
      ratio = metric === 'pct',
      limit = ratio ? 100 : peak;
    const show = (id, pop) => ({
      id,
      pop,
      pair: genes.map(gene => data.get(id)?.get(pop)?.get(gene))
    });
    const visible = fixed ? cols.map(pop => show(+pick, pop)) : ids.map(id => show(id, projectMode ? cols[0] : pick));
    const cell = r => {
      const start = '<td data-status="' + status380(r) + '">';
      if (!r?.measured) return start + '<span class="missing380">' + (r ? 'Unmeasured' : 'No profiles') + '</span></td>';
      return start + '<div class="values380"><strong>' + disp(r[metric]) + (ratio ? '%' : '') + '</strong>' + '<span>' + fmt(r.detected) + ' / ' + fmt(r.measured) + '</span></div>' + '<span aria-hidden="true" class="line380"><i style="width:' + r[metric] / limit * 100 + '%"></i></span></td>';
    };
    const heading = gene => '<th scope="col">' + e(gene) + '<span>Detected / measured</span></th>';
    list.innerHTML = '<table aria-label="' + e(g + ' · ' + measure.selectedOptions[0].textContent) + '"><thead><tr><th scope="col">' + (fixed ? studyLink(+pick) : 'Dataset') + '</th>' + genes.map(heading).join('') + '</tr></thead><tbody>' + visible.map(({
      id,
      pop,
      pair
    }) => '<tr data-study="' + id + '" data-pop="' + e(pop) + '"><th scope="row">' + (fixed && cols.length > 1 ? '<button type="button" class="jump380" title="Compare across datasets">' + e(pop) + '</button>' : fixed ? e(pop) : studyLink(id)) + links385.badge(id, pop) + '</th>' + pair.map(cell).join('') + '</tr>').join('') + '</tbody></table>';
    const query = ur('/gene', {
      gene: g,
      dx: a.dx,
      ids: a.ids,
      tech: a.tech,
      has: a.has,
      level: a.level,
      lineage,
      view,
      site320: tag,
      ...current()
    });
    output.onclick = () => {
      sync();
      if (output.disabled) return;
      const tsv = visible.map(({
        id,
        pop,
        pair
      }) => {
        const record = {
          project_id: id,
          project: srow(id).project,
          population: pop,
          profiles: pair[0]?.profiles,
          level: a.level
        };
        pair.forEach((r, i) => {
          const key = i ? 'b_' : 'a_';
          record[key + 'gene'] = genes[i];
          record[key + 'status'] = status380(r);
          record[key + 'measured'] = r?.measured;
          record[key + 'detected'] = r?.measured ? r.detected : null;
          record[key + 'mean'] = r?.measured ? r.mean : null;
          record[key + 'pct'] = r?.measured ? r.pct : null;
        });
        return {
          ...record,
          selected_metric: metric,
          fixed_axis: axis,
          disease_filter: a.dx,
          tissue_tag: tag,
          tag_scope: 'whole_project',
          project_technology_filter: a.tech,
          project_cell_filter: a.has,
          analysis_lineage: lineage,
          ...links385.record(id, pop),
          project_link: studyURL(id),
          query_link: query
        };
      });
      saveRows('Expression_pair_' + genes.join('_'), tsv);
    };
    sync();
    persist();
  }
  if (by) {
    list.addEventListener('click', ev => {
      const jump = ev.target.closest('.jump380');
      if (!jump) return;
      by.value = 'population';
      choose(jump.closest('tr').dataset.pop);
      list.scrollTop = 0;
      render();
      choice.focus({
        preventScroll: true
      });
    });
    by.onchange = () => {
      choose();
      list.scrollTop = 0;
      render();
    };
    choice.onchange = () => {
      list.scrollTop = 0;
      render();
    };
  }
  measure.onchange = render;
  $('#close380').onclick = () => {
    container.hidden = true;
    for (const [node, display] of original) node.style.display = display;
    persist();
    button.focus({
      preventScroll: true
    });
  };
  let first = true;
  function open() {
    if (first) {
      if (by) by.value = ['project', 'population'].includes(par.get('side380')) ? par.get('side380') : defaultAxis;
      measure.value = par.get('metric380') === 'pct' ? 'pct' : par.get('metric380') === 'mean' ? 'mean' : controls.querySelector('[name=metric]').value;
      choose(axis ? par.get('pick380') : null);
      first = false;
    }
    for (const [node] of original) node.style.display = 'none';
    container.hidden = false;
    const auto = par.has('side380');
    render();
    if (!auto) $('#close380').focus({
      preventScroll: true
    });else if (history.state?.dual385) {
      const {
        dual385: prev,
        ...state
      } = history.state;
      const node = [...list.querySelectorAll('.dual385')].find(x => x.dataset.href === prev.link);
      if (node && Number.isSafeInteger(Math.round(prev.top))) {
        list.scrollTop = prev.top;
        node.focus({
          preventScroll: true
        });
      }
      try {
        history.replaceState(state, '');
      } catch {}
    }
  }
  return {
    open,
    carry
  };
}
