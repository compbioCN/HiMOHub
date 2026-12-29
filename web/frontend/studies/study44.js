'use strict';

window.data44 = {};
async function detail44(t) {
  if (t?.idx == null) return;
  if (!window.data44[t.idx]) {
    const d = await get('/api/metadata44?idx=' + t.idx);
    if (d.title) window.data44[t.idx] = d;
  }
}
const compareGet44 = d => get(ur('/api/compare44', d));
function comparisonMenu44(contrasts, fields) {
  const menus = [];
  for (const c of contrasts) {
    const both = c.case + ' ' + c.ref;
    const type = /lesion/i.test(both) && /baseline/i.test(both) ? 'Lesion and visit' : /post-treatment|week \d|day \d|month \d|· post|\b(D28|M3|T6)\b/i.test(both) ? 'Visit' : /inflamed|lesion|white matter/i.test(both) ? 'Tissue status' : /active sjia|stable ipf|progressive ipf/i.test(both) ? 'Disease activity' : 'Disease';
    const label = type + ' · ' + c.tissue + ' · ' + (c.mode === 'nucleus' ? 'snRNA' : 'scRNA');
    let o = menus.find(k => k.title === label && !k.data.some(r => r.case === c.case && r.ref === c.ref));
    if (!o) {
      o = {
        key: 'fit.' + c.key,
        title: label,
        labels: [],
        data: []
      };
      menus.push(o);
    }
    o.data.push(c);
    for (const k of [c.case, c.ref]) if (!o.labels.includes(k)) o.labels.push(k);
  }
  for (let [key, d] of Object.entries(fields)) if (d.labels.length >= 2) menus.push({
    ...d,
    key,
    title: d.title.replace(/^Diagnosis/, 'Disease')
  });
  return menus;
}
function choose44(form, menus, change) {
  const u = form.elements,
    opt = (k, t) => '<option value="' + e(k) + '">' + e(t) + '</option>';
  u.by.innerHTML = [true, false].map(fit => {
    const sets = menus.filter(m => Boolean(m.data) === fit);
    return sets.length ? '<optgroup label="' + (fit ? 'Donor models' : 'Study metadata') + '">' + sets.map(m => opt(m.key, m.title)).join('') + '</optgroup>' : '';
  }).join('');
  const at = () => menus.find(m => m.key === u.by.value);
  const model = (m, a, b) => m.data?.find(c => c.case === m.labels[a] && c.ref === m.labels[b] || c.case === m.labels[b] && c.ref === m.labels[a]);
  const state = () => {
    let m = at(),
      a = +u.a.value,
      b = +u.b.value,
      c = model(m, a, b);
    return {
      m,
      a,
      b,
      c,
      flip: c ? m.labels[a] === c.ref : b < a
    };
  };
  function reset(first, second) {
    const m = at();
    u.a.innerHTML = m.labels.map((v, i) => opt(i, v)).join('');
    u.a.value = m.labels[first] != null ? first : 0;
    const a = +u.a.value;
    u.b.innerHTML = m.labels.map((v, i) => a !== i && (!m.data || model(m, a, i)) ? opt(i, v) : '').join('');
    if ([...u.b.options].some(x => x.value === String(second))) u.b.value = second;
    change(state());
  }
  u.by.onchange = () => reset(0, 1);
  u.a.onchange = () => reset(+u.a.value, +u.b.value);
  u.b.onchange = () => change(state());
  form.querySelector('.swap44').onclick = () => reset(+u.b.value, +u.a.value);
  let a = +(par.get('a') || 0),
    b = +(par.get('b') || 1);
  // Resolve a published model even when a menu's ordering has changed.
  const modelKey = par.get('model') || par.get('population');
  const matches = c => c.models.some(x => x.key === modelKey);
  const menu = modelKey && menus.find(m => m.data?.some(matches));
  if (menu) {
    u.by.value = menu.key;
    const contrast = menu.data.find(matches);
    if (par.has('reverse71') || menu.key !== par.get('by') || model(menu, a, b) !== contrast) {
      a = menu.labels.indexOf(contrast.case);
      b = menu.labels.indexOf(contrast.ref);
      if (par.get("reverse71") === "1") [a, b] = [b, a];
    }
  } else if (menus.some(m => m.key === par.get('by'))) u.by.value = par.get('by');
  reset(a, b);
  return state;
}
function pickBar44() {
  return '<div class="pick44">' + sel('by', 'Compare by', '') + sel('a', 'Group 1', '') + '<button class="swap44" type="button" title="Swap groups" aria-label="Swap groups">⇄</button>' + sel('b', 'Group 2', '') + '<button class="primary">Compare</button></div>';
}
function counts47(design) {
  const {
    sizes,
    unit,
    donors,
    eligible,
    pairs,
    reason
  } = design;
  const counts = sizes.map(fmt).join(' vs ') + ' ' + unit;
  const groups = donors?.some(Boolean) ? donors.map(fmt).join(' vs ') + ' linked donors · ' + counts : counts;
  const threshold = eligible?.some((n, i) => n !== donors[i]) ? eligible.map(fmt).join(' vs ') + ' donors with ≥20 profiles.' : '';
  const message = {
    no_ids: 'Donor IDs unavailable.',
    nonclinical: 'Donor tests require a clinical grouping.',
    mixed: 'Donor tests require one tissue and one assay.',
    paired: fmt(pairs) + ' eligible pairs. At least 3 pairs are required.',
    replicates: (threshold ? threshold + ' ' : '') + 'At least 3 donors per group are required.',
    size: 'This selection exceeds the interactive test limit.'
  };
  return [groups, 'Pooled means. ' + (message[reason] || '')];
}

// Only use the actual fitted design, with the original tissue and direction.
// A pooled metadata selection can encompass several different donor models.
function donorLinks48(id, tab, menus, abundance, selected) {
  const sections = [];
  for (const fit of menus) for (const c of fit.data || []) {
    const key = c.models.find(x => x.level === 'all') || c.models[0];
    if (!abundance && !key) continue;
    const a = fit.labels.indexOf(c.case),
      b = fit.labels.indexOf(c.ref);
    const population = abundance ? selected === 'subtype' ? 'subtype' : 'lineage' : key.key;
    const url = studyURL(id, {
      tab,
      by: fit.key,
      a,
      b,
      population
    });
    const cases = abundance ? c.n_case : key.n_case,
      refs = abundance ? c.n_ref : key.n_ref;
    const counts = c.paired ? fmt(cases) + ' donor pairs' : fmt(cases) + ' vs ' + fmt(refs) + ' donors';
    const text = c.case + ' vs ' + c.ref + ' · ' + c.tissue + ' · ' + (c.mode === 'nucleus' ? 'snRNA' : 'scRNA');
    sections.push('<div><a href="' + e(url) + '" data-fit="' + e(c.key) + '">' + e(text) + '</a> · ' + e(counts) + '</div>');
  }
  return sections.length ? '<strong>Study donor models</strong>' + sections.join('') : '';
}
// A saved donor comparison and a class name are both required. Never join by row position.
const Paired169 = (() => {
  const unique = (rows, fn) => {
    const matches = rows.filter(fn);
    return matches.length === 1 ? matches[0] : null;
  };
  const eligible = (id, c) => !!(c?.paired && String(c.id) === String(id) && Array.isArray(c.models) && /\bbaseline\b/i.test(c.ref) && /\b(post|day \d|week \d|month \d)/i.test(c.case) && c.prop_n > 0 && c.models.some(x => x.level === 'class'));
  const valid = x => x && Number.isSafeInteger(x.n_case) && x.n_case > 0 && x.n_case === x.n_ref;
  const list = (id, c, data) => {
    if (!eligible(id, c) || !data?.paired || data.case !== c.case || data.ref !== c.ref || !Array.isArray(data.rows)) return [];
    const rows = data.rows.filter(p => p.level === 'class' && p.method === 'Paired t test' && p.denominator === 'All named profiles' && valid(p));
    const result = [];
    for (const p of rows) {
      if (!/^[A-Za-z0-9]+$/.test(p.cluster) || !unique(rows, t => t.cluster === p.cluster)) continue;
      const key = c.key + '__' + p.cluster;
      const model = unique(c.models, m => m.key === key);
      if (model && (model.label !== p.label || model.level !== 'class' || model.cluster !== p.cluster || !valid(model) || model.n_case !== model.n_donors || !Number.isSafeInteger(model.genes) || model.genes < 1)) continue;
      if (!model && c.models.some(x => x.key === key || x.level === 'class' && x.label === p.label)) continue;
      result.push({
        p,
        model,
        key
      });
    }
    return result;
  };
  function write(box, entry, href, text, profiles = '') {
    const {
      p,
      model,
      key
    } = entry;
    const info = document.createElement('span');
    info.dataset.paired169 = key;
    info.setAttribute('aria-label', p.label + ' donor pairs');
    info.style.overflowWrap = 'anywhere';
    info.innerHTML = 'Expression ' + (model ? '<strong style="white-space:nowrap">' + fmt(model.n_case) + ' pairs</strong> · ' + fmt(model.genes) + ' genes tested' + (profiles ? ' · ' + e(profiles) : '') : 'unavailable') + ' · Proportions <strong style="white-space:nowrap">' + fmt(p.n_case) + ' pairs</strong>';
    if (href) {
      const link = document.createElement('a');
      link.textContent = text;
      link.href = href;
      link.dataset.open169 = '';
      link.style.whiteSpace = 'nowrap';
      info.append(' · ', link);
    }
    info.title = 'Expression requires ≥20 profiles and ≥10,000 counts for this class at each visit. Proportions include eligible donors with zero profiles of this class.';
    box.replaceChildren(info);
  }
  function save(key) {
    const u = new URL(location.href);
    if (key) u.searchParams.set('class169', key);else u.searchParams.delete('class169');
    history.replaceState(history.state, '', u.pathname + u.search + u.hash);
  }
  function menu(id, c, donor, fields, flip, key) {
    const m = unique(comparisonMenu44(donor.contrasts.filter(x => x.prop_n), fields), t => t.data?.some(r => r.key === c.key));
    if (!m) return;
    let a = m.labels.indexOf(c.case),
      b = m.labels.indexOf(c.ref);
    if (a < 0 || b < 0 || a === b || unique(m.data, x => x.case === c.case && x.ref === c.ref || x.case === c.ref && x.ref === c.case)?.key !== c.key) return;
    if (flip) [a, b] = [b, a];
    return studyURL(id, {
      tab: 'proportions',
      by: m.key,
      a,
      b,
      population: 'lineage',
      group: 'lineage',
      class169: key
    });
  }
  function select(box, id, items, flip, key) {
    box.replaceChildren();
    const which = document.createElement('select'),
      summary = document.createElement('span');
    summary.style.maxWidth = '100%';
    which.style.maxWidth = '100%';
    which.style.width = 'auto';
    which.setAttribute('aria-label', 'Donor pairs by cell type');
    which.dataset.select169 = '';
    which.add(new Option('Donor pairs by cell type', ''));
    for (const t of items) which.add(new Option(t.p.label, t.key));
    const layout = document.createElement('div');
    layout.style.cssText = 'display:flex;align-items:center;gap:6px 12px;flex-wrap:wrap;min-width:0';
    layout.append(which, summary);
    box.append(layout);
    which.onchange = () => {
      summary.replaceChildren();
      const x = items.find(v => v.key === which.value);
      if (x) write(summary, x, x.model && studyURL(id, {
        tab: 'genes',
        model: x.key,
        reverse71: +flip
      }), 'View expression');
      save(x?.key);
    };
    if (key) {
      if (!items.some(t => t.key === key)) {
        summary.textContent = 'Selected cell type unavailable. Choose a cell type.';
        return;
      }
      which.value = key;
      which.onchange();
    }
  }
  return {
    eligible,
    list,
    write,
    save,
    menu,
    select
  };
})();
// Provenance belongs to the model that returned the table, not the state
// of the form at download time. Reuse the rendered order and current filter.
// Only a verified donor model can attach this context. Its foreground uses
// the full table regardless of the selected gene or current volcano colors.
// The full ORA and its adjustment family stay fixed. Only the ten plotted
// records may change. Both directions own independent table and chart state.
function follow235(section, meta, rows) {
  const table = section.firstElementChild,
    plot = section.lastElementChild;
  const bar = table.querySelector('.bar30'),
    download = bar?.querySelector(':scope > button');
  if (!download || !plot?.querySelector('svg') || typeof dots44 !== 'function') return;
  const original = [...plot.childNodes];
  const dir = meta.direction === 'higher_in_group_1' ? 'up' : 'down';
  const filename = ['HiMOHub', meta.study_id, meta.model_key, meta.orientation, meta.library, dir, 'table'].join('_').replace(/[^a-zA-Z0-9_.-]/g, '_');
  const toolbar = document.createElement('div');
  toolbar.className = 'follow235';
  toolbar.style.cssText = 'display:none;align-items:center;flex-wrap:wrap;gap:.45rem .7rem;margin-bottom:.45rem';
  const label = document.createElement('label'),
    check = document.createElement('input');
  label.style.cssText = 'display:flex;align-items:center;gap:.35rem;cursor:pointer';
  check.type = 'checkbox';
  check.style.cssText = 'margin:0;width:1rem;height:1rem;cursor:pointer';
  label.append(check, 'Match plot to table');
  const status = document.createElement('span');
  status.setAttribute('role', 'status');
  const reset = document.createElement('button');
  reset.type = 'button';
  reset.textContent = 'Reset';
  reset.title = 'Clear the filter, sorting and plot selection';
  toolbar.append(label, status, reset);
  bar.after(toolbar);
  let prior;
  function render(shown, text, key, order, clear) {
    const n = shown.length;
    const active = check.checked,
      filtered = !!text;
    const changed = filtered || !!key;
    toolbar.style.display = changed || active ? 'flex' : 'none';
    download.disabled = !n;
    reset.onclick = () => {
      check.checked = false;
      clear();
      bar.querySelector('input')?.focus();
    };
    check.onchange = () => render(shown, text, key, order, clear);
    const head = table.querySelector('thead');
    const sort = key ? head?.querySelector('[data-key="' + key + '"]') : null;
    if (sort && !sort.parentElement.hasAttribute('aria-sort')) {
      sort.parentElement.setAttribute('aria-sort', order > 0 ? 'ascending' : 'descending');
      const arrow = document.createElement('span');
      arrow.textContent = order > 0 ? ' ↑' : ' ↓';
      arrow.setAttribute('aria-hidden', 'true');
      sort.append(arrow);
    }
    if (!active) {
      status.textContent = changed ? 'Original plot · ' + fmt(Math.min(10, rows.length)) + ' of ' + fmt(rows.length) : '';
      if (prior) plot.replaceChildren(...original);
      prior = null;
      return;
    }
    status.textContent = !n ? 'No matching sets' : n > 10 ? 'First 10 of ' + fmt(n) : fmt(n) + (n === 1 ? ' set plotted' : ' sets plotted');
    const display = shown.slice(0, 10);
    if (prior && n === prior.n && filtered === prior.filtered && key === prior.key && order === prior.order && display.every((r, i) => prior.display[i] === r)) return;
    prior = {
      n,
      filtered,
      key,
      order,
      display
    };
    if (!n) {
      plot.replaceChildren();
      return;
    }
    dots44(plot, display, filename);
    const svg = plot.querySelector('svg');
    if (!svg) return;
    const node = document.createElementNS('http://www.w3.org/2000/svg', 'metadata');
    node.id = 'ora230-' + meta.direction;
    node.textContent = JSON.stringify({
      ...meta,
      plot_scope: 'table',
      table_filtered: filtered,
      matching_sets: n,
      table_order: key || 'p',
      order_direction: key && order < 0 ? 'descending' : 'ascending',
      displayed_sets: display.map(r => r.term)
    });
    svg.prepend(node);
  }
  table.updateTerms235 = render;
}

// The overlap is defined by the fitted model and the directional BH foreground.
// Link an exact original row only. A gene by itself does not inherit a set q value.
const Overlap242 = (() => {
  function index(rows, ref) {
    const map = new Map();
    for (const r of rows) {
      if (typeof r?.gene !== 'string') continue;
      const key = r.gene.trim().toUpperCase();
      if (!ref.up.has(key) && !ref.down.has(key)) continue;
      if (map.has(key) || !Exact225.safe(r.gene) || !Number.isFinite(r.effect) || !(Number.isFinite(r.q) && r.q >= 0 && r.q < .05 && Number.isFinite(r.p) && r.p >= 0 && r.p <= 1) || !(ref.up.has(key) && r.effect > 0 || ref.down.has(key) && r.effect < 0)) {
        map.set(key, null);
      } else map.set(key, r);
    }
    return map;
  }
  function resolve(row, dir, genes) {
    if (!row || typeof row.genes !== 'string' || !['up', 'down'].includes(dir)) return;
    const names = row.genes.split(', ');
    if (!names.length || names.length !== row.hits || new Set(names).size !== names.length) return;
    const list = names.map(k => genes.get(k));
    if (list.every(r => r && (dir === 'up' ? r.effect > 0 : r.effect < 0))) return list;
  }
  function metric(x) {
    if (!x) return '0';
    const text = disp(x);
    if (Number(text) === .05 && x !== .05) return String(x);
    return text;
  }
  function bind(section, meta, rows, dir, genes) {
    const table = section.firstElementChild,
      prior = table.updateTerms235;
    if (typeof prior !== 'function' || !genes.size) return;
    const lookup = new Map();
    for (const r of rows) lookup.set(r.term, lookup.has(r.term) ? null : r);
    const line = dir === 'up' ? 'Higher in group 1' : 'Higher in group 2';
    function make(tag, text, style) {
      const e = document.createElement(tag);
      if (text != null) e.textContent = text;
      if (style) e.style.cssText = style;
      return e;
    }
    function geneLink(r, label = r.gene) {
      const a = make('a', label, 'text-decoration:underline;text-underline-offset:2px;overflow-wrap:anywhere');
      a.className = 'gene242';
      a.href = meta.path + '&gene=' + encodeURIComponent(r.gene) + '&focus242=1';
      a.target = '_blank';
      a.rel = 'noopener noreferrer';
      a.title = r.gene + ' · log₂ FC ' + metric(r.effect) + ' · P ' + metric(r.p) + ' · BH q ' + metric(r.q);
      a.setAttribute('aria-label', a.title + ' · Open model and volcano in a new tab');
      return a;
    }
    let active;
    function dismiss(focus) {
      if (!active) return;
      const {
        trigger,
        panel
      } = active;
      active = null;
      panel.remove();
      trigger.setAttribute('aria-expanded', 'false');
      trigger.removeAttribute('aria-controls');
      if (focus) trigger.focus();
    }
    function view(trigger, row, list) {
      if (active?.trigger === trigger) {
        dismiss(false);
        return;
      }
      dismiss(false);
      const panel = make('section', null, 'margin:.6rem 0 0;border:1px solid #bdd2e5;border-radius:4px;padding:.6rem;background:white;min-width:0');
      panel.id = 'overlap242-' + dir;
      panel.className = 'overlap242';
      panel.setAttribute('aria-label', 'Overlapping genes · ' + line);
      const head = make('div', null, 'display:flex;align-items:start;gap:.4rem;justify-content:space-between;margin-bottom:.35rem');
      const title = make('div', null, 'overflow-wrap:anywhere;min-width:0');
      title.append(make('strong', term44(row.term)), make('div', meta.population + ' · ' + line + ' · ' + (dir === 'up' ? meta.group_1 : meta.group_2) + ' · Set BH q ' + metric(row.q)));
      const close = make('button', 'Close', 'flex-shrink:0');
      close.type = 'button';
      close.onclick = () => dismiss(true);
      head.append(title, close);
      const scroll = make('div', null, 'overflow:auto;max-height:18rem');
      const report = make('table', null, 'width:100%;table-layout:fixed;border-collapse:collapse;font-variant-numeric:tabular-nums;font-size:.9em');
      report.setAttribute('aria-label', 'Gene results for ' + term44(row.term));
      const labels = ['Gene ↗', 'log₂ FC', 'P', 'BH q'];
      const header = report.createTHead().insertRow(),
        body = report.createTBody();
      const style = i => 'padding:.32rem .18rem;overflow-wrap:anywhere;text-align:' + (i ? 'right' : 'left') + ';border-bottom:1px solid #d7e5f0;';
      labels.forEach((label, i) => {
        const th = make('th', label, style(i) + 'position:sticky;top:0;background:#edf5fb;color:#132f49');
        th.scope = 'col';
        if (i === 1) th.title = 'Group 1 minus group 2';
        if (i === 3) th.title = 'Gene BH q in this model';
        header.append(th);
      });
      for (const r of list) {
        const tr = body.insertRow();
        const td = tr.insertCell();
        td.style.cssText = style(0);
        td.append(geneLink(r));
        for (const [i, n] of [r.effect, r.p, r.q].entries()) {
          const cell = tr.insertCell();
          cell.style.cssText = style(i + 1);
          cell.textContent = metric(n);
          cell.title = String(n);
        }
      }
      scroll.append(report);
      panel.append(head, scroll);
      table.append(panel);
      trigger.setAttribute('aria-expanded', 'true');
      trigger.setAttribute('aria-controls', panel.id);
      active = {
        trigger,
        panel
      };
      panel.onkeydown = e => {
        if (e.key === 'Escape') {
          e.preventDefault();
          dismiss(true);
        }
      };
      panel.querySelector('a').focus({
        preventScroll: true
      });
      panel.scrollIntoView({
        block: 'nearest'
      });
    }
    function render() {
      dismiss(false);
      // Resolve by the original term and the exact overlap on the displayed page,
      // independent of the current filter, sort order or page number.
      const grid = table.querySelector('.scroll30 .grid30');
      const cols = Array.from(grid?.tHead?.rows[0]?.cells || [], c => c.querySelector('[data-key]')?.dataset.key);
      if (!['term', 'hits', 'genes'].every(k => cols.includes(k))) return;
      for (const tr of grid.tBodies[0].rows) {
        const term = tr.cells[cols.indexOf('term')]?.querySelector('span[title]')?.title;
        const row = lookup.get(term),
          items = resolve(row, dir, genes);
        if (!items) continue;
        const hits = tr.cells[cols.indexOf('hits')],
          details = tr.cells[cols.indexOf('genes')]?.querySelector('details');
        const raw = details?.lastChild;
        if (hits?.textContent !== fmt(row.hits) || raw?.nodeType !== 3 || raw.textContent !== row.genes) continue;
        const b = make('button', fmt(row.hits), 'padding:.2rem .45rem;min-height:28px;min-width:30px;line-height:1.25;color:#10588d;background:#f1f7fe;border:1px solid #afcde7;border-radius:4px;cursor:pointer');
        b.type = 'button';
        b.className = 'hits242';
        b.setAttribute('aria-expanded', 'false');
        b.title = 'View gene effects · ' + term44(term);
        b.setAttribute('aria-label', b.title + ' · ' + line);
        b.onclick = () => view(b, row, items);
        hits.replaceChildren(b);
        details.addEventListener('toggle', () => {
          if (!details.open || !raw.isConnected) return;
          const frag = document.createDocumentFragment();
          for (const [i, x] of items.entries()) {
            if (i) frag.append(', ');
            frag.append(geneLink(x, x.gene.toUpperCase()));
          }
          raw.replaceWith(frag);
        });
      }
    }
    table.updateTerms235 = (...args) => {
      prior(...args);
      render();
    };
    render();
  }
  // One-time positioning hint, consumed on a verified exact URL only.
  // The saved address and TSV paths remain the canonical S225 links.
  let consumed = false;
  function locate(block, id, model, flip, d) {
    if (consumed || par.get('focus242') !== '1') return;
    consumed = true;
    const keys = ['id', 'tab', 'model', 'reverse71', 'gene', 'focus242'];
    if (!keys.every(k => par.getAll(k).length === 1) || [...par.keys()].some(k => !keys.includes(k)) || par.get('id') !== String(id) || par.get('tab') !== 'genes' || par.get('model') !== model || par.get('reverse71') !== (flip ? '1' : '0') || d.mode !== 'model' || !d.view72 || !d.ora) return;
    const table = block.querySelector('.table44');
    const gene = par.get('gene'),
      match = table?.exactRows225;
    if (match?.length !== 1 || match[0].gene !== gene) return;
    requestAnimationFrame(() => {
      if (!block.isConnected || table.exactRows225 !== match) return;
      const heading = block.querySelector('h3') || table;
      heading.style.scrollMarginTop = '7rem';
      heading.scrollIntoView({
        block: 'start'
      });
    });
  }
  return {
    index,
    resolve,
    bind,
    locate
  };
})();
const Ora230 = (() => {
  const count = n => Number.isSafeInteger(n) && n >= 0;
  const prob = n => Number.isFinite(n) && n >= 0 && n <= 1;
  const safe = x => typeof x === 'string' && /^[\s\u0000-\u001f]*[=+\-@]/.test(x) ? "'" + x : x;
  const keys = ['bp', 'cc', 'mf', 'reactome', 'kegg', 'hallmark', 'tf'];
  function input(rows) {
    const bg = new Set(),
      up = new Set(),
      down = new Set();
    for (const r of rows) {
      if (typeof r.gene !== 'string' || !Number.isFinite(r.effect) || !prob(r.p) || !prob(r.q)) continue;
      const name = r.gene.trim().toUpperCase();
      if (!name || ['NA', 'NONE', 'NAN', '-'].includes(name)) continue;
      bg.add(name);
      if (r.q < .05 && r.effect !== 0) (r.effect > 0 ? up : down).add(name);
    }
    let conflicts = 0;
    for (const name of up) if (down.has(name)) {
      up.delete(name);
      down.delete(name);
      conflicts++;
    }
    return {
      up,
      down,
      background: bg.size,
      conflicts
    };
  }
  function validated(d, selection, ref) {
    if (!d || d.library !== selection || !keys.includes(selection) || !count(d.tested) || d.background !== ref.background || d.conflicts !== ref.conflicts || d.up_n !== ref.up.size || d.down_n !== ref.down.size) return false;
    for (const k of ['up', 'down']) {
      const n = d[k + '_n'],
        rows = d[k];
      if (!Array.isArray(rows) || rows.length > d.tested || !n && rows.length) return false;
      for (const r of rows) {
        if (typeof r?.term !== 'string' || !r.term || !prob(r.p) || !prob(r.q) || !count(r.size) || !count(r.hits) || r.size < 5 || r.size > 500 || r.size >= d.background || r.hits < 1 || r.hits > Math.min(n, r.size) || r.ratio !== r.hits + '/' + n || r.fold !== r.hits * d.background / (r.size * n) || typeof r.genes !== 'string') return false;
        const names = r.genes.split(', ');
        if (names.length !== r.hits || names.some(name => !ref[k].has(name))) return false;
      }
    }
    return true;
  }
  function enrich(meta, dir, d, title) {
    const {
      effect_unit,
      effect_direction,
      path,
      ...context
    } = meta;
    return {
      ...context,
      input_effect_unit: effect_unit,
      input_effect_direction: effect_direction,
      library: d.library,
      library_name: title,
      direction: dir === 'up' ? 'higher_in_group_1' : 'higher_in_group_2',
      higher_in: dir === 'up' ? meta.group_1 : meta.group_2,
      background_genes: d.background,
      input_genes: d[dir + '_n'],
      input_rule: 'gene_BH_q_lt_0.05',
      conflicting_genes_excluded_from_input: d.conflicts,
      min_set_size: 5,
      max_set_size: Math.min(d.background - 1, 500),
      set_test: 'hypergeometric_upper_tail',
      set_correction: 'BH_per_direction_within_library',
      sets_tested: d.tested,
      sets_with_overlap: d[dir].length,
      path: path + '&lib72=' + d.library + '&ora230=' + dir
    };
  }
  function attach(section, meta, rows) {
    const table = section.firstElementChild;
    const cols = Object.fromEntries(Object.entries(meta).map(([k, v]) => [k, safe(v)]));
    table.exportRows222 = shown => shown.map(r => ({
      ...r,
      term: safe(r.term),
      genes: safe(r.genes),
      ...cols,
      exported_sets: shown.length
    }));
    const svg = section.querySelector('svg');
    if (!svg) return;
    const node = document.createElementNS('http://www.w3.org/2000/svg', 'metadata');
    node.id = 'ora230-' + meta.direction;
    node.textContent = JSON.stringify({
      ...meta,
      displayed_sets: rows.slice(0, 10).map(r => r.term)
    });
    svg.prepend(node);
    follow235(section, meta, rows);
  }
  let usedInitialLink = false;
  function bind(root, meta, response) {
    const box = root.querySelector('.ora44'),
      select = box?.querySelector('select[name=library]');
    if (!select || !response.ora || !response.view72) return;
    const ref = input(response.rows);
    let genes242;
    const incoming = par.get('ora230');
    let restore = !usedInitialLink && ['ora230', 'lib72', 'id', 'model', 'reverse71'].every(k => par.getAll(k).length === 1) && par.get('id') === String(meta.study_id) && par.get('model') === meta.model_key && par.get('reverse71') === (meta.orientation === 'reverse' ? '1' : '0') && ['up', 'down'].includes(incoming);
    usedInitialLink = true;
    function update(d) {
      if (!validated(d, select.value, ref)) return;
      const title = select.selectedOptions[0]?.textContent.trim();
      const dirs = ['up', 'down'].filter(k => d[k].length);
      const sections = Array.from(box.querySelectorAll('.terms44'));
      if (!title || sections.length !== dirs.length) return;
      if (d.tested) {
        const heading = box.querySelector('.method44');
        heading.textContent += ' · ' + fmt(d.tested) + ' sets per BH correction';
      }
      for (const [j, dir] of dirs.entries()) {
        const section = sections[j];
        attach(section, enrich(meta, dir, d, title), d[dir]);
        if (!genes242) genes242 = Overlap242.index(response.rows, ref);
        Overlap242.bind(section, meta, d[dir], dir, genes242);
        if (restore && dir === incoming && d.library === par.get('lib72')) {
          restore = false;
          requestAnimationFrame(() => {
            const url = new URL(location.href);
            if (!section.isConnected || select.value !== d.library || url.searchParams.get('lib72') !== d.library) return;
            const h = section.previousElementSibling;
            if (h?.tagName !== 'H3') return;
            url.searchParams.set('ora230', dir);
            history.replaceState(null, '', url.pathname + url.search + url.hash);
            h.style.scrollMarginTop = '7rem';
            h.scrollIntoView({
              block: 'start'
            });
          });
        }
      }
    }
    select.addEventListener('change', event => {
      if (event.isTrusted || par.get('lib72') !== select.value) restore = false;
      const u = new URL(location.href);
      if (!u.searchParams.has('ora230')) return;
      u.searchParams.delete('ora230');
      history.replaceState(null, '', u.pathname + u.search + u.hash);
    });
    select.addEventListener('result72', event => update(event.detail));
    update(response.ora);
  }
  return {
    bind,
    input,
    validated,
    enrich
  };
})();
const ModelExport222 = (() => {
  const positive = n => Number.isSafeInteger(n) && n > 0;
  function metadata(id, donor, contrast, population, response, flip) {
    if (response?.mode !== 'model' || !Array.isArray(response.rows) || !Number.isSafeInteger(Number(id)) || Number(id) < 0 || String(donor?.id) !== String(id) || !donor.project || !Array.isArray(contrast?.models) || !contrast.key || !population) return;
    const candidates = contrast.models.filter(m => m.key === population);
    if (candidates.length !== 1) return;
    const m = candidates[0],
      r = response,
      c = contrast;
    const x = flip ? m.n_ref : m.n_case,
      y = flip ? m.n_case : m.n_ref;
    const first = flip ? c.ref : c.case,
      second = flip ? c.case : c.ref;
    if (![x, y, m.n_donors, m.genes, m.profiles].every(positive) || m.genes !== r.rows.length || x !== r.n1 || y !== r.n2 || r.profiles !== m.profiles || !first || !second || first !== r.case || second !== r.ref || !['all', 'class', 'subtype'].includes(m.level) || !m.label || ![0, 1, true, false].includes(c.paired) || (c.paired ? x !== y || x !== m.n_donors : x + y !== m.n_donors)) return;
    return {
      study_id: Number(id),
      project: donor.project,
      contrast_key: c.key,
      model_key: m.key,
      level: m.level,
      population: m.label,
      tissue: c.tissue,
      modality: c.mode,
      design: c.paired ? 'paired' : 'independent',
      group_1: first,
      group_2: second,
      model_n_1: x,
      model_n_2: y,
      model_donors: m.n_donors,
      model_profiles: m.profiles,
      tested_genes: m.genes,
      effect_unit: 'log2_fold_change',
      effect_direction: 'group_1_minus_group_2',
      orientation: flip ? 'reverse' : 'forward',
      path: '/study?' + new URLSearchParams({
        id,
        tab: 'genes',
        model: m.key,
        reverse71: flip ? '1' : '0'
      })
    };
  }
  // Preserve numeric signs. Avoid formulas even if an identifier has leading spaces.
  const clean = x => typeof x === 'string' && /^[\s\u0000-\u001f]*[=+\-@]/.test(x) ? "'" + x : x;
  function extend(rows, meta) {
    const cols = Object.fromEntries(Object.entries(meta).map(([k, v]) => [k, clean(v)]));
    return rows.map(r => Object.assign({}, r, {
      gene: clean(r.gene)
    }, cols));
  }
  function canvas(source, meta) {
    const out = document.createElement('canvas');
    const pad = 24,
      width = source.width,
      limit = width - 2 * pad;
    const g = out.getContext('2d');
    const lines = [];
    function row(text, font, lineHeight) {
      g.font = font;
      let line = '';
      for (const word of text.split(/\s+/)) {
        const candidate = line ? line + ' ' + word : word;
        if (line && g.measureText(candidate).width > limit) {
          lines.push({
            line,
            font,
            lineHeight
          });
          line = word;
        } else line = candidate;
      }
      if (line) lines.push({
        line,
        font,
        lineHeight
      });
    }
    const paired = meta.design === 'paired',
      project = meta.project.replace(/^GEO\//, '');
    row([project, meta.tissue, meta.population].filter(Boolean).join(' · '), 'bold 29px Arial', 38);
    const names = [meta.group_1, meta.group_2];
    const n = [meta.model_n_1, meta.model_n_2];
    const namesWithCounts = names.map((name, j) => 'Group ' + (j + 1) + '  ' + name + (paired ? '' : '  (n = ' + fmt(n[j]) + ')'));
    const regular = '26px Arial';
    g.font = regular;
    const both = namesWithCounts.join('    ·    ');
    if (g.measureText(both).width <= limit) row(both, regular, 34);else namesWithCounts.forEach(text => row(text, regular, 34));
    row(fmt(meta.model_donors) + (paired ? ' paired donors' : ' donors') + ' · ' + fmt(meta.model_profiles) + ' profiles', '24px Arial', 33);
    const top = lines.reduce((h, x) => h + x.lineHeight, 24);
    out.width = width;
    out.height = source.height + top;
    g.fillStyle = '#fff';
    g.fillRect(0, 0, out.width, out.height);
    g.fillStyle = '#000';
    g.textBaseline = 'middle';
    let y = 12;
    for (const {
      line,
      font,
      lineHeight
    } of lines) {
      g.font = font;
      g.fillText(line, pad, y + lineHeight / 2, limit);
      y += lineHeight;
    }
    g.drawImage(source, 0, top);
    return out;
  }
  function bind(root, id, donor, contrast, population, response, flip) {
    const meta = metadata(id, donor, contrast, population, response, flip);
    if (!meta) return;
    const table = root.querySelector('.table44'),
      plot = root.querySelector('.volcano44');
    if (table) {
      table.exportRows222 = rows => extend(rows, meta);
      const place = root.parentElement?.querySelector('.with44');
      if (place) {
        const link = document.createElement('a');
        link.className = 'use239';
        link.href = '/workspace?' + new URLSearchParams({
          rna239: meta.model_key,
          reverse71: meta.orientation === 'reverse' ? '1' : '0'
        });
        link.textContent = 'Use as RNA reference';
        link.title = 'Use all ' + fmt(meta.tested_genes) + ' tested genes in the workspace';
        link.referrerPolicy = 'no-referrer';
        const terms = place.querySelector('details');
        if (terms) terms.before(' · ', link);else place.append(' · ', link);
      }
    }
    Ora230.bind(root, meta, response);
    if (plot) plot.exportCanvas222 = source => canvas(source, meta);
  }
  return {
    bind,
    metadata,
    extend
  };
})();

// A shared link names a gene. Typing is a free-text filter until a gene is picked.
let initial368 = ['#proportions368', '#components368', '#omit373', '#neut373'].includes(location.hash) ? location.hash : '';
let start362 = (!!initial368 || location.hash === '#regional362') && new URLSearchParams(location.search).get('model') === 'new51_ileum__Total';
function joint364(wrap, pick) {
  const box = document.createElement('details');
  box.className = 'joint364';
  wrap.append(box);
  const path = '/api/ileum364.tsv';
  box.innerHTML = '<summary>Compare both models · 15,650 genes tested in common</summary><div role="status"></div>';
  const body = box.lastChild;
  let loading = false;
  const select = async () => {
    if (loading || !box.open) return;
    loading = true;
    body.textContent = 'Reading both models…';
    try {
      const r = await fetch(path);
      if (!r.ok) throw Error();
      const lines = (await r.text()).replace(/\n$/, '').split('\n');
      const header = lines.shift();
      if (lines.length !== 25870 || header.split('\t').length !== 13) throw Error();
      const data = lines.map(line => line.split('\t'));
      if (!box.isConnected) return;
      show(header, data);
    } catch (ex) {
      loading = false;
      body.textContent = 'Could not load the comparison. Close and reopen to retry.';
    }
  };
  box.addEventListener('toggle', select);
  function show(header, data) {
    body.innerHTML = '<p>11 patients contribute to both models. Signs describe direction only. Each BH q uses the full set of genes in its model.</p>' + '<div class="tools364"><select aria-label="Gene coverage"><option value="common">Both tested</option><option value="same">Same direction</option><option value="opposite">Opposite directions</option><option value="overall_only">Disease model only</option><option value="paired_only">Paired model only</option><option value="neither">Neither tested</option><option value="all">All indexed genes</option></select>' + '<select aria-label="Evidence filter"><option value="none">All test results</option><option value="7">Disease BH q &lt; 0.05</option><option value="12">Paired BH q &lt; 0.05</option><option value="6">Disease P &lt; 0.05</option><option value="11">Paired P &lt; 0.05</option><option value="both">Both P &lt; 0.05</option></select>' + '<input type="search" maxlength="60" placeholder="Find gene" aria-label="Find gene in both models"></div>' + '<div class="counts364"></div><div class="links364"><button type="button">Filtered TSV ↓</button><a href="' + path + '" download>Complete TSV ↓</a></div>' + '<table><thead><tr><th>Gene</th><th>CD − healthy<br>log₂ FC</th><th>Inflamed − adjacent<br>log₂ FC</th></tr></thead><tbody class="page364"></tbody></table>' + '<nav aria-label="Model results"><button type="button">Previous</button><span></span><button type="button">Next</button></nav>';
    const [scope, metric] = body.querySelectorAll('select'),
      filter = body.querySelector('input');
    const rows = body.querySelector('tbody'),
      save = body.querySelector('button');
    const num = body.querySelector('.counts364'),
      status = body.querySelector('nav span');
    const [prev, next] = body.querySelectorAll('nav button');
    let selected = [],
      page = 0;
    const size = 10,
      fmt = x => +x < .05 && +x > 0 && +Number(x).toPrecision(3) >= .05 ? '&lt;0.05' : String(+Number(x).toPrecision(3));
    function cell(row, k) {
      if (row[k] === '') return k === 3 ? 'Unlisted' : row[2] === 'filtered_by_expression' ? 'Filtered' : 'Outside panel';
      return '<b style="color:' + (+row[k] > 0 ? '#ad351d' : '#075993') + '">' + fmt(row[k]) + '</b><span>P ' + fmt(row[k + 3]) + '</span><span>q ' + fmt(row[k + 4]) + '</span>';
    }
    function render() {
      const set = selected.slice(page * size, page * size + size);
      rows.innerHTML = set.map(r => '<tr><td><button type="button" class="b30">' + e(r[0]) + '</button></td><td>' + cell(r, 3) + '</td><td>' + cell(r, 8) + '</td></tr>').join('');
      rows.querySelectorAll('button').forEach((b, i) => b.onclick = () => {
        pick(set[i][0]);
        wrap.scrollIntoView({
          block: 'start'
        });
      });
      prev.disabled = page === 0;
      next.disabled = (page + 1) * size >= selected.length;
      status.textContent = selected.length ? page * size + 1 + '–' + (page * size + set.length) + ' / ' + selected.length : 'No matches';
      save.disabled = !selected.length;
    }
    function refresh() {
      const kind = scope.value,
        col = metric.value,
        key = filter.value.trim().toUpperCase();
      let same = 0,
        opp = 0;
      const pass = (r, k) => r[k] !== '' && +r[k] < .05;
      selected = data.filter(r => {
        if (key && !r[0].includes(key)) return false;
        if (kind === 'common' ? r[3] === '' || r[8] === '' : kind !== 'all' && kind !== r[1]) return false;
        if (col === 'both' ? !pass(r, 6) || !pass(r, 11) : col !== 'none' && !pass(r, col)) return false;
        if (r[1] === 'same') same++;
        if (r[1] === 'opposite') opp++;
        return true;
      });
      page = 0;
      num.textContent = selected.length.toLocaleString('en-US') + ' genes · ' + same.toLocaleString('en-US') + ' same · ' + opp.toLocaleString('en-US') + ' opposite · ' + (selected.length - same - opp).toLocaleString('en-US') + ' without two estimates';
      render();
    }
    scope.onchange = metric.onchange = filter.oninput = refresh;
    prev.onclick = () => {
      if (page > 0) {
        page--;
        render();
      }
    };
    next.onclick = () => {
      if (!next.disabled) {
        page++;
        render();
      }
    };
    save.onclick = () => {
      const content = [header, ...selected.map(r => r.join('\t'))].join('\n') + '\n';
      const a = document.createElement('a');
      a.download = 'GSE266616_ileum_' + scope.value + '_' + ['all', 'CD_q', 'paired_q', 'CD_P', 'paired_P', 'both_P'][metric.selectedIndex] + '.tsv';
      a.href = URL.createObjectURL(new Blob([content], {
        type: 'text/tab-separated-values;charset=utf-8'
      }));
      a.click();
      setTimeout(() => URL.revokeObjectURL(a.href), 3000);
    };
    refresh();
  }
}
function omit371(box, panel, entry) {
  const inline = document.createElement('button');
  inline.type = 'button';
  inline.textContent = 'HiMOAgent';
  inline.className = 'ask371 b30';
  inline.onclick = () => document.querySelector('#open37')?.click();
  if (document.querySelector('button#open37')) box.closest('#regional362').querySelector('.inputs362').append(inline);
  const view = document.createElement('details');
  view.hidden = true;
  view.className = 'omit371';
  view.innerHTML = '<summary>Leave one donor pair out</summary>' + '<div class="fields371"><label>Cell class<select></select></label><label>Measure<select></select></label><button type="button" class="download371 b30">All classes TSV ↓</button></div><div class="graph371" aria-live="polite"></div>';
  panel.before(view);
  const [cell, measure] = view.querySelectorAll('select');
  const graph = view.querySelector('.graph371'),
    download = view.querySelector('.download371');
  download.onclick = () => {
    const link = document.createElement('a');
    link.href = download.dataset.href;
    link.download = '';
    link.click();
  };
  const opts = {
    total: 'Total difference',
    composition: 'Composition',
    within: 'Within class',
    sparse: 'Sparse pairs',
    one_sided: 'One side only',
    sensitive_composition: 'Composition · any cell count',
    sensitive_within: 'Within · any cell count',
    delta_pp: 'Proportion change'
  };
  const num = x => x == null ? '—' : String(+x.toPrecision(3));
  const sign = v => v == null ? '—' : (v > 0 ? '+' : '') + num(v);
  const endpoint = '/api/omit371/';
  let gene = null,
    request = null,
    data = null;
  function render() {
    if (!data) return;
    const k = measure.value,
      t = data.terms[k],
      p = t.support;
    const rights = gene ? 'counts per 10,000 per cell' : 'percentage points';
    const summary = t.lost_pairs.length ? 'Removing ' + t.lost_pairs.join(', ') + ' leaves no qualifying pair.' : t.flipped_pairs.length ? 'Sign changes after omitting ' + t.flipped_pairs.join(', ') + '.' : t.zero === 11 ? 'All 11 estimates are zero.' : t.zero ? 'The estimate reaches zero in ' + t.zero + ' omissions.' : 'Direction retained in all 11 omissions.';
    const changes = () => {
      if (!gene || cell.value !== 'All' || !['total', 'composition', 'within'].includes(k)) return '';
      const diff = data.terms.composition.estimate - data.terms.within.estimate;
      const reversals = data.rows.filter(r => (r.without.composition - r.without.within) * diff < 0).map(r => r.pair);
      if (!reversals.length) return '';
      return '<p>Composition and within-class contributions switch order when omitting ' + reversals.join(', ') + '.</p>';
    };
    if (!p) {
      graph.textContent = 'No qualifying pair for this component.';
      return;
    }
    const rows = data.rows.map(r => {
      const rem = r.remaining[k],
        qualifies = r.supported[k];
      const lost = !rem,
        flip = t.flipped_pairs.includes(r.pair);
      return '<tr class="' + (lost ? 'lost371' : flip ? 'flip371' : '') + '"><th scope="row">' + r.pair + '</th><td title="' + (qualifies ? r.contributions[k] : '') + '">' + (qualifies ? sign(r.contributions[k]) : '—') + '</td><td title="' + (lost ? '' : r.without[k]) + '">' + (lost ? '—' : sign(r.without[k])) + '</td><td>' + rem + ' / 10</td></tr>';
    }).join('');
    const title = gene ? e(gene) + ' · ' + e(data.label) : e(data.label);
    graph.innerHTML = '<section><h3>' + title + '</h3><div class="range371">All pairs ' + sign(t.estimate) + '</div>' + '<div>After omission ' + sign(t.supported_low) + ' to ' + sign(t.supported_high) + '</div>' + '<div>' + rights + '</div><p><b>' + summary + '</b></p>' + '<p>' + p + ' of 11 pairs qualify' + (gene ? ' · ' + t.detected + ' with detected expression' : '') + '. The range excludes omissions with no remaining support. Each omission uses all 10 retained pairs.</p>' + changes() + '<p>Descriptive range only. The original paired model and its confidence interval are unchanged.</p></section>' + '<table class="table371" aria-label="Contributions and estimates after omitting each donor pair"><thead><tr><th>Pair</th><th>Pair value</th><th>Without pair</th><th>Eligible</th></tr></thead><tbody>' + rows + '</tbody></table>';
  }
  async function fetchData() {
    if (!view.open || view.hidden || !box.open) return;
    request?.abort();
    const id = request = new AbortController();
    graph.textContent = 'Loading…';
    data = null;
    const args = new URLSearchParams({
      lineage: cell.value
    });
    if (gene) args.set('gene', gene);
    try {
      const response = await fetch(endpoint + (gene ? 'gene' : 'proportions') + '.json?' + args, {
        signal: id.signal
      });
      if (!response.ok) throw Error();
      const result = await response.json();
      if (request !== id || !view.isConnected) return;
      data = result;
      render();
    } catch (err) {
      if (request === id && !id.signal.aborted) graph.textContent = 'Could not read pair values. Reopen to retry.';
    }
  }
  function update373() {
    if (!box.open || !box.isConnected || !gene || !box.closest('#regional362')?.open) return;
    const hash = view.open && measure.value === 'total' ? cell.value === 'All' ? '#omit373' : cell.value === 'Neutrophil' ? '#neut373' : '#components368' : '#components368';
    if (['#components368', '#omit373', '#neut373'].includes(location.hash) && location.hash !== hash) history.replaceState(null, '', location.pathname + location.search + hash);
  }
  view.ontoggle = () => {
    update373();
    if (!view.open) {
      request?.abort();
      request = null;
      data = null;
    } else if (!request) fetchData();
  };
  cell.onchange = () => {
    update373();
    fetchData();
  };
  measure.onchange = () => {
    update373();
    render();
  };
  return (rows, symbol) => {
    request?.abort();
    request = null;
    data = null;
    graph.replaceChildren();
    view.hidden = !rows;
    if (!rows) return;
    const changed = !!symbol !== !!gene;
    gene = symbol;
    if (changed || !cell.options.length) {
      const ordered = [...rows].sort((a, b) => a.label.localeCompare(b.label));
      cell.replaceChildren(...ordered.map(x => new Option(x.label, x.lineage)));
      if (gene) cell.prepend(new Option('All classes', 'All'));
      cell.value = gene ? 'All' : 'Neutrophil';
      const keys = gene ? Object.keys(opts).filter(k => k !== 'delta_pp') : ['delta_pp'];
      measure.replaceChildren(...keys.map(k => new Option(opts[k], k)));
      measure.disabled = !gene;
    }
    if (gene && (entry === '#omit373' || entry === '#neut373')) {
      cell.value = entry === '#neut373' ? 'Neutrophil' : 'All';
      measure.value = 'total';
      view.open = true;
      entry = '';
    }
    update373();
    download.dataset.href = endpoint + (gene ? 'gene.tsv?gene=' + encodeURIComponent(gene) : 'proportions.tsv');
    fetchData();
  };
}
function pieces367(wrap) {
  const box = document.createElement('details');
  box.className = 'pieces367';
  box.innerHTML = '<summary>Cell composition &amp; expression · 11 donor pairs</summary><div class="modes367"><button type="button">Expression components</button><button type="button">Cell proportions</button></div><div class="pane367" aria-live="polite"></div>';
  wrap.append(box);
  const panel = box.querySelector('.pane367'),
    modes = box.querySelectorAll('button'),
    api = '/api/lineages367/';
  let current = '',
    view = 'gene',
    cached = null,
    composition = null,
    request = null;
  const opening = initial368;
  initial368 = '';
  const heading = () => box.querySelectorAll('.wrap367 tr[data-type]').forEach(row => {
    const head = row.closest('table').tHead.rows[0];
    Array.from(row.cells).forEach((cell, i) => {
      if (i) cell.dataset.label = head.cells[i].textContent;
    });
  });
  if (opening) {
    view = opening === '#proportions368' ? 'composition' : 'gene';
    box.open = true;
    if (location.hash !== opening) history.replaceState(null, '', location.pathname + location.search + opening);
    requestAnimationFrame(() => requestAnimationFrame(() => {
      if (box.isConnected) box.scrollIntoView({
        block: 'start'
      });
    }));
  }
  const number = v => v == null ? '—' : +v === 0 ? '0' : String(Number(v.toPrecision(3)));
  const value = v => v == null ? '—' : (v > 0 ? '+' : v < 0 ? '−' : '') + number(Math.abs(v));
  const label = (v, name) => '<td data-value="' + (v ?? '') + '" title="' + (v ?? '') + '">' + (name ? number(v) : value(v)) + '</td>';
  const table = (head, rows) => '<table><thead><tr>' + head.map(x => '<th scope="col">' + x + '</th>').join('') + '</tr></thead><tbody>' + rows.join('') + '</tbody></table>';
  const audit371 = omit371(box, panel, opening);
  function proportions({
    rows,
    summary: s
  }) {
    const active = rows.filter(x => x.p != null).sort((a, b) => Math.abs(b.delta_pp) - Math.abs(a.delta_pp));
    panel.innerHTML = '<section><h3>Inflamed − adjacent · percentage points</h3>' + '<p>' + s.observed_lineages + ' cell classes observed · Global P ' + number(s.global_p) + '. ' + s.holm05 + ' pass Holm correction at 0.05.</p>' + '<p>All 11 pairs contribute to proportions. Counts include observed zeros. “Both” counts donors with that cell class in both regions.</p>' + '<p>Global and two-sided cell-class tests use all 2,048 within-donor swaps. Holm adjusts the 19 cell-class tests.</p>' + '<div class="downloads362"><a download href="' + api + 'composition.tsv">All 33 classes ↓</a><a download href="' + api + 'donors.tsv">Values by pair ↓</a></div></section>' + '<div class="wrap367" tabindex="0" aria-label="Paired differences in proportions">' + table(['Cell class', 'Both', 'Mean Δ', 'Median Δ', 'P', 'Holm'], active.map(r => '<tr data-type="' + e(r.lineage) + '"><th scope="row">' + e(r.label) + '</th><td>' + r.both + '</td>' + label(r.delta_pp) + label(r.median_delta_pp) + label(r.p, true) + label(r.holm, true) + '</tr>')) + '</div>';
  }
  function gene(r) {
    if (!r.rows.length) {
      panel.textContent = r.gene + ' · No paired expression test.';
      return;
    }
    const entries = [['Composition', r.composition], ['Within class', r.within], ['One side only', r.one_sided], ['Sparse pairs', r.sparse]];
    const max = Math.max(1e-15, ...entries.map(x => Math.abs(x[1])));
    const bars = entries.map(([key, x]) => {
      const w = 49 * Math.abs(x) / max;
      return '<div class="row367"><span>' + key + '</span><i aria-hidden="true">' + (x ? '<span style="left:' + (x < 0 ? 50 - w : 50) + '%;width:' + w + '%;background:' + (x < 0 ? '#347bb2' : '#dc6955') + '"></span>' : '') + '</i><b title="' + x + '">' + value(x) + '</b></div>';
    }).join('');
    const selected = r.panel_tested ? '<details class="group367"><summary>Exploratory tests · 3 selected genes</summary>' + table(['Component', 'P', 'Holm'], [['Composition', 'composition'], ['Within class', 'within']].map(([k, f]) => '<tr><th scope="row">' + k + '</th>' + label(r[f + '_p'], true) + label(r[f + '_holm'], true) + '</tr>')) + '<p>Six paired tests for IL1B, S100A8 and S100A9. The transcriptome-wide pseudobulk result for ' + e(r.gene) + ' is BH q ' + number(r.model.q) + '.</p></details>' : '';
    panel.innerHTML = '<section><h3>' + e(r.gene) + ' · Total difference ' + value(r.total) + '</h3>' + '<p>Inflamed − adjacent · mean counts per 10,000 per cell, averaged across 11 donors.</p>' + bars + '<p class="model367">Each region needs ≥20 cells and ≥10,000 counts for a class to be split. Other contributions stay in the last two rows.</p>' + '<details class="group367"><summary>Include sparse pairs</summary><p>With any cells on both sides, composition contributes ' + value(r.sensitive_composition) + ' and within-class expression ' + value(r.sensitive_within) + '. One-sided contributions stay separate.</p>' + '<p>Composition uses the change in class fraction times the mean of the two expression levels. Within-class expression uses the change in expression times the mean of the two fractions. Both are linear quantities.</p></details>' + selected + '<div class="downloads362"><a href="' + api + 'gene.tsv?gene=' + encodeURIComponent(r.gene) + '" download>All components ↓</a></div></section>' + '<div><p>Pairs meeting both thresholds · out of 11. The net change includes sparse and one-sided observations.</p>' + '<div class="wrap367" tabindex="0" aria-label="Changes by cell class">' + table(['Cell class', 'Pairs', 'Net Δ', 'Composition', 'Within'], [...r.rows].sort((a, b) => Math.abs(b.total) - Math.abs(a.total)).map(x => '<tr data-type="' + e(x.lineage) + '"><th scope="row">' + e(x.label) + '</th><td>' + x.eligible + '</td>' + label(x.total) + label(x.composition) + label(x.within) + '</tr>')) + '</div></div>';
  }
  function draw() {
    const fragment = view === 'composition' ? '#proportions368' : '#components368';
    if (box.isConnected && wrap.open && ['', '#regional362', '#proportions368', '#components368', '#neut373', '#omit373'].includes(location.hash)) {
      const goal = box.open ? fragment : '#regional362';
      if (location.hash !== goal) history.replaceState(null, '', location.pathname + location.search + goal);
    }
    audit371(null);
    redraw().then(() => {
      heading();
      if (!box.open || !wrap.open || !box.isConnected || !panel.querySelector('.wrap367')) return;
      if (view === 'gene' && cached?.gene === current) audit371(cached.rows, current);else if (view === 'composition' && composition) audit371(composition.rows.filter(x => x.p != null), '');
    });
  }
  async function redraw() {
    request?.abort();
    if (!box.open || !wrap.open) return;
    const byGene = view === 'gene';
    modes.forEach((m, i) => m.setAttribute('aria-pressed', String(i === +!byGene)));
    if (byGene && !/^[A-Z0-9][A-Z0-9_.-]{0,59}$/.test(current)) {
      panel.textContent = 'Select a paired gene above.';
      return;
    }
    if (byGene && cached?.gene === current) return gene(cached);
    if (!byGene && composition) return proportions(composition);
    const handle = request = new AbortController();
    panel.textContent = 'Loading…';
    try {
      const res = await fetch(api + (byGene ? 'gene.json?gene=' + encodeURIComponent(current) : 'composition.json'), {
        signal: handle.signal
      });
      if (!res.ok) throw Error();
      const data = await res.json();
      if (request !== handle || !box.isConnected) return;
      if (byGene) {
        cached = data;
        gene(data);
      } else {
        composition = data;
        proportions(data);
      }
    } catch (err) {
      if (!handle.signal.aborted && handle === request) panel.textContent = 'Could not load results. Select a view to retry.';
    }
  }
  box.ontoggle = draw;
  modes.forEach((m, i) => m.onclick = () => {
    view = i ? 'composition' : 'gene';
    draw();
  });
  return symbol => {
    current = symbol;
    if (!current) view = 'composition';else if (!composition && !cached && opening !== '#proportions368') view = 'gene';
    draw();
  };
}
function regional362(block, term) {
  const mark = '#regional362';
  const wrap = document.createElement('details');
  wrap.id = 'regional362';
  wrap.innerHTML = '<summary>Terminal ileum · Inflamed vs adjacent tissue · 11 paired donors</summary>' + '<div class="inputs362"><input aria-label="Paired gene" placeholder="Gene symbol" maxlength="60"><button type="button">Compare</button>' + ['IL1B', 'S100A8', 'S100A9'].map(g => '<button type="button" class="b30">' + g + '</button>').join('') + '</div>' + '<div class="data362" aria-live="polite"></div>' + '<div class="downloads362"><a href="/api/ileum362/tests.tsv" download>15,771 paired tests ↓</a><a href="/api/ileum362/missing.tsv" download>Excluded genes ↓</a><a href="/api/ileum362/coverage.tsv" download>Pair coverage ↓</a></div>';
  const style = document.createElement('style');
  style.textContent = "#regional362{margin:.45rem 0 1rem;border-top:2px solid #225c8d;border-bottom:1px solid #ccdbea;scroll-margin-top:7rem;color:#142b43;max-width:100%;min-width:0}\n#regional362 summary{padding:.65rem .75rem;background:#eff6fc;font-weight:bold;cursor:pointer;color:#124f81}\n#regional362 .inputs362{display:flex;flex-wrap:wrap;align-items:center;gap:.4rem;padding:.6rem 0}\n#regional362 .inputs362 input{max-width:9.5em;min-width:0}\n#regional362 .inputs362 button{min-height:2rem}\n#regional362 .results362{display:grid;grid-template-columns:minmax(300px,1.25fr) minmax(295px,1fr);gap:1.5rem;padding:.25rem 0 .8rem}\n#regional362 .downloads362{padding:0 0 .7rem;display:flex;gap:.45rem 1.1rem;flex-wrap:wrap}\n#regional362 .results362 section{min-width:0}\n#regional362 h3{margin:0 0 .45rem;font-size:1.04rem;overflow-wrap:anywhere}\n#regional362 .fit362{border-left:3px solid #006f71;padding:.25rem .6rem;margin:.6rem 0}\n#regional362 .fit362+.fit362{border-left-color:#466a97}\n#regional362 .fit362 span{display:block;line-height:1.65;font-variant-numeric:tabular-nums}\n#regional362 .grid362{border-collapse:collapse;width:100%;font-variant-numeric:tabular-nums;font-size:.85rem;min-width:0;table-layout:auto}\n#regional362 .grid362 :is(td,th){padding:.17rem .18rem;border-bottom:1px solid #d7e2eb;text-align:right;white-space:nowrap}\n#regional362 .grid362 th:first-child{text-align:left}\n#regional362 .grid362 thead th{background:#eef5fa}\n#regional362 .grid362 .bars362{width:44%;position:relative}\n#regional362 .bars362:after{position:absolute;left:50%;top:0;height:100%;content:'';border-left:1px solid #34536e}\n#regional362 .bars362 i{position:absolute;top:28%;height:44%;border:1px solid #253b53;box-sizing:border-box}\n@media(max-width:820px){#regional362 .results362{display:block}#regional362 .results362 section+section{margin-top:1rem}#regional362 .grid362 .bars362{width:auto;min-width:2.1rem}}\n";
  const compare376 = document.createElement('a');
  compare376.textContent = 'Ileal resection · 10 donor pairs ↗';
  wrap.querySelector('.downloads362').prepend(compare376);
  wrap.append(style);
  style.textContent += "#regional362 .joint364{margin-bottom:.7rem;color:#102944;min-width:0}\n.joint364 .tools364{display:flex;gap:.4rem;flex-wrap:wrap;margin:.65rem 0}\n.joint364 .tools364 :is(select,input){flex:1 1 11rem;min-width:0;max-width:100%}\n.joint364 nav{display:flex;align-items:center;gap:.5rem;flex-wrap:wrap;padding:.55rem 0}\n.joint364 table{width:100%;font-size:.91rem;border-collapse:collapse;font-variant-numeric:tabular-nums}\n.joint364 :is(td,th){padding:.27rem;text-align:right;border-bottom:1px solid #cbdaed}\n.joint364 :is(td,th):first-child{text-align:left;overflow-wrap:anywhere}\n.joint364 th{background:#eff6fc}\n.joint364 td span{display:block}\n.joint364 .links364{display:flex;align-items:center;gap:.5rem 1rem;flex-wrap:wrap;margin:.6rem 0}\n.joint364 .page364 button{padding:.14rem .4rem;font-size:inherit;overflow-wrap:anywhere;white-space:normal}\n.joint364 .page364{font-family:Arial,sans-serif}\n.joint364 .page364 span{font-size:.86rem}\n@media(max-width:680px){.joint364 table{table-layout:fixed;font-size:.8rem}.joint364 .page364 span{font-size:.78rem;overflow-wrap:anywhere}.joint364 :is(td,th):first-child{width:30%}.joint364 td:first-child button{padding:.25rem;max-width:100%}}\n";
  style.textContent += "#regional362 .pieces367{scroll-margin-top:7rem;margin:.6rem 0;min-width:0;line-height:1.45}\n.pieces367 .modes367{display:flex;gap:.4rem;flex-wrap:wrap;padding:.65rem 0;align-items:center}\n.pieces367 [aria-pressed=true]{background:#174f80;color:#fff}\n.pieces367 .pane367{display:grid;grid-template-columns:minmax(16rem,0.83fr) minmax(0,1.27fr);gap:1rem}\n.pieces367 .pane367 :is(p,h3){margin:0 0 .65rem}\n.pieces367 table{width:100%;border-collapse:collapse;font-size:.9rem;font-weight:400;font-variant-numeric:tabular-nums}\n.pieces367 table :is(td,th){padding:.26rem .32rem;text-align:right;border-bottom:1px solid #d4e3ef;line-height:1.35}\n.pieces367 table th[scope=row],.pieces367 thead th:first-child{text-align:left;overflow-wrap:anywhere}\n.pieces367 thead th{background:#edf5fc}\n.pieces367 .wrap367{max-width:100%;overflow:auto;max-height:25rem;position:relative}\n.pieces367 .wrap367 thead th{position:sticky;top:0}\n.pieces367 .row367{display:grid;grid-template-columns:minmax(5rem,1.25fr) minmax(4rem,1fr) 4.4rem;align-items:center;gap:.3rem;font-variant-numeric:tabular-nums;margin:.4rem 0}\n.pieces367 .row367 i{display:block;position:relative;border:1px solid #afc5d5;height:1.05rem;background:linear-gradient(to right,transparent calc(50% - .5px),#445e74 calc(50% - .5px),#445e74 calc(50% + .5px),transparent calc(50% + .5px))}\n.pieces367 .row367 i span{position:absolute;top:2px;bottom:2px;display:block;border:1px solid #193656;box-sizing:border-box}\n.pieces367 .row367 b{text-align:right}\n.pieces367 .model367{padding-top:.5rem;border-top:1px solid #cddfed}\n.pieces367 .group367{padding:.4rem 0}\n@media(max-width:930px){.pieces367 .pane367{display:block}.pieces367 .wrap367{margin-top:.6rem;max-height:none}.pieces367 table{font-size:.8rem}.pieces367 table :is(td,th){padding:.29rem .15rem}.pieces367 .row367{font-size:.86rem}}\n@media(max-width:550px){.pieces367 table{table-layout:fixed}.pieces367 table :is(td,th){overflow-wrap:anywhere}.pieces367 .wrap367 th:first-child{width:30%}.pieces367 .wrap367 th:nth-child(2){width:12%}}\n";
  style.textContent += "@media(max-width:600px){\n #regional362 .pieces367 .wrap367 :is(table,tbody){display:block}\n #regional362 .pieces367 .wrap367 thead{position:absolute;width:1px;height:1px;overflow:hidden;clip-path:inset(50%)}\n #regional362 .pieces367 .wrap367 tbody tr{display:grid;grid-template-columns:repeat(3,minmax(0,1fr));gap:0 .25rem;padding:.3rem 0 .55rem;border-top:1px solid #b5ccdf;align-items:center}\n #regional362 .pieces367 .wrap367 tbody tr:has(td:nth-child(6)){grid-template-columns:repeat(4,minmax(0,1fr))}\n #regional362 .pieces367 .wrap367 tbody tr :is(th,td){border:none;width:auto;padding:.13rem 0;font-size:.84rem;font-variant-numeric:tabular-nums}\n #regional362 .pieces367 .wrap367 tbody tr th{grid-row:1;grid-column:1/-2;font-size:.93rem}\n #regional362 .pieces367 .wrap367 tbody tr td{white-space:nowrap;text-align:right}\n #regional362 .pieces367 .wrap367 tbody td:before{display:block;content:attr(data-label);font-size:.79rem;color:#164970;font-weight:bold}\n #regional362 .pieces367 .wrap367 tbody td:nth-child(2):before{display:inline;margin-right:.3rem}\n #regional362 .pieces367 .wrap367 tbody tr td:nth-child(3){text-align:left}\n #regional362 .pieces367 .wrap367 tbody tr td:nth-child(4):not(:has(~td:nth-child(6))){text-align:center}\n}\n";
  style.textContent += "#regional362 .omit371{margin:.6rem 0;line-height:1.5}\n.omit371 .fields371{display:flex;gap:.75rem;flex-wrap:wrap;margin:.6rem 0;max-width:100%;align-items:flex-end}\n.omit371 .fields371 label{display:grid;gap:.18rem;font-weight:bold;min-width:0;max-width:100%}\n.omit371 .fields371 select{max-width:100%;min-width:0}\n.omit371 .graph371{display:grid;grid-template-columns:minmax(260px,.85fr) minmax(320px,1.15fr);gap:1rem;margin:.75rem 0}\n.omit371 .range371{font-size:1.1rem;font-weight:bold}\n.omit371 .table371 tr.flip371{background:#fcefe7;color:#722f19}\n.omit371 .table371 tr.lost371{background:#eef4fb}\n.omit371 .table371 tr td:first-child{text-align:left}\n.omit371 .table371 th{white-space:normal}\n.omit371 .table371 td{white-space:nowrap}\n.omit371 .fields371 a{padding:.5rem 0}\n@media(max-width:800px){.omit371 .graph371{display:block}.omit371 .fields371{gap:.35rem}.omit371 .fields371 label{flex:1 1 10rem}}\n.ask371{display:none}\n@media(max-width:700px){\n body:has(#regional362[open]) #dock37{display:none!important}\n #regional362 .inputs362 .ask371{display:inline-flex}\n #regional362 .omit371 .table371{table-layout:auto}\n #regional362 .omit371 .table371 :is(th,td){width:auto;padding:.25rem .18rem;overflow-wrap:normal;font-size:.81rem}\n}\n";
  const pieces = pieces367(wrap);
  joint364(wrap, pick);
  block.before(wrap);
  const search = wrap.querySelector('input'),
    target = wrap.querySelector('.data362');
  let request,
    chosen = '',
    first = true;
  const v = x => Number(x.toPrecision(4)).toString();
  const pv = x => x < .05 && +v(x) >= .05 ? '&lt;0.05' : v(x);
  const row = (r, title, reason) => '<div class="fit362"><b>' + title + '</b>' + (r.effect_status === 'tested' ? '<span>log₂ FC ' + v(r.effect) + ' · 95% CI [' + v(r.lo) + ', ' + v(r.hi) + ']</span><span>P ' + pv(r.p) + ' · BH q ' + pv(r.q) + '</span>' : '<span>' + reason + '</span>') + '</div>';
  function output({
    paired: r,
    overall: m,
    points
  }) {
    const reason = {
      outside_common_measurements: 'Outside the common gene panel.',
      filtered_by_expression: 'Excluded by the paired expression filter.',
      outside_gene_index: 'No matching symbol in the study index.'
    }[r.reason] || 'Not tested.';
    const top = '<section><h3>' + e(r.gene) + ' · GSE266616</h3>' + row(r, 'Inflamed − adjacent · 11 pairs', reason) + row(m, 'Crohn’s disease − healthy · 20 vs 16 donors', 'No test reported in the overall model.') + '<p>The same 11 donors also contribute to the overall case group. Adjacent tissue is from patients with Crohn’s disease.</p>' + '<details><summary>Model and sample selection</summary><p>All named cells · 28,896 inflamed and 31,953 adjacent. Donor pseudobulk, TMM, limma-voom with donor fixed effects. The model weights observations by precision. Each model has its own BH correction.</p>' + '<p>Of 13 donors with adjacent tissue, 11 also had inflamed tissue. No donor contributed both inflamed and non-inflamed tissue. Exposure groups are combined.</p></details></section>';
    target.innerHTML = '<div class="results362">' + top + '</div>';
    if (!points.length) return;
    const max = Math.max(...points.map(p => Math.abs(p.delta)), 1e-12);
    const panel = document.createElement('section');
    panel.innerHTML = '<h3>Higher in inflamed tissue · ' + r.pairs_higher + ' of ' + points.length + '</h3>' + '<table class="grid362" aria-label="TMM-normalized log2 CPM by donor"><thead><tr><th>Pair</th><th>Inflamed</th><th>Adjacent</th><th>Δ</th><th style="text-align:center">− &nbsp; +</th></tr></thead><tbody>' + points.map(p => {
      const w = Math.abs(p.delta) / max * 48;
      return '<tr><th scope="row">' + e(p.pair) + '</th>' + [p.inflamed, p.adjacent, p.delta].map(x => '<td title="' + x + '">' + x.toFixed(2) + '</td>').join('') + '<td class="bars362"><i style="left:' + (p.delta > 0 ? 50 : 50 - w) + '%;width:' + w + '%;background:' + (p.delta > 0 ? '#da634e' : '#337db2') + ';' + (w ? '' : 'display:none') + '"></i></td></tr>';
    }).join('') + '</tbody></table><div class="downloads362">TMM log₂ CPM · Δ inflamed − adjacent <button type="button" class="b30">Paired values ↓</button></div>';
    target.firstChild.append(panel);
    panel.querySelector('button').onclick = () => {
      const tsv = [['gene', 'pair', 'inflamed_log2CPM', 'adjacent_log2CPM', 'inflamed_minus_adjacent_log2CPM', 'study', 'model'], ...points.map(p => [r.gene, p.pair, p.inflamed, p.adjacent, p.delta, r.project, r.key])].map(a => a.join('\t')).join('\n') + '\n';
      const a = document.createElement('a');
      a.href = URL.createObjectURL(new Blob([tsv], {
        type: 'text/tab-separated-values;charset=utf-8'
      }));
      a.download = r.project + '_' + r.gene + '_paired_logCPM.tsv';
      a.click();
      setTimeout(() => URL.revokeObjectURL(a.href), 2000);
    };
  }
  function lookup(value) {
    request?.abort();
    const gene = value.trim().toUpperCase();
    chosen = gene;
    compare376.href = link376(gene || 'S100A8');
    link388(wrap.querySelector('.downloads362'), 51, gene);
    pieces(gene);
    search.value = gene;
    target.replaceChildren();
    if (!wrap.open || !gene) return;
    if (!/^[A-Z0-9][A-Z0-9_.-]{0,59}$/.test(gene)) {
      target.textContent = 'Choose one gene symbol.';
      return;
    }
    const controller = request = new AbortController();
    target.textContent = 'Loading ' + gene + '…';
    fetch('/api/ileum362.json?gene=' + encodeURIComponent(gene), {
      signal: controller.signal
    }).then(res => {
      if (!res.ok) throw Error();
      return res.json();
    }).then(data => {
      if (controller === request && wrap.isConnected) output(data);
    }).catch(() => {
      if (controller === request && !controller.signal.aborted) target.textContent = 'Paired values unavailable. Try again.';
    });
  }
  function pick(g) {
    const s = g.trim().toUpperCase();
    if (!/^[A-Z0-9][A-Z0-9_.-]{0,59}$/.test(s)) {
      search.setCustomValidity('Choose one gene symbol.');
      search.reportValidity();
      return;
    }
    search.setCustomValidity('');
    if (s === term.value && s === chosen) return lookup(s);
    term.choose225(s);
  }
  search.oninput = () => search.setCustomValidity('');
  search.onkeydown = ev => {
    if (ev.key === 'Enter') {
      ev.preventDefault();
      pick(search.value);
    }
  };
  wrap.querySelectorAll('.inputs362 button:not(.ask371)').forEach((b, i) => b.onclick = () => pick(i ? b.textContent : search.value));
  wrap.open = start362 || location.hash === mark;
  start362 = false;
  wrap.ontoggle = () => {
    if (!wrap.isConnected) return;
    if (wrap.open) {
      if (!location.hash) history.replaceState(null, '', location.pathname + location.search + mark);
      if (!target.hasChildNodes()) lookup(chosen);
    } else if ([mark, '#proportions368', '#components368', '#neut373', '#omit373'].includes(location.hash)) history.replaceState(null, '', location.pathname + location.search);
  };
  return value => {
    lookup(value);
    if (first && wrap.open && !wrap.querySelector('.pieces367').open) requestAnimationFrame(() => {
      if (wrap.isConnected) wrap.scrollIntoView({
        block: 'start'
      });
    });
    first = false;
  };
}
const Exact225 = (() => {
  const safe = text => /^[A-Z0-9._-]{1,60}$/i.test(text);
  function resolve(rows, text) {
    text = text.trim().toUpperCase();
    if (!safe(text)) return [];
    return rows.filter(row => String(row.gene).toUpperCase() === text);
  }
  function bind(block, id, model, flip, response, search, isExact, restore, save) {
    const table = block.querySelector('.table44'),
      plot = block.querySelector('.volcano44');
    const term = table.querySelector('input[type=search]'),
      bar = table.querySelector('.bar30');
    const refresh = term.oninput,
      download = bar.querySelector(':scope > button');
    const panel = document.createElement('div');
    panel.className = 'focus225';
    panel.style.cssText = 'flex-wrap:wrap;align-items:center;gap:.4rem;margin:0 0 .45rem';
    const message = document.createElement('span');
    message.setAttribute('role', 'status');
    const change = document.createElement('button'),
      reset = document.createElement('button');
    change.type = reset.type = 'button';
    reset.textContent = 'Show all genes';
    reset.className = 'reset225';
    change.className = 'match225';
    panel.append(message, change, reset);
    bar.after(panel);
    const context = block.parentNode.querySelector('.with44');
    let selected = null,
      locked = false;
    const regional = String(id) === '51' && model === 'new51_ileum__Total' && !flip ? regional362(block, term) : null;
    const exported = table.exportRows222;
    table.exportRows222 = rows => {
      const result = exported(rows);
      if (selected && result.length === 1 && result[0].gene === selected.gene) result[0].path += '&gene=' + encodeURIComponent(selected.gene);
      return result;
    };
    function retarget() {
      if (!selected || !block.isConnected) return;
      View71.study(block, id, model, flip, selected.gene);
    }
    // Keep the donor-model context after the significance control redraws.
    plot.addEventListener('rule72', () => queueMicrotask(retarget));
    function update(exact) {
      const text = term.value.trim();
      const found = resolve(response.rows, text);
      locked = !!text && exact;
      const hit = found.length === 1 ? found[0] : null;
      const prior = selected;
      selected = locked ? hit : null;
      if (selected) term.value = selected.gene;
      table.exactRows225 = locked ? selected ? [selected] : [] : null;
      refresh.call(term);
      download.disabled = table.count225 === 0;
      panel.style.display = text ? 'flex' : 'none';
      message.textContent = locked ? selected ? 'Exact gene' : found.length ? 'Ambiguous gene symbol.' : 'Gene not tested in this model.' : '';
      message.hidden = !message.textContent;
      change.textContent = locked ? 'Filter by text' : 'Exact gene';
      change.hidden = !locked && !hit;
      window.Workflow356?.study(bar, panel, term, id, model, flip, selected);
      if (selected !== prior) {
        plot.focused225 = selected && Number.isFinite(selected.effect) && Number.isFinite(selected.p) && selected.p >= 0 && selected.p <= 1 ? selected : null;
        plot.repaint225?.();
      }
      const symbol = locked ? selected?.gene || text : '';
      const filter = !locked && safe(text) ? text : '';
      save(symbol, filter);
      regional?.(symbol);
      const url = new URL(location.href);
      for (const [key, value] of [['gene', symbol], ['filter225', filter]]) {
        if (value) url.searchParams.set(key, value);else url.searchParams.delete(key);
      }
      const path = url.pathname + url.search + url.hash;
      if (path !== location.pathname + location.search + location.hash) history.replaceState(null, '', path);
      context.querySelector('.choice88')?.remove();
      if (selected) {
        const link = Donor70.changeOrder88(id, model, selected.gene, flip);
        if (link) {
          const choice = document.createElement('span');
          choice.className = 'choice88';
          choice.append(' · ', link);
          context.insertBefore(choice, context.querySelector('details'));
        }
        retarget();
      } else if (prior || locked) {
        if (restore) restore();else View71.clear();
      }
    }
    term.oninput = () => update(false);
    term.choose225 = name => {
      term.value = selected && selected.gene === name ? '' : name || '';
      update(true);
    };
    change.onclick = () => {
      update(!locked);
      term.focus();
    };
    reset.onclick = () => {
      term.value = '';
      update(false);
      term.focus();
    };
    term.value = search;
    update(isExact);
  }
  return {
    bind,
    resolve,
    safe
  };
})();
function studies382(box, out, load) {
  const pane = document.createElement('details');
  pane.className = 'joint382';
  pane.style.cssText = 'border-top:1px solid #bdd2e3;padding:.6rem 0;scroll-margin-top:7rem';
  pane.innerHTML = '<summary>Compare genes across both studies</summary><div></div>';
  out.after(pane);
  const body = pane.querySelector('div');
  let view = null,
    working = false;
  const mark = location.hash.match(/^#cross382(?:\?(.*))?$/);
  pane.ontoggle = async () => {
    if (!pane.isConnected) return;
    if (!pane.open) {
      view?.close();
      if (box.open && location.hash.startsWith('#cross382')) {
        history.replaceState(null, '', link376(box.querySelector('input').value));
      }
      return;
    }
    if (working) return;
    if (!view) {
      working = true;
      body.textContent = 'Loading…';
      try {
        const mod = await import('/v30/cross382.js?v=63dfdc12c701');
        view = mod.setup(body, box, out, load, mark?.[1] || '', link376);
      } catch {
        body.textContent = 'Could not open the table. Close and reopen to retry.';
        return;
      } finally {
        working = false;
      }
    }
    if (pane.open && pane.isConnected) view.open();
  };
  if (mark && start376) {
    pane.open = true;
    requestAnimationFrame(() => requestAnimationFrame(() => pane.isConnected && pane.scrollIntoView({
      block: 'start'
    })));
  }
  return pane;
}
const start376 = (location.hash === '#regional374' || location.hash.startsWith('#cross382')) && new URLSearchParams(location.search).get('id') === '44';
const link376 = gene => '/study?id=44&tab=genes&gene=' + encodeURIComponent(gene) + '#regional374';
function resection376(root, active, other = true) {
  const box = document.createElement('details');
  const endpoint = '/api/paired376/';
  box.id = 'regional374';
  const style = document.createElement('style');
  style.textContent = "#regional374{scroll-margin-top:7rem;font:1rem/1.5 Arial,sans-serif;color:#122940;border-top:2px solid #145a90;border-bottom:1px solid #b6cee0;min-width:0;padding:.75rem 0;margin:.3rem 0 .9rem}\n#regional374 summary{font-weight:700;color:#144e79;cursor:pointer}\n#regional374 :is(input,select){min-width:0;max-width:100%}\n#regional374 :is(.in376,.files376){display:flex;gap:.55rem;align-items:center;flex-wrap:wrap;margin:.7rem 0}\n#regional374 .fit376{display:grid;grid-template-columns:1.35fr 1.5fr 1.25fr .85fr .85fr;align-items:center;gap:1.1rem;border-bottom:1px solid #cfdfeb;padding:.56rem 0;font-variant-numeric:tabular-nums;color:#111}\n#regional374 .interval376{position:relative;height:2rem;color:#006b83;background:linear-gradient(to right,transparent calc(50% - .5px),#121212 calc(50% - .5px),#121212 calc(50% + .5px),transparent calc(50% + .5px))}\n#regional374 .interval376 i{position:absolute;top:calc(50% - 1px);height:2px;background:currentColor}\n#regional374 .interval376 b{position:absolute;top:50%;height:.62rem;width:.62rem;background:currentColor;transform:translate(-50%,-50%);border-radius:100%;border:1px solid #fff}\n#regional374 .scale376{border:0;padding:.35rem 0}\n#regional374 .scale376 div{display:flex;justify-content:space-between;align-items:center;font-size:.88rem}\n#regional374 .gap376{grid-column:2/-1}\n#regional374 .message376{background:#ebf5f9;padding:.6rem .8rem;color:#122b47}\n#regional374 :is(.extra376,.pairs376,.method376,.other376){margin:.7rem 0}\n#regional374 .pairs376 table{width:100%;max-width:39rem;border-collapse:collapse}\n#regional374 .pairs376 :is(th,td){border:1px solid #ccdce8;text-align:right;padding:.25rem .5rem}\n#regional374 .other376{border-top:1px solid #adc6d9;padding-top:.65rem}\n@media(max-width:960px){\n #regional374 .fit376{grid-template-columns:1fr 1fr;gap:.4rem .9rem}\n #regional374 .fit376>div:first-child{grid-column:1/-1;display:flex;flex-wrap:wrap;justify-content:space-between}\n #regional374 .fit376 .interval376{grid-column:1/-1}\n #regional374 .scale376{grid-template-columns:1fr}\n #regional374 .gap376{grid-column:1/-1}\n #regional374 .fit376>div:nth-child(3){grid-column:1/-1}\n #regional374 .pairs376 :is(th,td){font-size:.83rem;overflow-wrap:normal;padding:.23rem .12rem}\n}\n#regional374 .agent376{display:none}\n@media(max-width:1250px){\n body:has(#regional374[open] .agent376) #dock37{display:none!important}\n #regional374 .agent376{display:inline-flex}\n}\n";
  box.innerHTML = '<summary>Crohn’s disease · Paired ileal resections · 10 donors</summary>' + '<div class="in376"><input aria-label="Resection gene" maxlength="60" placeholder="Gene symbol"><button type="button">Compare</button>' + ['S100A8', 'S100A9', 'IL1B'].map(g => '<button type="button" class="b30">' + g + '</button>').join('') + '</div>' + '<div class="result376" aria-live="polite"></div>' + '<details class="method376"><summary>Sample matching and methods</summary>' + '<p>GSE134809 · Ileal lamina propria from paired resection regions. The public atlas subset contains 50,962 cells from 11 pairs. One pair (M08, GSM3972023 and GSM3972024) matched the opposite region more closely across the two count sources. Both libraries were excluded without switching labels.</p>' + '<p>10 retained donors · 25,276 involved and 19,335 uninvolved cells. Donor pseudobulk, TMM and limma-voom with donor fixed effects. Two checks reuse the same study. One uses original GEO counts for matched cells, the other excludes the only v1 pair. BH correction is applied within each model.</p>' + '<a download href="' + endpoint + 'audit.tsv">22 libraries TSV ↓</a> · <a href="https://www.ncbi.nlm.nih.gov/geo/query/acc.cgi?acc=GSE134809">GEO ↗</a> · <a href="https://explore.data.humancellatlas.org/projects/504e0cee-1688-40fa-b936-361c4a831f87">HCA ↗</a> · <a href="https://doi.org/10.1016/j.cell.2019.08.008">Article ↗</a></details>' + '<div class="files376"><label>Study files <select><option value="atlas">Atlas counts · 10 pairs</option><option value="geo">GEO counts · same 10</option><option value="v2">v2 subset · 9 pairs</option></select></label></div>';
  box.append(style);
  root.prepend(box);
  const input = box.querySelector('input'),
    out = box.querySelector('.result376'),
    files = box.querySelector('.files376'),
    select = files.querySelector('select');
  const fields = ['tests', 'counts', 'missing'];
  for (const [i, k] of fields.entries()) {
    const a = document.createElement('a');
    a.textContent = ['All tests TSV ↓', 'Counts TSV ↓', 'Excluded genes TSV ↓'][i];
    a.download = '';
    a.dataset.file = k;
    files.append(a);
  }
  select.onchange = () => files.querySelectorAll('a').forEach(a => a.href = endpoint + a.dataset.file + '.tsv?fit=' + select.value);
  select.onchange();
  const fmt = x => Number.isFinite(x) ? String(+x.toPrecision(3)) : '—';
  const sign = x => Number.isFinite(x) ? (x > 0 ? '+' : '') + fmt(x) : '—';
  const int = x => Number(x).toLocaleString('en-US');
  const titles = {
    atlas: 'Atlas counts',
    geo: 'GEO counts',
    v2: 'v2 subset',
    s362: 'Inflamed − adjacent'
  };
  let current = null;
  function draw(data) {
    const rows = data.rows;
    const max = Math.max(0.1, ...Object.values(rows).filter(x => x.effect_status === 'tested').flatMap(x => [Math.abs(x.hi), Math.abs(x.lo)]));
    const lim = Math.ceil(max * 10) / 10;
    const pct = x => 50 * (x / lim + 1);
    const missing = reason => ({
      filtered_by_expression: 'Below expression filter',
      outside_common_measurements: 'Outside shared panel',
      outside_gene_index: 'Unrecognized symbol'
    })[reason] || 'No test in this model';
    const line = k => {
      const r = rows[k],
        tested = r.effect_status === 'tested';
      const title = '<div><b>' + titles[k] + '</b><div>' + r.donors + ' pairs · ' + int(r.bh_tests) + ' tests</div></div>';
      const pos = tested ? '<div class="interval376" aria-hidden="true"><i style="left:' + pct(r.lo) + '%;width:' + (pct(r.hi) - pct(r.lo)) + '%"></i><b style="left:' + pct(r.effect) + '%"></b></div>' : '';
      const stats = tested ? pos + '<div><b>' + sign(r.effect) + '</b> [' + fmt(r.lo) + ', ' + fmt(r.hi) + ']</div><div>P ' + fmt(r.p) + '<br>BH q ' + fmt(r.q) + '</div><div>' + r.pairs_higher + ' / ' + r.donors + ' higher</div>' : '<div class="gap376">' + missing(r.reason) + '</div>';
      return '<div data-fit376="' + k + '" class="fit376">' + title + stats + '</div>';
    };
    const pairs = k => {
      const rr = data.pairs[k];
      if (!rr.length) return '';
      const tr = rr.map(r => '<tr><th scope="row">' + e(r.pair) + '</th><td>' + fmt(r.involved) + '</td><td>' + fmt(r.uninvolved) + '</td><td>' + sign(r.delta) + '</td></tr>');
      return '<details class="pairs376"><summary>' + titles[k] + ' · ' + rr.length + ' donor differences</summary><table><caption>TMM-normalized log₂ CPM</caption><thead><tr><th>Pair</th><th>Involved</th><th>Uninvolved</th><th>Δ</th></tr></thead><tbody>' + tr.join('') + '</tbody></table></details>';
    };
    const a = rows.atlas,
      b = rows.s362;
    const status = a.effect_status === 'tested' && b.effect_status === 'tested' ? '<p class="message376">' + (a.effect * b.effect > 0 ? 'Same direction' : a.effect * b.effect < 0 ? 'Opposite directions' : 'At least one zero estimate') + ' · ' + (a.q < .05 ? b.q < .05 ? 'Both studies' : 'Only GSE134809' : b.q < .05 ? 'Only GSE266616' : 'Neither study') + ' at BH q &lt; 0.05 in the primary comparisons.</p>' : '';
    out.innerHTML = '<h3>' + e(a.symbol) + ' · log₂ fold change [95% CI]</h3>' + status + '<div class="fit376 scale376"><b>GSE134809</b><div><span>−' + fmt(lim) + '</span><span>0</span><span>+' + fmt(lim) + '</span></div></div>' + '<strong>Ileal lamina propria · Involved − uninvolved</strong>' + line('atlas') + '<details class="extra376"><summary>Same study · Two sensitivity analyses</summary>' + line('geo') + line('v2') + pairs('geo') + pairs('v2') + '</details>' + pairs('atlas') + '<div class="other376"><strong>GSE266616 · Terminal ileum</strong>' + line('s362') + '<a href="' + e(b.url) + '">Inspect adjacent tissue comparison ↗</a> · <a download href="' + endpoint + 'gene.tsv?gene=' + encodeURIComponent(data.gene) + '">Four estimates TSV ↓</a></div>';
  }
  async function load(value) {
    const gene = value.toUpperCase().trim();
    input.setCustomValidity('');
    if (!/^[A-Z0-9][A-Z0-9_.-]{0,59}$/.test(gene)) {
      input.setCustomValidity('Use one gene symbol.');
      input.reportValidity();
      return;
    }
    current?.abort();
    const ref = current = new AbortController();
    input.value = gene;
    out.textContent = 'Loading…';
    link388(files, 44, gene);
    if (box.isConnected) history.replaceState(null, '', link376(gene).replace('#regional374', scope382.open && location.hash.startsWith('#cross382') ? location.hash : '#regional374'));
    try {
      const response = await fetch(endpoint + 'gene.json?gene=' + encodeURIComponent(gene), {
        signal: ref.signal
      });
      if (ref !== current || !box.isConnected) return;
      if (response.status === 404) {
        out.textContent = 'Gene symbol not found.';
        return;
      }
      if (!response.ok) throw Error();
      const d = await response.json();
      if (ref === current && box.isConnected) draw(d);
    } catch (err) {
      if (current === ref && !ref.signal.aborted) out.textContent = 'Could not load paired estimates. Select Compare to retry.';
    }
  }
  const scope382 = studies382(box, out, load);
  input.value = par.get('gene') || 'S100A8';
  input.oninput = () => input.setCustomValidity('');
  input.onkeydown = ev => {
    if (ev.key === 'Enter') {
      ev.preventDefault();
      load(input.value);
    }
  };
  box.querySelectorAll('.in376 button').forEach((b, i) => b.onclick = () => load(i ? b.textContent : input.value));
  const opener = document.querySelector('button#open37');
  if (opener) {
    const button = document.createElement('button');
    button.type = 'button';
    button.className = 'b30 agent376';
    button.textContent = 'HiMOAgent';
    button.onclick = () => opener.click();
    files.append(button);
  }
  box.ontoggle = () => {
    if (!box.isConnected) return;
    if (box.open) load(input.value);else {
      current?.abort();
      scope382.open = false;
      if (location.hash === '#regional374' || location.hash.startsWith('#cross382')) history.replaceState(null, '', '/study?id=44&tab=genes');
    }
  };
  if (active) {
    box.open = true;
    const back = document.createElement('a');
    back.href = '/study?id=44&tab=genes';
    back.textContent = 'All study comparisons';
    if (start376 && other) box.after(back);
    if (start376 && !scope382.open) requestAnimationFrame(() => box.isConnected && box.scrollIntoView({
      block: 'start'
    }));
  }
}
function link388(container, id, x, y, lineage = 'all', first = false) {
  const a = container.querySelector('a[data-go388]') || document.createElement('a');
  a.dataset.go388 = '';
  a.textContent = 'Paired ileal co-detection ↗';
  const gene = x || 'S100A8';
  const p = new URLSearchParams({
    x: gene,
    y: y || (gene.toUpperCase() === 'S100A9' ? 'S100A8' : 'S100A9'),
    lineage
  });
  a.href = '/study?id=' + id + '&tab=genes#codetect388?' + p;
  if (first) {
    a.style.cssText = 'display:inline-block;margin:.6em 0;font-weight:bold';
    container.prepend(a);
  } else container.append(a);
}
async function mount388(root, id) {
  const holder = document.createElement('section');
  holder.id = 'codetect388';
  holder.style.scrollMarginTop = '7rem';
  holder.textContent = 'Loading donor pairs…';
  root.replaceChildren(holder);
  try {
    const page = await import('/v30/pair388.js?v=2aa43e2d28f9');
    if (holder.isConnected) await page.create(holder, +id, location.hash.slice('#codetect388?'.length));
  } catch {
    if (holder.isConnected) holder.textContent = 'Cannot load donor pairs. Reload to retry.';
  }
}
async function compareStudy44(root, id, f, tab) {
  if (tab === 'genes' && [44, 51].includes(+id) && location.hash.startsWith('#codetect388?')) {
    mount388(root, id);
    return;
  }
  const abundance = tab === 'proportions';
  const [info, donor] = await Promise.all([clinicalQuery42(id, 'info'), get(ur('/api/donor15', {
    id,
    view: 'info'
  }))]);
  if (!Array.isArray(donor?.contrasts) || String(donor.id) !== String(id) || donor.contrasts.some(c => !Array.isArray(c.models))) {
    root.textContent = 'The list of comparisons is unavailable for this study.';
    return;
  }
  const menus = comparisonMenu44(donor.contrasts.filter(c => abundance ? c.prop_n : c.models.length), info.fields);
  if (!abundance && String(id) === '44' && start376) {
    root.replaceChildren();
    resection376(root, true, menus.length > 0);
    return;
  }
  if (!menus.length) {
    if (!abundance && String(id) === '44') {
      root.replaceChildren();
      resection376(root, true);
      return;
    }
    root.innerHTML = '<p>This study has one documented group. Compare cell types within the study using ' + a30(studyURL(id, {
      tab: 'markers'
    }), 'Markers') + ' or explore ' + a30(studyURL(id, {
      tab: 'expression'
    }), 'gene expression') + '.</p>';
    return;
  }
  root.innerHTML = '<form class="analysis44">' + pickBar44() + '<div class="context44">' + sel('population', abundance ? 'Annotation' : 'Cell population', '') + '<div class="comparisonHint44"></div></div></form><nav hidden class="donorLinks48" aria-label="Study donor models" style="padding:10px 0;line-height:1.6;overflow-wrap:anywhere"></nav><section class="compareResult44" aria-live="polite"></section>';
  const form = root.querySelector('form'),
    body = root.querySelector('.compareResult44'),
    u = form.elements;
  if (!abundance && String(id) === '44') resection376(root, false);
  const hint = form.querySelector('.comparisonHint44');
  const bridge = root.querySelector('.donorLinks48');
  function links(c) {
    bridge.innerHTML = c ? '' : donorLinks48(id, tab, menus, abundance, u.population.value);
    bridge.hidden = !bridge.childElementCount;
  }
  const kinds = f.fields.modality?.map(z => z.label),
    unitName = kinds?.length === 1 ? {
      nucleus: 'nuclei',
      cell: 'cells'
    }[kinds[0]] || 'profiles' : 'profiles';
  let serial = 0;
  const levelOptions = [['lineage', 'Atlas cell types'], ['subtype', 'Atlas subtypes'], ['local', 'Project cell types']];
  const level67 = el('label', 'Annotation<select name="level">' + opts(levelOptions) + '</select>');
  const select67 = level67.querySelector('select');
  u.population.parentNode.before(level67);
  const requested67 = (par.get('population') || '').split(':')[0];
  select67.value = [requested67, par.get('group'), 'lineage'].find(t => levelOptions.some(([k]) => k === t));
  function populate67() {
    const k = select67.value;
    u.population.innerHTML = '<option value="">All ' + unitName + '</option>' + opts(f.fields[k].map((r, j) => [k + ':' + j, r.label + ' (' + fmt(r.n) + ')']));
  }
  select67.onchange = () => {
    if (level67.hidden) return;
    invalidate();
    populate67();
    links(null);
  };
  function change({
    m,
    a,
    b,
    c,
    flip
  }) {
    serial++;
    const prev = u.population.value;
    level67.hidden = select67.disabled = abundance || !!c;
    level67.style.display = level67.hidden ? 'none' : '';
    hint.style.gridColumn = level67.hidden ? '' : '1 / -1';
    if (abundance) u.population.innerHTML = opts([['lineage', 'Atlas cell type'], ['subtype', 'Atlas subtype'], ...(!c ? [['local', 'Project cell type']] : [])]);else if (c) u.population.innerHTML = opts(c.models.map(r => {
      const n = c.paired ? fmt(r.n_case) + ' donor pairs' : fmt(flip ? r.n_ref : r.n_case) + ' vs ' + fmt(flip ? r.n_case : r.n_ref) + ' donors';
      return [r.key, r.label + '  (' + n + ')'];
    }));else populate67();
    const selected = [prev, par.get('model'), par.get('population'), abundance && par.get('group')].find(k => k && [...u.population.options].some(t => t.value === k));
    if (selected) u.population.value = selected;
    links(c);
    const lastClass169 = hint.querySelector('[data-select169]')?.value;
    if (lastClass169) initial169 = lastClass169.startsWith(c?.key + '__') ? lastClass169 : null;
    if (initial169 && c && !initial169.startsWith(c.key + '__')) initial169 = null;
    hint.textContent = abundance ? c ? c.paired ? 'Paired donors' : 'Independent donors' : fmt(m.totals[a]) + ' vs ' + fmt(m.totals[b]) + ' ' + unitName : '';
    View71.clear();
    body.replaceChildren();
  }
  let initial169 = par.get('class169');
  const state = choose44(form, menus, change);
  function invalidate() {
    View71.clear();
    ++serial;
    body.replaceChildren();
    if (!abundance) hint.textContent = '';else if (hint.querySelector('[data-select169]')) hint.textContent = 'Paired donors';
  }
  u.population.onchange = () => {
    invalidate();
    links(state().c);
  };
  const pending169 = new Map();
  let query72 = (par.get('gene') || '').split(/[ ,]/)[0];
  let filter225 = !query72 && Exact225.safe(par.get('filter225') || '') ? par.get('filter225') : '';
  function canRestore72() {
    if (abundance) {
      const {
        m,
        a,
        b,
        c
      } = state();
      if (par.has('class169') && (!Paired169.eligible(id, c) || par.getAll('class169').length !== 1 || u.population.value !== 'lineage' || !par.get('class169').startsWith(c.key + '__') || ['id', 'a', 'b', 'by', 'group', 'population'].some(k => par.getAll(k).length !== 1) || par.get('population') !== 'lineage' || par.get('group') !== 'lineage' || par.has('k'))) return false;
      if (par.get('by')?.startsWith('fit.') || par.has('class169')) {
        if (!c || m.key !== par.get('by') || ['a', 'b', 'by'].some(k => par.getAll(k).length > 1)) return false;
        if (par.has('a') && String(a) !== par.get('a') || par.has('b') && String(b) !== par.get('b')) return false;
      }
      return true;
    }
    const {
      m,
      a,
      b,
      c
    } = state();
    const model = par.get('model'),
      pop = par.get('population');
    if (par.has('reverse71') && (!c || !['1', '0'].includes(par.get('reverse71')))) return false;
    if (model) return !!c && u.population.value === model;
    if (pop && pop !== u.population.value) return false;
    if (c && pop) return true;
    return (!par.has('by') || par.get('by') === m.key) && (!par.has('a') || par.get('a') === String(a)) && (!par.has('b') || par.get('b') === String(b));
  }
  async function run() {
    const {
        m,
        a,
        b,
        c,
        flip
      } = state(),
      population = u.population.value,
      ref = ++serial;
    if (a === b || m.data && !c) return;
    const one = m.labels[a],
      two = m.labels[b],
      caption = one + ' − ' + two;
    const params = {
      tab,
      by: m.key,
      a,
      b,
      population,
      group: abundance ? population : c ? null : select67.value
    };
    if (c && !abundance) Object.assign(params, {
      model: population,
      reverse71: +flip
    });
    const requested225 = !!query72;
    const search = query72 || (c ? filter225 : '');
    const active169 = hint.querySelector('[data-select169]')?.value;
    const wanted169 = initial169 || active169;
    initial169 = null;
    if (abundance) hint.textContent = c ? c.paired ? 'Paired donors' : 'Independent donors' : hint.textContent;
    history.replaceState(null, '', studyURL(id, {
      ...params,
      gene: query72,
      filter225: !query72 && c ? filter225 : null,
      from70: Donor70.origin70()
    }) + (!abundance && !flip && population === 'new51_ileum__Total' && location.hash === '#regional362' ? location.hash : ''));
    const file = ['HiMOHub', id, m.key, a, b, population].join('_').replace(/[^a-zA-Z0-9_.-]/g, '_');
    View71.clear();
    body.textContent = 'Loading…';
    try {
      if (abundance) {
        let nShown = 0;
        if (c) {
          const r = await get(ur('/api/donor15', {
            id,
            view: 'proportions',
            contrast: c.key
          }));
          if (serial !== ref) return;
          const rows = r.rows.filter(t => t.level === (population === 'lineage' ? 'class' : 'subtype')).map(t => flip ? {
            ...t,
            case_mean: t.ref_mean,
            ref_mean: t.case_mean,
            effect: -t.effect,
            hi: -t.lo,
            lo: -t.hi,
            n_case: t.n_ref,
            n_ref: t.n_case
          } : t);
          body.innerHTML = '<h3>' + e(caption) + '</h3><p>Mean donor proportions and estimated differences in percentage points. Subtypes use their parent cell type as denominator.</p><div class="abChart44"></div><div class="abTable44"></div>';
          if (population === 'lineage' && Paired169.eligible(id, c)) {
            const items = Paired169.list(id, c, r);
            if (items.length) Paired169.select(hint, id, items, flip, wanted169);else if (wanted169) hint.textContent = 'Selected cell type unavailable.';
          }
          nShown = rows.length;
          if (rows.length) chart42(body.querySelector('.abChart44'), [one, two], rows.slice(0, 14).map(x => ({
            ...x,
            values: [x.case_mean, x.ref_mean]
          })), [HimoPalette.red, HimoPalette.blue], file, true, false);
          pages30(body.querySelector('.abTable44'), rows, {
            label: 'Population',
            denominator: 'Denominator',
            n_case: 'n₁',
            n_ref: 'n₂',
            case_mean: one + ' (%)',
            ref_mean: two + ' (%)',
            effect: 'Δ (pp)',
            lo: '95% CI low',
            hi: '95% CI high',
            p: 'P',
            q: 'BH q',
            method: 'Method'
          }, {}, file);
        } else {
          const d = await clinicalQuery42(id, 'summary', {
            by: m.key,
            level: population
          });
          if (serial !== ref) return;
          const rows = f.fields[population].map((r, j) => {
            let x = d.counts[a][j],
              y = d.counts[b][j],
              values = [100 * x / m.totals[a], 100 * y / m.totals[b]];
            return {
              label: r.label,
              n1: x,
              n2: y,
              a: values[0],
              b: values[1],
              effect: values[0] - values[1],
              values
            };
          }).filter(x => x.n1 + x.n2).sort((x, y) => Math.abs(y.effect) - Math.abs(x.effect));
          body.innerHTML = '<h3>' + e(caption) + '</h3><p>Share of named profiles within each group. Pooled percentages are descriptive.</p><div class="abChart44"></div><div class="abTable44"></div>';
          nShown = rows.length;
          chart42(body.querySelector('.abChart44'), [one, two], rows.slice(0, 14), colors42([one, two]), file, false, false);
          pages30(body.querySelector('.abTable44'), rows.map(({
            values,
            ...r
          }) => r), {
            label: 'Population',
            n1: 'Profiles 1',
            n2: 'Profiles 2',
            a: one + ' (%)',
            b: two + ' (%)',
            effect: 'Δ (pp)'
          }, {}, file);
        }
        const nPop = body.querySelector('.abChart44');
        if (nShown > 14) nPop.insertAdjacentHTML('afterend', '<p>First 14 of ' + fmt(nShown) + ' populations.</p>');
        return;
      }
      const args = {
        id,
        reverse: +flip,
        ...(c ? {
          model: population
        } : {
          by: m.key,
          a: Math.min(a, b),
          b: Math.max(a, b),
          population
        })
      };
      const d = await compareGet44(args);
      if (serial !== ref) return;
      const isFit = d.mode === 'model',
        desc = d.mode === 'descriptive';
      const [n, note] = desc ? counts47(d.design) : [(c?.paired || d.mode === 'paired' ? fmt(d.n1) + ' donor pairs' : fmt(d.n1) + ' vs ' + fmt(d.n2) + ' donors') + ' · ' + fmt(d.profiles) + ' ' + (d.design?.unit || unitName), isFit ? 'Donor pseudobulk · TMM · limma-voom' : 'Donor means · ' + (d.mode === 'paired' ? 'Paired t-test' : 'Welch’s t-test')];
      hint.textContent = n;
      const current169 = c?.models.find(x => x.key === population);
      if (isFit && current169?.level === 'class' && current169.genes === d.rows.length && Paired169.eligible(id, c)) {
        const href = Paired169.menu(id, c, donor, info.fields, flip, population);
        if (href) {
          if (!pending169.has(c.key)) pending169.set(c.key, get(ur('/api/donor15', {
            id,
            view: 'proportions',
            contrast: c.key
          })).catch(() => {
            pending169.delete(c.key);
            return null;
          }));
          pending169.get(c.key).then(data => {
            if (serial !== ref || !hint.isConnected) return;
            const x = Paired169.list(id, c, data).find(v => v.key === population);
            if (x?.model && x.model.n_case === d.n1 && x.model.n_ref === d.n2) Paired169.write(hint, x, href, 'View proportions', fmt(d.profiles) + ' ' + (d.design?.unit || unitName));
          });
        }
      }
      const unit = isFit ? 'log₂ FC' : 'Δ log expression';
      body.innerHTML = '<p class="with44">' + e(note) + (desc ? '' : ' · ' + fmt(d.rows.length) + ' genes · <span class="counts63"></span>') + ' ' + a30('/documentation#compare44', 'Methods') + '</p><div class="contrastBody44"></div>';
      if (isFit) {
        const adjustment = current169?.adjustment;
        if (adjustment) body.querySelector('.with44').append(el('details', '<summary>Model terms</summary>' + e(adjustment)));
      }
      renderComparison44(body.lastChild, {
        ...d,
        context: 'study/' + id,
        summary: body.querySelector('.counts63'),
        descriptive: desc,
        unit,
        file,
        query: isFit ? null : search,
        title: caption,
        libraryLoader: library => compareGet44({
          ...args,
          view: 'enrichment',
          library
        })
      });
      if (isFit) ModelExport222.bind(body.lastChild, id, donor, c, population, d, flip);
      const searchBox72 = body.querySelector('.table44 input[type=search]');
      if (isFit && searchBox72 && body.querySelector('.table44')?.exportRows222) {
        const block = body.lastChild;
        const restore = d.view72 && View71.bind(block, d.view72, d.ora, desc);
        if (!restore) View71.clear();
        Exact225.bind(block, id, population, flip, d, search, requested225, restore, (gene, filter) => {
          query72 = gene;
          filter225 = filter;
        });
        Overlap242.locate(block, id, population, flip, d);
        return;
      }
      if (isFit && searchBox72 && search) {
        searchBox72.value = search;
        searchBox72.dispatchEvent(new Event('input'));
      }
      if (searchBox72) searchBox72.addEventListener('input', () => {
        const query = searchBox72.value.trim().toUpperCase();
        const symbol = /^[A-Z0-9._-]{1,60}$/.test(query) && d.rows.some(r => r.gene === query) ? query : '';
        if (query72 === symbol) return;
        query72 = symbol;
        const url = new URL(location.href);
        if (symbol) url.searchParams.set('gene', symbol);else url.searchParams.delete('gene');
        history.replaceState(null, '', url.pathname + url.search + url.hash);
      });
      // A successful published comparison can offer a second action.
      // The ordinary return link continues to open the unmodified selection.
      if (isFit && searchBox72) {
        const bar88 = body.querySelector('.with44');
        const refresh88 = () => {
          bar88.querySelector('.choice88')?.remove();
          if (!query72 || searchBox72.value.trim().toUpperCase() !== query72 || !d.rows.some(r => r.gene === query72)) return;
          const link = Donor70.changeOrder88(id, population, query72, flip);
          if (!link) return;
          const choice = document.createElement('span');
          choice.className = 'choice88';
          choice.append(' · ', link);
          bar88.insertBefore(choice, bar88.querySelector('details'));
        };
        refresh88();
        searchBox72.addEventListener('input', refresh88);
      }
      const block72 = body.lastChild;
      const restore72 = d.view72 && View71.bind(block72, d.view72, d.ora, desc);
      if (isFit && search) {
        View71.study(block72, id, population, flip, search);
        if (restore72) searchBox72?.addEventListener('input', () => {
          if (searchBox72.value.trim().toUpperCase() !== search.toUpperCase()) restore72();else View71.study(block72, id, population, flip, search);
        });
      } else if (!d.view72) View71.clear();
    } catch (x) {
      if (serial === ref) err30(body, x);
    }
  }
  form.onsubmit = ev => {
    ev.preventDefault();
    run();
  };
  const source113 = par.get('from113');
  if (source113) {
    const {
      m,
      a,
      b,
      c,
      flip
    } = state();
    const level = par.get('group');
    const requested = par.get('population') || '';
    const keys = ['from113', 'by', 'population', 'group', 'a', 'b', 'model', 'cid113', 'reverse71'];
    let valid = keys.every(k => par.getAll(k).length <= 1) && ['lineage', 'subtype', 'local'].includes(level) && m.key === par.get('by') && requested === u.population.value && (!abundance || requested === level);
    if (source113 === 'donor') {
      const target = c?.models.find(row => row.key === requested);
      valid = valid && !!c && c.key === par.get('cid113') && !flip && level !== 'local' && String(a) === par.get('a') && String(b) === par.get('b') && (abundance ? !par.has('model') && !par.has('reverse71') : target && [level === 'subtype' ? 'subtype' : 'class', 'all'].includes(target.level) && par.get('model') === requested && par.get('reverse71') === '0');
    } else if (source113 === 'metadata') {
      valid = valid && !c && !m.data && !par.has('model') && !par.has('cid113') && !par.has('reverse71') && (abundance || select67.value === level && (!requested || requested.startsWith(level + ':'))) && (m.labels.length === 2 ? par.get('a') === '0' && par.get('b') === '1' : !par.has('a') && !par.has('b'));
    } else valid = false;
    if (!valid || source113 === 'metadata' && m.labels.length > 2) {
      body.textContent = !valid && source113 !== 'choose' ? 'This selection is unavailable. Choose groups to compare.' : 'Choose two groups and select Compare.';
      return;
    }
  }
  if (!canRestore72()) {
    body.textContent = 'This comparison is unavailable. Choose groups and select Compare.';
    return;
  }
  if (state().c || cat.studies[id].n <= 80000 || par.has('a')) await run();
}
async function orderStudy44(root, id, f) {
  const menu = await compareGet44({
    view: 'order_info',
    id
  });
  const pinned116 = par.has('start116');
  const target116 = par.get('start116');
  let active116 = pinned116;
  const matches116 = [];
  const allPaths116 = () => a30(studyURL(id, {
    tab: 'order',
    group: 'subtype'
  }), 'Browse all paths');
  if (pinned116) {
    const index = f.fields.subtype.findIndex(row => row.label === target116);
    const valid = par.get('id') === String(id) && par.get('grouping') === '67' && par.get('group') === 'subtype' && par.get('tab') === 'order' && index >= 0 && par.has('panel') === par.has('root') && ['id', 'tab', 'group', 'grouping', 'start116', 'root', 'panel', 'gene'].every(k => par.getAll(k).length <= 1);
    if (valid) menu.forEach((item, panel) => {
      if (item.level === 'subtype' && item.groups.some(g => g.index === index && g.label === target116)) matches116.push(panel);
    });
    if (!valid || par.has('panel') && (!matches116.some(j => String(j) === par.get('panel')) || par.get('root') !== String(index))) {
      root.innerHTML = '<p>This starting state does not match the selected path.</p>' + allPaths116();
      return;
    }
    const back = a30(studyURL(id, {
      tab: 'map',
      group: 'subtype',
      focus: target116,
      gene: par.get('gene')
    }), 'Back to UMAP');
    if (!matches116.length) {
      root.innerHTML = '<p>No eligible path starts from ' + e(target116) + '.</p>' + back + (menu.length ? ' · ' + allPaths116() : '');
      return;
    }
    if (matches116.length > 1 && !par.has('panel')) {
      root.innerHTML = '<h3>Start from ' + e(target116) + '</h3><div class="pickPath116"></div>' + back + ' · ' + allPaths116();
      const list = root.querySelector('.pickPath116');
      for (const panel of matches116) {
        const path = menu[panel],
          start = path.groups.find(g => g.index === index);
        const assay = f.fields.modality[path.m].label === 'cell' ? 'scRNA' : 'snRNA';
        const link = el('a', '', 'b30');
        link.textContent = f.fields.tissue[path.t].label + ' · ' + assay + ' · ' + fmt(start.n) + ' in starting group';
        link.href = studyURL(id, {
          tab: 'order',
          group: 'subtype',
          grouping: '67',
          start116: target116,
          panel,
          root: index,
          gene: par.get('gene')
        });
        const row = el('div', '', 'row30');
        row.append(link);
        list.append(row);
      }
      return;
    }
  }
  if (!menu.length) {
    root.innerHTML = '<p>No connected states meet the minimum group sizes for this study.</p>';
    return;
  }
  const names = menu.map((p, j) => [j, [f.fields.lineage[p.lin].label, f.fields.tissue[p.t].label, f.fields.modality[p.m].label === 'cell' ? 'scRNA' : 'snRNA', fmt(p.n) + ' profiles'].join(' · ')]);
  root.innerHTML = '<form class="bar30 order44">' + sel('panel', 'Cell type and tissue', opts(active116 ? names.filter(([j]) => matches116.includes(j)) : names)) + sel('root', 'Starting state', '') + '<label>Gene (optional)' + sym30('gene', par.get('gene') || '', 'Gene symbol') + '</label><button class="primary">Plot</button></form><div class="axis44"></div>';
  const form = root.querySelector('form'),
    u = form.elements,
    box = root.querySelector('.axis44');
  function reset() {
    const p = menu[u.panel.value];
    u.root.innerHTML = opts(p.groups.map(g => [g.index, g.label + ' (' + fmt(g.n) + ')']));
  }
  let stale = false;
  const prior = par.get('grouping') !== '67';
  const index = Number(par.get('panel') ?? (active116 ? matches116[0] : 0));
  const target = prior && par.has('panel') ? menu.findIndex(p => p.legacy_panel === index) : index;
  if (Number.isInteger(target) && menu[target]) u.panel.value = String(target);else stale = true;
  reset();
  if (active116) u.root.value = String(f.fields.subtype.findIndex(t => t.label === target116));
  if (!stale && par.has('root')) {
    const key = Number(par.get('root'));
    const item = menu[target].groups.find(r => prior ? r.legacy_indices?.includes(key) : r.index === key);
    if (item) u.root.value = String(item.index);else stale = true;
  }
  let seq = 0;
  async function run() {
    const current = ++seq,
      params = Object.fromEntries(new FormData(form));
    box.textContent = 'Reading the expression graph…';
    try {
      const data = await compareGet44({
        id,
        view: 'order',
        ...params
      });
      if (current !== seq) return;
      const gene = params.gene.trim().toUpperCase(),
        file = 'Pseudotime_' + id + '_' + params.panel + '_' + params.root;
      const context116 = menu[+params.panel];
      const state = data.roots.find(r => r.index === data.root);
      if (!state || context116.level !== 'subtype' || state.index !== Number(params.root) || state.label !== f.fields.subtype[state.index]?.label || active116 && state.label !== target116) {
        throw Error('Choose a starting subtype for this path.');
      }
      const name = state.label;
      const tissue116 = f.fields.tissue[context116.t].label;
      const assay116 = f.fields.modality[context116.m].label === 'cell' ? 'scRNA' : 'snRNA';
      const origins116 = [];
      data.time.forEach((value, j) => {
        if (value === 0) origins116.push(j);
      });
      if (!origins116.length || origins116.some(j => data.labels[j] !== state.index)) {
        throw Error('This path has no matching starting cells.');
      }
      const profile116 = assay116 === 'snRNA' ? 'starting nuclei' : 'starting cells';
      const source116 = studyURL(id, {
        tab: 'map',
        group: 'subtype',
        focus: name,
        gene
      });
      const where116 = [tissue116, assay116].join(' · ');
      history.replaceState(null, '', studyURL(id, {
        tab: 'order',
        grouping: '67',
        ...params,
        ...(active116 ? {
          group: 'subtype',
          start116: name
        } : {})
      }));
      box.innerHTML = '<h3>Distance from ' + e(name) + '</h3>' + '<div class="row30"><strong>' + e(where116) + '</strong>' + a30(source116, 'View subtype on UMAP') + (active116 ? allPaths116() : '') + '</div>' + '<p>' + fmt(origins116.length) + ' ' + profile116 + ' · ' + fmt(state.connected) + ' connected in the starting group · ' + fmt(data.time.length) + ' in the graph · ' + fmt(data.n) + ' eligible profiles</p>' + '<p>Relative graph distance (0–1) does not measure elapsed time. ' + a30('/documentation#compare44', 'Methods') + '</p>' + '<div class="twocol44"><div class="ordermap44"></div><div class="orderbins44"></div></div><div class="ordertable44"></div>';
      const left = box.querySelector('.ordermap44'),
        right = box.querySelector('.orderbins44');
      const c = el('canvas');
      c.width = 1200;
      c.height = 814;
      c.style.width = '100%';
      left.append(c);
      const g = c.getContext('2d');
      g.scale(2, 2);
      g.fillStyle = 'white';
      g.fillRect(0, 0, 600, 407);
      const lo = [Math.min(...data.x), Math.min(...data.y)],
        hi = [Math.max(...data.x), Math.max(...data.y)];
      const scale = Math.min(540 / (hi[0] - lo[0] || 1), 307 / (hi[1] - lo[1] || 1));
      const xx = x => 300 + (x - (lo[0] + hi[0]) / 2) * scale,
        yy = y => 190 - (y - (lo[1] + hi[1]) / 2) * scale;
      const labels = f.fields[menu[params.panel].level];
      const categories = el('div', '');
      const toggle = el('button', 'Show cell groups');
      let grouped = false;
      function paint() {
        g.fillStyle = 'white';
        g.fillRect(0, 0, 600, 407);
        for (let [k, t] of data.time.entries()) {
          g.fillStyle = grouped ? labels[data.labels[k]].color : HimoPalette.gradient(t);
          g.beginPath();
          g.arc(xx(data.x[k]), yy(data.y[k]), 2.5, 0, 2 * Math.PI);
          g.fill();
        }
        // Only rows with a stored distance of exactly zero are actual graph origins.
        const ring116 = (x, y) => {
          g.beginPath();
          g.arc(x, y, 4, 0, Math.PI * 2);
          g.strokeStyle = '#FFFFFF';
          g.lineWidth = 3.3;
          g.stroke();
          g.strokeStyle = '#111C31';
          g.lineWidth = 1.6;
          g.stroke();
        };
        for (const j of origins116) ring116(xx(data.x[j]), yy(data.y[j]));
        ring116(12, 11);
        g.fillStyle = '#122341';
        g.font = '14px Arial';
        g.textAlign = 'left';
        g.fillText(fmt(origins116.length) + ' ' + profile116, 22, 16);
        c.dataset.origins116 = origins116.length;
        c.setAttribute('aria-label', name + ' · ' + where116 + ' · ' + origins116.length + ' ' + profile116 + ' · relative graph distance');
        if (grouped) {
          g.fillStyle = '#122341';
          g.font = '15px Arial';
          g.textAlign = 'center';
          g.fillText('Cell groups', 300, 16);
          const stats = new Map();
          data.labels.forEach(id => stats.set(id, 1 + (stats.get(id) || 0)));
          categories.innerHTML = [...stats.entries()].sort((a, b) => b[1] - a[1]).map(([i, n]) => '<div><span style="display:inline-block;width:10px;height:10px;border-radius:50%;margin-right:6px;background:' + e(labels[i].color) + '"></span>' + e(labels[i].label) + ' (' + fmt(n) + ')</div>').join('');
          return;
        }
        categories.replaceChildren();
        for (let j = 0; j < 240; j++) {
          g.fillStyle = HimoPalette.gradient(j / 239);
          g.fillRect(180 + j, 365, 1, 10);
        }
        g.fillStyle = '#122341';
        g.font = '15px Arial';
        g.textAlign = 'center';
        g.fillText('Study UMAP', 300, 16);
        g.fillText('Relative pseudotime', 300, 396);
        g.fillText('0', 165, 377);
        g.fillText('1', 435, 377);
      }
      paint();
      plotExport(left, file);
      left.append(left.nextElementSibling);
      toggle.type = 'button';
      toggle.onclick = () => {
        grouped = !grouped;
        toggle.textContent = grouped ? 'Show pseudotime' : 'Show cell groups';
        paint();
      };
      left.append(toggle);
      const max = Math.max(.01, ...data.bins.map(t => (gene ? t.mean : t.n) || 0)) * 1.08,
        y = t => 329 - 276 * t / max;
      let z = tx30(60, 25, gene ? gene + ' · mean log expression' : 'Profiles', 'start', 'font-weight="bold"');
      for (let j = 0; j <= 4; j++) z += tx30(48, y(max * j / 4) + 4, +(max * j / 4).toPrecision(3), 'end') + (j > 0 && j < 4 ? line30(56, y(max * j / 4), 578, y(max * j / 4), '#d4e0ec') : '');
      data.bins.forEach((b, j) => {
        let v = gene ? b.mean : b.n;
        if (v != null) z += rect30(61 + j * 52, y(v), 42, 329 - y(v), HimoPalette.gradient(j / 9), disp(v), window.plotFrame61.bar);
      });
      z += window.plotFrame61.svg(56, y(max), 522, 329 - y(max));
      for (let j = 0; j <= 5; j++) z += tx30(56 + 104 * j, 351, j / 5, 'middle');
      z += tx30(316, 393, 'Relative pseudotime', 'middle');
      plot30(right, svg30(600, 407, z), file + '_bins');
      const exportButton = el('button', 'Download coordinates and distances');
      left.append(exportButton, categories);
      exportButton.onclick = () => saveRows(file, data.time.map((time, j) => ({
        x: data.x[j],
        y: data.y[j],
        time,
        group: labels[data.labels[j]].label,
        color: labels[data.labels[j]].color,
        start_subtype: name,
        is_start: Number(time === 0),
        tissue: tissue116,
        assay: assay116,
        axis: 'relative graph distance',
        ...(gene ? {
          [gene]: data.expression[j]
        } : {})
      })));
      pages30(box.querySelector('.ordertable44'), data.bins, {
        start: 'Start',
        end: 'End',
        n: 'Profiles',
        ...(gene ? {
          measured: 'Measured',
          mean: gene + ' mean'
        } : {})
      }, {}, file + '_bins');
    } catch (err) {
      if (current === seq) err30(box, err);
    }
  }
  u.panel.onchange = () => {
    const previous = u.root.value;
    reset();
    if (active116) u.root.value = previous;
    run();
  };
  u.root.onchange = () => {
    if (active116) {
      const panel = u.panel.value;
      active116 = false;
      u.panel.innerHTML = opts(names);
      u.panel.value = panel;
    }
    run();
  };
  form.onsubmit = ev => {
    ev.preventDefault();
    run();
  };
  if (stale) {
    box.textContent = 'This link uses a previous annotation. Choose a starting state and select Plot.';
    return;
  }
  await run();
}

// The service bins only jointly observed profiles, in X-major order.
function density78(graph, d, r) {
  const {
      h,
      x,
      y,
      co78: a
    } = d,
    M = h.length,
    W = 405,
    L = 56,
    sz = W / M,
    peak = Math.max(...h.flat());
  const wrap = (value, n) => String(value).split(' ').reduce((lines, word) => {
    if (lines.at(-1) && lines.at(-1).length + word.length + 1 > n) lines.push('');
    while (word.length > n) {
      lines.push(word.slice(0, n), '');
      word = word.slice(n);
    }
    lines[lines.length - 1] = (lines.at(-1) + ' ' + word).trim();
    return lines;
  }, ['']).filter(Boolean);
  const lines = wrap(r.label, 43),
    top = 72 + 19 * lines.length,
    H = top + W + 66;
  const txt = (x, y, t, anchor = 'start', bold = false) => tx30(x, y, t, anchor, 'font-size="16" fill="#000"' + (bold ? ' font-weight="bold"' : ''));
  const axis = (v, range) => v.toFixed(range.at(-1) < .1 ? 3 : 2);
  let s = lines.map((l, j) => txt(10, 19 + 19 * j, l, 'start', true)).join('');
  s += txt(10, top - 49, shortid(a.project) + ' · Joint n = ' + fmt(r.shared) + ' · r = ' + disp(r.r));
  s += txt(10, top - 15, a.y + ' log expression', 'start', true);
  s += txt(L + W / 2, H - 12, a.x + ' log expression', 'middle', true);
  for (let i = 0; i < M; i++) for (let j = 0; j < M; j++) {
    const n = h[i][j];
    if (n) s += rect30(L + i * sz, top + (M - 1 - j) * sz, sz, sz, shade30(Math.log1p(n), Math.log1p(peak)), fmt(n) + ' profiles');
  }
  for (let j = 0; j <= M; j += M / 5) {
    s += txt(L + j * sz, top + W + 22, axis(x[j], x), 'middle');
    s += txt(L - 6, top + W - j * sz + 5, axis(y[j], y), 'end');
  }
  s += window.plotFrame61.svg(L, top, W, W);
  const legendY = H + 12;
  s += txt(L, legendY, 'Profiles per bin (log1p)') + txt(263, legendY, '1', 'end');
  for (let i = 0; i < 84; i++) s += rect30(270 + i * 1.52, legendY - 13, 1.57, 13, shade30(Math.log(2) + i / 83 * (Math.log1p(peak) - Math.log(2)), Math.log1p(peak)));
  s += txt(404, legendY, fmt(peak));
  plot30(graph, svg30(496, H + 24, s), 'HiMOHub_' + a.id + '_' + a.level + '_' + r.k + '_' + a.x + '_' + a.y);
}
async function genePair44(root, id, f, g) {
  const input = (k, title) => '<label>' + title + '<input name="' + k + '" type="text" list="' + k + '44" maxlength="64" autocomplete="off" spellcheck="false" required placeholder="Gene symbol"><datalist id="' + k + '44"></datalist></label>';
  root.innerHTML = '<form class="bar30 genePair44">' + group30(f.fields, 'group', true) + sel('index', 'Population', '') + input('one', 'Gene X') + input('two', 'Gene Y') + '<button class="primary">Compare</button></form><div class="pairResults44"></div>';
  const form = root.firstChild,
    u = form.elements,
    out = form.nextSibling,
    axes = [u.one, u.two];
  let lock385 = par.get('match385');
  const levels = ['lineage', 'subtype', 'local'],
    cache = new Map();
  let sequence = 0,
    controller,
    genes = f.genes || [],
    loading;
  const label = () => u.index.selectedOptions[0]?.textContent;
  const symbol = s => s.trim().toUpperCase();
  const names = () => axes.map(x => symbol(x.value));
  const key = () => [u.group.value, u.index.value, ...names()].join('\t');
  const message = (text, bad = false) => {
    const p = el('p', e(text), bad ? 'error30 error78' : 'prompt78');
    p.setAttribute('role', bad ? 'alert' : 'status');
    out.replaceChildren(p);
  };
  function populate(old) {
    const rows = f.fields[u.group.value];
    u.index.innerHTML = options([[0, 'All profiles'], ...rows.map((r, j) => [j + 1, r.label])]);
    const keep = rows.findIndex(r => r.label === old);
    if (keep >= 0) u.index.value = String(keep + 1);
  }
  function url(gene = '') {
    history.replaceState(history.state, '', studyURL(id, {
      tab: 'pair',
      group: u.group.value,
      index: u.index.value,
      gene,
      match385: lock385
    }));
  }
  function invalidate() {
    sequence++;
    controller?.abort();
    window.clearPair78?.();
    out.replaceChildren();
  }
  function draft() {
    invalidate();
    const [x, y] = names();
    url(!y ? x : '');
    if (x && !y) message('Choose a second gene to compare with ' + x + '.');else if (x && y) message('Select Compare to update the results.');else {
      message('Enter two gene symbols to compare detection in the same profiles.');
      if (!x && !y && f.genes?.length >= 2) {
        const pair = ['S100A8', 'S100A9'].every(v => f.genes.includes(v)) ? ['S100A8', 'S100A9'] : f.genes.slice(0, 2);
        const example = el('button', 'Try ' + e(pair.join(' × ')), 'example78');
        example.onclick = () => {
          axes.forEach((box, j) => {
            box.value = pair[j];
          });
          run();
        };
        out.append(example);
      }
    }
  }
  for (const box of axes) {
    const suggest = () => {
      const prefix = symbol(box.value);
      box.list.innerHTML = opts(genes.filter(v => symbol(v).startsWith(prefix)).slice(0, 45));
    };
    box.onfocus = () => {
      suggest();
      if (!loading) loading = get(ur('/api/sc30', {
        id,
        view: 'genes'
      })).then(d => {
        genes = d.genes;
      }).catch(() => {
        loading = null;
      });
      loading.then(suggest);
    };
    box.oninput = () => {
      suggest();
      draft();
    };
  }
  function validate(d, level, index, query) {
    const a = d.co78,
      labels = f.fields[level];
    const matches = a?.id === id && a.level === level && [a.x, a.y].every((v, j) => symbol(v) === query[j]) && a.rows.length === labels.length;
    if (!matches || a.rows.some((r, j) => r.index !== j || r.label !== labels[j].label || r.profiles !== labels[j].n)) throw Error();
    const rows = [{
      ...a,
      label: 'All profiles'
    }, ...a.rows];
    if (d.x?.length !== 46 || d.y?.length !== 46 || d.h?.length !== 45 || ![...d.x, ...d.y].every(Number.isFinite) || d.h.some(b => b.length !== 45 || !b.every(n => Number.isInteger(n) && n >= 0))) throw Error();
    if (rows[0].profiles !== labels.reduce((n, r) => n + r.n, 0) || d.rows.length !== rows.length || rows[index].shared !== d.h.flat().reduce((n, x) => n + x, 0)) throw Error();
    return rows.map((r, j) => {
      const old = d.rows[j],
        parts = [r.both, r.x_only, r.y_only, r.neither];
      if (old.population !== r.label || old.measured !== r.shared || old.both !== (r.both ?? 0) || (r.shared ? parts.some(x => !Number.isInteger(x) || x < 0) || parts.reduce((n, x) => n + x, 0) !== r.shared : parts.some(x => x !== null)) || !(old.r === null || Number.isFinite(old.r) && r.shared >= 5)) throw Error();
      return {
        ...r,
        k: j,
        r: old.r
      };
    });
  }
  const pct78 = v => v == null ? '—' : (v > 0 && v < .01 ? '<0.01' : v < 100 && v > 99.99 ? '>99.99' : v.toLocaleString('en-US', {
    maximumFractionDigits: 2
  })) + '%';
  const frac = (n, total) => total ? fmt(n) + ' / ' + fmt(total) + ' (' + e(pct78(100 * n / total)) + ')' : '—';
  function render(d, rows, index, check) {
    const a = d.co78,
      {
        x,
        y,
        level,
        project
      } = a,
      r = rows[index],
      scope = index ? String(index - 1) : '';
    const title = x + ' × ' + y + ' · ' + r.label,
      cap = shortid(project) + ' · ' + title;
    const reason = r.r != null ? '' : !r.shared ? 'No jointly measured profiles.' : r.shared < 5 ? 'Fewer than five jointly measured profiles.' : 'One or both genes have no variation.';
    const side = (axis, gene) => {
      const m = r[axis + '_measured'],
        n = r[axis + '_positive'];
      const link = studyURL(id, {
        tab: 'map',
        group: level,
        gene,
        focus: index ? r.label : ''
      });
      return '<div>' + a30(link, gene + ' UMAP') + '<span>' + (m ? 'Measured ' + fmt(m) + ' / ' + fmt(r.profiles) + ' · Detected ' + frac(n, m) : 'Not measured in this population') + '</span></div>';
    };
    const parts = [['Both', r.both], [x + ' only', r.x_only], [y + ' only', r.y_only], ['Neither', r.neither]];
    const partition = r.shared ? '<div class="partition78">' + parts.map(([title, value]) => '<div><span>' + e(title) + '</span><b>' + fmt(value) + '</b> ' + e(pct78(100 * value / r.shared)) + '</div>').join('') + '</div>' : '';
    const plot = !!r.shared && r.both + r.x_only > 0 && r.both + r.y_only > 0;
    out.innerHTML = '<section class="summary78"><header><h3>' + e(title) + '</h3><div><button type="button" class="tsv78">Group TSV</button><button type="button" class="ask78 primary">Ask HiMOAgent</button></div></header>' + '<div class="metrics78"><span>Jointly measured <b>' + frac(r.shared, r.profiles) + '</b></span><span>Both detected <b>' + frac(r.both, r.shared) + '</b></span><span>Pearson r <b>' + e(disp(r.r)) + '</b></span></div>' + (reason ? '<p class="reason78">' + e(reason) + '</p>' : '') + partition + '<div class="margins78">' + side('x', x) + side('y', y) + '</div></section>' + '<div class="twocol44 compare78"><div class="graph78"' + (plot ? '' : ' hidden') + '></div><div class="groups78"></div></div>';
    const summary = out.firstChild,
      ask = summary.querySelector('.ask78');
    const [graph, table] = out.lastChild.children;
    if (plot) density78(graph, d, r);
    table.innerHTML = '<div class="filter78"><strong>Detection by population</strong><input type="search" aria-label="Filter populations" placeholder="Find population"></div><div></div>';
    const term = table.querySelector('input'),
      container = table.lastChild;
    let sort = '',
      direction = 1;
    function draw() {
      const subset = rows.filter(row => !term.value || row.label.toLowerCase().includes(term.value.trim().toLowerCase()));
      if (sort) subset.sort((a, b) => {
        const l = a[sort],
          r = b[sort];
        if (l == null || r == null) return Number(l == null) - Number(r == null);
        return direction * (sort === 'label' ? l.localeCompare(r) : l - r);
      });
      container.innerHTML = table30({
        label: 'Population',
        shared: 'Joint n',
        both: 'Both n',
        pct: 'Both %',
        r: 'Pearson r'
      }, subset, {
        label: t => '<button type="button" class="pop44" data-index="' + t.k + '" aria-pressed="' + (t.k === index) + '">' + e(t.label) + '</button>',
        pct: t => e(pct78(t.pct))
      }, true);
      if (!subset.length) container.textContent = 'No matching population.';
      for (const b of container.querySelectorAll('[data-key]')) if (sort === b.dataset.key) b.parentNode.setAttribute('aria-sort', direction > 0 ? 'ascending' : 'descending');
    }
    table.onclick = ev => {
      const b = ev.target.closest('button');
      if (!b || !check()) return;
      if (b.dataset.index != null) {
        if (b.dataset.index !== u.index.value) {
          u.index.value = b.dataset.index;
          run(true);
        }
      } else if (b.dataset.key) {
        direction = sort === b.dataset.key ? -direction : b.dataset.key === 'label' ? 1 : -1;
        sort = b.dataset.key;
        draw();
        container.querySelector('[data-key="' + sort + '"]')?.focus();
      }
    };
    term.oninput = draw;
    draw();
    out.insertAdjacentHTML('beforeend', '<p class="notes78">Detection means expression above zero. Both %, the four detection categories and Pearson r use jointly measured profiles. Each gene’s detection rate uses its own measured profiles.</p>' + (a.x_measured && a.y_measured ? b30(dlsc(id, 'cells', {
      gene: x + ',' + y
    }), 'Study expression TSV') : ''));
    summary.querySelector('.tsv78').onclick = () => {
      if (!check()) return;
      saveRows('Detection_' + id + '_' + level + '_' + x + '_' + y, rows.map(t => ({
        project,
        id,
        level,
        index: t.k,
        population: t.label,
        selected: Number(index === t.k),
        x,
        y,
        profiles: t.profiles,
        x_measured: t.x_measured,
        y_measured: t.y_measured,
        x_positive: t.x_positive,
        y_positive: t.y_positive,
        shared: t.shared,
        both: t.both,
        x_only: t.x_only,
        y_only: t.y_only,
        neither: t.neither,
        both_pct_of_shared: t.pct,
        pearson_r: t.r
      })));
    };
    ask.onclick = () => {
      if (check()) window.askPair78();
    };
    window.bindPair78?.(summary, {
      id: String(id),
      level,
      x,
      y,
      index: scope
    }, cap, check);
  }
  async function run(scroll = false) {
    invalidate();
    const token = sequence,
      level = u.group.value,
      index = Number(u.index.value),
      query = names(),
      k = key();
    const check = () => token === sequence && form.isConnected && key() === k;
    url();
    if (!query.every(v => /^[\x21-\x7e]{1,64}$/.test(v) && !v.includes(',')) || query[0] === query[1]) {
      message('Enter two distinct atlas gene symbols.', true);
      return;
    }
    const gene = query.join(',');
    message('Counting jointly measured profiles…');
    controller = new AbortController();
    try {
      let d = cache.get(k);
      if (!d) {
        const res = await fetch(ur('/api/browse30/pair', {
          id,
          level,
          index,
          gene
        }), {
          signal: controller.signal,
          referrerPolicy: 'no-referrer'
        });
        if (!check()) return;
        if (!res.ok) {
          message(res.status === 400 ? 'Check the atlas gene symbols ' + query.join(' and ') + '.' : 'Could not load this comparison. Select Compare to retry.', true);
          return;
        }
        d = await res.json();
      }
      if (!check()) return;
      const rows = validate(d, level, index, query),
        a = d.co78;
      if (lock385 !== null) {
        const rec = rows[index];
        const key = JSON.stringify([id, level, index, a.x, a.y, rec.label, rec.profiles, rec.x_measured, rec.y_measured, rec.x_positive, rec.y_positive, rec.shared]);
        if (par.getAll('match385').length !== 1 || !rec.shared || key !== lock385) throw Error('Unmatched population');
      }
      cache.set(k, d);
      if (cache.size > 6) cache.delete(cache.keys().next().value);
      axes[0].value = a.x;
      axes[1].value = a.y;
      url(a.x + ',' + a.y);
      render(d, rows, index, check);
      if ([44, 51].includes(+id)) link388(out, id, a.x, a.y, index && level === 'lineage' ? rows[index].label : 'all', true);
      if (scroll) out.scrollIntoView({
        block: 'start'
      });
    } catch (err) {
      if (check()) {
        invalidate();
        message('This gene pair could not be verified for the selected population. Select Compare to retry.', true);
      }
    }
  }
  form.addEventListener('input', () => {
    lock385 = null;
  }, true);
  out.addEventListener('click', event => {
    if (event.target.closest('button.pop44')) lock385 = null;
  }, true);
  const refresh = () => names().every(Boolean) ? run() : draft();
  u.group.onchange = () => {
    populate(u.index.value !== '0' ? label() : null);
    refresh();
  };
  u.index.onchange = refresh;
  form.onsubmit = ev => {
    ev.preventDefault();
    run();
  };
  const level = par.get('group') ?? 'lineage',
    idx = par.get('index') ?? '0';
  const initial = g.trim() ? g.includes(',') ? g.split(',').map(v => v.trim()) : g.trim().split(/\s+/) : [];
  axes.forEach((box, j) => {
    box.value = initial[j] || '';
  });
  if (levels.includes(level)) u.group.value = level;
  populate();
  const validIndex = Array.from(u.index.options).some(opt => opt.value === idx);
  if (validIndex) u.index.value = idx;
  if (!levels.includes(level) || !validIndex || ['id', 'group', 'index', 'gene'].some(k => par.getAll(k).length > 1)) {
    message('This link does not identify a single population. Select an annotation and population.', true);
    return;
  }
  if (initial.length > 2 || initial.some(v => !v)) {
    message('Use exactly two genes for this comparison.', true);
    return;
  }
  if (initial.length === 2) await run();else draft();
}
function countsMap44(r) {
  const n = r.groups.length,
    step = n > 24 ? 17 : 22,
    L = 192,
    H = 170,
    S = step * n,
    W = Math.max(470, L + S + 28);
  const peak = Math.max(1, ...r.matrix.flat()),
    label = t => tip30(t, 25);
  let s = tx30(5, 17, 'Sender ↓   Receiver →', 'start', 'font-weight="bold"');
  r.groups.forEach((a, i) => {
    const y = H + step * i,
      x = L + i * step;
    s += tx30(L - 7, y + step * .69, label(a.label), 'end') + '<g transform="translate(' + (x + step * .68) + ' ' + (H - 7) + ') rotate(-56)">' + tx30(0, 0, label(a.label)) + '</g>';
    r.groups.forEach((b, j) => {
      const v = r.matrix[i][j],
        chosen = a.index === r.sender && b.index === r.receiver,
        q = Math.sqrt(v / peak),
        X = L + j * step;
      const title = a.label + ' → ' + b.label + ' · ' + v + ' pairs';
      s += '<g class="countChoice44" data-sender="' + a.index + '" data-receiver="' + b.index + '"><title>' + e(title) + '</title><rect x="' + (X + 1) + '" y="' + (y + 1) + '" width="' + (step - 2) + '" height="' + (step - 2) + '" fill="rgb(' + Math.round(242 - 222 * q) + ',' + Math.round(247 - 162 * q) + ',' + Math.round(250 - 111 * q) + ')" stroke="' + (chosen ? '#d04325' : 'none') + '" stroke-width="2.5"/>' + (n < 22 ? '<text text-anchor="middle" x="' + (X + step / 2) + '" y="' + (y + step * .67) + '" fill="' + (q > .63 ? 'white' : 'black') + '" font-size="' + (peak > 999 ? 8 : 10) + '">' + v + '</text>' : '') + '</g>';
    });
  });
  if (n) s += window.plotFrame61.svg(L - 1, H - 1, S + 2, S + 2);
  for (let j = 0; j < 80; j++) {
    let q = j / 79;
    s += rect30(L + j * 2, H + S + 16, 2.1, 10, 'rgb(' + Math.round(242 - 222 * q) + ',' + Math.round(247 - 162 * q) + ',' + Math.round(250 - 111 * q) + ')', '');
  }
  s += tx30(L - 6, H + S + 26, 0, 'end') + tx30(L + 167, H + S + 26, peak + ' pairs');
  return svg30(W, H + S + 42, s);
}
function openContrast44(t) {
  const q = t.contrast44;
  if (!q) return '';
  return ur('/assay', {
    idx: t.idx,
    mode: 'contrast',
    ...(q.bk ? {
      key: q.bk
    } : {
      matrix: q.mx
    })
  });
}
function columnLabels44(data, cols) {
  const fields = Object.entries(data?.fields || {}),
    headers = {};
  for (const [i, [field, groups]] of fields.entries()) {
    const key = 'category' + i;
    headers[key] = field;
    for (const [label, ids] of Object.entries(groups)) for (const j of ids) if (cols[j - 1]) cols[j - 1][key] = label;
  }
  return headers;
}
