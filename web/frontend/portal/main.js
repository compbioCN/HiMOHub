/* links258 */
let products31 = {};
'use strict';
const dlsc = (id, view, p = {}) => ur('/api/sc30/download', {
    id,
    view,
    ...p
  }),
  aux30 = async () => {
    if (!meta) {
      let d = await get('/api/omics14?view=index');
      meta = Object.fromEntries(d.tables.map(t => [t.key, t]));
    }
    return meta;
  },
  tableURL = (k, g = '') => ur('/assay', {
    key: k,
    gene: g
  }),
  pval = x => x == null ? '—' : x === 0 ? '&lt;1e−300' : disp(x),
  xref = t => window.meta44(t) || '<p>' + e(t.idx === 1794 ? 'IBDome protein measurements and linked study metadata' : t.title) + '<br>' + ssrc(t) + ' &nbsp; ' + pmids(t) + ' &nbsp; ' + e(t.platform.join(', ')) + '</p>';

// A named atlas subtype can start more than one tissue/assay graph.
// A project type or a broad atlas lineage is never a graph start.
const orderMenus116 = new Map();
function nav116() {
  return [...document.querySelectorAll('.studyNav30 a,.links42 a')].filter(a => {
    const u = new URL(a.href);
    return u.pathname === '/study' && u.searchParams.get('tab') === 'order';
  });
}
function resetPath116() {
  for (const a of nav116()) {
    if (!a.dataset.clear116) continue;
    const u = new URL(a.dataset.clear116, location.href);
    const group = new URL(a.href).searchParams.get('group');
    if (group) u.searchParams.set('group', group);
    a.href = u.pathname + u.search;
    delete a.dataset.clear116;
  }
}
function addPath116(bar, id, fields, index, label, gene = '') {
  if (!bar.isConnected || fields.subtype[index]?.label !== label) return;
  const data = {
    tab: 'order',
    group: 'subtype',
    grouping: '67',
    start116: label,
    gene
  };
  const destination = studyURL(id, data);
  for (const a of nav116()) {
    if (!a.dataset.clear116) a.dataset.clear116 = a.getAttribute('href');
    a.href = destination;
  }
  const entry = el('span', '', 'entry116');
  entry.style.cssText = 'max-width:100%;overflow-wrap:anywhere';
  entry.setAttribute('aria-live', 'polite');
  bar.append(entry);
  const show = () => {
    entry.replaceChildren();
    if (!orderMenus116.has(id)) {
      orderMenus116.set(id, compareGet44({
        id,
        view: 'order_info'
      }).catch(error => {
        orderMenus116.delete(id);
        throw error;
      }));
    }
    orderMenus116.get(id).then(menu => {
      if (!entry.isConnected) return;
      const paths = [];
      menu.forEach((item, panel) => {
        if (item.level !== 'subtype') return;
        const start = item.groups.find(g => g.index === index && g.label === label);
        if (!start) return;
        const assay = fields.modality[item.m].label;
        const title = fields.tissue[item.t].label + ' · ' + {
          cell: 'scRNA',
          nucleus: 'snRNA'
        }[assay];
        const link = el('a', '');
        link.href = studyURL(id, {
          ...data,
          panel,
          root: index
        });
        link.textContent = title;
        link.title = label + ' · ' + fmt(start.n) + ' profiles';
        paths.push(link);
      });
      if (!paths.length) {
        entry.textContent = 'No pseudotime start for this subtype';
      } else if (paths.length === 1) {
        const link = paths[0];
        link.textContent = 'Pseudotime · ' + link.textContent;
        entry.append(link);
      } else {
        const list = el('details', '<summary>Pseudotime · ' + paths.length + ' paths</summary>');
        list.querySelector('summary').style.cssText = 'cursor:pointer;color:#15568d;font-weight:600';
        for (const link of paths) {
          link.style.cssText = 'display:block;padding:5px 0';
          list.append(link);
        }
        entry.append(list);
      }
    }).catch(() => {
      if (!entry.isConnected) return;
      const retry = el('button', 'Retry pseudotime paths');
      retry.type = 'button';
      retry.onclick = show;
      entry.replaceChildren(retry);
    });
  };
  show();
}
function cellActions68(out, id, group, fields, data, initial) {
  if (!['local', 'lineage', 'subtype'].includes(group)) return;
  const choices = all('.mapkey button[data-i]', out),
    labels = fields[group];
  const bar = el('div', '', 'actions68');
  bar.setAttribute('aria-live', 'polite');
  bar.hidden = true;
  const title = out.querySelector('.spread h3'),
    heading = title.textContent;
  const root = title.closest('.spread');
  root.classList.add('map73');
  const totals = root.lastElementChild;
  totals.classList.add('counts73');
  if (data.shown === data.n) totals.textContent = fmt(data.n) + ' profiles';
  const methods = {
    local: ['Project', 'Leiden clusters grouped by dominant atlas type'],
    lineage: ['Atlas type', 'Atlas cell type assigned per profile'],
    subtype: ['Atlas subtype', 'Atlas subtype assigned per profile']
  };
  const [scope, origin] = methods[group];
  const source = el('a', '', 'origin73');
  source.textContent = origin;
  source.href = '/documentation#expression';
  const ask = el('button', 'Ask HiMOAgent', 'ask73');
  ask.type = 'button';
  ask.onclick = () => window.View71?.askMap?.();
  let links = el('div', '', 'link73');
  root.append(source, ask, bar, links);
  let selected = '';
  const form = document.getElementById('f');
  function refresh73() {
    if (!root.isConnected) return;
    // Replace the old target so async annotation responses cannot reach a new selection.
    const next = el('div', '', 'link73');
    links.replaceChildren();
    links.replaceWith(next);
    links = next;
    const inputs = form.elements;
    const ready = inputs.group.value === group && !inputs.gene.value.trim() && !inputs.program.value;
    resetPath116();
    bar.querySelector('.entry116')?.remove();
    if (ready && group === 'subtype' && selected !== '') addPath116(bar, id, fields, +selected, labels[+selected].label);
    ask.hidden = !ready || !window.View71?.map || !window.View71?.askMap;
    if (!ready) {
      window.View71?.clear();
      return;
    }
    const caption = selected === '' ? heading : scope + ' · ' + labels[+selected].label;
    window.View71?.map?.(root, id, group, selected, caption);
  }
  function focus69(value) {
    const url = new URL(location.href);
    if (value) url.searchParams.set('focus', value);else url.searchParams.delete('focus');
    history.replaceState(history.state, '', url);
  }
  function clear() {
    bar.hidden = true;
    bar.replaceChildren();
    title.textContent = heading;
    focus69('');
    window.population68 = fields.lineage.slice().sort((a, b) => b.n - a.n).find(r => r.n >= 5)?.label;
    selected = '';
    refresh73();
  }
  out.querySelector('[data-umap-reset]').addEventListener('click', clear);
  for (const b of choices) {
    b.addEventListener('click', () => {
      if (b.getAttribute('aria-pressed') !== 'true') return clear();
      if (b.hidden) {
        const filter = out.querySelector('.filter68');
        if (filter) {
          filter.value = '';
          filter.oninput();
        }
      }
      const name = data.labels[+b.dataset.i];
      const index = labels.findIndex(x => x.label === name);
      if (index < 0) return clear();
      const go = (tab, args, caption) => a30(studyURL(id, {
        tab,
        group,
        ...args
      }), caption);
      focus69(name);
      window.population68 = name;
      title.textContent = name;
      bar.innerHTML = go('markers', {
        index
      }, 'Markers') + go('pair', {
        index: index + 1
      }, 'Gene correlation') + go('gsea', {
        label: index
      }, 'GSEA') + go('cci', {
        sender: index
      }, 'Ligand–receptor pairs');
      const count = labels[index].n;
      const pop = el('span', '', 'share69');
      pop.textContent = fmt(count) + ' / ' + fmt(data.n) + ' (' + (count / data.n < .0001 ? '<0.01' : Number((100 * count / data.n).toFixed(2))) + '%)';
      bar.prepend(pop);
      if (group !== 'local') {
        const back = document.createElement('a');
        back.href = '/classic#atlas?' + new URLSearchParams({
          population: name,
          projects: '1'
        });
        back.textContent = 'Other projects';
        bar.append(back);
      }
      bar.hidden = false;
      selected = String(index);
      refresh73();
    });
  }
  if (choices.length >= 15) {
    const key = out.querySelector('.mapkey');
    const filter = el('input', '', 'filter68');
    filter.type = 'search';
    filter.placeholder = group === 'subtype' ? 'Find a subtype' : 'Find a cell type';
    filter.setAttribute('aria-label', filter.placeholder);
    const empty = el('div', 'No matching cell types.', 'empty68');
    empty.hidden = true;
    function apply() {
      const search = filter.value.trim().toLowerCase();
      for (const b of choices) b.hidden = !String(data.labels[+b.dataset.i]).toLowerCase().includes(search);
      empty.hidden = choices.some(b => !b.hidden);
    }
    filter.oninput = apply;
    key.prepend(filter);
    key.append(empty);
    out.querySelector('[data-umap-reset]').addEventListener('click', () => {
      filter.value = '';
      apply();
      key.scrollTop = 0;
    });
  }
  if (initial) {
    const item = choices.find(b => data.labels[+b.dataset.i] === initial);
    if (item && item.getAttribute('aria-pressed') !== 'true') {
      item.click();
      const key = out.querySelector('.mapkey');
      key.scrollTop += item.getBoundingClientRect().top - key.getBoundingClientRect().top - 50;
    }
  }
  if (selected === '') refresh73();
  return refresh73;
}

// The UMAP is a preview. All summaries below come from the full study partition.
function scale76(root, d) {
  const scale = root.querySelector('.row30:not([data-umap-tools])');
  if (!scale || !d.values.length) return;
  const seen = d.values.some(x => x != null),
    nonzero = d.values.some(x => x > 0);
  const key = (label, color) => {
    const dot = el('i', '', 'swatch');
    dot.style.background = color;
    scale.append(dot, document.createTextNode(label));
  };
  if (nonzero && root.id === 'plot' && scale.lastElementChild) {
    scale.lastElementChild.textContent = scale.lastElementChild.textContent.split(' · ')[0];
    scale.prepend(el('span', 'Preview scale'));
  } else if (!nonzero) {
    scale.replaceChildren();
    if (seen) key('Zero in measured preview points', '#f4f6fa');
  }
  if (!d.measured || d.values.some(x => x == null)) {
    key(!d.measured ? 'Not measured in this study' : seen ? 'Not measured' : 'No measured points in preview', '#bda997');
  }
  if (!d.measured) scale.classList.add('error76');
}
function legend77(scale, signal) {
  const {
    positive,
    zero,
    missing,
    top
  } = signal;
  scale.replaceChildren();
  scale.dataset.max77 = positive ? String(top) : '';
  const swatch = (color, label) => {
    const dot = el('i', '', 'swatch');
    dot.style.background = color;
    dot.style.border = '1px solid #163957';
    const item = el('span');
    item.style.cssText = 'display:inline-flex;align-items:center;gap:5px;white-space:nowrap';
    item.append(dot, el('span', label));
    scale.append(item);
  };
  if (positive) {
    const ramp = el('i');
    ramp.style.cssText = 'width:130px;height:11px;background:linear-gradient(90deg,#fff,' + HimoPalette.blue + ')';
    const range = el('span');
    range.style.cssText = 'display:inline-flex;align-items:center;gap:7px;white-space:nowrap';
    range.append(el('span', '0'), ramp, el('span', disp(top)));
    scale.append(range);
  }
  if (zero) swatch('#f4f6fa', 'Measured zero');
  if (missing) swatch('#bda997', 'Not measured');
}
function image77(canvas, result, index, extra, counts, signal) {
  const output = document.createElement('canvas');
  const group = index === '' ? result : result.rows[index];
  const name = group.label || 'All profiles',
    kind = result.kind === 'program' ? 'Mean score' : 'Mean log expression';
  const visible = canvas.dataset.visible77;
  const place = extra ? counts : counts + (visible ? ' · ' + fmt(+visible) + ' shown' : '');
  const scale = canvas.width / 1500;
  output.width = canvas.width;
  output.height = canvas.height + Math.ceil(209 * scale);
  const ctx = output.getContext('2d');
  ctx.fillStyle = '#ffffff';
  ctx.fillRect(0, 0, output.width, output.height);
  ctx.drawImage(canvas, 0, Math.round(137 * scale));
  ctx.scale(scale, scale);
  ctx.fillStyle = '#101e31';
  ctx.font = 'bold 31px Arial';
  const layer = {
    local: 'Project types',
    lineage: 'Atlas types',
    subtype: 'Atlas subtypes'
  }[result.level];
  ctx.fillText([result.project, layer, result.title].join(' · '), 18, 37, 1464);
  ctx.font = 'bold 28px Arial';
  ctx.fillText(name, 18, 78, 1464);
  ctx.font = '25px Arial';
  const stats = [place, 'Measured ' + fmt(group.measured) + ' / ' + fmt(group.profiles)];
  if (group.measured) {
    stats.push(kind + ' ' + disp(group.mean));
    if (result.program) stats.push('Genes used ' + fmt(result.genes) + ' / ' + fmt(result.total_genes));else stats.push('Detected ' + fmt(group.positive) + ' / ' + fmt(group.measured));
  }
  ctx.fillText(stats.join(' · '), 18, 119, 1464);
  const y = canvas.height / scale + 177;
  let x = 35;
  if (signal.positive) {
    const ramp = ctx.createLinearGradient(55, 0, 338, 0);
    ramp.addColorStop(0, '#ffffff');
    ramp.addColorStop(1, HimoPalette.blue);
    ctx.fillText('0', x, y);
    ctx.fillStyle = ramp;
    ctx.fillRect(55, y - 20, 283, 20);
    ctx.strokeStyle = '#acc1d2';
    ctx.strokeRect(55, y - 20, 283, 20);
    ctx.fillStyle = '#101e31';
    ctx.fillText(disp(signal.top), 350, y);
    x = 350 + ctx.measureText(disp(signal.top)).width + 48;
  }
  function swatch(label, color) {
    ctx.beginPath();
    ctx.arc(x, y - 9, 10, 0, Math.PI * 2);
    ctx.fillStyle = color;
    ctx.fill();
    if (extra && label !== 'Other groups') {
      ctx.strokeStyle = '#163957';
      ctx.lineWidth = 2;
      ctx.stroke();
    }
    ctx.fillStyle = '#101e31';
    ctx.fillText(label, x + 21, y);
    x += ctx.measureText(label).width + 66;
  }
  if (signal.zero) swatch('Measured zero', '#f4f6fa');
  if (signal.missing) swatch('Not measured', '#bda997');
  if (index !== '') swatch('Other groups', '#e6edf4');
  const title = ['HiMOHub', result.id, result.level, result.title, name].join('_').replace(/[^a-zA-Z0-9_.-]/g, '_');
  output.toBlob(blob => {
    if (blob) dl(title + '.png', blob, 'image/png');
  }, 'image/png');
}
function expression76(out, form, id, h, d, focus, live, fields116) {
  const program = h.program || '',
    gene = program ? '' : d.gene,
    level = h.group;
  const controller = new AbortController(),
    u = form.elements;
  const pane = out.querySelector('.spread'),
    heading = pane.querySelector('h3'),
    counts = heading.nextElementSibling;
  pane.classList.add('expression76');
  counts.className = 'counts76';
  const actions = el('div', '', 'tools76'),
    summary = el('div', '', 'summary76');
  summary.setAttribute('aria-live', 'polite');
  const button = (label, cls, action) => {
    const b = el('button', e(label), cls);
    b.type = 'button';
    b.onclick = action;
    actions.append(b);
    return b;
  };
  const clear = button('Show cell types', 'clear76', () => {
    u.gene.value = '';
    u.program.value = '';
    form.requestSubmit();
  });
  const pair = el('a', 'Gene pair', 'pair78');
  pair.hidden = true;
  if (gene) actions.append(pair);
  const tsv = button('Group TSV', 'tsv76', download);
  const ask = button('Ask HiMOAgent', 'ask76', () => {
    if (valid()) window.askExpression76?.();
  });
  tsv.hidden = ask.hidden = true;
  pane.append(actions, summary);
  const groups129 = el('div', '', 'detection129');
  let cancel129,
    seq129 = 0;
  function anchor129(hash = '') {
    if (location.hash.startsWith('#group129=') || hash) history.replaceState(history.state, '', location.pathname + location.search + hash);
  }
  const clear129 = () => {
    if (groups129.hasChildNodes()) anchor129();
    ++seq129;
    cancel129?.();
    cancel129 = null;
    groups129.replaceChildren();
    groups129.hidden = false;
    if (b129) b129.setAttribute('aria-expanded', 'false');
  };
  const saved129 = location.hash.startsWith('#group129=') ? new URLSearchParams(location.hash.slice(1)) : null;
  let restoring129 = false;
  const b129 = gene && level === 'lineage' ? button('Detection by group', 'by129', async () => {
    if (groups129.hasChildNodes()) {
      groups129.hidden = !groups129.hidden;
      b129.setAttribute('aria-expanded', String(!groups129.hidden));
      return;
    }
    const selected = current,
      seq = ++seq129,
      saved = restoring129 ? saved129 : null;
    restoring129 = false;
    try {
      const mod = await import('/v30/rates129.js');
      if (!active() || current !== selected || seq !== seq129) return;
      const holder = document.createElement('div');
      const populate = population => {
        cancel129?.();
        cancel129 = mod.inspect(holder, {
          id: Number(id),
          gene,
          population,
          minimum: 20
        }, false, saved?.get('group129') || '', hash => {
          if (!active() || selected !== current || seq !== seq129 || current === '') return;
          anchor129(hash);
        });
      };
      b129.textContent = 'Detection by group';
      b129.setAttribute('aria-expanded', 'true');
      if (current === '') {
        const lab = document.createElement('label'),
          menu = document.createElement('select');
        lab.textContent = 'Cell class ';
        menu.add(new Option('Choose a cell class', ''));
        for (const name of d.labels) menu.add(new Option(name, name));
        menu.onchange = () => {
          if (menu.value) populate(menu.value);else {
            cancel129?.();
            holder.replaceChildren();
          }
        };
        lab.append(menu);
        groups129.append(lab);
      }
      groups129.append(holder);
      if (current !== '') populate(d.labels[current]);
    } catch {
      b129.textContent = 'Retry group counts';
    }
  }) : null;
  if (b129) {
    pane.append(groups129);
    b129.setAttribute('aria-expanded', 'false');
  }
  controller.signal.addEventListener('abort', clear129, {
    once: true
  });
  const canvas = out.querySelector('canvas');
  const scale = out.querySelector('.row30:not([data-umap-tools])');
  scale.classList.add('scale77');
  scale.style.cssText = 'display:flex;align-items:center;gap:6px 12px;margin:4px 0 8px;flex-wrap:wrap;font-size:14px';
  pane.after(scale);
  const initialScale = Array.from(scale.childNodes);
  const key = out.querySelector('.mapkey'),
    choices = Array.from(key.querySelectorAll('button[data-i]'));
  const preview = new Uint32Array(d.labels.length);
  for (const j of d.group) preview[j]++;
  let current = '',
    response = null,
    failed = false;
  const supplemental = () => current !== '' && canvas.dataset.focus77 === current ? Number(canvas.dataset.restored) || 0 : 0;
  function updateCount() {
    const n = current === '' ? d.shown : preview[current];
    const total = current === '' ? d.n : d.counts[current];
    counts.textContent = supplemental() ? fmt(+canvas.dataset.visible77) + ' / ' + fmt(total) + ' shown · 0 in preview' : fmt(n) + ' in preview · ' + fmt(total) + ' profiles';
  }
  canvas.addEventListener('visible77', updateCount);
  const exportButton = out.querySelector('[data-umap-tools]').lastElementChild;
  const downloadPNG = exportButton.onclick;
  exportButton.onclick = () => {
    if (!response) return downloadPNG.call(exportButton);
    const signal = canvas.signal77 || {
      top: 0,
      missing: 0,
      zero: 0,
      positive: 0
    };
    if (!canvas.signal77) d.values.forEach((value, j) => {
      signal.top = Math.max(signal.top, value ?? 0);
      if (current === '' || d.group[j] === +current) signal[value === null ? 'missing' : value === 0 ? 'zero' : 'positive']++;
    });
    image77(canvas, response, current, !!supplemental(), counts.textContent, signal);
  };
  const active = () => live() && pane.isConnected && !controller.signal.aborted;
  const valid = () => active() && !!response && u.group.value === level && u.program.value === program && u.gene.value.trim().toUpperCase() === (h.gene || '').trim().toUpperCase();
  const count = (n, total) => {
    if (n == null || !total) return '—';
    const p = 100 * n / total;
    const pc = p > 99.99 && n < total ? '>99.99' : p > 0 && p < .01 ? '<0.01' : String(Number(p.toFixed(2)));
    return fmt(n) + ' / ' + fmt(total) + ' (' + pc + '%)';
  };
  function download() {
    if (!response || !active()) return;
    const all = response.rows.map(row => ({
      project: response.project,
      annotation: level,
      group: row.label,
      profiles: row.profiles,
      measured: row.measured,
      coverage_pct: 100 * row.measured / row.profiles,
      ...(program ? {
        program,
        mean_score: row.mean,
        genes_used: response.genes,
        total_genes: response.total_genes,
        members: response.members.join('|'),
        excluded: response.missing.join('|')
      } : {
        gene,
        mean_log_expression: row.mean,
        positive: row.positive,
        detected_pct_of_measured: row.pct
      }),
      preview_n: preview[row.index]
    }));
    saveRows(('HiMOHub_' + id + '_' + level + '_' + d.gene).replace(/[^A-Za-z0-9_.-]/g, '_'), all);
  }
  function refresh() {
    if (!active()) return;
    tsv.disabled = !valid();
    resetPath116();
    actions.querySelector('.entry116')?.remove();
    if (level === 'subtype' && current !== '' && valid() && gene) addPath116(actions, id, fields116, +current, d.labels[current], gene);
    pair.hidden = !valid() || !gene;
    if (!pair.hidden) {
      pair.href = studyURL(id, {
        tab: 'pair',
        group: level,
        index: current === '' ? 0 : Number(current) + 1,
        gene
      });
      pair.title = 'Compare ' + gene + ' with another gene';
    } else pair.removeAttribute('href');
    ask.hidden = !valid() || !window.askExpression76 || !window.bindExpression76;
    if (ask.hidden) {
      window.clearExpression76?.();
      return;
    }
    const view = {
      id: String(id),
      level,
      gene,
      program,
      index: current
    };
    const caption = [d.gene, current === '' ? 'All profiles' : d.labels[current], shortid(response.project)].join(' · ');
    window.bindExpression76(pane, view, caption, () => current === view.index && valid());
  }
  function render() {
    if (!active()) return;
    const i = current === '' ? null : +current;
    const name = i == null ? 'All profiles' : d.labels[i],
      n = i == null ? d.shown : preview[i];
    updateCount();
    if (supplemental()) legend77(scale, canvas.signal77);else {
      scale.replaceChildren(...initialScale);
      delete scale.dataset.max77;
    }
    const title = el('strong', e(name), 'group76');
    if (i != null) title.style.setProperty('--swatch76', choices[i].querySelector('i').style.backgroundColor);
    summary.replaceChildren(title);
    clear.textContent = i != null ? 'Locate on cell map' : 'Show cell types';
    clear.title = i != null ? 'Return to the annotation map with ' + name + ' selected' : 'Show cell annotations';
    if (!n && !supplemental()) {
      summary.append(el('span', 'No preview points. Use the cell map to locate this group.', 'empty76'));
    }
    if (response) {
      const row = i == null ? response : response.rows[i];
      const add = (title, text) => summary.append(el('span', e(title) + ' <b>' + e(text) + '</b>'));
      if (!row.measured) {
        add('Not measured', fmt(row.measured) + ' / ' + fmt(row.profiles));
        summary.classList.add('error76');
      } else {
        summary.classList.remove('error76');
        add(program ? 'Mean score' : 'Mean log expression', disp(row.mean));
        add('Measured', count(row.measured, row.profiles));
        if (program) {
          add('Genes used', fmt(response.genes) + ' / ' + fmt(response.total_genes));
          summary.lastElementChild.title = response.members.join(', ');
        } else add('Detected among measured', count(row.positive, row.measured));
      }
      tsv.hidden = false;
    } else if (failed) {
      summary.append(el('span', 'Group summary unavailable. Plot again.', 'error76'));
    } else summary.append(el('span', 'Loading full counts…'));
    refresh();
  }
  function select() {
    if (!active()) return;
    current = choices.find(b => b.getAttribute('aria-pressed') === 'true')?.dataset.i ?? '';
    clear129();
    const url = new URL(location.href);
    if (current !== '' && choices[+current].hidden) {
      const filter = key.querySelector('.filter68');
      if (filter) {
        filter.value = '';
        filter.oninput();
      }
    }
    if (current !== '') url.searchParams.set('focus', d.labels[current]);else url.searchParams.delete('focus');
    history.replaceState(history.state, '', url.pathname + url.search + url.hash);
    render();
  }
  const reset = out.querySelector('[data-umap-reset]');
  for (const b of choices) b.addEventListener('click', select);
  reset.addEventListener('click', select);
  if (choices.length >= 15) {
    const filter = el('input', '', 'filter68'),
      empty = el('div', 'No matches.', 'empty68');
    filter.type = 'search';
    filter.placeholder = level === 'subtype' ? 'Find a subtype' : 'Find a cell type';
    filter.setAttribute('aria-label', filter.placeholder);
    key.prepend(filter);
    key.append(empty);
    empty.hidden = true;
    filter.oninput = () => {
      const q = filter.value.trim().toLowerCase();
      for (const b of choices) b.hidden = !d.labels[b.dataset.i].toLowerCase().includes(q);
      empty.hidden = choices.some(b => !b.hidden);
    };
    reset.addEventListener('click', () => {
      filter.value = '';
      filter.oninput();
      key.scrollTop = 0;
    });
  }
  if (focus && d.labels.includes(focus)) {
    const b = choices[d.labels.indexOf(focus)];
    b.click();
    const offset = b.getBoundingClientRect().top - key.getBoundingClientRect().top;
    if (offset > key.clientHeight - b.clientHeight) key.scrollTop += offset - 50;
  } else select();
  if (b129 && saved129 && current !== '' && saved129.get('group129') && saved129.getAll('group129').length === 1) {
    restoring129 = true;
    b129.click();
  }
  async function load() {
    try {
      const r = await fetch('/api/expression76?' + new URLSearchParams({
        id,
        level,
        gene,
        program
      }), {
        signal: controller.signal,
        referrerPolicy: 'no-referrer'
      });
      if (!r.ok) throw Error('Summary unavailable');
      const z = await r.json();
      if (!active()) return;
      if (z.id !== id || z.level !== level || z.title !== d.gene || z.gene !== gene || z.program !== program || z.profiles !== d.n || z.measured !== d.measured || z.rows.length !== d.labels.length || z.rows.some((row, j) => row.index !== j || row.profiles !== d.counts[j] || row.label !== d.labels[j])) throw Error('Summary mismatch');
      response = z;
      canvas.validate77?.(z.rows);
    } catch (err) {
      if (!active()) return;
      failed = true;
    }
    render();
  }
  load();
  return {
    refresh,
    stop() {
      controller.abort();
      window.clearExpression76?.();
    }
  };
}
async function study30() {
  document.body.classList.add('study68');
  const id = Number(par.get('id') || '137'),
    t = cat.studies[id];
  if (!t) throw Error('Unknown atlas project.');
  const r = srow(id),
    tab = par.get('tab') || 'map',
    g = par.get('gene') || '';
  // Keep the original field merge order. Only the network reads are independent.
  const [f,, donor120, clinical120, general120] = await Promise.all([scget(id, 'info'), detail44(r), tab === 'map' ? get('/api/sc30?view=donorinfo&id=' + id).catch(() => ({
    fields: {}
  })) : null, tab === 'map' ? clinicalQuery42(id, 'info') : null, tab === 'map' || tab === 'expression' ? api('general', {
    id
  }) : null]);
  window.population68 = f.fields.lineage.slice().sort((a, b) => b.n - a.n).find(r => r.n >= 5)?.label;
  await clusterLabels65.prepare(id, f.fields.local);
  if (data44[r.idx]) data44[r.idx].counts.push(['Genes', t.measured], ['Project types', t.clusters], ['Atlas types', f.fields.lineage.length], ['Atlas subtypes', f.fields.subtype.length]);
  const tabs = [['networks', 'Regulatory networks'], ['markerplots', 'Marker atlas'], ['overview', 'Overview & QC'], ['map', 'UMAP'], ['clusters', 'Project annotations'], ['figures', 'Study plots'], ['expression', 'Gene expression'], ['signature', 'Gene signatures'], ['markers', 'Markers'], ['composition', 'Composition'], ['groups', 'Sample groups'], ['genes', 'Compare expression'], ['proportions', 'Compare proportions'], ['gsea', 'GSEA'], ['tf', 'Transcription factors'], ['cci', 'Cell communication'], ['pair', 'Gene correlation'], ['programs', 'Programs'], ['trajectory', 'Prespecified trajectories'], ['order', 'Pseudotime'], ['pairs', 'Paired donors'], ['hvg', 'Variable genes'], ['annotation', 'Marker summary'], ['tfscore', 'TF scores'], ['tf_de', 'TF contrasts'], ['enrich', 'DE enrichment'], ['download', 'Download']];
  const sub = par.get('group') || (['map', 'clusters'].includes(tab) ? 'local' : 'lineage'),
    base = {
      id,
      group: sub
    };
  start30(shortid(r.project), xref(r), studyTabs30(tabs, tab, id, sub, g) + '<section id="result"></section>', 'mast30');
  const root = $('#result');
  await window.himo46.links(r, $('.compact68 .links68') || $('.mast30 .wrap'));
  const from81 = par.get('from81');
  if (from81?.startsWith('/analysis?') && from81.length <= 1400) {
    const p81 = new URL(from81, location.origin);
    if (p81.origin === location.origin && p81.pathname === '/analysis' && p81.searchParams.get('tool') === 'tissue') {
      const back81 = el('a', '← Tissue comparison', 'return70 back81');
      back81.href = p81.pathname + p81.search;
      document.querySelector('main h1')?.before(back81);
    }
  }
  const toolbar73 = $('.compact68 .links68') || $('.mast30 .wrap');
  if (toolbar73) toolbar73.insertAdjacentHTML('afterbegin', a30(studyURL(id, {
    tab: 'groups'
  }), 'Sample groups'));
  const indexed73 = dnames(r),
    more73 = $('.compact68 .records44 details:last-of-type dl');
  if (indexed73 && more73) more73.insertAdjacentHTML('beforeend', '<dt>Indexed under</dt><dd>' + e(indexed73) + '</dd>');
  studyLevel67(sub);
  root.addEventListener('change', ev => {
    const el = ev.target;
    if (el.name === 'group' || el.name === 'level') studyLevel67(el.value);
    if (el.name === 'population') studyLevel67(el.value.split(':')[0]);
  });
  if (tab === 'clusters') return window.clusterAnnotations63(root, id);
  if (tab === 'genes' || tab === 'proportions') return compareStudy44(root, id, f, tab);
  if (tab === 'order' || tab === 'trajectory' && !t.fixed44) return orderStudy44(root, id, f);
  if (tab === 'composition') return composition42(root, id, f, tab);
  if (tab === 'networks') {
    await load30('ex31');
    return window.ex31(root, par);
  }
  if (tab === 'markerplots') {
    await load30('mx31');
    return window.mx31.atlas(root, id, f);
  }
  if (['gsea', 'cci', 'tf'].includes(tab)) {
    await load30('extra30');
    return window.extra30(root, par);
  }
  if (['genes', 'proportions', 'trajectory', 'annotation', 'tfscore', 'tf_de', 'enrich', 'pairs', 'groups'].includes(tab)) {
    root.className = 'extra15 extra17';
    if (tab === 'groups') {
      root.innerHTML = '<section id="groups42"></section><h3>Original study strata</h3><div id="strata42"></div>';
      await groupLinks42($('#groups42'), id);
      donorScope208($('#strata42'), id);
      return donors17($('#strata42'), id, tab, par);
    }
    if (tab === 'pairs') return donorPairs208(root, id, tab, par);
    if (tab === 'enrich') return enrich16(root, id, par);
    return study15(root, id, tab === 'tfscore' ? 'tf' : tab, par);
  }
  if (tab === 'figures') return maps30(root, id);
  if (tab === 'signature') {
    await load30('signature30');
    return window.signature30(root, par);
  }
  if (tab === 'overview') return studyOverview30(root, id, f);
  if (tab === 'download') {
    let c = await get('/api/sc30?id=' + id + '&view=info'),
      assets = await api('assets');
    root.innerHTML = '<h2>Study groups</h2><div class="row30">' + b30('/v42/groups/' + id + '.tsv', 'Group counts TSV') + b30(studyURL(id, {
      tab: 'composition'
    }), 'Compare populations') + '</div><h2>Project cell types</h2><div class="row30">' + b30(studyURL(id, {
      tab: 'clusters'
    }), 'Project annotations') + b30('/v60/clusters/' + id + '.tsv', 'Annotations TSV') + b30('/v60/cells/' + id + '.tsv.gz', 'Cell annotation key') + '</div><h2>Processed expression</h2><p>H5AD and Seurat retain the original cluster IDs. Join the cell annotation key by cell ID for grouped labels. Use the annotations TSV for current donor codes.</p><div class="row30">' + [...(c.h5ad_ready ? [b30(dlsc(id, 'h5ad'), 'H5AD · ' + (c.h5ad_bytes / 1e9).toFixed(2) + ' GB', 'primary')] : []), ...(assets.seurat[id] ? [b30(dlsc(id, 'seurat'), 'Seurat ' + assets.formats[id].toUpperCase() + ' · ' + (assets.seurat[id] / 1e6).toFixed(1) + ' MB')] : []), b30(dlsc(id, 'figures'), 'Study plots ZIP'), b30(dlsc(id, 'matrix'), 'Sparse matrix ZIP'), b30(dlsc(id, 'summary'), 'Group means ZIP'), b30(dlsc(id, 'genes'), 'Measured genes TSV'), b30(dlsc(id, 'all_markers'), 'Full marker archive'), b30('/api/browse30/brief?id=' + id + '&format=pdf', 'Study PDF'), b30(dlsc(id, 'cells'), 'Cell annotations TSV'), a30('/documentation#expression', 'Matrix format')].join('') + '</div>' + '<h3 style="margin-top:26px">Expression per cell</h3><form class="bar30"><label class="grow30">Up to eight symbols' + sym30('gene', g || f.genes.slice(0, 2).join(', ')) + '</label><button class="primary">Download TSV</button></form><p>All ' + fmt(t.n) + ' profiles in this study. Unmeasured features are recorded as NA.</p><h3>Marker statistics</h3><div class="row30">' + ['lineage', 'subtype', 'local'].map((l, j) => b30(studyURL(id, {
      tab: 'markers',
      group: l,
      direction: 'all'
    }), ['By cell type', 'By subtype', 'By project type'][j])).join('') + '</div><p>' + ssrc(r) + ' · ' + e(r.project) + '</p>';
    root.querySelector('form').onsubmit = ev => {
      ev.preventDefault();
      location.href = dlsc(id, 'cells', {
        gene: ev.currentTarget.gene.value
      });
    };
    return;
  }
  if (tab === 'pair') return genePair44(root, id, f, g);
  if (tab === 'hvg') {
    let v = await scget(id, 'hvg');
    return pages30(root, v.rows, {
      gene: 'Gene',
      score: 'Dispersion score',
      mean: 'Mean',
      pct: 'Detected (%)',
      n: 'Measured'
    }, {
      gene: x => a30(studyURL(id, {
        gene: x.gene
      }), x.gene)
    }, 'HVG_' + id);
  }
  if (tab === 'markers') return markers30(id, f, root);
  const extfields = ['unit', 'donor', 'sex', 'sample', 'reference'];
  if (tab === 'map') {
    Object.assign(f.fields, donor120.fields);
    await addFields42(id, f, clinical120);
  }
  if (general120) f.fields.general = general120.rows;
  let expr = ['map', 'expression', 'pair'].includes(tab),
    basegroup = ['composition', 'pair', 'programs'].includes(tab);
  root.innerHTML = '<form id="f" class="bar30">' + group30(f.fields, 'group', basegroup) + (tab === 'composition' ? sel('by', 'Split by', opts(['arm', 'tissue', 'disease', 'modality', 'inflammation', 'treatment'])) : '') + (expr ? '<label class="grow30">' + (tab === 'pair' ? 'Two genes' : 'Genes') + sym30('gene', g, 'e.g. S100A8, S100A9') + '</label>' : '') + (tab === 'map' ? sel('display', 'Multiple genes', opts([['separate', 'Separate maps'], ['signature', 'Mean expression']])) : '') + (tab === 'expression' ? sel('kind', 'Plot', opts([['dot', 'Dot plot'], ['heat', 'Heatmap'], ['violin', 'Violin plot']])) : '') + (tab === 'map' || tab === 'programs' ? sel('program', 'Program', opts(f.programs, tab === 'map' ? 'Use annotation or genes' : 'All programs')) : '') + (tab === 'pair' ? sel('index', 'Population', '') : '') + '<button class="primary">Plot</button></form><div id="plot"></div><div id="grid"></div>';
  const form = $('#f'),
    u = form.elements,
    out = $('#plot'),
    grid = $('#grid');
  val30(form);
  if (tab === 'map' && !par.has('group')) u.group.value = 'local';
  if (tab === 'pair' && g.split(/[\s,]+/).length !== 2) u.gene.value = 'S100A8, S100A9';
  if (tab === 'expression' && !g) u.gene.value = f.genes.slice(0, 4).join(', ');
  function setPop() {
    if (tab === 'pair') u.index.innerHTML = options([['0', 'All profiles'], ...f.fields[u.group.value].map((l, j) => [j + 1, clusterLabels65.caption(l.label)])]);
  }
  setPop();
  if (tab === 'pair' && par.has('index')) u.index.value = par.get('index');
  const setMapLayer = tab === 'map' && window.mapLayers58 ? window.mapLayers58(form, f.fields) : null;
  let serial = 0,
    refreshMap73,
    stop76;
  if (tab === 'map') {
    u.gene.addEventListener('input', () => refreshMap73?.());
    window.addEventListener('pagehide', () => window.View71?.clear());
    window.addEventListener('pageshow', event => {
      if (event.persisted) refreshMap73?.();
    });
  }
  // These three public annotation layers belong to this study view only.
  // An explicit Plot always reloads. No gene, program or query result is retained.
  const layers120 = new Map();
  if (tab === 'map') window.addEventListener('pagehide', () => layers120.clear());
  async function annotation120(level, reuse) {
    if (!reuse || !layers120.has(level)) {
      const reading = get(ur('/api/umap73', {
        id,
        level
      })).catch(err => {
        if (layers120.get(level) === reading) layers120.delete(level);
        throw err;
      });
      layers120.set(level, reading);
    }
    const layer = await layers120.get(level);
    // Rare groups extend x and y for the focused display, never the source arrays.
    return {
      ...layer,
      x: layer.x.slice(),
      y: layer.y.slice()
    };
  }
  async function show(reuse120 = false) {
    let v = ++serial,
      h = Object.fromEntries(new FormData(form)),
      gene = h.gene || '';
    const prior = new URLSearchParams(location.search);
    const supported76 = tab === 'map' && ['local', 'lineage', 'subtype'].includes(h.group);
    const priorFocus76 = prior.get('focus') || '';
    const focus73 = supported76 && f.fields[h.group].some(row => row.label === priorFocus76) ? priorFocus76 : '';
    if (tab === 'map' && stop76) {
      stop76();
      stop76 = null;
    }
    if (tab === 'map') {
      refreshMap73 = null;
      resetPath116();
      window.View71?.clear();
      out.querySelector('.link73')?.replaceChildren();
    }
    if (setMapLayer) {
      setMapLayer(h);
      window.population68 = f.fields.lineage.slice().sort((a, b) => b.n - a.n).find(r => r.n >= 5)?.label;
    }
    out.textContent = 'Loading results…';
    grid.innerHTML = '';
    try {
      if (v === 1 && tab === 'map') {
        if (['id', 'group', 'focus', 'program', 'gene'].some(key => prior.getAll(key).length > 1)) throw Error('The link contains multiple selections. Choose one annotation and plot again.');
        if (prior.get('program') && !h.program) throw Error('This program is not available in this project. Choose another program.');
        if (prior.get('group') && prior.get('group') !== h.group) throw Error('The requested annotation is not available in this project.');
        if (priorFocus76 && supported76 && !focus73) throw Error('This cell group is unavailable in the linked annotation. Select a group from the map.');
      }
      history.replaceState(null, '', studyURL(id, {
        tab,
        ...h,
        from81: document.querySelector('.back81')?.getAttribute('href')
      }) + (v === 1 && tab === 'map' && location.hash.startsWith('#group129=') ? location.hash : ''));
      let op = tab === 'expression' && h.kind === 'violin' ? 'violin' : tab;
      if (op === 'map' && gene.split(/[\s,]+/).filter(Boolean).length > 1) {
        const gs = [...new Set(gene.split(/[\s,]+/).filter(Boolean))];
        if (gs.length > 8) throw Error('Select up to eight genes.');
        if (u.display.value === 'separate') {
          out.className = 'split30';
          out.innerHTML = '';
          for (let key of gs) {
            let one = {
              ...h,
              gene: key
            };
            let q = h.group === 'general' ? await api('general', {
              id,
              ...one,
              view: 'map'
            }) : extfields.includes(h.group) ? await get(ur('/api/sc30', {
              id,
              ...one,
              view: 'donormap'
            })) : await scOrClinical42(id, 'map', one);
            if (v !== serial) return;
            let cell = el('div', '', 'chart30');
            out.append(cell);
            map30(cell, q, f.fields[h.group], true);
            scale76(cell, q);
          }
          grid.innerHTML = b30(dlsc(id, 'cells', {
            gene
          }), 'All cells TSV');
          window.clusterComposition58(grid, id, h.group, f.fields.local);
          return;
        }
      }
      const use73 = op === 'map' && !gene.trim() && !h.program && ['local', 'lineage', 'subtype'].includes(h.group);
      let d = use73 ? await annotation120(h.group, reuse120 === true) : h.group === 'general' ? await api('general', {
        id,
        view: op,
        ...h
      }) : op === 'map' && extfields.includes(h.group) ? await get(ur('/api/sc30', {
        id,
        ...h,
        view: 'donormap'
      })) : op === 'pair' ? await api('pair', {
        id,
        level: h.group,
        gene,
        index: h.index
      }) : op === 'composition' ? await api('breakdown', {
        id,
        level: h.group,
        by: h.by
      }) : await scOrClinical42(id, op, h);
      if (v !== serial) return;
      out.innerHTML = '';
      if (op === 'map') {
        out.className = 'chart30';
        map30(out, d, f.fields[h.group]);
        grid.innerHTML = '<div class="bar30">' + b30(dlsc(id, 'cells', {
          gene
        }), gene ? 'Download all measured cells & NA' : 'All annotations & coordinates') + b30(studyURL(id, {
          tab: 'download'
        }), 'Study matrix') + a30('/documentation#expression', 'UMAP and expression methods') + '</div>';
        if (!d.values.length) {
          const title = {
            lineage: 'Atlas cell types',
            subtype: 'Atlas subtypes',
            local: 'Project cell types'
          }[h.group] || u.group.selectedOptions[0].textContent;
          out.querySelector('h3').textContent = title;
          out.querySelector('canvas').setAttribute('aria-label', title + ' UMAP');
          if (!gene.trim() && !h.program) refreshMap73 = cellActions68(out, id, h.group, f.fields, d, focus73);
        }
        window.clusterComposition58(grid, id, h.group, f.fields.local);
        if (d.values.length) scale76(out, d);
        if (supported76 && d.values.length && (!gene.trim() || gene.trim().split(/[\s,]+/).filter(Boolean).length === 1)) {
          const control = expression76(out, form, id, h, d, focus73, () => v === serial && out.isConnected, f.fields);
          refreshMap73 = control.refresh;
          stop76 = control.stop;
        } else if (gene && !d.measured && !d.values.length) out.insertAdjacentHTML('afterbegin', '<p class="error30">This selection was not measured in this study.</p>');
        return;
      }
      if (op === 'programs') {
        let rows = d.rows.filter(t => !h.program || t.name === h.program);
        pages30(grid, rows, {
          label: 'Population',
          name: 'Program',
          mean: 'Mean',
          n: 'Measured',
          genes: 'Genes used',
          total: 'Set size',
          representatives: 'Representative genes'
        }, {
          name: x => a30(studyURL(id, {
            program: x.name,
            group: h.group
          }), x.name)
        }, 'programs_' + id);
        return;
      }
      if (op === 'composition') {
        composition30(out, d.rows);
        pages30(grid, d.rows, {
          stratum: 'Group',
          population: 'Population',
          profiles: 'Profiles',
          total: 'Group total',
          pct: 'Fraction (%)'
        }, {}, 'composition_' + id);
        return;
      }
      if (op === 'pair') {
        out.className = 'split30';
        out.innerHTML = '<div id="density"></div><div id="pstats"></div>';
        pair30($('#density'), d, gene.split(/[,\s]+/));
        $('#density').insertAdjacentHTML('beforeend', '<p>Cell density by log expression. Colour shows log bin count.</p>');
        pages30($('#pstats'), d.rows, {
          population: 'Population',
          measured: 'Paired profiles',
          both: 'Both positive',
          r: 'Pearson r'
        }, {}, 'pair_' + id, 10);
        return;
      }
      if (op === 'violin') violin30(out, d, gene);else matrix30(out, d.rows.map(x => ({
        ...x,
        row: x.label,
        col: x.gene,
        measured: x.n
      })), h.kind, 'mean');
      out.insertAdjacentHTML('beforeend', ' &nbsp; ' + b30(dlsc(id, 'cells', {
        gene
      }), 'All cells TSV') + ' ' + a30('/gene?gene=' + enc(gene), 'Compare across studies'));
      pages30(grid, d.rows, {
        gene: op === 'violin' ? 'Mean signature' : 'Gene',
        label: 'Population',
        n: 'Measured',
        mean: 'Mean',
        pct: 'Detected (%)',
        ...(op === 'violin' ? {
          q25: 'Q1',
          q50: 'Median',
          q75: 'Q3'
        } : {})
      }, {}, 'Expression_' + id);
    } catch (x) {
      if (v !== serial) return;
      if (tab === 'map') {
        refreshMap73 = null;
        window.View71?.clear();
      }
      err30(out, x);
    }
  }
  form.onsubmit = ev => {
    ev.preventDefault();
    show();
  };
  u.group.onchange = () => {
    setPop();
    show(true);
  };
  if (u.program) u.program.onchange = () => {
    if (u.gene) u.gene.value = '';
    show();
  };
  if (u.gene && u.program) u.gene.oninput = () => u.program.value = '';
  for (let k of ['kind', 'by', 'index', 'display']) if (u[k]) u[k].onchange = show;
  await show();
}
async function markers30(id, f, root) {
  root.innerHTML = '<form id="mf" class="bar30">' + group30(f.fields, 'group', true) + sel('index', 'Population', '') + sel('direction', 'Change', opts([['up', 'Higher'], ['down', 'Lower'], ['all', 'Both']])) + sel('sort', 'Order', opts([['score', 'Marker score'], ['q', 'BH q'], ['p', 'P'], ['log2fc', 'log₂ FC'], ['delta', 'Difference'], ['pct', 'Detection'], ['z', 'Z statistic']])) + '<label>Gene or prefix' + sym30('gene', '', 'All markers') + '</label>' + sel('q', 'BH q', opts(['0.05', '0.01', '0.001'], 'All')) + '<button class="primary">Search</button></form><div id="mr"></div>';
  const f1 = $('#mf'),
    u = f1.elements,
    m = $('#mr');
  val30(f1);
  let j = 0;
  function populate() {
    u.index.innerHTML = options(f.fields[u.group.value].map((r, i) => [i, clusterLabels65.name(r.label) + ' (' + fmt(r.n) + ')']));
  }
  populate();
  val30(f1);
  async function run(pg = 0) {
    let k = ++j,
      d = {
        ...Object.fromEntries(new FormData(f1)),
        id,
        view: 'markers'
      };
    m.textContent = 'Reading marker ranks…';
    try {
      let a = await get(ur('/api/sc30', {
        ...d,
        offset: pg * 25,
        limit: 25
      }));
      if (j !== k) return;
      history.replaceState(null, '', studyURL(id, {
        ...d,
        view: '',
        tab: 'markers'
      }));
      let link = dlsc(id, 'markers', d);
      m.innerHTML = '<div class="spread"><strong>' + e(clusterLabels65.caption(a.label)) + ' · ' + fmt(a.total) + ' results from ' + fmt(a.tested) + ' tested genes</strong><div class="row30">' + b30(dlsc(id, 'all_markers'), 'All groups ZIP') + b30(link, 'Filtered TSV') + b30(dlsc(id, 'markers', {
        group: d.group,
        index: d.index,
        direction: 'all'
      }), 'All tested genes', 'primary') + '</div></div><p class="note30">Cell-level Wilcoxon rank-sum · group vs rest · ' + a30(studyURL(id, {
        tab: 'genes',
        group: d.group
      }), 'Compare groups') + '</p>';
      if (!a.total) {
        m.insertAdjacentHTML('beforeend', '<p>' + (a.small_group ? 'Fewer than five profiles on one side. Expression and annotation are available.' : !a.tested ? 'No gene met the measurement threshold on both sides.' : 'No genes match the selected filters.') + '</p>');
        return;
      }
      m.insertAdjacentHTML('beforeend', table30({
        gene: 'Gene',
        log2fc: 'log₂ FC',
        pct: 'In (%)',
        pct_rest: 'Rest (%)',
        mean: 'Mean in',
        other: 'Mean rest',
        n: 'n in',
        n_rest: 'n rest',
        z: 'Z',
        p: 'P',
        q: 'BH q',
        score: 'Score'
      }, a.rows, {
        gene: x => a30(studyURL(id, {
          gene: x.gene,
          group: d.group
        }), x.gene),
        p: x => pval(x.p),
        q: x => pval(x.q),
        log2fc: x => x.multi_feature ? '<span title="Multiple source features">—</span>' : disp(x.log2fc)
      }) + '<div class="bar30">' + pager30(a.total, pg, 25) + a30('/documentation#markers', 'Marker definitions') + '</div>');
      for (let b of all('[data-page]', m)) b.onclick = () => run(+b.dataset.page);
    } catch (err) {
      err30(m, err);
    }
  }
  f1.onsubmit = ev => {
    ev.preventDefault();
    run();
  };
  f1.onchange = ev => {
    if (ev.target === u.group) populate();
    if (ev.target !== u.gene) run();
  };
  await run();
}
async function gene30() {
  const clean = value => {
    const norm = symbolList86(value);
    if (!['within', 'corr'].includes(par.get('view')) || !norm || norm.includes(',')) return norm;
    const items = value.split(/[,;、，；]+/).filter(s => s.trim());
    const repeated = items.length > 1 || value.trim().split(/\s+/).length === 2 && value.trim().split(/\s+/).every(s => symbolList86(s) === norm);
    return repeated ? norm + ',' + norm : norm;
  };
  const initial373 = par.get('gene') || '';
  const g = resolve373(initial373) ? '' : clean(initial373),
    view = par.get('view') || 'dot';
  if (g && g !== par.get('gene')) {
    const u = new URL(location.href);
    u.searchParams.set('gene', g);
    history.replaceState(history.state, '', u.pathname + u.search + u.hash);
    par.set('gene', g);
  }
  const from = (par.get('ids') || '').split(',').filter(Boolean),
    l = Object.keys(cat.lineages).sort();
  // A project set alone does not identify a tissue. Accept only an explicit
  // tag and the complete public selection for that disease and tissue.
  const tag320 = par.get('site320'),
    dx320 = par.get('dx');
  let selected320;
  let included324;
  function coverage324(a, records, count) {
    // Only the complete, validated S320 cohort and a complete expression response.
    if (!included324 || !['dot', 'heat'].includes(view) || records.length !== count) return;
    const panel = $('#projects320'),
      genes = [...new Set(g.split(','))];
    const lineage = ['lineage', 'subtype'].includes(a.level) ? a.lineage : '';
    if (!panel || genes.some(x => !/^[A-Za-z0-9_.-]{1,48}$/.test(x))) return;
    if (['lineage', 'level', 'gene'].some(k => par.getAll(k).length > 1) || par.get('level') && par.get('level') !== a.level || par.get('lineage') && par.get('lineage') !== a.lineage) return;
    const byId = new Map(),
      populations = new Set();
    for (const row of records) {
      const {
        id,
        population,
        profiles,
        gene,
        measured,
        detected,
        mean,
        pct
      } = row;
      if (!included324.has(id) || !genes.includes(gene) || !population || ![profiles, measured, detected].every(Number.isSafeInteger) || profiles <= 0 || detected < 0 || detected > measured || measured > profiles || measured && (!Number.isFinite(mean) || !Number.isFinite(pct))) return;
      if (lineage && (a.level === 'lineage' ? population : cat.subtypes[population]) !== lineage) return;
      if (!byId.has(id)) byId.set(id, new Map());
      const item = byId.get(id);
      if (!item.has(population)) item.set(population, new Map());
      const group = item.get(population);
      if (group.has(gene)) return;
      group.set(gene, row);
      populations.add(population);
    }
    // Missing combinations must be absent annotations, not lost pages or genes.
    for (const id of included324) {
      const project = cat.studies[id],
        item = byId.get(id);
      if (!item) {
        if (!lineage || project.lineage.includes(lineage)) return;
        continue;
      }
      if (lineage && !project.lineage.includes(lineage)) return;
      let total = 0;
      for (const group of item.values()) {
        if (group.size !== genes.length) return;
        const n = group.get(genes[0]).profiles;
        for (const row of group.values()) if (row.profiles !== n) return;
        total += n;
      }
      if (!lineage && total !== project.n) return;
    }
    const button = el('button', 'Expression coverage TSV');
    button.type = 'button';
    button.id = 'coverage324';
    button.title = 'All queried genes and chart populations, including excluded projects';
    const sync = () => {
      button.hidden = clean(f.elements.gene.value) !== g || ['lineage', 'level', 'dx', 'tech', 'has'].some(k => f.elements[k].value !== a[k]);
    };
    function export324() {
      sync();
      if (button.hidden) return;
      const rows = [],
        pops = populations.size ? [...populations] : [lineage && a.level === 'lineage' ? lineage : ''];
      const query = ur('/gene', {
        gene: g,
        dx: dx320,
        ids: from.join(','),
        site320: tag320,
        tech: a.tech,
        has: a.has,
        level: a.level,
        lineage,
        view
      });
      for (const r of selected320) {
        const id = r.sc,
          study = cat.studies[id],
          included = included324.has(id),
          item = byId.get(id);
        const excluded = [];
        if (a.tech && !study.modality.includes(a.tech)) excluded.push('technology');
        if (a.has && !study.lineage.includes(a.has)) excluded.push('project_cell_type');
        const tags = {
          selected_disease: dx[dx320]?.ab || dx320,
          selected_tissue: tag320,
          project_disease_tags: r.codes.map(c => dx[c]?.ab || c).join(' | '),
          project_tissue_tags: study.tissue.join(' | '),
          tag_scope: 'whole_project',
          project_technology_filter: a.tech,
          project_cell_filter: a.has,
          analysis_lineage: lineage,
          project_link: projectURL(r),
          query_link: query
        };
        for (const gene of genes) for (const population of included ? pops : ['']) {
          const t = item?.get(population)?.get(gene);
          const status = !included ? 'tag_match_only' : !t ? 'no_matching_annotation' : !t.measured ? 'gene_unmeasured' : !t.detected ? 'measured_zero_detected' : 'detected';
          rows.push({
            project_id: id,
            project: r.project,
            gene,
            level: a.level,
            population,
            coverage_status: status,
            excluded_by: excluded.join(' | '),
            profiles: t?.profiles,
            measured_profiles: t?.measured,
            detected_profiles: t?.measured ? t.detected : null,
            mean: t?.measured ? t.mean : null,
            detected_pct: t?.measured ? t.pct : null,
            ...tags
          });
        }
      }
      saveRows('Expression_coverage_' + genes[0], rows);
    }
    button.onclick = export324;
    panel.querySelector('summary').after(button);
    f.addEventListener('input', sync);
    sync();
  }
  if (par.has('site320')) {
    const unique = new Set(from);
    selected320 = cat.rows.filter(r => r.sc != null && r.codes.includes(dx320) && cat.studies[r.sc]?.tissue.includes(tag320));
    const expected = selected320.map(r => String(r.sc));
    const valid = tag320 && tag320 !== 'Not reported' && expected.length && unique.size === expected.length && expected.every(k => unique.has(k)) && par.get('ids') === from.join(',') && from.length === unique.size && ['site320', 'dx', 'ids', 'tech', 'has'].every(k => par.getAll(k).length <= 1) && (!par.get('tech') || ['cell', 'nucleus'].includes(par.get('tech'))) && (!par.get('has') || Object.hasOwn(cat.lineages, par.get('has')));
    if (!valid) {
      start30('Gene exploration', '', '<p role="alert" id="unavailable320">This link no longer matches the project selection. ' + a30('/', 'Search again') + '</p>');
      return;
    }
  }
  function display320(f) {
    if (!selected320) return;
    // Match the same "projects containing" and technology filters as b.ids.
    // A cell type to analyse does not remove projects from this initial set.
    const access = view === 'omics' ? '' : f.elements.tech.value;
    const cell = view === 'omics' ? '' : f.elements.has.value;
    const rows = selected320.filter(r => {
      const study = cat.studies[r.sc];
      return (!access || study.modality.includes(access)) && (!cell || study.lineage.includes(cell));
    });
    included324 = new Set(rows.map(r => r.sc));
    const additional = r => [...new Set(cat.studies[r.sc].tissue)].filter(s => s && s !== tag320 && s !== 'Not reported');
    const n = rows.filter(r => additional(r).length).length;
    const d = el('details'),
      title = el('summary');
    d.id = 'projects320';
    d.style.cssText = 'min-width:0;max-width:100%;overflow-wrap:anywhere';
    title.textContent = rows.length + ' selected project' + (rows.length === 1 ? '' : 's') + ' · ' + tag320 + ' tag' + (n ? ' · ' + n + ' with other tissue tags' : '');
    d.append(title);
    if (rows.length) {
      d.append(el('p', 'Tags select whole projects. Profiles from other tissues or diseases may contribute.'));
      const list = el('ul');
      for (const r of rows) {
        const item = el('li');
        item.dataset.study320 = r.sc;
        const link = el('a');
        link.href = projectURL(r);
        link.title = r.project;
        link.textContent = shortid(r.project);
        item.append(link, ' · ' + r.codes.map(c => dx[c]?.ab || c).join(', ') + ' · ' + tag320);
        const more = additional(r);
        if (more.length) {
          const box = el('details');
          const h = el('summary');
          h.textContent = more.length + ' other tissue tag' + (more.length === 1 ? '' : 's');
          box.append(h, more.join(', '));
          item.append(box);
        }
        list.append(item);
      }
      d.append(list);
    }
    const target = el('a', 'View datasets');
    target.dataset.tagged320 = '';
    target.href = ur('/datasets', {
      dx: dx320,
      tissue: tag320,
      access,
      cell
    });
    $('#symbols68 b').replaceWith(d, target);
    f.addEventListener('input', () => {
      // A draft disease or project filter has not been applied yet.
      const pending = f.elements.dx.value !== dx320 || view !== 'omics' && (f.elements.tech.value !== access || f.elements.has.value !== cell);
      d.hidden = target.hidden = pending;
    });
  }
  start30('Gene exploration', '', '<form id="gf" class="filters30"><label class="wide">Gene symbols' + sym30('gene', g, 'Up to 8 genes, separated by commas') + '</label>' + sel('level', 'Annotation', opts([['lineage', 'Cell type'], ['subtype', 'Cell subtype'], ['general', 'Broad compartment'], ['project', 'Entire project']])) + sel('dx', 'Disease', opts(cat.diseases.map(d => [d.disease_id, d.label]), 'All diseases')) + sel('has', 'Projects containing', opts(l, 'All projects')) + sel('lineage', 'Cell type to analyze', opts(l, 'All cell types')) + sel('tech', 'Technology', opts([['cell', 'Includes scRNA'], ['nucleus', 'Includes snRNA']], 'All technologies')) + '<div style="display:flex;align-items:end;gap:8px"><button class="primary" style="width:100%">Search</button>' + b30('/gene', 'Reset') + '</div></form><div class="bar30" id="symbols68"><strong>Examples</strong>' + ['S100A8', 'S100A9', 'CXCL9', 'ICAM1', 'STAT1', 'ISG15', 'MZB1'].map(geneLink).join('') + (from.length ? '<b>' + from.length + ' selected projects</b>' : '') + '</div><div id="gn"></div><div id="out"></div>');
  const f = $('#gf');
  val30(f);
  display320(f);
  const tissueLink81 = el('a', 'Compare expression by tissue', 'b30 tissueLink81');
  $('#symbols68').after(tissueLink81);
  const out = $('#out'),
    symbols = f.elements.gene;
  if (!g && initial373) symbols.value = initial373;
  const cleanList86 = value => {
    const names = clean(value || '').split(',');
    return names.length > 1 && names.length <= 8 && names.every(x => /^[A-Za-z0-9_.-]{1,48}$/.test(x)) ? names : [];
  };
  let refresh86;
  let carry380;
  const list86 = cleanList86(par.get('list86'));
  const saved86 = value => list86.includes(value) ? list86 : [];
  function display86(value) {
    const choice = $('#controls [name=show]')?.value || par.get('focus86');
    return value === g && choice && value.split(',').includes(choice) ? choice : '';
  }
  const fields68 = () => {
    const data = Object.fromEntries(new FormData(f));
    return {
      ...data,
      gene: clean(data.gene),
      ids: from.join(',')
    };
  };
  const tabs = [['dot', 'Dot plot'], ['heat', 'Heatmap'], ['marker', 'Markers'], ['within', 'Within-study correlations'], ['corr', 'Across-study correlations'], ['donor', 'Donor effects'], ['omics', 'Multi-omics'], ['survival', 'Clinical outcomes']];
  const single = ['marker', 'donor', 'omics'].includes(view),
    pair = ['corr', 'within'].includes(view);
  if (single || pair) symbols.placeholder = single ? 'One gene symbol' : 'One gene or a pair';
  for (const key of ['tech', 'has', 'level', 'lineage']) {
    const field = f.elements[key];
    if (view === 'omics' || view === 'donor' && ['level', 'lineage'].includes(key) || pair && key === 'level') field.parentElement.hidden = true;
  }
  function donorTarget84(data, target) {
    const state = new URLSearchParams(location.search),
      next = {
        ...data,
        view: target
      };
    if (selected320 && next.dx === dx320 && next.ids === from.join(',')) next.site320 = tag320;
    const origin85 = Donor70.origin70();
    if (origin85?.startsWith('/gene?') && view === 'donor' && target === 'donor') next.from70 = origin85;
    if (origin85?.startsWith('/program-compare?')) next.from70 = origin85;
    // Carry the donor comparison as a return address. Expression charts do
    // not apply clinical filters or submit them to the expression API.
    for (const k of ['category', 'scope70', 'site70', 'pair70', 'cell84', 'reverse71', 'exclude87']) if (state.has(k)) next[k] = state.get(k);
    if (view === 'donor') {
      if (target !== 'donor') {
        const cell = state.get('cell84');
        next.lineage = state.get('scope70') === 'class' && Object.hasOwn(cat.lineages, cell) ? cell : '';
      }
    } else if (!f.elements.lineage.parentElement.hidden) {
      if (next.lineage) {
        next.cell84 = next.lineage;
        next.scope70 = 'class';
      } else if (state.get('lineage') && state.get('scope70') === 'class') {
        delete next.cell84;
        delete next.scope70;
      }
    }
    if (target === 'donor') delete next.lineage;
    const one = ['donor', 'marker', 'omics'].includes(target);
    const saved = saved86(next.gene),
      show = display86(next.gene);
    if (one) {
      if (show && cleanList86(next.gene).length) {
        next.list86 = next.gene;
        next.gene = show;
      } else if (saved.length) next.list86 = saved.join(',');
    } else if (['dot', 'heat'].includes(target)) {
      if (saved.length) {
        next.focus86 = next.gene;
        next.gene = saved.join(',');
      } else if (show && cleanList86(next.gene).length) next.focus86 = show;
      if (next.gene === g) carry380?.(next);
    }
    if (target === 'within' && view === 'within' && par.get('group181') && next.dx && next.gene?.split(',').length === 2) {
      next.group181 = par.get('group181');
      next.study = 'all';
    }
    if (target === 'within' && view === 'within' && par.get('tissue177') && next.gene?.split(',').length === 2) {
      next.tissue177 = par.get('tissue177');
      next.study = 'all';
    }
    return ur('/gene', next);
  }
  const picker373 = el('div', '', 'bar30');
  picker373.id = 'alias373';
  picker373.setAttribute('aria-live', 'polite');
  f.after(picker373);
  let cancel395;
  function coverage395(panel, term, genes, selected) {
    const field = f.elements.lineage;
    if (!field.value || !selected.length || new Set(selected).size !== selected.length) return;
    const ticket = cancel395 = new AbortController();
    const lineage = field.value;
    const live = () => panel.isConnected && !ticket.signal.aborted && !field.parentElement.hidden && field.value === lineage;
    const timer = setTimeout(async () => {
      if (!live()) return;
      const query = new URLSearchParams({
        term,
        lineage,
        ids: selected.join(',')
      });
      let data;
      try {
        const response = await fetch('/api/browse30/cellcover395?' + query, {
          signal: ticket.signal
        });
        if (!response.ok) return;
        data = await response.json();
      } catch {
        return;
      }
      if (!live() || data.lineage !== lineage || data.rows.length !== genes.length || data.rows.some((r, i) => r.gene !== genes[i]) || data.ids.length !== selected.length || !data.ids.every(id => selected.includes(id))) return;
      const rows = Array.from(panel.children).slice(1);
      if (rows.length !== genes.length) return;
      const n = v => v.toLocaleString('en-US');
      const ratio = (a, b, c) => n(a) + ' / ' + n(b) + ' (' + String(+c.toPrecision(4)) + '%)';
      const joint = data.shared_measured;
      const restricted = data.rows.some(r => r.measured !== joint);
      const info = el('div', lineage + ' · ' + (data.profiles ? n(data.profiles) + ' profiles · detected / measured' : 'No profiles in the selected projects'));
      info.dataset.coverage395 = '';
      info.style.cssText = 'font-weight:600;color:#153d62;margin-top:.3rem';
      panel.firstChild.after(info);
      if (!data.profiles) return;
      for (const [i, r] of data.rows.entries()) {
        const cell = el('div', r.measured ? ratio(r.detected, r.measured, r.pct) : 'Not measured in ' + lineage);
        cell.dataset.cover395 = r.gene;
        cell.style.cssText = 'flex-basis:100%;text-align:right;font-variant-numeric:tabular-nums';
        if (joint && restricted) {
          const sub = el('span', 'Shared set · ' + ratio(r.shared_detected, joint, r.shared_pct));
          sub.style.cssText = 'display:inline-block;margin-left:.95rem;color:#144e71';
          cell.append(sub);
        }
        rows[i].append(cell);
      }
      if (!joint) panel.append(el('div', 'No profiles measured for all candidates.'));else if (restricted) panel.append(el('div', 'Shared set · profiles with all candidates measured. Detection is counted separately for each gene.'));
    }, 110);
    ticket.signal.addEventListener('abort', () => clearTimeout(timer), {
      once: true
    });
  }
  function pickShared390({
    parts,
    j,
    group
  }) {
    const match = f.elements.dx.value,
      tech = f.elements.tech.value,
      has = f.elements.has.value;
    const ids = match ? shared390.dx[match] || [] : all390;
    const subset = new Set(from.map(Number));
    const studies = new Map(cat.studies.map(s => [Number(s.id), s]));
    const selected = ids.filter(id => (!from.length || subset.has(id)) && (!tech || studies.get(id)?.modality.includes(tech)) && (!has || studies.get(id)?.lineage.includes(has)));
    const panel = el('div');
    panel.dataset.shared390 = '';
    panel.style.cssText = 'width:100%;max-width:48rem;min-width:0;line-height:1.4;overflow-wrap:anywhere';
    panel.append(el('strong', parts[j] + ' · Choose a gene'));
    picker373.append(panel);
    for (const gene of group.genes) {
      const [name, id] = shared390.labels[gene],
        state = status390(gene, selected);
      const row = el('div');
      row.style.cssText = 'display:flex;align-items:center;flex-wrap:wrap;gap:.35rem .85rem;padding:.4rem 0;border-bottom:1px solid #d4e4ed';
      const pick = el('button', gene, 'b30');
      pick.type = 'button';
      pick.disabled = !state.measured;
      const detail = el('a', name + ' ↗');
      detail.href = 'https://www.ncbi.nlm.nih.gov/gene/' + id;
      detail.title = 'NCBI Gene ' + id;
      detail.target = '_blank';
      detail.rel = 'noopener noreferrer';
      const note = el('span', state.text);
      note.style.marginLeft = 'auto';
      pick.onclick = () => {
        const genes = parts.slice();
        genes[j] = gene;
        symbols.value = genes.join(', ');
        symbols.dispatchEvent(new Event('input', {
          bubbles: true
        }));
        if (resolve373(symbols.value)) {
          picker373.querySelector('button:enabled')?.focus();
          return;
        }
        f.requestSubmit();
      };
      row.append(pick, detail, note);
      panel.append(row);
    }
    coverage395(panel, parts[j], group.genes, selected);
    return true;
  }
  function show373() {
    const input = symbols.value;
    const request = resolve373(input);
    cancel395?.abort();
    picker373.replaceChildren();
    if (!request) {
      const key = key373(input);
      const hits = Object.hasOwn(exact71, key) && exact71[key];
      const alias = hits?.length === 1 && Array.isArray(hits[0]) && hits[0][0];
      picker373.hidden = !alias;
      picker373.style.display = alias ? '' : 'none';
      if (alias) picker373.append(el('strong', input.trim() + ' → ' + alias));
      return false;
    }
    picker373.hidden = false;
    picker373.style.display = '';
    const {
      parts,
      j,
      group
    } = request;
    if (group.conflict390) return pickShared390(request);
    const title = group.kind === 'alias' ? parts[j] : group.title;
    picker373.append(el('strong', title + ' · Choose a transcript'));
    const pick = (label, term) => {
      const button = el('button', label, 'b30');
      button.type = 'button';
      button.onclick = () => {
        const values = parts.slice();
        values[j] = term;
        symbols.value = values.join(', ');
        symbols.dispatchEvent(new Event('input', {
          bubbles: true
        }));
        if (resolve373(symbols.value)) {
          picker373.querySelector('button:enabled')?.focus();
          return;
        }
        f.requestSubmit();
      };
      picker373.append(button);
    };
    for (const gene of group.genes) pick(gene, gene);
    if (group.kind === 'subunits' && !single && parts.length < (pair ? 2 : 8)) pick('Both transcripts', group.genes.join(','));
    if (group.other) pick(group.other + ' · Shared alias', group.other);
    return true;
  }
  let restored328 = false;
  function update68() {
    const current = fields68();
    if (restored328) current.gene = g;
    if (show373() && !restored328) current.gene = '';
    if (!['corr', 'within', 'donor', 'omics', 'marker'].includes(view)) {
      const hide = ['general', 'project'].includes(current.level);
      f.elements.lineage.parentElement.hidden = hide;
      if (hide) current.lineage = '';
    }
    refresh86?.();
    const first81 = display86(current.gene) || current.gene.split(',')[0];
    const state84 = new URLSearchParams(location.search);
    const tissue84 = (state84.get('site70') || '').replaceAll('_', ' ');
    const matching84 = view === 'donor' && ['Skin', 'Gut', 'Colon', 'Rectum', 'Ileum', 'Blood', 'PBMC', 'Lung', 'Airway', 'Gingiva', 'Periodontium', 'Oral mucosa', 'Synovium', 'Synovial fluid', 'Brain', 'Kidney', 'Liver'].includes(tissue84);
    const cell84 = view === 'donor' ? state84.get('cell84') : '';
    const pop81 = cell84 && [cat.lineages, cat.subtypes].some(labels => Object.hasOwn(labels, cell84)) ? cell84 : f.elements.lineage.parentElement.hidden ? '' : current.lineage;
    const origin85 = Donor70.origin70();
    tissueLink81.href = ur('/analysis', {
      tool: 'tissue',
      from70: origin85?.startsWith('/program-compare?') ? origin85 : '',
      gene: first81,
      sites: matching84 ? tissue84 : 'Skin,Gut',
      population: pop81,
      level: pop81 && Object.hasOwn(cat.subtypes, pop81) ? 'subtype' : 'lineage',
      filter: 'all'
    });
    tissueLink81.textContent = first81 ? 'Compare ' + first81 + ' by tissue across the atlas' : 'Compare expression by tissue';
    for (const a of all('#symbols68 > a:not([data-tagged320])')) a.href = donorTarget84({
      ...current,
      gene: a.textContent
    }, view);
    $('#gn').innerHTML = nav30(tabs.map(([k, l]) => [k, l, k === 'survival' ? ur('/survival', {
      gene: first81
    }) : donorTarget84(current, k)]), view);
  }
  f.oninput = update68;
  update68();
  f.onsubmit = ev => {
    ev.preventDefault();
    const d = fields68();
    if (show373()) {
      picker373.querySelector('button:enabled')?.focus();
      return;
    }
    if (!d.gene) {
      symbols.focus();
      return;
    }
    if (['general', 'project'].includes(d.level) && !pair) d.lineage = '';
    const target84 = donorTarget84(d, view);
    if (view === 'donor') Donor70.carry84?.(target84);
    location.href = target84;
  };
  if (!g) return;
  if (single) {
    const choices = cleanList86(g).length ? cleanList86(g) : saved86(g);
    if (choices.length) {
      const nav = el('div', '', 'bar30');
      nav.id = 'list86';
      nav.setAttribute('role', 'group');
      nav.setAttribute('aria-label', 'Gene selection');
      nav.append(el('strong', choices.includes(g) ? 'Gene' : 'Choose a gene'));
      for (const gene of choices) {
        const a = document.createElement('a');
        const u = new URL(donorTarget84({
          ...fields68(),
          gene
        }, view), location.origin);
        u.searchParams.set('list86', choices.join(','));
        a.href = u.pathname + u.search;
        a.textContent = gene;
        if (gene === g) {
          a.removeAttribute('href');
          a.setAttribute('aria-current', 'true');
          a.style.fontWeight = 'bold';
        }
        nav.append(a);
      }
      $('#out').before(nav);
      refresh86 = () => {
        for (const a of nav.querySelectorAll('a[href]')) {
          const u = new URL(donorTarget84({
            ...fields68(),
            gene: a.textContent
          }, view), location.origin);
          u.searchParams.set('list86', choices.join(','));
          a.href = u.pathname + u.search;
        }
      };
      nav.onclick = ev => {
        const link = ev.target.closest('a[href]');
        if (link && view === 'donor' && !ev.ctrlKey && !ev.metaKey && !ev.shiftKey) Donor70.carry84?.(link.href);
      };
      if (!choices.includes(g)) return;
    }
  }
  const a = {
    ...Object.fromEntries(new FormData(f)),
    ids: from.join(',')
  };
  out.innerHTML = '<p>Reading indexed measurements…</p>';
  try {
    let gs = g.trim().split(/[,\s]+/).map(v => v.toUpperCase());
    if (view === 'marker') return await geneRanks30(out, a);
    if (view === 'within') return await within30(out, a, gs);
    if (view === 'donor' || view === 'omics') {
      if (gs.length > 1) throw Error('Choose one gene for this analysis.');
      if (view === 'donor') {
        const allowed = new Set(cat.studies.filter(t => (!from.length || from.includes(String(t.id))) && (!a.tech || t.modality.includes(a.tech)) && (!a.has || t.lineage.includes(a.has))).map(t => Number(t.id)));
        return await Donor70.genePage(out, g.trim().toUpperCase(), a.dx, allowed, update68);
      }
      const [data, units137] = await Promise.all([api15('gene', {
        q: g
      }), import('/v30/units137.js')]);
      const diseaseNames = new Map(cat.diseases.map(d => [d.disease_id, d.label]));
      const codes = t => [...new Set(String(t.disease || '').split('|').map(x => x.trim()).filter(Boolean))];
      const scope = new Set();
      if (from.length) {
        const ids = new Set(from);
        for (const study of cat.studies) if (ids.has(String(study.id))) {
          const entry = cat.byId[study.idx];
          if (entry && entry.sc === study.id && entry.project) scope.add(entry.project);
        }
      }
      const singles = [],
        mixed = [];
      const selected = par.get('dx') || '';
      for (const r of data.rows) {
        if (from.length && !scope.has(r.project)) continue;
        const list = codes(r);
        if (selected && !list.includes(selected)) continue;
        const row = {
          ...r,
          ...units137.measure(r.key),
          diagnosis: list.map(k => diseaseNames.get(k) || k).join(' / ') || 'Unspecified'
        };
        if (selected && list.length > 1) mixed.push(row);else singles.push(row);
      }
      out.innerHTML = '<h2>' + e(g) + '</h2>';
      if (from.length) {
        const remove = new URL(location.href);
        remove.searchParams.delete('ids');
        remove.searchParams.delete('site320');
        const bar = el('div', '', 'bar30');
        bar.append(el('strong', 'Same study accession'), el('span', scope.size + ' selected'));
        const link = el('a', 'Search all projects', 'b30');
        link.href = remove.pathname + remove.search;
        bar.append(link);
        out.append(bar);
      }
      const owned = {
        "BAG3": ["02.02"],
        "CD14": ["02.02"],
        "CD2": ["02.02"],
        "CD36": ["02.02"],
        "CD3D": ["02.02"],
        "CD3E": ["02.02"],
        "CHI3L1": ["02.02"],
        "GZMA": ["02.02"],
        "GZMH": ["02.02"],
        "GZMK": ["02.02"],
        "HSPB1": ["06.01"],
        "IDO1": ["02.02"],
        "IFIT1": ["02.02"],
        "IL1R2": ["02.02"],
        "JUNB": ["02.02"],
        "LGALS3BP": ["02.02"],
        "LYZ": ["06.01", "02.02"],
        "MKI67": ["02.02"],
        "OAS1": ["02.02"],
        "OAS3": ["02.02"],
        "S100A8": ["06.01", "02.02"],
        "S100A9": ["06.01", "02.02"],
        "THBS1": ["06.01"],
        "TOP2A": ["02.02"],
        "VCAN": ["06.01"]
      }[g];
      if (!from.length && Array.isArray(owned) && (!selected || owned.includes(selected))) {
        const panel = document.createElement('details');
        panel.id = 'paired135';
        const title = document.createElement('summary');
        const sites = owned.filter(k => !selected || selected === k).map(k => k === '02.02' ? 'UC colon' : 'Psoriatic skin');
        title.textContent = 'Spatial RNA and tissue protein · ' + sites.join(' / ');
        title.style.cssText = 'font-size:1rem;color:#114c7b;cursor:pointer;font-weight:bold';
        panel.style.cssText = 'border-block:1px solid #b6cde4;margin:12px 0;padding:12px 2px';
        const slot = document.createElement('div');
        panel.append(title, slot);
        out.append(panel);
        let done = false;
        panel.ontoggle = async () => {
          if (done || !panel.open) return;
          done = true;
          slot.textContent = 'Loading…';
          try {
            const mod = await import('/v30/evidence135.js');
            if (slot.isConnected) mod.render(slot, g, selected, saveRows, dl);
          } catch (err) {
            done = false;
            slot.textContent = 'Close and reopen to retry.';
          }
        };
      }
      const render135 = (id, root, rows) => {
        const dest = el('div', '');
        dest.id = id;
        root.append(dest);
        const stateKey = 'filter135_' + id,
          key = 'measure136_' + id;
        const bar = document.createElement('div');
        bar.className = 'bar30';
        bar.dataset.facets136 = id;
        bar.style.scrollMarginTop = '95px';
        dest.addEventListener('click', ev => {
          const link = ev.target.closest('a[href$="#gene135"]');
          if (link) history.replaceState({
            ...history.state,
            return137: id
          }, '');
        });
        bar.style.cssText = 'align-items:end;gap:9px;flex-wrap:wrap;margin:10px 0';
        const normalize = v => String(v || '').replaceAll('_', ' ').replace(/ +/g, ' ').trim().toLowerCase() || 'unspecified';
        const format = (r, k) => {
          const code = normalize(r[k]);
          if (k === 'assay') return {
            array: 'Microarray',
            microarray: 'Microarray',
            'bulk rna': 'Bulk RNA',
            'spatial rna': 'Spatial RNA',
            'dna methylation': 'DNA methylation'
          }[code] || r[k] || 'Unspecified';
          if (k === 'site') return code;
          return r[k] || 'Unspecified';
        };
        const dimensions = [['assay', 'Assay'], ['site', 'Tissue or context'], ['column', 'Measure']];
        const controls = new Map();
        const counts = document.createElement('span');
        counts.setAttribute('role', 'status');
        const allTerms = new Map();
        for (const [field, title] of dimensions) {
          const names = new Map();
          for (const r of rows) {
            const val = format(r, field);
            if (!names.has(val)) names.set(val, field === 'site' ? (r.site || 'Unspecified').replaceAll('_', ' ') : val);
          }
          if (names.size < 2) continue;
          const label = document.createElement('label');
          label.textContent = title;
          label.style.cssText = 'display:grid;min-width:0;max-width:100%;gap:3px;flex:1 1 170px';
          const sel = document.createElement('select');
          sel.setAttribute('aria-label', title);
          sel.dataset.field136 = field;
          sel.style.cssText = 'min-width:0;width:100%';
          sel.add(new Option('All', ''));
          for (const [value, caption] of [...names].sort((a, b) => a[1].localeCompare(b[1]))) {
            sel.add(new Option(caption, value));
          }
          const old = history.state?.[key]?.[field];
          if (names.has(old)) sel.value = old;
          allTerms.set(field, names);
          controls.set(field, sel);
          label.append(sel);
          bar.append(label);
          sel.onchange = () => {
            forgetLink();
            remember();
            draw();
          };
        }
        // Serialize only known table options. Never copy a free-text search or unrelated URL fields.
        const open = document.createElement('a');
        open.textContent = 'Link to selection ↗';
        open.target = '_blank';
        open.dataset.selection138 = id;
        open.rel = 'noopener noreferrer';
        open.style.marginLeft = '14px';
        open.hidden = true;
        const saved = new URLSearchParams(location.hash.slice(1));
        const savedHere = saved.get('table138') === id;
        const canonical = (value, source) => {
          const v = value.trim().toLowerCase();
          return v && source.some(r => r.project.toLowerCase() === v || r.project.split('/').at(-1).toLowerCase() === v);
        };
        if (savedHere) {
          const raw = saved.get('study') || '';
          const invalid = location.hash.length > 1200 || [...saved].some(([k, v]) => saved.getAll(k).length !== 1 || !v || !(k === 'table138' || k === 'study' && canonical(v, rows) || allTerms.get(k)?.has(v)));
          if (invalid) {
            if (id !== 'dtab') root.open = true;
            dest.textContent = 'Selection unavailable for this gene and disease. ';
            const retry = document.createElement('a');
            retry.href = location.pathname + location.search;
            retry.textContent = 'Reset selection';
            retry.onclick = ev => {
              ev.preventDefault();
              history.replaceState(null, '', retry.href);
              location.reload();
            };
            dest.append(retry);
            return;
          }
          for (const [field, sel] of controls) sel.value = saved.get(field) || '';
          history.replaceState({
            ...history.state,
            [stateKey]: raw,
            [key]: Object.fromEntries([...controls].map(([k, el]) => [k, el.value]))
          }, '');
          if (id !== 'dtab') root.open = true;
        }
        const updateLink = (term, shown) => {
          open.hidden = true;
          open.removeAttribute('href');
          if (!shown.length || term && !canonical(term, shown)) return;
          const values = new URLSearchParams({
            table138: id
          });
          for (const [field, sel] of controls) if (sel.value) values.set(field, sel.value);
          if (term) values.set('study', term.trim().toUpperCase());
          if (values.size === 1) return;
          const url = new URL('/gene', location.origin);
          url.searchParams.set('gene', g);
          url.searchParams.set('view', 'omics');
          if (selected) url.searchParams.set('dx', selected);
          if (from.length) {
            if (!from.every(n => /^\d{1,3}$/.test(n))) return;
            url.searchParams.set('ids', from.join(','));
            if (selected320) url.searchParams.set('site320', tag320);
          }
          url.hash = values.toString();
          if (url.hash.length > 1200) return;
          open.href = url.pathname + url.search + url.hash;
          open.hidden = false;
        };
        const forgetLink = () => {
          if (savedHere && location.hash.startsWith('#table138=')) history.replaceState(history.state, '', location.pathname + location.search);
        };
        const clear = document.createElement('button');
        clear.type = 'button';
        clear.textContent = 'Clear filters';
        clear.onclick = () => {
          forgetLink();
          for (const sel of controls.values()) sel.value = '';
          history.replaceState({
            ...history.state,
            [stateKey]: ''
          }, '');
          remember();
          draw();
        };
        const remember = () => history.replaceState({
          ...history.state,
          [key]: Object.fromEntries([...controls].map(([field, el]) => [field, el.value]))
        }, '');
        if (controls.size) {
          clear.style.marginRight = '48px';
          bar.append(clear);
          dest.before(bar, counts, open);
        }
        function draw() {
          const selectedTerms = [...controls].filter(([, el]) => el.value);
          const fits = (r, skip) => selectedTerms.every(([k, el]) => k === skip || format(r, k) === el.value);
          for (const [field, sel] of controls) {
            const freq = new Map();
            let n = 0;
            for (const r of rows) if (fits(r, field)) {
              const v = format(r, field);
              freq.set(v, (freq.get(v) || 0) + 1);
              n++;
            }
            sel.options[0].text = 'All (' + n + ')';
            for (let i = 1; i < sel.options.length; i++) {
              const opt = sel.options[i],
                m = freq.get(opt.value) || 0;
              opt.disabled = !m && opt.value !== sel.value;
              opt.text = allTerms.get(field).get(opt.value) + ' (' + m + ')';
            }
          }
          const subset = rows.filter(r => fits(r));
          const suffix = selectedTerms.map(([k, el]) => k + '-' + el.value.replace(/[^a-zA-Z0-9.-]+/g, '-').slice(0, 42)).join('_');
          const filename = ['omics', g, selected, from.length ? 'selected' : '', id === 'dtab' ? '' : 'combined', suffix].filter(Boolean).join('_');
          pages30(dest, subset, {
            project: 'Project',
            diagnosis: 'Disease',
            name: 'Analysis',
            assay: 'Assay',
            site: 'Tissue',
            column: 'Measure',
            value: 'Median',
            n: 'Matched rows'
          }, {
            project: t => a30(tableURL(t.key, g) + '#gene135', shortid(t.project)),
            column: t => units137.display(t, e)
          }, filename);
          const input = dest.querySelector('input[type="search"]');
          if (!input) {
            counts.textContent = '';
            open.hidden = true;
            open.removeAttribute('href');
            return;
          }
          const term = history.state?.[stateKey];
          if (typeof term === 'string' && term.length <= 500 && term) {
            input.value = term;
            input.dispatchEvent(new Event('input'));
          }
          if ((term || selectedTerms.length) && id !== 'dtab') root.open = true;
          const sync = () => {
            clear.disabled = !selectedTerms.length && !input.value;
            const text = input.value.trim().toLowerCase();
            const shown = !text ? subset : subset.filter(r => Object.values(r).some(v => String(v ?? '').toLowerCase().includes(text)));
            updateLink(text, shown);
            const download = dest.querySelector('.bar30 > button');
            if (download) download.disabled = shown.length === 0;
            const n = new Set(shown.map(r => r.project)).size;
            counts.textContent = n + ' study accession' + (n === 1 ? '' : 's');
          };
          sync();
          input.addEventListener('input', () => {
            forgetLink();
            history.replaceState({
              ...history.state,
              [stateKey]: input.value.slice(0, 500)
            }, '');
            sync();
          });
        }
        draw();
        if (savedHere || history.state?.return137 === id && performance.getEntriesByType('navigation')[0]?.type === 'back_forward') {
          if (id !== 'dtab') root.open = true;
          const focus = bar.isConnected ? bar : dest;
          focus.style.scrollMarginTop = '96px';
          requestAnimationFrame(() => requestAnimationFrame(() => focus.scrollIntoView({
            block: 'start',
            behavior: 'instant'
          })));
        }
      };
      const requested138 = new URLSearchParams(location.hash.slice(1)).get('table138');
      if (requested138 !== null && requested138 !== 'dtab' && (requested138 !== 'mixedtab135' || !mixed.length)) {
        out.insertAdjacentHTML('beforeend', '<p>Selection unavailable for this gene and disease. ' + a30(location.pathname + location.search, 'Reset selection') + '</p>');
        return;
      }
      render135('dtab', out, singles);
      if (mixed.length) {
        const box = document.createElement('details');
        box.id = 'mixed135';
        const title = document.createElement('summary');
        title.textContent = 'Multiple diagnoses · ' + mixed.length + ' records including ' + (diseaseNames.get(selected) || selected);
        title.style.cssText = 'padding:12px 0;cursor:pointer;font-weight:bold';
        box.append(title);
        out.append(box);
        render135('mixedtab135', box, mixed);
      }
      return;
    }
    if (view === 'corr') {
      if (gs.length === 2 && gs[0] === gs[1]) throw Error('Choose two different genes.');
      if (gs.length > 2) throw Error('Choose a seed gene or enter a pair.');
      for (const k of ['lineage', 'dx', 'tech', 'has']) if (par.get(k) && !a[k]) throw Error('This link contains an unavailable ' + {
        lineage: 'cell type',
        dx: 'disease',
        tech: 'technology',
        has: 'project filter'
      }[k] + '. Choose a replacement and search again.');
      const controls = () => new URLSearchParams(new FormData(f)).toString(),
        initial = controls();
      const r = await api('corr', a);
      const [x, y] = gs,
        cell = a.lineage || 'All cell types',
        condition = a.dx ? dx[a.dx]?.label || a.dx : 'All diseases';
      const chosen = new Set(from.map(Number));
      const scope = cat.studies.filter(t => (!chosen.size || chosen.has(t.id)) && (!a.dx || srow(t.id).codes.includes(a.dx)) && (!a.tech || t.modality.includes(a.tech)) && (!a.has || t.lineage.includes(a.has)));
      const title = gs.join(' and ') + ' · ' + cell;
      const filters = [condition, a.tech && 'Includes ' + (a.tech === 'cell' ? 'scRNA' : 'snRNA'), a.has && 'Contains ' + a.has].filter(Boolean).join(' · ');
      const name = ('HiMOHub_' + gs.join('_') + '_' + cell + '_' + (a.dx || 'all')).replace(/[^A-Za-z0-9_.-]+/g, '_');
      const meta = {
        seed: x,
        cell_type: cell,
        disease_filter: condition,
        technology: a.tech,
        contains: a.has,
        filtered_projects: scope.length,
        query: url30({})
      };
      document.title = title + ' · ' + condition + ' | HiMOHub';
      out.style.overflowWrap = 'anywhere';
      out.style.scrollMarginTop = f.style.scrollMarginTop = '82px';
      const scopeText = chosen.size && scope.length !== chosen.size ? ' · ' + scope.length + ' of ' + chosen.size + ' selected projects match' : '';
      out.innerHTML = '<h2 style="margin:.5em 0 .1em">' + e(title) + '</h2>' + '<div id="scope166" class="bar30"><span>' + e(filters + scopeText) + '</span>' + (chosen.size ? a30(url30({
        ids: ''
      }), 'Show all matching projects') : '') + '<button id="edit166" type="button" class="end30">Edit filters</button></div>' + '<p id="summary166" role="status"></p><div id="points"></div><div id="peers"></div>';
      const summary = $('#summary166'),
        points = $('#points'),
        peers = $('#peers');
      $('#edit166').onclick = () => {
        f.scrollIntoView();
        symbols.focus({
          preventScroll: true
        });
      };
      const prompt = el('p', '<button type="submit" form="gf">Update correlations</button>');
      prompt.hidden = true;
      out.before(prompt);
      const sync = () => {
        out.hidden = controls() !== initial;
        prompt.hidden = !out.hidden;
      };
      f.addEventListener('input', sync);
      window.addEventListener('pageshow', () => requestAnimationFrame(sync));
      points.style.scrollMarginTop = peers.style.scrollMarginTop = '82px';
      const context = 'Disease and tissue tags select whole projects. Means use measured profiles across all study groups' + (a.lineage ? ' within the selected cell type' : '') + '.';
      if (!y) {
        summary.textContent = !scope.length ? 'No projects match these filters.' : r.projects + ' of ' + scope.length + ' projects have a mean for ' + x + '. ' + (r.projects < 5 ? 'Pearson r needs at least 5 projects.' : r.rows.length ? 'Up to 200 partners ranked by absolute Pearson r.' : 'No variable pair meets the coverage threshold.');
        if (r.projects >= 5) summary.append(el('span', ' Each pair requires at least 5 projects and 60% of the seed projects.'));
        if (r.rows.length) pages30(peers, r.rows, {
          gene: 'Partner',
          r: 'Pearson r',
          projects: 'Paired projects'
        }, {
          r: t => String(t.r),
          gene: t => a30(url30({
            gene: x + ',' + t.gene
          }), t.gene)
        }, name);
      } else {
        const n = r.points.length,
          estimate = r.rows[0]?.r,
          valid = Number.isFinite(estimate);
        const explanation = n < 5 ? 'At least 5 paired projects are required.' : 'Project means vary too little for one or both genes.';
        const label = valid ? 'Pearson r = ' + estimate : 'Pearson r not estimated';
        summary.innerHTML = '<strong>' + e(label) + '</strong> · ' + (scope.length ? n + ' of ' + scope.length + ' projects have both means.' + (valid ? '' : ' ' + explanation) : 'No projects match these filters.');
        const paired = new Set(r.points.map(t => t.id));
        const omitted = scope.filter(t => !paired.has(t.id));
        const pairUrl = id => studyURL(id, {
          tab: 'pair',
          group: 'lineage',
          index: a.lineage ? cat.studies[id].lineage.indexOf(a.lineage) + 1 : 0,
          gene: gs.join(',')
        });
        const details = {
          gene: y,
          r: valid ? estimate : null,
          projects: n,
          ...meta,
          paired_ids: r.points.map(t => t.id).join(','),
          status: valid ? 'estimated' : scope.length ? explanation : 'No projects match these filters.'
        };
        const area = el('div');
        area.style.cssText = 'display:grid;grid-template-columns:repeat(auto-fit,minmax(min(100%,425px),1fr));gap:8px 22px;align-items:start';
        points.before(area);
        area.append(points, peers);
        const actions = el('div', '', 'bar30');
        area.before(actions);
        const button = el('button', 'Correlation TSV');
        actions.append(button);
        button.onclick = () => saveRows(name + '_correlation', [details]);
        if (scope.length) actions.append(el('span', b30(url30({
          view: 'within',
          study: 'all'
        }), 'Check within projects')));
        actions.append(el('span', 'Each mean requires ≥10 measured profiles.'));
        if (n) {
          const data = r.points.map(p => ({
            id: p.id,
            project: srow(p.id).project,
            x: p.x,
            y: p.y
          }));
          peers.innerHTML = '<div class="bar30"><strong>Project means</strong><button type="button">Project means TSV</button></div>' + table30({
            project: 'Project',
            x,
            y
          }, data, {
            project: t => a30(pairUrl(t.id), shortid(t.project))
          });
          peers.querySelector('.scroll30').style.maxHeight = '355px';
          peers.querySelector('button').onclick = () => saveRows(name + '_means', data.map(t => ({
            project: t.project,
            id: t.id,
            gene_x: x,
            mean_x: t.x,
            gene_y: y,
            mean_y: t.y,
            cell_type: cell,
            disease_filter: condition,
            study: pairUrl(t.id),
            query: meta.query
          })));
          const small = points.clientWidth < 440,
            w = small ? 367 : 509,
            h = small ? 283 : 342,
            left = 61,
            right = w - 31,
            bottom = h - 49,
            top = 31;
          const max = k => Math.max(...data.map(p => p[k])) || 1;
          const X = max('x'),
            Y = max('y');
          const tick = t => t === 0 ? '0' : t < .0001 ? t.toExponential(2) : String(Number(t.toPrecision(3)));
          const linkHint = 'Select a project to compare the genes within its cells.';
          let s = '<title>' + e(title + ' · ' + filters + ' · ' + label + ' · ' + n + ' paired projects') + '</title>' + tx30(4, 15, y) + tx30((left + right) / 2, h - 5, x, 'middle');
          for (let i = 0; i <= 4; i++) {
            const u = left + (right - left) * i / 4,
              v = bottom - (bottom - top) * i / 4;
            if (i > 0 && i < 4) s += line30(left, v, right, v, '#d8e4f0');
            s += tx30(left - 7, v + 4, tick(Y * i / 4), 'end') + tx30(u, bottom + 22, tick(X * i / 4), 'middle');
          }
          s += window.plotFrame61.svg(left, top, right - left, bottom - top);
          for (const p of data) {
            const caption = e(p.project + ' · ' + x + ' ' + disp(p.x) + ' · ' + y + ' ' + disp(p.y));
            s += '<a href="' + e(pairUrl(p.id)) + '" aria-label="' + caption + '"><circle cx="' + (left + (right - left) * p.x / X) + '" cy="' + (bottom - (bottom - top) * p.y / Y) + '" r="4.5" fill="#176cad" fill-opacity=".78"><title>' + caption + '</title></circle></a>';
          }
          plot30(points, svg30(w, h, s), name + '_project_means');
          const svg = points.querySelector('svg');
          svg.style.cssText = 'max-width:100%;height:auto;display:block';
          svg.parentElement.style.minWidth = '0';
          peers.append(el('p', linkHint));
        }
        if (omitted.length) {
          const more = el('details', '<summary>Missing or insufficient measurements (' + omitted.length + ')</summary><div></div>');
          more.style.marginBlock = '12px';
          more.style.cursor = 'pointer';
          area.after(more);
          let loaded = false;
          more.ontoggle = async () => {
            if (!more.open || loaded) return;
            loaded = true;
            const box = more.lastElementChild;
            box.textContent = 'Reading measured profile counts…';
            try {
              const ids = omitted.filter(t => !a.lineage || t.lineage.includes(a.lineage)).map(t => t.id);
              const rows = ids.length ? (await api('expression', {
                ...a,
                level: a.lineage ? 'lineage' : 'project',
                ids: ids.join(','),
                limit: 4000
              })).rows : [];
              const counts = new Map(rows.map(t => [t.id + '|' + t.gene.toUpperCase(), t.measured]));
              const data = omitted.map(t => ({
                id: t.id,
                x: counts.get(t.id + '|' + x),
                y: counts.get(t.id + '|' + y)
              }));
              box.innerHTML = '<p>Measured profiles per gene. A dash indicates no record for this cell type.</p>' + table30({
                id: 'Project',
                x,
                y
              }, data, {
                id: t => studyLink(t.id)
              });
            } catch {
              loaded = false;
              box.textContent = 'Close and reopen to retry the profile counts.';
            }
          };
        }
      }
      out.append(el('p', e(context)));
      sync();
      if (out.hidden) return;
      const target = location.hash && document.getElementById(location.hash.slice(1));
      if (target && out.contains(target)) target.scrollIntoView();else if (!location.hash && !scrollY && out.getBoundingClientRect().top > innerHeight - 160 && performance.getEntriesByType('navigation')[0]?.type === 'navigate') out.scrollIntoView();
      return;
    }
    // The submitted expression request is already fixed in a. A draft belongs
    // to this browser history entry only, never to a shared URL or the API.
    const scope328 = JSON.stringify([g, a.ids, a.dx, a.tech, a.has, a.level, a.lineage, view]);
    const saved328 = history.state?.expression328;
    const previous328 = saved328?.scope === scope328 ? saved328 : null;
    const valid328 = (s, n) => typeof s === 'string' && s.length <= n && !/[\u0000-\u001f]/.test(s);
    let filter328 = valid328(previous328?.filter, 500) ? previous328.filter : '';
    if (valid328(previous328?.draft, 160) && symbols.value === g && document.activeElement !== symbols) {
      symbols.value = previous328.draft;
      restored328 = true;
    }
    let dirty328 = false,
      timer328,
      table330 = null;
    function flush328() {
      if (!dirty328) return;
      clearTimeout(timer328);
      window.removeEventListener('beforeunload', flush328);
      const next = {
        ...history.state
      };
      const draft = symbols.value;
      const state = {
        scope: scope328
      };
      if (valid328(draft, 160) && draft !== g) state.draft = draft;
      if (filter328 && valid328(filter328, 500)) state.filter = filter328;
      if (table330 && valid328(filter328, 500)) state.table330 = table330;
      if ('draft' in state || 'filter' in state || state.table330) next.expression328 = state;else delete next.expression328;
      try {
        history.replaceState(next, '');
        dirty328 = false;
      } catch {}
    }
    function edit328() {
      // Only while edits are pending, flush before an immediate back/reload.
      window.addEventListener('beforeunload', flush328);
      dirty328 = true;
      clearTimeout(timer328);
      timer328 = setTimeout(flush328, 170);
    }
    symbols.addEventListener('input', () => {
      restored328 = false;
      edit328();
    });
    symbols.addEventListener('blur', flush328);
    document.addEventListener('click', flush328, true);
    f.addEventListener('submit', flush328, true);
    window.addEventListener('pagehide', flush328);
    function bind328(field) {
      if (!field) return;
      if (filter328) {
        field.value = filter328;
        field.dispatchEvent(new Event('input'));
      }
      field.addEventListener('input', () => {
        filter328 = field.value;
        edit328();
      });
      field.addEventListener('blur', flush328);
    }
    const q = {
      ...a,
      limit: 4000,
      sort: 'id',
      order: 'asc'
    };
    let first = await api('expression', q),
      rows = first.rows;
    if (!rows.length) coverage324(a, rows, first.count);
    if (!rows.length) throw Error('No studies match these filters.');
    let pages = Math.ceil(first.count / 4000);
    out.innerHTML = '<div id="plot"></div><div id="controls" class="bar30"></div><div id="table"></div>';
    for (let i = 1; i < pages; i++) rows = rows.concat((await api('expression', {
      ...q,
      offset: 4000 * i
    })).rows);
    coverage324(a, rows, first.count);
    let p = 0,
      rowsWithIds = rows.map(x => ({
        ...x,
        project: srow(x.id).project
      }));
    const genes = unq(rows.map(t => t.gene)),
      projects = Object.fromEntries([...new Set(rows.map(t => t.id))].map(i => [i, shortid(srow(i).project)]));
    let order = Object.keys(projects).map(Number),
      m = 18,
      cols = unq(rows.map(t => t.population)).sort((x, y) => x.localeCompare(y));
    $('#controls').innerHTML = '<strong></strong>' + sel('show', 'Display gene', opts(genes)) + sel('metric', 'Colour', opts([['mean', 'Mean'], ['pct', 'Detection (%)']])) + sel('chunk', 'Population set', options(Array.from({
      length: Math.ceil(cols.length / 27)
    }, (_, i) => [i, i * 27 + 1 + '–' + Math.min(i * 27 + 27, cols.length)]))) + '<div id="pgn"></div>' + b30(ur('/api/browse30/expression.tsv', a), 'All results TSV', 'primary');
    $('#plot').before($('#controls'));
    if (genes.includes(par.get('focus86'))) $('#controls [name=show]').value = par.get('focus86');
    function redraw() {
      update68();
      const show = $('select[name=show]').value,
        metric = $('select[name=metric]').value,
        c = +$('select[name=chunk]').value,
        classes = cols.slice(c * 27, c * 27 + 27),
        pick = order.slice(p * m, p * m + m);
      // Count over all pages for the chosen gene, including measured zeroes.
      const measured328 = new Set();
      for (const r of rows) if (r.gene === show && r.measured > 0) measured328.add(r.id);
      const n328 = measured328.size;
      $('#controls strong').textContent = n328 + ' measured project' + (n328 === 1 ? '' : 's');
      if (genes.length > 1 && show !== par.get('focus86')) {
        const u = new URL(location.href);
        u.searchParams.set('focus86', show);
        history.replaceState(history.state, '', u.pathname + u.search + u.hash);
        par.set('focus86', show);
      }
      let mat = rows.filter(x => pick.includes(x.id) && x.gene === show && classes.includes(x.population)).map(r => ({
        ...r,
        row: projects[r.id],
        col: r.population
      })).sort((x, y) => x.col.localeCompare(y.col));
      $('#pgn').innerHTML = pager30(order.length, p, m);
      all('[data-page]', $('#pgn')).forEach(b => b.onclick = () => {
        p = +b.dataset.page;
        redraw();
      });
      matrix30($('#plot'), mat, view, metric, 'HiMOHub_' + show, rows.reduce((v, t) => t.gene === show ? Math.max(v, t[metric] || 0) : v, 0), {
        x: classes,
        y: pick.map(i => projects[i])
      });
      const eligible = pick.filter(i => mat.some(r => r.id === i && r.measured > 0)).slice(0, 6);
      if (eligible.length > 1) {
        const cfg = {
          rows: eligible.map(i => cat.studies[i].idx).join(','),
          gene: show,
          level: a.level === 'project' ? 'lineage' : a.level
        };
        $('#plot').insertAdjacentHTML('beforeend', '<div class="row30">First ' + eligible.length + ' measured studies on this page ' + b30(ur('/compare', cfg), 'Compare UMAPs') + b30(ur('/compare', {
          ...cfg,
          view: 'violin'
        }), 'Compare violins') + '</div>');
      }
    }
    all('select', $('#controls')).forEach(f => f.onchange = redraw);
    redraw();
    $('#table').innerHTML = '<p>Fixed scale across pages · Blank = absent population · × = unmeasured gene</p><div></div>';
    pages30($('#table div'), rowsWithIds, {
      project: 'Dataset',
      population: 'Population',
      gene: 'Gene',
      measured: 'Measured',
      detected: 'Detected',
      mean: 'Mean',
      pct: 'Detected (%)'
    }, {
      project: t => studyLink(t.id, {
        gene: t.gene,
        group: a.level === 'project' ? 'lineage' : a.level
      })
    }, 'Expression_' + gs[0]);
    bind328($('#table .bar30 input[type=search]'));
    if (genes.length === 2 && ['dot', 'heat'].includes(view) && g.split(',').length === 2 && g.split(',').every(x => genes.includes(x))) {
      const button = el('button', 'Side by side');
      button.id = 'pair380';
      button.type = 'button';
      button.setAttribute('aria-expanded', 'false');
      $('#controls [name=show]').parentElement.after(button);
      let widget;
      button.onclick = async () => {
        if (button.disabled) return;
        button.disabled = true;
        $('#warning380')?.remove();
        try {
          if (!widget) {
            const mod = await import('/v30/side380.js?v=886a6a9ab6d4');
            widget = await mod.create({
              rows,
              count: first.count,
              g,
              a,
              order,
              cols,
              view,
              tag: selected320 ? tag320 : '',
              included: included324,
              f,
              clean,
              button,
              update: update68
            });
            carry380 = widget.carry;
          }
          widget.open();
        } catch (cause) {
          const error = el('span', cause.message === 'Invalid comparison link' ? 'Comparison unavailable. Choose a dataset or cell type again.' : 'Cannot align both genes. Refresh the query.');
          error.setAttribute('role', 'alert');
          error.id = 'warning380';
          button.after(error);
        } finally {
          button.disabled = false;
        }
      };
      if (par.has('side380')) button.click();
    }
    // pages30 owns filtering, sorting, pagination and the download array. Invoke
    // its existing handlers only after the entry's applied filter has returned.
    function bind330(root) {
      if (!root) return;
      const buttons = () => [...root.querySelectorAll('thead button[data-key]')];
      const header = k => buttons().find(b => b.dataset.key === k);
      const saved = previous328?.table330;
      const field = root.querySelector('.bar30 input[type=search]');
      let replay = true;
      root.updateTerms235 = (items, term, key, d) => {
        const page = Number(root.querySelector('.end30 .cur[data-page]')?.dataset.page || 0);
        table330 = key || page ? {
          key,
          d,
          page,
          count: items.length
        } : null;
        if (key) {
          const column = header(key);
          if (column) {
            column.closest('th').setAttribute('aria-sort', d === 1 ? 'ascending' : 'descending');
            column.append(d === 1 ? ' ↑' : ' ↓');
          }
        }
        if (!replay) edit328();
      };
      try {
        if (!saved || !field || field.value !== filter328 || typeof saved.key !== 'string' || ![1, -1].includes(saved.d) || !Number.isSafeInteger(saved.page) || saved.page < 0 || !Number.isSafeInteger(saved.count) || saved.count < 0) return;
        if (saved.key) {
          if (!header(saved.key)) return;
          header(saved.key).onclick();
          if (saved.d === -1) header(saved.key).onclick();
        }
        const count = Number(root.querySelector('.bar30 > span')?.textContent.replace(/[^0-9]/g, ''));
        if (!saved.page || saved.count !== count) return;
        const pager = root.querySelector('.end30');
        const controls = [...pager.querySelectorAll('button[data-page]:enabled')];
        const last = Math.max(-1, ...controls.map(b => Number(b.dataset.page)));
        if (saved.page > last) return;
        // A middle page may not yet appear in the first pager. Its native
        // handler reads data-page, so one bounded jump suffices, even at p.100.
        const button = controls.find(b => +b.dataset.page === saved.page) || pager.querySelector('button.cur');
        if (!button?.onclick) return;
        const old = button.dataset.page;
        try {
          button.dataset.page = String(saved.page);
          button.onclick();
        } finally {
          button.dataset.page = old;
        }
      } finally {
        replay = false;
      }
    }
    bind330($('#table div'));
  } catch (x) {
    err30(out, x);
  }
}
async function compare30() {
  const idx = [...new Set((par.get('rows') || '').split(',').filter(Boolean))],
    selrows = idx.map(i => cat.byId[i]);
  if (selrows.length < 2 || selrows.length > 12 || selrows.includes(undefined)) throw Error('Select 2–12 datasets in the dataset browser.');
  const sc = selrows.filter(t => t.sc != null),
    ma = selrows.filter(t => t.tables.length),
    st = selrows.filter(t => products31[t.idx]?.sp);
  let g = par.get('gene') || 'S100A8',
    view = par.get('view') || 'map',
    level = par.get('level') || 'lineage';
  start30('Compare datasets', '<p>' + selrows.map(t => a30(projectURL(t), shortid(t.project))).join(' · ') + '</p>', '<form class="bar30" id="cf"><label class="grow30">Gene or signature' + sym30('gene', g) + '</label>' + sel('level', 'Annotation', opts([['lineage', 'Cell type'], ['subtype', 'Cell subtype'], ['general', 'Broad compartment'], ['local', 'Project cell types']])) + sel('view', 'Plot', opts([['map', 'UMAP'], ['violin', 'Violin'], ['dot', 'Dot plot'], ['heat', 'Heatmap']])) + '<button class="primary">Compare</button>' + b30('/datasets', 'Browse') + '</form><div id="cmp"></div><section id="studyCompare"></section><section id="mcmp"></section><section id="stcmp"></section>');
  let f = $('#cf');
  val30(f);
  f.onsubmit = ev => {
    ev.preventDefault();
    location.href = url30(Object.fromEntries(new FormData(f)));
  };
  if (sc.length) {
    let block = $('#cmp');
    block.innerHTML = '<h2>Single-cell and single-nucleus studies</h2><div class="split30"></div>';
    let root = block.lastElementChild;
    block.firstElementChild.insertAdjacentHTML('afterend', '<p>' + a30(ur('/gene', {
      ids: sc.map(t => t.sc).join(','),
      gene: g,
      level: level === 'local' ? 'lineage' : level
    }), 'Across-project heatmap and co-expression') + '</p>');
    let items = [];
    for (let r of sc) {
      const x = el('div', '<h3>' + studyLink(r.sc, {
        gene: g
      }) + '</h3><div>Loading expression…</div>', 'chart30');
      root.append(x);
      try {
        let op = ['heat', 'dot'].includes(view) ? 'expression' : view,
          d = level === 'general' ? await api('general', {
            id: r.sc,
            gene: g,
            view: op
          }) : await scget(r.sc, op, {
            group: level,
            gene: g
          });
        if (view === 'map') items.push([x.lastElementChild, d]);else if (view === 'violin') violin30(x.lastElementChild, d, g);else matrix30(x.lastElementChild, d.rows.map(t => ({
          ...t,
          row: t.label,
          col: t.gene,
          measured: t.n
        })), view, 'mean');
      } catch (err) {
        err30(x.lastElementChild, err);
      }
    }
    let mx = Math.max(0, ...items.map(([_, d]) => Math.max(0, ...d.values)));
    for (let [z, d] of items) map30(z, d, null, true, mx);
  }
  if (selrows.some(t => products31[t.idx]?.bk || products31[t.idx]?.mx)) {
    try {
      await load30('cmp31');
      await window.cmp31($('#studyCompare'), selrows, g);
    } catch (x) {
      err30($('#studyCompare'), x);
    }
  }
  if (ma.length) {
    let k = $('#mcmp'),
      m = await aux30();
    k.innerHTML = '<h2>Molecular results</h2><div class="bar30">' + ma.map(r => sel('key', shortid(r.project), options(r.tables.map(t => [t, m[t].name])))).join('') + '</div><div id="mm"></div>';
    async function refresh() {
      try {
        let v = await api('compare', {
          keys: all('select', k).map(f => f.value).join(','),
          gene: g
        });
        let cols = Object.fromEntries([...new Set(v.rows.flatMap(t => Object.keys(t)))].map(k => [k, k.replaceAll('_', ' ')]));
        pages30($('#mm'), v.rows, cols, {
          result: t => a30(tableURL(t.result, g), t.result)
        }, 'Molecular_comparison');
      } catch (err) {
        err30($('#mm'), err);
      }
    }
    all('select', k).forEach(x => x.onchange = refresh);
    await refresh();
  }
  if (st.length) $('#stcmp').innerHTML = '<h2>Spatial expression</h2>' + st.map(t => b30(ur('/spatial', {
    project: t.project,
    gene: g,
    view: 'expression'
  }), shortid(t.project))).join(' ');
}
// Read the actual response selection. Never infer a source matrix from a route, row index or saved comparison.
function matrix271(t, root) {
  if (!root || typeof verified271 !== 'function') return;
  const entries = verified271(t);
  if (!entries) return;
  function refresh() {
    const head = root.querySelector('.bk-head'),
      menu = head?.querySelector('select[data-bk="matrix"]');
    const actual = root.study258?.matrix,
      rec = entries.find(x => x.key === actual);
    if (!rec || !menu || menu.value !== actual || head.querySelector('[data-source271]')) return;
    if (entries.length > 1) {
      for (const o of menu.options) {
        const row = entries.find(x => x.key === o.value);
        if (row) o.textContent = o.textContent.replace(/^([0-9]+\. )/, '$1' + tools271[row.kind] + ' · ');
      }
    }
    const detail = document.createElement('details');
    detail.dataset.source271 = actual;
    detail.style.cssText = 'grid-column:1/-1;min-width:0;justify-self:stretch;overflow-wrap:anywhere';
    const lookup = 'https://www.ncbi.nlm.nih.gov/geo/query/acc.cgi?acc=';
    const source = id => '<a target="_blank" rel="noopener noreferrer" href="' + lookup + e(id) + '">' + e(id) + '</a>';
    const id = sources271[t.idx].study;
    const compare = rec.kind === 'chip' ? '' : '&technology=' + rec.kind;
    detail.innerHTML = '<summary style="cursor:pointer;font-weight:600;color:#145082;line-height:1.65">' + e(tools271[rec.kind]) + ' · ' + e(rec.gpl) + ' · Source</summary>' + '<div>' + e(rec.note) + '</div><div>GEO ' + source(id) + ' · ' + source(rec.gpl) + ' · ' + a30('/datasets?assay=Microarray' + compare, 'Microarray registry') + '</div>';
    const next = head.querySelector('[data-probes248],.matrixFiles68');
    if (next) next.before(detail);else head.append(detail);
  }
  // The matrix header is replaced as a unit after loading. Avoid any stale labels during changes or request failures.
  new MutationObserver(refresh).observe(root, {
    childList: true
  });
  refresh();
}
async function assay30() {
  const go135 = location.hash === '#gene135';
  document.body.classList.add('study68');
  let m = await aux30(),
    k = par.get('key'),
    t = cat.byId[par.get('idx') ?? cat.bykey[k] ?? /^m(\d+)_[0-9a-f]{12}(?:c\d+)?$/.exec(k || '')?.[1]],
    g = par.get('gene') || '';
  if (!t && !Object.hasOwn(m, k)) return start30('Dataset browser', '', b30('/datasets', 'Browse datasets'));
  if (!t) t = {
    project: m[k].project,
    assay: m[k].assay,
    tables: [k],
    title: m[k].name,
    codes: [],
    pmid: [],
    platform: []
  };
  await detail44(t);
  let list = t.tables.map(x => m[x]),
    selkey = t.tables.includes(k) ? k : t.tables[0];
  start30(shortid(t.project) + ' · ' + (typeof assay271 === 'function' ? assay271(t) : t.assay), xref(t), '<div id="aslinks" class="bar30"></div><section id="bk31"></section><section id="mx31"></section><section id="bulk"></section><section id="assay"></section><div id="additional"></div>');
  // Assay pages do not load donor70.js. Restore the public comparison immediately.
  const origin80 = par.get('from70');
  if (origin80 && origin80.length <= 2100 && origin80.startsWith('/program-compare?')) {
    const target = new URL(origin80, location.origin);
    if (target.origin === location.origin && target.pathname === '/program-compare') {
      const back = el('a', '← Program comparison', 'return70');
      back.href = target.pathname + target.search;
      document.querySelector('main h1')?.before(back);
    }
  }
  if (products31[t.idx]?.sp) {
    let d = await get('/api/spatial30?view=list');
    if (d.projects.some(s => s.project === t.project)) $('#aslinks').innerHTML = b30(ur('/spatial', {
      project: t.project,
      gene: g
    }), 'Open spatial maps', 'primary');
  }
  if (t.idx != null) {
    if (!products31[t.idx] && !t.tables.length) {
      const s = (await get('/api/mx31?view=coverage')).status[t.idx];
      if (s?.note) $('#aslinks').innerHTML = '<p>' + e(s.note) + '</p>' + (s.url?.startsWith('/spatial?') ? b30(s.url, 'Mapped source project') : '');
    }
    await window.himo46.links(t, $('.compact68 .links68') || $('#aslinks'));
    matrix271(t, $('#bk31'));
    await launch31(t);
  }
  const bk258 = $('#bk31');
  if (list.length && products31[t.idx]?.bk) {
    const initial = bk258.study258 || {
      links: {},
      matrices: []
    };
    const params = location.hash.startsWith('#result?') ? new URLSearchParams(location.hash.split('?')[1]) : null;
    const fromHash = params?.get('result') || params?.get('key');
    const direct = t.tables.includes(k);
    const hashKey = !direct && t.tables.includes(fromHash) && (!k || !g && initial.matrix === k) ? fromHash : '';
    const matching = (ctx, id) => !!ctx?.matrix && ctx.links[id]?.matrix === ctx.matrix;
    const best = ctx => {
      const candidates = list.filter(x => matching(ctx, x.key));
      return (candidates.find(x => x.source === 'profiles') || candidates[0] || list[0]).key;
    };
    selkey = direct ? k : hashKey || best(initial);
    // A requested saved result owns its explicit query. A matrix identifier can
    // supply a feature only after exact validation in that specific source table.
    let applied = direct && g ? g : direct && fromHash === k || hashKey && (!k || matching(initial, hashKey)) ? params?.get('feature') || '' : initial.focus === selkey && matching(initial, selkey) ? g.trim() : '';
    if (applied.length > 80) applied = '';
    const saved = el('details', '<summary>Saved study results</summary>', 'source47');
    saved.id = 'saved47';
    $('#bulk').before(saved);
    const source = el('div', '', 'origin258');
    source.style.cssText = 'line-height:1.5;overflow-wrap:anywhere;margin:.45rem 0';
    saved.append(source, $('#bulk'), $('#assay'));
    saved.open = !!applied || !!direct || !!hashKey || location.hash === '#saved47';
    const write = (id, term, manual) => {
      const u = new URL(location.href);
      if (manual) {
        u.searchParams.set('idx', t.idx);
        if (bk258.study258?.matrix) u.searchParams.set('key', bk258.study258.matrix);else u.searchParams.delete('key');
        u.searchParams.delete('gene');
        u.searchParams.delete('gene2');
      }
      u.hash = 'result?result=' + enc(id) + (term ? '&feature=' + enc(term) : '');
      history.replaceState(null, '', u);
    };
    if (applied) write(selkey, applied, false);
    const context = {
      result: selkey,
      feature: applied
    };
    const refresh = () => {
      const ctx = bk258.study258 || initial;
      const choose = $('#assay .a14key');
      if (!choose) return;
      const info = window.bkSource258?.(ctx, choose.value);
      source.innerHTML = info?.note || 'Study-level result';
      const any = list.some(x => matching(ctx, x.key));
      saved.querySelector('summary').textContent = 'Saved study results' + (!any ? ' · Study level' : info?.match ? '' : ' · Other source');
      for (const option of choose.options) {
        option.dataset.original258 ??= option.text;
        const label = window.bkSource258?.(ctx, option.value)?.label || 'Study level';
        option.text = label + ' · ' + option.dataset.original258;
      }
    };
    const loading = assay14($('#assay'), list, context);
    const select = $('#assay .a14key');
    refresh();
    if (select) {
      let revision = 0;
      const showBulk = async (term = '') => {
        const key = select.value,
          ticket = ++revision;
        $('#bulk').replaceChildren();
        if (m[key]?.source !== 'bulk') return;
        if (!window.bulk30) await load30('bulk30');
        if (ticket === revision) await window.bulk30($('#bulk'), key, term);
      };
      const reset = () => {
        select.value = best(bk258.study258);
        select.dispatchEvent(new CustomEvent('change', {
          detail: 'matrix258'
        }));
      };
      select.addEventListener('change', ev => {
        refresh();
        if (ev.detail !== 'matrix258') write(select.value, '', true);
        showBulk().catch(x => err30($('#bulk'), x));
      });
      context.update = (id, text) => write(id, text, true);
      bk258.addEventListener('matrix258', reset);
      const boot = showBulk(applied);
      await Promise.all([loading, boot]);
    } else await loading;
  } else if (list.length) {
    if ($('#bk31').childElementCount || $('#mx31').childElementCount) {
      const saved = el('details', '<summary>Saved study results</summary>', 'source47');
      saved.id = 'saved47';
      $('#bulk').before(saved);
      saved.append($('#bulk'), $('#assay'));
      saved.open = !!g || t.tables.includes(k) || location.hash.startsWith('#result');
    }
    list.sort((x, y) => (y.key === selkey) - (x.key === selkey));
    if (g) history.replaceState(null, '', url30({}) + '#result?result=' + enc(selkey) + '&feature=' + enc(g));
    await assay14($('#assay'), list);
    let s = $('.a14key');
    const bulk = async () => {
      let key = s.value,
        d = m[key];
      $('#bulk').replaceChildren();
      if (!d || d.source !== 'bulk') return;
      if (!window.bulk30) await load30('bulk30');
      await window.bulk30($('#bulk'), key, g);
    };
    if (s) {
      s.addEventListener('change', () => {
        history.replaceState(null, '', tableURL(s.value));
        bulk().catch(x => err30($('#bulk'), x));
      });
      await bulk();
    }
  }
  if (t.idx != null) await extras15(t, $('#additional'));
  if (go135 && g && t.tables.includes(k)) {
    const target = $('#assay input[placeholder="Search genes or features"]') || $('#assay');
    if (target) {
      const details = target.closest('details');
      if (details) details.open = true;
      target.style.scrollMarginTop = '125px';
      target.scrollIntoView({
        block: 'center',
        behavior: 'instant'
      });
    }
  }
  if (location.hash === '#saved47') $('#saved47')?.scrollIntoView({
    block: 'start'
  });
}
let loading69;
async function catalog69() {
  if (cat?.rows) return;
  const digest = document.querySelector('meta[name=catalog69]')?.content;
  loading69 ??= Promise.all([api('catalog', digest ? {
    v69: digest
  } : {}), get('/api/mx31?view=index')]).then(([data, products]) => {
    data.byId = Object.fromEntries(data.rows.map(r => [r.idx, r]));
    Object.keys(data.lineages).forEach((t, i) => data.lineages[t] = HimoPalette.cat(i, t));
    const counts = new Map();
    for (const row of data.rows) for (const code of row.codes) counts.set(code, (counts.get(code) || 0) + 1);
    dx = {};
    for (const [i, d] of data.diseases.entries()) {
      dx[d.disease_id] = d;
      d.ab = shortDX[i];
      d.n = counts.get(d.disease_id) || 0;
    }
    cat = data;
    products31 = products;
  }).catch(err => {
    loading69 = null;
    throw err;
  });
  await loading69;
}
async function entry30() {
  if (path === '/spatial') {
    start30('Spatial atlas', window.himo46.menu('rna'), '<div id="result" role="status">Loading sections…</div>');
    const root = $('#result');
    try {
      const [data] = await Promise.all([get('/api/spatial30?view=list&studies=1'), load30('sp31'), load30('spatial30')]);
      if (!Array.isArray(data?.projects) || !Array.isArray(data?.samples)) throw Error('Missing sections.');
      // A page opened during a release may still have the earlier spatial module or list.
      if (window.spatial30.length < 3 || data.projects.some(p => !Object.hasOwn(p, 'idx'))) await catalog69();
      return window.spatial30(root, par, data);
    } catch {
      root.innerHTML = '<p role="alert">Spatial atlas unavailable. <button class="b30" type="button">Retry</button></p>';
      root.querySelector('button').onclick = () => location.reload();
      root.removeAttribute('role');
      return;
    } finally {
      root.removeAttribute('role');
    }
  }
  if (path === '/analysis' && par.get('tool') === 'models') {
    await load30('models243');
    return window.models243();
  }
  if (path === '/analysis' && par.get('tool') === 'overlap') {
    await load30('overlap141');
    return window.overlap141();
  }
  if (path === '/' && location.hash && location.hash !== '#home') {
    location.replace('/classic' + location.hash);
    return;
  }
  if (path === '/analysis' && par.get('tool') === 'tissue') {
    const version = document.querySelector('meta[name="annotations106"]')?.content;
    if (/^[0-9a-f]{24}$/.test(version || '')) {
      const options = await get('/api/annotations106?v69=' + version).catch(() => null);
      if (options?.lineages && options?.subtypes && Object.keys(options.lineages).length && Object.keys(options.subtypes).length && Object.values(options.subtypes).every(v => Object.hasOwn(options.lineages, v))) {
        // A concurrent agent query may already have upgraded cat to the full catalogue.
        if (!cat?.rows) cat = {
          lineages: options.lineages,
          subtypes: options.subtypes
        };
        return window.tissue81();
      }
    }
  }
  if (['/', '/research', '/program-compare'].includes(path)) {
    cat = await get('/api/summary69');
    dx = {};
    for (const [i, d] of cat.diseases.entries()) {
      d.ab = shortDX[i];
      dx[d.disease_id] = d;
    }
    if (path === '/program-compare') return programCompare69();
  } else await catalog69();
  if (['/spatial-protein', '/tools', '/comparisons', '/evidence', '/replication'].includes(path)) return window.himo46.open();
  if (path === '/survival') {
    start30('Clinical outcomes', '', '<div id="result">Loading results…</div>');
    await load30('extra30');
    par.set('tab', 'survival');
    return window.extra30($('#result'), par);
  }
  if (path === '/analysis' && par.get('tool') === 'tissue') return window.tissue81();
  if (path === '/analysis') {
    await load30('mx31');
    return window.mx31.catalog();
  }
  const routes = {
    '/': home30,
    '/diseases': diseases30,
    '/datasets': dataset30,
    '/gene': gene30,
    '/study': study30,
    '/compare': compare30,
    '/assay': assay30
  };
  if (routes[path]) {
    await routes[path]();
    if (path === '/study' || path === '/gene') Donor70.back();
    return;
  }
  if (path === '/downloads') return downloads30();
  if (path === '/statistics') return statistics30();
  if (path === '/research') return research30();
  return docs30();
}
entry30().catch(x => {
  console.error(x);
  let sh = $('#result') || $('#out') || $('.body30') || main;
  err30(sh, x);
});
async function downloads30() {
  const tab = par.get('tab') || 'sc';
  const cells = !['material', 'bulk', 'st', 'other'].includes(tab);
  const [summary, assets, a, bulk, s, m] = await Promise.all([api('inventory200'), cells ? api('assets') : null, cells ? get('/api/sc30?view=status') : null, tab === 'bulk' ? get('/api/sc30?view=bulk_index') : null, tab === 'st' ? get('/api/spatial30?view=list') : null, tab === 'other' ? aux30() : null]);
  start30('Data downloads', window.himo46.menu('download'), '<div class="downloads68">' + '<div><strong>Studies</strong>' + a30('/v31/HiMOHub31.xlsx', 'Inventory XLSX') + a30('/api/browse30/metadata.tsv', 'Catalogue TSV') + a30('/v30/HiMOHub30_projects.tsv', 'Study counts') + a30('/api/browse30/study-model-counts.zip', 'Study & model counts (ZIP)') + a30('/v31/coverage.tsv', 'Coverage TSV') + a30('/agent#data', 'Source tables') + '</div>' + '<div><strong>Comparisons</strong>' + a30('/v46/clinical_groups.zip', 'Clinical groups & donor models') + a30('/v46/contrasts.tsv', 'Comparison index') + a30('/v46/coverage46.xlsx', 'Analysis coverage') + a30('/api/sc30/download?view=clinical', 'Sample coverage') + a30('/analysis', 'Study analyses') + '</div>' + '<div><strong>Annotations</strong>' + a30('/api/sc30/download?view=features', 'Gene mappings') + a30('/v30/HiMOHub30_groups.tsv', 'Marker index') + a30('/api/sc30/download?view=coverage', 'Expression & marker coverage') + a30('/api/sc30/download?view=qc', 'Study QC') + a30('/v31/microarray_provenance.xlsx', 'Probe sources XLSX') + a30('/v31/microarray_provenance.tsv', 'Probe sources TSV') + '</div></div>' + nav30([['sc', summary.h5ad + ' cell matrices'], ['material', 'Study matrices'], ['bulk', summary.bulk + ' bulk contrasts (archive)'], ['st', summary.sections + ' spatial maps'], ['other', fmt(cat.nTables) + ' result tables']].map(([k, l]) => [k, l, '/downloads?tab=' + k]), tab) + '<p id="why"></p><div id="grid"></div>');
  const root = $('#grid');
  if (tab === 'material') return inventory31(root);
  if (tab === 'bulk') {
    text30('#why', 'Bulk contrasts may share samples.');
    return pages30(root, bulk.entries, {
      project: 'Study',
      case: 'Group',
      reference: 'Reference',
      paired: 'Paired',
      n_case: 'Group n',
      n_reference: 'Ref. n',
      unit: 'Unit',
      genes: 'Genes',
      key: 'Matrix'
    }, {
      project: r => a30(tableURL(r.key), shortid(r.project)),
      key: r => a30(dlsc(null, 'bulk_matrix', {
        key: r.key
      }), 'TSV.gz')
    }, 'Bulk_catalog');
  }
  if (tab === 'st') {
    text30('#why', 'Each ZIP includes expression, features and coordinates.');
    return pages30(root, s.samples, {
      project: 'Project',
      tissue: 'Tissue',
      platform: 'Platform',
      id: 'Section',
      condition: 'Condition',
      n: 'Positions',
      unit: 'Unit',
      dl: 'Download'
    }, {
      project: t => a30('/spatial?id=' + enc(t.id), shortid(t.project)),
      dl: t => a30('/api/spatial30/download?id=' + enc(t.id), 'ZIP')
    }, 'Spatial_catalog');
  }
  if (tab === 'other') {
    $('#why').hidden = true;
    let list = Object.values(m).map(t => ({
      project: t.project,
      assay: t.assay,
      name: t.name,
      rows: t.rows,
      scale: t.scale,
      key: t.key
    }));
    return pages30(root, list, {
      project: 'Study',
      assay: 'Assay',
      name: 'Analysis',
      rows: 'Rows',
      scale: 'Scale',
      key: 'Results'
    }, {
      project: r => a30(tableURL(r.key), shortid(r.project)),
      key: r => a30('/api/omdownload?key=' + enc(r.key), 'NPZ')
    }, 'Omics_catalog');
  }
  root.insertAdjacentHTML('beforebegin', '<div class="row30"><b>Project cell types</b>' + a30('/v60/projects.tsv', 'Project summary') + a30('/v60/clusters.tsv', 'All annotations') + a30('/v60/markers.tsv', 'Marker statistics') + a30('/v60/source.tsv', 'Original labels') + '</div>');
  text30('#why', fmt(a.profiles) + ' profiles · ' + (a.rows.reduce((v, r) => v + r.h5ad_bytes, 0) / 1e9).toFixed(2) + ' GB AnnData · ' + Object.keys(assets.seurat).length + ' Seurat files · Sparse ZIP includes R and Python readers.');
  pages30(root, a.rows.map(r => ({
    ...r,
    disease: dnames(srow(r.id))
  })), {
    project: 'Study',
    disease: 'Disease',
    profiles: 'Profiles',
    measured_genes: 'Genes',
    h5ad_bytes: 'AnnData',
    seurat: 'Seurat',
    units: 'Sparse',
    cells: 'Metadata',
    id: 'Group means',
    markers_ready: 'Markers',
    figures: 'Study plots',
    brief: 'Overview'
  }, {
    project: r => studyLink(r.id),
    h5ad_bytes: r => r.h5ad_ready ? a30(dlsc(r.id, 'h5ad'), (r.h5ad_bytes / 1e6).toFixed(1) + ' MB') : 'Pending',
    figures: r => assets.figures[r.id] ? a30(dlsc(r.id, 'figures'), 'ZIP') : '—',
    seurat: r => assets.seurat[r.id] ? a30(dlsc(r.id, 'seurat'), assets.formats[r.id].toUpperCase() + ' ' + (assets.seurat[r.id] / 1e6).toFixed(1) + ' MB') : 'Use R reader',
    units: r => a30(dlsc(r.id, 'matrix'), 'ZIP'),
    cells: r => a30(dlsc(r.id, 'cells'), 'TSV'),
    id: r => a30(dlsc(r.id, 'summary'), 'ZIP'),
    markers_ready: r => a30(dlsc(r.id, 'all_markers'), 'ZIP'),
    brief: r => a30('/api/browse30/brief?id=' + r.id + '&format=pdf', 'PDF')
  }, 'Cells_catalog');
}
function counts30(t, a) {
  return '<section class="tile30"><h3>' + e(t) + '</h3><div class="statBars61">' + a.map(([l, n, p], j) => '<div class="stat30">' + (p ? a30(p, l) : '<span>' + e(l) + '</span>') + '<i><b style="background:' + HimoPalette.cat(j, l) + ';width:' + 100 * n / Math.max(1, ...a.map(t => t[1])) + '%"></b></i><strong>' + fmt(n) + '</strong></div>').join('') + '</div></section>';
}
async function statistics30() {
  const [assets, a, m, s] = await Promise.all([api('assets'), get('/api/sc30?view=status'), get('/api/extra30?tab=status'), api('inventory200')]);
  let z = cat.profiles;
  start30('Statistics', window.himo46.menu('stats') + '<div class="stats68">' + [[z.cells, 'single cells', '/datasets?access=cell'], [z.nuclei, 'nuclei', '/datasets?access=nucleus'], [a.total, 'atlas projects', '/datasets?access=sc'], [cat.nSources, 'source groups'], [cat.rows.length, 'project–assay records', '/datasets'], [new Set(cat.rows.map(r => r.project)).size, 'distinct project IDs'], [cat.assays.length, 'assay categories', '/analysis']].map(([n, title, href]) => '<div><strong>' + fmt(n) + '</strong>' + (href ? a30(href, title) : e(title)) + '</div>').join('') + '</div>' + '<div class="coverage68">' + fmt(cat.coverage44.matrix_or_map) + ' records with matrices or maps · ' + fmt(cat.coverage44.result_only) + ' with summary results only · ' + a30('/datasets?access=arms44', fmt(cat.rows.filter(r => r.contrast44).length) + ' records with two-group comparisons') + ' · ' + a30('/v31/coverage.tsv', 'Study index TSV') + '</div>', '<div class="split30"><div>' + counts30('Atlas analysis coverage', [['AnnData matrices', a.h5ad, '/downloads'], ['Seurat exports', Object.keys(assets.seurat).length, '/downloads'], ['Study plot sets', Object.keys(assets.figures).length, '/downloads'], ['Marker tables', a.markers, '/downloads'], ['GSEA', m.gsea.projects, '/study?id=0&tab=gsea'], ['TF target enrichment', m.tf_overlap.projects, '/study?id=0&tab=tf'], ['TF scores', m.tf_signed.projects], ['Ligand–receptor pairs', m.lr_tested.projects], ['Prespecified trajectories', cat.studies.filter(t => t.fixed44).length, '/datasets?access=trajectory'], ['Selectable pseudotime', cat.studies.filter(t => t.paths44).length, '/datasets?access=order'], ['Gene correlation', cat.studies.length, '/study?id=60&tab=pair'], ['Clinical groups', cat.studies.filter(t => t.clinical42.clinical).length, '/datasets?access=clinical'], ['Documented healthy groups', cat.studies.filter(t => t.clinical42.healthy).length, '/datasets?access=healthy'], ['Healthy control comparisons', cat.studies.filter(t => t.clinical42.verified).length, '/datasets?access=verified'], ['Donor abundance tests', cat.de.proportion_projects, '/datasets?access=abundance'], ['Donor contrasts', cat.de.ready, '/datasets?access=donor']]) + '<br>' + counts30('Records by system', cat.systems.map((n, i) => [n, cat.rows.filter(t => t.codes.some(c => dx[c]?.group === i)).length, '/datasets?system=' + i])) + '<p>Records can span more than one disease or system.</p></div>' + counts30('Project–assay records', cat.assays.map(t => [t, cat.rows.filter(a => a.assay === t).length, '/datasets?assay=' + enc(t)]).sort((a, b) => b[1] - a[1])) + '</div><h2 style="margin-top:25px">Coverage by annotation level</h2>' + table30({
    label: 'Level',
    n: 'Project × group',
    tested: 'Groups tested',
    tests: 'Gene comparisons'
  }, ['lineage', 'subtype', 'local'].map((k, j) => ({
    label: ['Cell type', 'Cell subtype', 'Project cell type'][j],
    n: z[k + '_groups'],
    tested: a.rows.reduce((v, r) => v + r[k + '_tested_groups'], 0),
    tests: a.rows.reduce((v, r) => v + r[k + '_tests'], 0)
  }))) + '<p>' + a30('/api/sc30/download?view=coverage', 'Project coverage TSV') + '</p>' + '<h2>Analysis coverage</h2><p>' + a30('/evidence?tab=cells', fmt(cat.studies.filter(r => r.clinical42.clinical).length) + ' projects with clinical groups') + ' · ' + a30('/evidence?tab=cells', fmt(cat.de.gene_projects) + ' with donor expression tests') + ' · ' + a30('/spatial-protein', '3 spatial protein studies, 542 fields') + ' · ' + a30('/evidence', 'Evidence by study') + '</p><h2>Study coverage</h2><p>Groups tested / annotated · Contrasts require eligible donor groups · ' + a30('/v31/HiMOHub31.xlsx', 'Download workbook') + '</p><div id="scledger"></div><h2 style="margin-top:24px">Spatial studies</h2><p>' + s.projects.length + ' projects · ' + s.sections + ' sections or regions · ' + fmt(s.positions) + ' positions. Spatial observations are counted separately.</p><div id="grid"></div>');
  const rows = a.rows.map(t => ({
    ...t,
    dx: dnames(srow(t.id)),
    seurat: assets.formats[t.id]?.toUpperCase() || '—',
    contrasts: cat.studies[t.id].contrasts,
    types: t.lineage_tested_groups + '/' + t.lineage_groups,
    subtypes: t.subtype_tested_groups + '/' + t.subtype_groups,
    clusters: t.local_tested_groups + '/' + t.local_groups
  }));
  pages30($('#scledger'), rows, {
    project: 'Study',
    dx: 'Disease',
    profiles: 'Profiles',
    measured_genes: 'Genes',
    types: 'Types',
    subtypes: 'Subtypes',
    clusters: 'Project types',
    samples: 'Samples',
    donor_codes: 'Donors',
    contrasts: 'Contrasts',
    seurat: 'Seurat'
  }, {
    project: t => studyLink(t.id, {
      tab: 'overview'
    }),
    types: t => a30(studyURL(t.id, {
      tab: 'markers'
    }), t.types),
    subtypes: t => a30(studyURL(t.id, {
      tab: 'markers',
      group: 'subtype'
    }), t.subtypes),
    clusters: t => a30(studyURL(t.id, {
      tab: 'markers',
      group: 'local'
    }), t.clusters),
    seurat: t => t.seurat === '—' ? '—' : a30(dlsc(t.id, 'seurat'), t.seurat),
    contrasts: t => t.contrasts ? a30(studyURL(t.id, {
      tab: 'genes'
    }), t.contrasts) : '—'
  }, 'HiMOHub_coverage', 10);
  pages30($('#grid'), s.projects, {
    project: 'Project',
    tissue: 'Tissue',
    platform: 'Platform',
    samples: 'Maps',
    images: 'Images',
    n: 'Positions',
    unit: 'Unit'
  }, {
    project: r => a30('/spatial?project=' + enc(r.project), shortid(r.project))
  }, 'Spatial_projects', 10);
}
const Cases406 = (() => {
  const examples = [['skin', 'Spatial RNA', 'Do two genes occur at the same skin sites?', 'Compare S100A8 and S100A9 in two psoriasis studies. Read the donor differences alongside the background expected from each gene’s detection rate.', [['GSE206391', '/spatial?id=S206391-03&view=expression&gene=S100A8&other394=S100A9'], ['GSE202011', '/spatial?id=GSM6086615&view=expression&gene=S100A8&other394=S100A9'], ['Spot 2', '/spatial?id=S206391-01&view=expression&gene=S100A8&other394=S100A9#spot397=2']], ['Do S100A8 and S100A9 co-detect in the same spots across both psoriasis skin studies?', '银屑病皮肤空间切片 S100A8 和 S100A9 在同一位点检出吗？']], ['ileum', 'Single-cell RNA', 'Which cell populations account for a change in co-detection?', 'Trace the change in S100A8 and S100A9 double-positive cells to shifts in lineage proportions and within-lineage detection in paired ileum samples.', [['GSE266616', '/study?id=51&tab=genes#codetect388?x=S100A8&y=S100A9&lineage=all'], ['GSE134809', '/study?id=44&tab=genes#codetect388?x=S100A8&y=S100A9&lineage=all'], ['Both studies', '/study?id=44&tab=genes&gene=S100A8#cross382?criterion=p&scope=primary_q&support=q']], ['Do changes in cell proportions explain ileal S100A8 and S100A9 co-detection?', '回肠 S100A8 和 S100A9 双阳性来自细胞组成还是谱系内检出率变化？']], ['followup', 'Microarrays', 'Does the result change when every visit must be present?', 'Compare GPR84 at baseline, then follow IL1B in the same donors. Does the direction change when you subtract visit medians instead of taking the median individual change?', [['Find paired studies', '/analysis?tool=paired&gene=GPR84&kind=visit&filter=GSE112366'], ['Baseline · 67 pairs', '/assay?idx=837&key=m837_fd081e78d384&mode=expression&gene=GPR84#paired392?code=ust_iw8_vs_iw0&open=baseline'], ['Visit series · IL1B', '/assay?idx=837&key=m837_fd081e78d384&mode=expression&gene=IL1B#paired392?code=ust_iw8_vs_iw0&open=visits&series=ust8w&cohort=all'], ['Small groups · CCDC66', '/assay?idx=837&key=m837_fd081e78d384&mode=expression&gene=CCDC66#paired392?code=ust_ust8w_mw44_vs_iw0&open=baseline']], ['GSE112366 Ust to Ust8W IL1B from induction week 8 to maintenance week 44, why do the median changes differ?', 'GSE112366 Ust→Ust8W 的 IL1B 从诱导第8周到维持第44周，为什么中位变化方向相反？']], ['synovium', 'Cross-study RNA', 'How many sources support an RNA signal?', 'Start with S100A9 in rheumatoid arthritis synovium. Check which comparisons share a source before leaving one study out.', [['Synovium', '/study?id=63&tab=genes&model=new63_synovium__Total&gene=S100A9'], ['RNA references', '/analysis?tool=models&gene=S100A9']], ['Does S100A9 RNA change consistently across RA synovium studies?', '类风湿关节炎滑膜 S100A9 的 RNA 在各研究中是否一致？有哪些研究？']], ['sections', 'Spatial RNA', 'Can the choice of section reverse a difference?', 'Check whether changing the sections for one donor or the entire atopic dermatitis group reverses the difference in PTPRC and KRT14 co-detection.', [['PTPRC and KRT14', '/spatial?id=S206391-07&view=expression&gene=PTPRC&other394=KRT14#pair402=S206391-06.both.20.433']], ['GSE206391 donor D002 PTPRC and KRT14 same-spot detection?', 'GSE206391 特应性皮炎 D002 PTPRC 和 KRT14 同点检出呢？']], ['coverage', 'Cell atlas', 'Was a gene measured in the same cells?', 'Separate missing measurements from observed zeros. Check the shared denominator before comparing two genes.', [['S100A8 and S100A9', '/gene?gene=S100A8%2CS100A9&view=dot'], ['TRAC and DDX3Y', '/gene?gene=TRAC%2CDDX3Y&view=dot']]]];
  const question = t => t[5][0];
  function menu(root) {
    for (const row of examples) {
      const [key, assay, title, body, links, q] = row;
      const box = document.createElement('article');
      box.id = 'example406-' + key;
      box.style.cssText = 'border-top:1px solid #a6c5e1;padding:.9rem 0;scroll-margin-top:6rem';
      const add = (parent, tag, str, css = '') => {
        const a = document.createElement(tag);
        a.textContent = str;
        a.style.cssText = css;
        parent.append(a);
        return a;
      };
      add(box, 'strong', assay, 'color:#106576');
      add(box, 'h3', title, 'margin:.2em 0 .3em;line-height:1.35');
      add(box, 'div', body);
      const nav = add(box, 'div', '', 'display:flex;align-items:center;gap:.35rem 1.25rem;flex-wrap:wrap;margin-top:.5rem');
      for (const [text, to] of links) add(nav, 'a', text).href = to;
      if (q) {
        const a = add(nav, 'a', 'Ask HiMOAgent ↗', 'font-weight:700');
        a.href = '/research#example406=' + key;
        a.title = question(row);
      }
      root.append(box);
    }
  }
  function open(f, chat, key) {
    const row = examples.find(t => t[0] === key && t[5]);
    if (!row) return;
    const q = f.elements.q;
    const mem = window.Memory66?.active();
    const draft = question(row);
    if (q.value || mem?.draft || q.readOnly) {
      const reminder = document.createElement('details');
      const title = document.createElement('summary');
      title.textContent = 'Show example question';
      reminder.append(title, document.createTextNode(draft));
      reminder.style.cssText = 'padding:.25rem .5rem;max-width:100%;overflow-wrap:anywhere';
      f.before(reminder);
      return;
    }
    const prompt = mem?.turns?.length ? 'New question. ' + draft : draft;
    chat.example('research', prompt);
  }
  return {
    menu,
    open
  };
})();
function docs30() {
  const link = a30;
  const details = (title, body) => '<details><summary>' + title + '</summary><p>' + body + '</p></details>';
  const blocks = [['start', 'Start with a question', '<ul><li>' + link('/study?id=68&tab=map&gene=IL7R&group=lineage&focus=T+cells', 'Where is IL7R expressed in T cells?') + ' GSE282122 opens with T cells highlighted.</li>' + '<li>' + link('/study?id=92&tab=genes', 'Which genes differ in coeliac disease?') + ' Compare duodenal samples from 21 case and 11 control donors.</li>' + '<li>' + link('/program-compare?a=06.02&siteA=Skin&b=06.02&siteB=Skin&program=PF004', 'How does the interferon response change in atopic dermatitis?') + ' Open Studies to check the contributing cohorts.</li></ul>' + '<p>Ask ' + link('/research', 'HiMOAgent') + ' a question with a gene, disease and tissue. Try “Which study sources do UC and CD share?” and follow with “Only T-cell donor models”. Open the ' + link('/analysis?tool=overlap&left=UC&right=CD&category=control&level=class&cell=T+cells&gene=IL7R', 'IL7R source comparison') + ' to see how excluding shared sources changes the evidence. A source group can include several projects. Donor overlap may remain.</p>'], ['examples406', 'Research examples', '<div id="caseList406"></div>'], ['mydata47', 'Analyze a matrix', details('How can I repeat a comparison?', 'Use <b>Save design</b> in the results to keep the selected groups. The design file contains sample and donor identifiers. Keep it private. Import it with the original matrix and check the group order and measurement scale. The results ZIP contains a Python checker for the reported statistics.') + '<p>' + link('/workspace', 'Matrix analysis') + ' runs in this browser. Try <b>Atopic dermatitis and healthy skin</b> (GSE230200). In <b>Compare groups</b>, select <b>Programs</b> and open <b>Compare with public studies</b>. Paste the GEO series IDs of contributing studies to check for shared sources. IDs stay in this browser. Save results before leaving.</p>' + '<p>Choose a data type and download its example ZIP. Extract the CSV or TSV files. Use features in rows and samples in columns. For a group test, match every sample ID in a separate table with <code>sample</code>, <code>group</code> and optional <code>donor</code> columns. Reuse the same donor ID for repeated samples.</p>' + details('Which matrix should I use?', 'Use cluster means for atlas matching and donor pseudobulk per cell type for group tests. Use human gene symbols for RNA program scores. Protein, methylation, metabolite, lipid, taxon and cytometry matrices have separate examples. Use NA for missing measurements. Count matrices must be complete.')], ['mapping51', 'Map cells or nuclei', '<p>' + link('/mapping', 'Single-cell mapping') + ' sends a de-identified file to the server with your consent. Start with <b>Run example</b>. Use human RNA counts in H5AD, h5Seurat, 10x H5 or 10x ZIP (up to 128 MiB and 20,000 cells). Convert Seurat RDS locally with the supplied R script. The server removes the temporary input when the request ends.</p>' + '<p>Cells are matched to 258 reference clusters. Projected positions interpolate nearby anchors. Scores cover up to 85 programs. Disease similarity compares program profiles within a cell class. Open <b>Compare program contributions</b> to see what drives the difference between two references. Similarity scores are descriptive and cannot establish a diagnosis.</p>'], ['compare44', 'Read a volcano plot', '<p>In <b>Compare expression</b>, check the population and independent donor counts. Positive effects indicate higher expression in group 1. Swap the groups to reverse the direction.</p>' + '<p>' + link('/assay?idx=900&mode=contrast', 'GSE130563 muscle samples') + ' illustrate why a plot can turn grey. Comparing pancreatic ductal adenocarcinoma with chronic pancreatitis (22 versus 8 measurements), 1,712 of 23,155 genes pass raw P &lt; 0.05. None pass BH q &lt; 0.05. Switch <b>Color by</b> from <b>Raw P</b> to <b>BH q</b> to account for multiple testing.</p>' + '<p>Raw P is the default highlight where available. Directional enrichment uses BH q &lt; 0.05 regardless of plot color. With insufficient independent replication, a mean–difference plot summarizes expression without a significance test.</p>' + details('Donor tests and enrichment', 'Donor pseudobulk models use TMM and limma–voom. BH adjustment covers genes within each model. Exploratory clinical comparisons use unweighted donor means within one tissue and assay, with ≥20 profiles per donor per group and ≥3 donors per arm or ≥3 complete pairs. Tests are two-sided Welch or paired t-tests. Enrichment tests positive and negative genes separately against unique tested symbols, excluding conflicting directions from both lists. One-sided hypergeometric tests use 5–500 measured genes per set, fewer than the background, with BH correction per library and direction. Saved results retain their original design.')], ['clinical', 'Groups and donors', '<p>' + link('/assay?idx=1073&mode=contrast&key=m1073_700da58c89f0&selected=m1073_700da58c89f0&field=Response&a=responder&b=non_responder&level=gene&find74=IFNG', 'How many donors contributed IFNG measurements?') + ' In GSE20881, select <b>Explain IFNG</b> and compare biopsy sites. Colon and ileum share 12 of the 42 donor codes with measured IFNG.</p>' + '<p>Use ' + link('/datasets?access=donor', 'donor contrasts') + ' to check pairing and study controls. A control can have another disease. Healthy groups require an explicit source label. Samples, libraries and matrix columns may share a donor.</p>' + '<p>Composition pools profiles in each stratum. Donor proportions use eligible named profiles per donor for cell types and the parent type for subtypes. Differences are in percentage points. ' + link('/v42/coverage.tsv', 'Group coverage TSV') + '</p>'], ['microarrays', 'Microarray probes', '<p>Select <b>Source probes</b> to inspect original IDs. Gene-level tests use the median across mapped probes per sample. Unmapped probes remain in the source matrix. ' + link('/v31/microarray_annotation.tsv', 'Mapping index TSV') + ' · ' + link('/v31/microarray_provenance.xlsx', 'Probe sources XLSX') + ' · ' + link('/v31/microarray_provenance.tsv', 'Probe sources TSV') + '</p>' + '<p>' + link('/assay?idx=900&mode=expression&field=Disease&gene=XIST', 'XIST by disease') + ' shows raw P and Holm correction across group pairs for this gene. Matrix-wide BH adjustment covers all testable rows at the selected level, including rows hidden by a filter.</p>' + details('Independent and paired samples', 'Repeated measurements are averaged within donor and group. Shared donors restrict testing to complete pairs. Independent groups use Welch’s t-test. Without donor IDs the test assumes independent samples. Single-gene tests exclude unlinked labels.')], ['registry', 'Find datasets', '<p>' + link('/gene?gene=S100A8%2CTRAC%2CDDX3Y&dx=02.02&ids=53%2C44%2C243%2C246%2C204%2C52&site320=colon', 'Does a blank mean zero expression?') + ' Expand the UC projects tagged with colon and open <b>Expression coverage TSV</b>. Compare measured profiles with detections. Project tags may include several tissues.</p>' + '<p>Select a ' + link('/diseases', 'disease') + ' or filter ' + link('/datasets', 'datasets') + ' by assay and tissue. Choose 2–12 records and select <b>Compare</b>. Check shared sources before counting independent cohorts.</p>' + '<p>The ' + link('/classic#atlas', 'integrated atlas') + ' includes 23,031,807 profiles from 260 projects and 240 source groups. The 258 reference clusters cover 33 major types and 176 distinct subtype names.</p>'], ['analyses31', 'Choose an assay', '<p>' + link('/analysis', 'Study analyses') + ' lists available comparisons. Select a measured gene in ' + link('/assay?idx=1307', 'GSE55235 synovial tissue') + ' or pair two features in the ' + link('/assay?idx=1794', 'IBDome protein panel') + '. ' + link('/v31/HiMOHub31.xlsx', 'Study inventory XLSX') + ' · ' + link('/v31/methods.tsv', 'Methods TSV') + '</p>'], ['expression', 'UMAP and labels', '<p>In ' + link('/study?id=137', 'GSE207502') + ', switch annotations on the same map. Atlas types and subtypes label individual profiles. Project cell types pool Leiden clusters by their most frequent atlas type. Identical names share a color and analysis group within each level. Counts can differ across levels.</p>' + '<p>Maps preview up to 30,000 profiles. Statistics use all eligible profiles. The ' + link('/study?id=137&tab=markerplots&gene=MZB1,CD3D', 'MZB1 and CD3D marker atlas') + ' bins measured profiles. NA indicates an unmeasured gene. Zero indicates a measured gene with no counts.</p>' + details('Annotation, embedding and expression', 'For 31 types, reference Leiden clusters were named using markers. Other profiles used a weighted vote of 13 reference neighbours. Stellate cells and odontoblasts were clustered separately using all eligible profiles. Project UMAP and Leiden use up to 20,000 profiles with a ten-neighbour PCA extension. Expression uses log1p per 10,000. ' + link('/api/sc30/download?view=features', 'Features sharing symbols') + ' were summed after transformation. Combined maps and violins require all requested genes to be measured. Dot plots use gene-specific denominators.')], ['markers', 'Cell markers', '<p>' + link('/study?id=137&tab=markers', 'GSE207502 markers') + ' compare a population with other profiles in that study. Cells from one donor may be correlated. Use donor models for disease comparisons.</p>' + details('Marker statistics', 'Both groups require five measurements per feature. A two-sided Wilcoxon rank-sum test uses tie correction and BH adjustment within population. The descriptive score weights mean differences by detection and regularized dispersion. Log₂ fold change uses mean CP10K plus one and is omitted for ambiguous merged features.')], ['markers2', 'Markers by gene', '<p>Open ' + link('/gene?view=marker&gene=MZB1&dx=08.01', 'MZB1 in periodontitis') + ' and choose a population to inspect its rank. The ' + link('/v30/HiMOHub30_groups.tsv', 'population index') + ' includes groups too small for testing.</p>'], ['tools', 'Pathways and states', '<p>' + link('/study?id=0&tab=gsea', 'GSEA') + ' ranks within-study markers. Inspect leading genes, ' + link('/study?id=0&tab=tf', 'DoRothEA targets') + ' and ' + link('/study?id=137&tab=networks', 'regulatory networks') + '. ' + link('/study?id=0&tab=cci', 'Cell communication') + ' ranks candidate ligand–receptor interactions by sender and receiver expression.</p>' + '<p>' + link('/study?id=0&tab=order', 'Pseudotime') + ' orders expression states relative to the chosen start. Direction depends on that selection. Distances do not measure elapsed time.</p>' + details('Selectable trajectories', 'The largest connected component of a trimmed, symmetric 15-neighbour PCA graph uses one tissue, assay and type with ≥60 profiles. A fixed sample retains up to 3,500 profiles. Named subtypes define starts. Shortest distances from roots near the selected state centroid are rescaled to 0–1. Prespecified trajectories use separate endpoints.')], ['signatures', 'Gene signatures', '<p>Score ' + link('/study?id=137&tab=signature&gene=STAT1,ISG15,MX1', 'STAT1, ISG15 and MX1') + ' by per-cell mean or median. Uploaded lists are parsed locally and the symbols enter the server query. ' + link('/study?id=137&tab=figures', 'Study plots') + ' include profiles beyond the preview.</p>'], ['correlation', 'Correlation', '<p>Explore ' + link('/gene?view=within&gene=CD3D&dx=08.01', 'CD3D across cells within studies') + ' or ' + link('/gene?gene=MZB1&view=corr', 'MZB1 across project means') + '. Both report descriptive Pearson correlations. ' + link('/survival', 'Clinical outcomes') + ' uses separate follow-up cohorts.</p>' + details('Pair eligibility', 'Within-study rankings require 20 jointly measured profiles, ≥5 detections per gene and nonzero variance. The top 500 partners are ranked by absolute correlation. Project means require ≥10 measured profiles. Ranked partners require ≥5 projects covering ≥60% of the seed set. An explicit pair requires ≥5 projects. Its within-project coefficients require ≥5 jointly measured cells with nonconstant expression.')], ['spatial', 'Spatial data', '<p>' + link('/spatial?id=S206391-03&view=expression&gene=S100A8&example327=skin', 'Do widely detected genes also cluster in space?') + ' In GSE206391, change <b>Condition</b> between lesional and nonlesional psoriasis. Compare median detection with Moran’s I. Select a gene for section-level results. Each section has its own BH correction.</p>' + '<p>Open a ' + link('/spatial', 'section or region') + ' and check the unit before interpreting neighbourhoods. A location may represent one segmented cell or a multicellular spot. Reference weights estimate similarity. ' + link('/statistics', 'Statistics') + ' lists maps and tissue images.</p>'], ['access', 'Download data', '<p>Use ' + link('/downloads', 'Data downloads') + ' for study matrices, annotations, spatial maps and result tables. The ' + link('/validation28', 'validation workspace') + ' links replication tests to their source estimates.</p>'], ['exports', 'Seurat and AnnData', '<p>In ' + link('/study?id=137&tab=download', 'GSE207502 downloads') + ', join <b>Cell annotation key</b> by cell ID for pooled labels. H5AD and Seurat retain original cluster IDs. Use the annotations TSV for current donor codes.</p>' + '<p>Normalized expression is in H5AD X or the Seurat RNA data layer. Sparse ZIP includes R and Python readers. Use measurement masks to separate unmeasured features from measured zeros.</p>'], ['api', 'Read-only API', '<p>Study groups and summaries are available from ' + a30('/api/clinical42?id=92&view=info', 'group metadata') + ' and ' + a30('/api/clinical42?id=92&level=lineage&by=r_diagnosis', 'composition') + '.</p><p>Requests use GET with URL-encoded parameters. Study IDs are zero-based atlas indices. The browser registry uses a separate idx. Project identifiers are included in the catalogue.</p><ul>' + ['/api/browse30/catalog', '/api/sc30?view=status', '/api/sc30?view=genes&id=137', '/api/sc30?view=markers&id=137&group=subtype&index=0', '/api/sc30/download?view=cells&id=137&gene=MZB1', '/api/browse30/expression?gene=STAT1&level=subtype&dx=08.01', '/api/browse30/corr?gene=S100A8,S100A9', '/api/extra30?tab=status', '/api/spatial30?view=list', '/api/sc30?view=bulk_index'].map(s => '<li class="mono30">' + a30(s, s) + '</li>').join('') + '</ul>']];
  const list = blocks.map(([id, t]) => link('#' + id, t)).join('');
  const nav = '<aside><div style="max-height:calc(100vh - 40px);overflow-y:auto"><details id="topics149"' + (window.matchMedia('(min-width:971px)').matches ? ' open' : '') + '><summary>All topics</summary><nav aria-label="Documentation topics">' + list + '</nav></details></div></aside>';
  start30('Documentation', window.himo46.menu('docs'), '<div class="doc30">' + nav + '<div style="overflow-wrap:anywhere">' + blocks.map(([id, t, h]) => '<h2 id="' + id + '">' + t + '</h2>' + h).join('') + '</div></div>');
  Cases406.menu(document.getElementById('caseList406'));
  if (location.hash) document.getElementById(location.hash.slice(1))?.scrollIntoView();
}
async function research30() {
  ; // The catalog contains public questions only. Nothing from a chat is sent on page load.
  window.Entry346 = (() => {
    const groups = {
      "studies": [{
        "id": "sources",
        "en": ["Leave-one-out analysis", "Does S100A9 RNA change consistently across RA synovium studies?", "Leave one source out."],
        "zh": ["逐一排除研究", "类风湿关节炎滑膜中，S100A9 的 RNA 在各研究中是否一致？", "逐一排除每个研究，结果稳健吗？"],
        "version": "HiMOAgent 300"
      }, {
        "id": "spatial",
        "en": ["Spatial detection", "In GSE206391, how often is S100A8 detected in lesional vs nonlesional psoriasis skin?", "Show Moran’s I for these sections."],
        "zh": ["空间检出率", "GSE206391 银屑病皮损与非皮损皮肤中，S100A8 空间检出率有何差异？", "同一批切片的 Moran’s I 呢？"],
        "version": "HiMOAgent 336"
      }, {
        "id": "response",
        "en": ["Treatment response", "In GSE20881, does IFNG differ between responders and non-responders in the colon and terminal ileum?", "Switch to S100A8. Do the same donors contribute?"],
        "zh": ["治疗应答", "GSE20881 中，应答者与未应答者的结肠和回肠末端 IFNG 表达有何差异？", "换成 S100A8，还是同一批供者吗？"],
        "version": "HiMOAgent 321"
      }, {
        "id": "batch",
        "en": ["Shared batches", "In GSE179285, is S100A8 elevated in inflamed UC sigmoid colon versus controls?", "Compare all and shared batches."],
        "zh": ["共同批次", "GSE179285 中，溃疡性结肠炎患者发炎的乙状结肠里，S100A8 是否高于对照？", "比较所有批次与共同批次"],
        "version": "HiMOAgent 310"
      }, {
        "id": "paired",
        "en": ["Paired donors", "Do donor estimates for ISG15 agree across studies of T cells in psoriasis skin?", "What about dendritic cells?"],
        "zh": ["供者配对", "银屑病皮肤 T 细胞中，ISG15 的供者级差异在两个研究中一致吗？", "树突状细胞呢？"],
        "version": "HiMOAgent 342"
      }, {
        "id": "fibroblast",
        "en": ["Cell subtypes", "Compare POSTN in skin fibroblasts across systemic sclerosis donor studies.", "What about PI16+ fibroblasts?"],
        "zh": ["细胞亚群", "系统性硬化症皮肤成纤维细胞中，POSTN 的供者级差异在两项研究中一致吗？", "PI16⁺ 外膜样成纤维细胞呢？"],
        "version": "HiMOAgent 342"
      }],
      "explore": [{
        "id": "types",
        "en": ["Cell types", "Which cells express S100A8 in psoriasis?"],
        "zh": ["细胞类型", "银屑病中哪些细胞表达 S100A8？"]
      }, {
        "id": "donor",
        "en": ["Donor comparison", "Is S100A8 elevated in psoriasis skin versus healthy controls?"],
        "zh": ["供者比较", "与健康对照相比，银屑病皮肤的 S100A8 是否升高？"]
      }, {
        "id": "programs",
        "en": ["Shared programs", "Which programs are shared across diseases?"],
        "zh": ["共享程序", "哪些炎症程序在多种疾病中共享？"]
      }, {
        "id": "map",
        "en": ["Spatial RNA", "How does S100A8/A9 spatial localization differ in psoriasis and ulcerative colitis?"],
        "zh": ["空间转录组", "S100A8/A9 在银屑病与溃疡性结肠炎中的空间定位有何不同？"]
      }, {
        "id": "datasets",
        "en": ["Datasets", "Which single-cell studies are available for rheumatoid arthritis?"],
        "zh": ["数据集", "类风湿关节炎有哪些单细胞研究？"]
      }, {
        "id": "design",
        "en": ["Study design", "How can I test whether cell composition explains S100A8 expression in psoriasis?"],
        "zh": ["研究设计", "如何验证细胞组成能否解释银屑病中的 S100A8 表达？"]
      }]
    };
    const placeholder = () => 'Ask about a gene, disease, program or study';
    function button(key, text) {
      const b = document.createElement('button');
      b.type = 'button';
      b.textContent = text;
      b.dataset.entry346 = key;
      return b;
    }
    function mount(form, chat) {
      const root = document.querySelector('#starters66'),
        grid = root.querySelector('#examples');
      let section = 'studies';
      const head = document.createElement('div');
      head.className = 'entry346';
      const studies = button('studies', 'Study comparisons'),
        explore = button('explore', 'Atlas');
      head.append(studies, explore);
      root.querySelector('h2').replaceWith(head);
      function draw() {
        if (!root.hidden) form.elements.q.placeholder = placeholder();
        studies.setAttribute('aria-pressed', String(section === 'studies'));
        explore.setAttribute('aria-pressed', String(section === 'explore'));
        grid.replaceChildren();
        for (const item of groups[section]) {
          const [title, question] = item.en;
          const b = button(item.id, '');
          const label = document.createElement('b'),
            prompt = document.createElement('span');
          label.textContent = title;
          prompt.textContent = question;
          b.append(label, prompt);
          b.onclick = () => {
            const field = form.elements.q;
            if (field.readOnly || form.elements.mode.value !== 'research' || root.hidden) return;
            if (field.value.trim() || window.Memory66?.active()?.draft?.trim()) {
              field.focus();
              return;
            }
            if (chat.example('research', question)) form.requestSubmit();
          };
          grid.append(b);
        }
      }
      studies.onclick = () => {
        section = 'studies';
        draw();
      };
      explore.onclick = () => {
        section = 'explore';
        draw();
      };
      draw();
    }
    function follow(node, turn) {
      const d = turn.data;
      if (d.chart || d.compact || d.result.mode !== 'records' || !d.records?.length) return;
      const lang = d.scope.zh ? 'zh' : 'en';
      const item = groups.studies.find(x => x[lang][1] === turn.question && x.version === d.version);
      const reply = node.querySelector('.reply65');
      if (!item || !reply) return;
      const ask = item[lang][2];
      const next = button(item.id + '-next', ask + ' ↗');
      next.dataset.ask = '';
      next.className = 'ask68';
      next.lang = lang;
      next.onclick = () => next.dispatchEvent(new CustomEvent('ask68', {
        bubbles: true,
        detail: ask
      }));
      // Show one action on this exact starter. Subsequent replies keep their own suggestions.
      reply.querySelector('button[data-ask]')?.remove();
      reply.querySelector('.answer68')?.after(next);
    }
    return {
      mount,
      follow,
      placeholder
    };
  })();
  start30('HiMOAgent', '', '<section id="workspace66"><div class="read66" tabindex="0" aria-label="Research messages"><div id="starters66"><h2>Explore inflammation studies</h2><div class="row30 shortcuts65" id="examples"></div></div><div id="answer" role="log"></div><div id="tools66" hidden></div></div><form id="rq" class="agent65">' + sel('mode', 'Search scope', opts([['research', 'Ask HiMOAgent'], ['atlas', 'Study & gene lookup'], ['study', 'Available analyses'], ['team', 'Study evidence'], ['rules', 'Evidence tables']])) + '<label class="grow30"><textarea aria-label="Research question" maxlength="12000" rows="2" required name="q" placeholder="Which cells express MZB1 in periodontitis? How could I test this in another cohort?"></textarea></label><button class="primary">Send</button>' + HiMOResearch.online + '</form></section>');
  const f = $('#rq'),
    o = $('#tools66');
  val30(f);
  const u = f.elements,
    frag = new URLSearchParams(location.hash.slice(1));
  const seed = {};
  if (frag.has('q') || par.has('q')) seed.draft = (frag.get('q') ?? par.get('q')).slice(0, 12000);
  if (frag.has('online')) seed.online = frag.get('online') !== '0';
  const chat = Chat66.attach({
    form: f,
    mode: u.mode,
    q: u.q,
    feed: $('#answer'),
    scroll: $('#workspace66 .read66'),
    legacy: o,
    run: f.querySelector('.primary'),
    suggest: $('#starters66'),
    seed: Object.keys(seed).length ? seed : null
  });
  if (location.hash || par.has('q')) history.replaceState(null, '', ur('/research', {
    mode: u.mode.value
  }));
  const band = document.querySelector('main .band30');
  if (band) {
    band.classList.add('agentband68');
    band.querySelectorAll('nav').forEach(n => n.hidden = true);
  }
  window.Entry346.mount(f, chat);
  if ([...frag.keys()].join(',') === 'example406' && !par.size) Cases406.open(f, chat, frag.get('example406'));
  let active;
  let seq = 0;
  async function run(plan) {
    let n = ++seq,
      {
        q,
        mode
      } = Object.fromEntries(new FormData(f));
    o.textContent = 'Querying research data…';
    active?.abort();
    active = new AbortController();
    try {
      await catalog69();
      if (!plan && (mode === 'study' || mode === 'atlas' && /available (data|analys)|what can i analy[sz]|what results|有哪些分析|有什么数据/i.test(q))) return await ask31(o, q, () => n === seq);
      if (mode === 'atlas' && !plan) {
        let t = await api('intent', {
          q: query37(q)
        });
        if (n !== seq) return;
        o.innerHTML = '<div class="spread"><h2>' + e(t.title) + '</h2>' + b30(t.url, 'Open analysis', 'primary') + '</div><div id="lookup"></div>';
        if (t.rows.length) pages30($('#lookup'), t.rows, Object.fromEntries(Object.keys(t.rows[0]).map(k => [k, {
          pct: 'Detected (%)',
          measured: 'Measured profiles',
          other: 'Mean rest',
          q: 'BH q'
        }[k] || k.replaceAll('_', ' ')])), {
          gene: x => geneLink(x.gene),
          q: x => pval(x.q),
          project: x => {
            let r = cat.rows.find(t => t.project === x.project && t.sc != null);
            return r ? a30(projectURL(r), shortid(r.project)) : e(x.project);
          }
        }, 'Atlas_results');
        return;
      }
      let r = await fetch(plan ? '/api/replay29' : '/api/agent29', {
        method: 'POST',
        headers: {
          'Content-Type': 'application/json'
        },
        body: JSON.stringify(plan ? {
          plan
        } : {
          question: q,
          mode
        })
      });
      if (!r.ok) throw Error(await r.text());
      let data = await r.json();
      if (n !== seq) return;
      function v(z) {
        if (z == null) return '—';
        if (typeof z !== 'object') return /^https:\/\//.test(String(z)) ? a30(z, 'Open source') : e(disp(z));
        if (Array.isArray(z) && z.every(t => typeof t !== 'object')) return z.map(v).join(' · ');
        return '<dl class="results30">' + Object.entries(z).map(([k, t]) => '<dt>' + e(k.replaceAll('_', ' ')) + '</dt><dd>' + v(t) + '</dd>').join('') + '</dl>';
      }
      o.innerHTML = '<p>' + e(data.error ? 'No validated result. Check the question or select a different search scope.' : data.trace.map(t => t.role).join(' → ') || data.mode) + '</p>' + data.results.map((t, i) => '<h3>' + e(data.plan[i].tool) + ' · ' + e(data.sources[i]) + '</h3>' + v(t)).join('') + '<div class="row30"><button id="replay">Recalculate</button><button id="json">Download evidence</button></div>';
      $('#replay').disabled = !data.plan.length;
      $('#replay').onclick = () => run(data.plan);
      $('#json').onclick = () => dl('HiMOAgent_' + data.version + '.json', JSON.stringify(data, null, 2), 'application/json');
    } catch (error) {
      if (n === seq) {
        const s = o.querySelector('.state65');
        if (s) s.textContent = error.message;else err30(o, error);
      }
    }
  }
  f.onsubmit = ev => {
    ev.preventDefault();
    if (u.mode.value === 'research') chat.send();else run();
  };
  if (f.elements.q.value && ['atlas', 'study'].includes(f.elements.mode.value)) await run();
}

// Only the original-strata analyses use the earlier donor assignments.
function revised208(s) {
  return s && ['geo_donor_field', 'geo_subject_codes'].includes(s.donor_source);
}
function donorScope208(anchor, id) {
  const s = cat.studies[id];
  if (!anchor || !revised208(s)) return;
  const box = document.createElement('section');
  box.className = 'scope208';
  box.setAttribute('aria-label', 'Donor coverage');
  const counts = (title, c, n) => {
    const line = document.createElement('div');
    const label = document.createElement('strong');
    label.textContent = title;
    line.append(label, ' · ' + fmt(c) + ' donor codes · ' + fmt(n) + ' linked profiles');
    box.append(line);
  };
  counts('Original', s.original_donors, s.original_linked);
  counts('Current', s.donors, s.linked);
  const row = document.createElement('div');
  row.className = 'row30';
  row.append(s.donor_source === 'geo_donor_field' ? 'Updated from the GEO donor field' : 'Updated from subject codes in GEO sample titles');
  const link = (text, params) => {
    const a = document.createElement('a');
    a.href = studyURL(id, params);
    a.textContent = text;
    row.append(a);
  };
  link('Composition by donor', {
    tab: 'composition',
    metric: 'pooled',
    group: 'lineage',
    by: 'donor'
  });
  if (s.contrasts) link('Expression comparisons', {
    tab: 'genes'
  });
  box.append(row);
  anchor.before(box);
}
async function donorPairs208(root, id, tab, params) {
  const s = cat.studies[id];
  if (!revised208(s)) return donors17(root, id, tab, params);
  const original = await api17('groups', {
    id
  });
  if (!Array.isArray(original.contrasts) || original.contrasts.length) return donors17(root, id, tab, params);
  // A negative result here concerns the original strata alone. Check the
  // current fitted comparisons independently, never infer pairs from codes.
  const note = document.createElement('p');
  note.className = 'meta17';
  note.textContent = 'No eligible paired comparison in the original strata.';
  root.replaceChildren(note);
  donorScope208(note, id);
  if (!s.contrasts) return;
  const d = await get(ur('/api/donor15', {
    id,
    view: 'info'
  }));
  if (String(d?.id) !== String(id) || !Array.isArray(d.contrasts)) return;
  for (const c of d.contrasts) {
    if (!c.paired || !Number.isSafeInteger(c.n_case) || c.n_case < 1 || c.n_case !== c.n_ref) continue;
    const msg = document.createElement('p');
    msg.className = 'paired208';
    msg.textContent = 'Current comparison · ' + c.case + ' vs ' + c.ref + ' · ' + fmt(c.n_case) + ' paired donors';
    root.append(msg);
  }
}
async function studyOverview30(root, id, f) {
  const [a, v] = await Promise.all([get('/api/sc30?view=info&id=' + id), get('/api/results17?view=groups&id=' + id)]);
  const pct = x => x == null || !Number.isFinite(+x) ? '—' : disp(x) + '%';
  root.innerHTML = '<div class="row30">' + b30('/api/browse30/brief?id=' + id + '&format=pdf', 'Download study PDF', 'primary') + b30(dlsc(id, 'cells'), 'Cell metadata & QC') + b30(dlsc(id, 'h5ad'), 'H5AD') + b30(dlsc(id, 'genes'), 'Gene list') + b30(dlsc(id, 'all_markers'), 'All marker groups') + b30(ur('/research', {
    q: 'Show ' + cat.studies[id].lineage[0] + ' markers in ' + srow(id).project
  }), 'Ask HiMOAgent') + '</div><br><div class="split30"><div><img style="width:100%" src="/api/browse30/brief?id=' + id + '" alt="Project UMAP, cell composition and representative marker expression"></div><div><h2>Study profile</h2>' + table30({
    field: 'Measure',
    value: 'Value'
  }, Object.entries({
    'Single cells': a.cells,
    'Single nuclei': a.nuclei,
    'Matrix units': a.units,
    'Profiles linked to donors': a.linked,
    'Donor codes': a.donor_codes,
    'Median detected features': a.median_detected_genes,
    'Median mitochondrial fraction': pct(a.median_mt_percent),
    'Measured genes': a.measured_genes,
    'Genes shared across units': a.shared_genes,
    'UMAP fit': a.landmarks,
    'UMAP projected': a.profiles - a.landmarks,
    'Cell type marker tests': a.lineage_tests,
    'Subtype marker tests': a.subtype_tests,
    'Cluster marker tests': a.local_tests
  }).map(([field, value]) => ({
    field,
    value
  }))) + '</div></div><h2>Group comparisons</h2><div id="groups42"></div><h2>Original study strata</h2><div id="grp"></div><h2 style="margin-top:25px">Representative markers</h2><div class="bar30">' + group30(f.fields, 'group', true) + '<div id="mrp"></div></div><div id="mro"></div>';
  await groupLinks42($('#groups42'), id);
  donorScope208($('#grp'), id);
  pages30($('#grp'), v.groups, {
    tissue: 'Tissue',
    disease: 'Condition',
    reference: 'Reference',
    modality: 'Material',
    treatment: 'Treatment',
    inflammation: 'Inflammation',
    profiles: 'Profiles',
    donors: 'Original donor codes'
  }, {}, 'Study_groups_' + id, 8);
  const sel = $('select[name=group]');
  async function draw(pg = 0) {
    const t = await api('overview', {
      id,
      group: sel.value,
      offset: pg * 15
    });
    $('#mrp').innerHTML = pager30(t.count, pg, 15);
    all('[data-page]', $('#mrp')).forEach(b => b.onclick = () => draw(+b.dataset.page));
    matrix30($('#mro'), t.rows.map(x => ({
      ...x,
      row: x.label,
      col: x.gene,
      measured: x.n
    })), 'dot', 'mean', 'Study_' + id + '_markers');
    $('#mro').insertAdjacentHTML('beforeend', '<p>Positive markers by expression difference, detection and dispersion · ' + a30(studyURL(id, {
      tab: 'markers',
      group: sel.value
    }), 'All ranks and adjusted P values') + '</p>');
  }
  sel.onchange = () => draw();
  await draw();
}
async function maps30(root, id) {
  const d = await api('maps', {
    id
  });
  const fields = {
    lineage: 'Cell type',
    subtype: 'Subtype',
    local: 'Project cell type',
    unit: 'Source matrix',
    arm: 'Group',
    donor: 'Donor',
    reference: 'Reference',
    sex: 'Sex',
    disease: 'Disease',
    modality: 'Technology',
    sample: 'Sample',
    tissue: 'Tissue',
    inflammation: 'Inflammation',
    treatment: 'Treatment'
  };
  const label = s => s === 'composition_ring' ? 'Composition · ring' : s === 'composition_bar' ? 'Composition · comparison' : fields[s.slice(5)] || s;
  root.innerHTML = '<div class="bar30">' + sel('sheet', 'Study plot', opts([['compare42', 'Interactive group comparison ↗'], ...d.images.map(s => [s, label(s)])])) + b30(dlsc(id, 'figures'), 'Study plots ZIP', 'primary') + b30('/api/browse30/brief?id=' + id + '&format=pdf', 'Study PDF') + '<a class="b30" download id="imdl">Download PNG</a><span>' + fmt(d.profiles) + ' profiles · ' + d.dpi + ' dpi</span></div><div class="chart30"><img style="max-width:100%;max-height:790px;display:block;margin:auto" id="pic30"></div>';
  const select = $('select[name=sheet]');
  select.value = d.images[0];
  const current = el('div');
  root.append(current);
  if ([...d.images, 'compare42'].includes(par.get('sheet'))) select.value = par.get('sheet');
  function show() {
    const name = select.value,
      u = ur('/api/browse30/image', {
        id,
        name
      });
    const comp = name === 'compare42';
    current.hidden = !comp;
    $('#pic30').parentNode.hidden = comp;
    $('#imdl').hidden = comp;
    if (comp) {
      location.href = studyURL(id, {
        tab: 'composition'
      });
      return;
    }
    history.replaceState(null, '', studyURL(id, {
      tab: 'figures',
      sheet: name
    }));
    $('#imdl').href = u;
    $('#imdl').download = 'HiMOHub_' + id + '_' + name + '.png';
    $('#pic30').src = u;
    $('#pic30').alt = label(name);
  }
  select.onchange = show;
  show();
}
async function programCompare69() {
  const apiData = await get('/api/programs69');
  const {
    rows,
    programs
  } = apiData;
  const byId = id => document.getElementById('pc69' + id);
  const ids = Object.keys(programs),
    dxs = cat.diseases.filter(d => cat.contexts.includes(d.disease_id)).sort((a, b) => a.label.localeCompare(b.label));
  const sites = k => [...new Set(rows.filter(r => r.dx === k).map(r => r.site))];
  const siteLabel = s => s === 'Intestine_unspecified' ? 'Intestine (unspecified)' : s.replaceAll('_', ' ');
  const group = side => '<div class="pcPair">' + sel('dx' + side, 'Disease ' + side, opts(dxs.map(d => [d.disease_id, d.label + ' (' + d.ab + ')']))) + sel('site' + side, 'Tissue', '') + '</div>';
  const tnum = n => n === null || n === undefined ? '—' : n === 0 ? '0' : n < .001 ? n.toExponential(2) : (v => {
    for (let digits = 3; digits <= 17; digits++) {
      const out = Number(v.toPrecision(digits));
      if (out !== 0.05 || v === 0.05) return String(out);
    }
    return String(v);
  })(n);
  const actions = '<button id="pc69share" type="button">Copy link</button><button id="pc69save" type="button">All-reference TSV</button>';
  start30('Compare inflammatory programs', window.hub58.section(), '<section id="pc69"><form id="pc69settings">' + group('A') + '<button type="button" id="pc69swap" aria-label="Swap disease and tissue selections" title="Swap">⇄</button>' + group('B') + '</form>' + '<div class="pcLine"><div><b>Bulk RNA &amp; microarray</b> · Each tissue vs its own reference</div><div>' + actions + '</div></div>' + '<div class="pcBody"><div class="pcMain"><div class="pcTools"><input type="search" id="pc69filter" placeholder="Program or gene" aria-label="Filter by program name or gene symbol" maxlength="90"><select id="pc69match" aria-label="Filter by direction"></select></div>' + '<div id="pc69summary" role="status"></div><div id="pc69list"></div></div>' + '<aside id="pc69details" aria-label="Selected program"></aside></div>' + '<details class="pcMethods"><summary>Analysis and coverage</summary><p>Arrows show the direction reproduced in at least two source groups (BH q &lt; 0.05 across 2,629 tests). Each group contributes its largest eligible comparison. The test uses the second smallest one-sided P value for each direction, adjusted for the number of sources and both directions. A dash indicates q ≥ 0.05. Comparing two directions does not test for a difference between diseases.</p><p>Of 85 atlas programs, 77 had replication tests in at least one tissue. An empty result marked “Not tested” means that setting has no eligible replication test. The plots show study-specific differences in standardized program scores with 95% t intervals. Paired studies use within-pair differences. Other studies use linear regression with HC3 standard errors. Source q values cover 12,671 program-by-contrast tests. Study records list controls, units and covariates. Sources can contribute to multiple settings.</p></details></section>');
  document.querySelector('.tabs58')?.classList.add('compareMenu69');
  const form = byId('settings'),
    [da, sa, db, sb] = ['dxA', 'siteA', 'dxB', 'siteB'].map(key => form.elements[key]);
  const query = byId('filter'),
    match = byId('match'),
    details = byId('details'),
    list = byId('list');
  form.onsubmit = ev => ev.preventDefault();
  function initSites(dxInput, siteInput, requested) {
    const values = sites(dxInput.value);
    siteInput.innerHTML = opts(values.map(x => [x, siteLabel(x)]));
    siteInput.value = values.includes(requested) ? requested : values[0];
  }
  const fromKey = k => dxs.find(d => d.disease_id === k || d.ab.toUpperCase() === k?.toUpperCase())?.disease_id;
  let selected = Object.hasOwn(programs, par.get('program')) ? par.get('program') : ids.find(id => programs[id].name === par.get('program'));
  // A direct program search must display the requested program, including rare ones.
  const candidates = selected && !par.has('a') && !par.has('b') ? rows.filter(r => r.family === selected).sort((x, y) => y.blocks - x.blocks || x.dx.localeCompare(y.dx) || x.site.localeCompare(y.site)) : [];
  const first = candidates.find(r => r.dx === '06.01' && r.site === 'Skin') || candidates[0];
  const second = candidates.find(r => r !== first && r.dx === '02.02' && r.site === 'Colon') || candidates.find(r => r !== first && r.site === first.site) || candidates.find(r => r !== first && r.dx !== first.dx) || candidates[1];
  da.value = fromKey(par.get('a')) || first?.dx || '06.01';
  initSites(da, sa, par.get('siteA') || first?.site);
  const preferred = dxs.find(d => d.disease_id !== da.value && sites(d.disease_id).includes(sa.value))?.disease_id;
  db.value = fromKey(par.get('b')) || second?.dx || (par.has('a') && preferred ? preferred : da.value === '02.02' ? '06.01' : '02.02');
  initSites(db, sb, par.get('siteB') || second?.site || sa.value);
  const single80 = () => da.value === db.value && sa.value === sb.value;
  let healthy80 = par.get('ref80') === 'healthy',
    secondary80 = par.get('programB') || '';
  let lastPrimary80,
    unavailable80 = '';
  const current80 = family => rows.find(t => t.dx === da.value && t.site === sa.value && t.family === family);
  function differ() {
    if (!single80()) secondary80 = '';
    unavailable80 = '';
    if (secondary80 && !current80(secondary80)) {
      unavailable80 = secondary80;
      secondary80 = '';
    }
  }
  differ();
  query.value = (par.get('q') || '').slice(0, 90);
  if ((!single80() || !selected) && par.has('program') && !query.value && (!selected || !rows.some(r => r.family === selected && (r.dx === da.value && r.site === sa.value || r.dx === db.value && r.site === sb.value)))) query.value = par.get('program').slice(0, 90);
  let groupFilter = par.get('show') || 'all',
    shown = [],
    run = 0,
    exported = [],
    cache = new Map();
  const pick = (key, site) => new Map(rows.filter(r => r.dx === key.value && r.site === site.value).map(r => [r.family, r]));
  let donorView = Donor70.comparison(sync);
  const arrow = r => !r ? 'Not tested' : r.q >= .05 ? '—' : r.direction === 1 ? '↑' : '↓';
  const sign = r => r && r.q < .05 ? r.direction : 0;
  const cell = r => r ? '<span class="pcSign pc' + (sign(r) > 0 ? 'Up' : sign(r) < 0 ? 'Down' : 'None') + '"><b>' + arrow(r) + '</b> ' + tnum(r.q) + '</span>' : '<span>Not tested</span>';
  const label = (d, s) => dx[d.value].ab + ' · ' + siteLabel(s.value);
  function sync() {
    remember146(ur('/program-compare', {
      a: da.value,
      siteA: sa.value,
      b: db.value,
      siteB: sb.value,
      program: selected || '',
      programB: secondary80,
      ref80: healthy80 ? 'healthy' : '',
      q: query.value.trim(),
      show: groupFilter === 'all' ? '' : groupFilter,
      ...donorView.params()
    }));
    syncMembers85();
  }
  function syncMembers85() {
    if (!single80()) return;
    for (const link of details.querySelectorAll('.pcGenes a[data-member85]')) {
      const gene = link.dataset.member85;
      link.href = ur('/gene', {
        gene,
        dx: da.value,
        view: 'donor',
        site70: sa.value,
        category: healthy80 ? 'healthy' : '',
        from70: location.pathname + location.search
      });
      link.title = 'Open ' + gene + ' donor models in ' + sa.value + (healthy80 ? ' with explicitly healthy controls' : '');
    }
  }
  function download(name, rows) {
    const clean = v => String(v ?? '').replace(/[\t\r\n]/g, ' ').replace(/^[=+@]|^-(?![.0-9])/, "'$&");
    const blob = new Blob([rows.map(row => row.map(clean).join('\t')).join('\n') + '\n'], {
      type: 'text/tab-separated-values;charset=utf-8'
    });
    const link = document.createElement('a');
    link.href = URL.createObjectURL(blob);
    link.download = 'HiMOHub_' + name + '.tsv';
    link.click();
    setTimeout(() => URL.revokeObjectURL(link.href), 3000);
  }
  function render() {
    const a = pick(da, sa),
      b = pick(db, sb);
    const key = query.value.trim().toUpperCase();
    const choices = ids.filter(id => a.has(id) || b.has(id)).map(id => {
      const left = a.get(id),
        right = b.get(id),
        x = sign(left),
        y = sign(right);
      const kind = x * y < 0 ? 'opposite' : x === 1 && y === 1 ? 'up' : x === -1 && y === -1 ? 'down' : !left || !right ? 'missing' : x || y ? 'one' : 'neither';
      return {
        id,
        left,
        right,
        kind
      };
    }).filter(({
      id
    }) => !key || id.includes(key) || programs[id].name.toUpperCase().includes(key) || programs[id].genes.some(g => g.toUpperCase() === key));
    if (single80()) for (const row of choices) {
      row.right = null;
      row.kind = sign(row.left) === 1 ? 'up' : sign(row.left) === -1 ? 'down' : 'neither';
    }
    const categories = single80() ? {
      all: 'All programs',
      up: 'Higher',
      down: 'Lower',
      neither: 'q ≥ 0.05'
    } : {
      all: 'All programs',
      up: 'Both higher',
      down: 'Both lower',
      opposite: 'Opposite',
      one: 'One q < 0.05',
      neither: 'Neither q < 0.05',
      missing: 'Tested in one'
    };
    if (!Object.hasOwn(categories, groupFilter)) groupFilter = 'all';
    match.innerHTML = opts(Object.entries(categories).map(([k, label]) => [k, label + ' (' + choices.filter(r => k === 'all' || k === r.kind).length + ')']));
    match.value = groupFilter;
    const order = {
      opposite: 0,
      up: 1,
      down: 2,
      one: 3,
      neither: 4,
      missing: 5
    };
    const rank = r => Math.max(r.left?.q || 0, r.right?.q || 0);
    shown = choices.filter(r => groupFilter === 'all' || r.kind === groupFilter).sort((l, r) => order[l.kind] - order[r.kind] || rank(l) - rank(r) || l.id.localeCompare(r.id));
    const absent146 = single80() && !key && groupFilter === 'all' && selected && Object.hasOwn(programs, selected) && !a.has(selected);
    const entry = absent146 ? {
      id: selected,
      unavailable146: true
    } : shown.find(r => r.id === selected) || shown[0];
    selected = entry?.id;
    byId('summary').textContent = shown.length + ' shown · ' + (single80() ? '' : shown.filter(r => r.left && r.right).length + ' tested in both · ') + 'All references · Replication q < 0.05';
    byId('save').disabled = !entry;
    const heading80 = '<th>' + e(label(da, sa)) + '<br>q</th>' + (single80() ? '' : '<th>' + e(label(db, sb)) + '<br>q</th>');
    list.innerHTML = entry ? '<table><thead><tr><th>Program</th>' + heading80 + '</tr></thead><tbody>' + shown.map(r => '<tr data-pc="' + r.id + '"><td><button type="button" aria-pressed="' + (r.id === selected) + '">' + e(programs[r.id].name) + '</button></td><td>' + cell(r.left) + '</td>' + (single80() ? '' : '<td>' + cell(r.right) + '</td>') + '</tr>').join('') + '</tbody></table>' : '<p>No programs match these filters. <button id="pc69reset">Clear filters</button></p>';
    if (!entry) byId('reset').onclick = () => {
      push146 = true;
      query.value = '';
      groupFilter = 'all';
      render();
    };
    const row = list.querySelector('button[aria-pressed="true"]')?.closest('tr');
    list.scrollTop = row && row.offsetTop > list.clientHeight - 42 ? row.offsetTop - 85 : 0;
    activate(entry);
  }
  function moreSettings(id) {
    const values = rows.filter(t => t.family === id).sort((a, b) => a.q - b.q || a.dx.localeCompare(b.dx) || a.site.localeCompare(b.site));
    const matches = (t, d, s) => t.dx === d.value && t.site === s.value;
    const choose = (t, side) => '<button type="button" data-setting="' + e(t.dx) + '" data-tissue="' + e(t.site) + '" data-target="' + side + '" aria-label="' + e((single80() ? side === 'A' ? 'View ' : 'Compare with ' : 'Set ' + side + ' to ') + dx[t.dx].label + ' ' + siteLabel(t.site)) + '">' + (single80() ? side === 'A' ? 'View' : 'Compare' : side) + '</button>';
    return '<details class="pcAcross"><summary>All settings · all references (' + values.length + ')</summary><div class="pcLine"><span>' + (single80() ? 'View or compare a setting' : 'Choose a row for A or B') + '</span><button type="button" id="pc69all">All settings TSV</button></div><div class="pcSettingsTable"><table><thead><tr><th>Setting</th><th>q</th><th>Set</th></tr></thead><tbody>' + values.map(t => '<tr><td>' + e(dx[t.dx].label) + ' · ' + e(siteLabel(t.site)) + '</td><td>' + cell(t) + '</td><td>' + (matches(t, db, sb) ? single80() ? '<b>Current</b>' : '<b>B</b>' : matches(t, da, sa) ? '<b>A</b>' : choose(t, 'A') + choose(t, 'B')) + '</td></tr>').join('') + '</tbody></table></div></details>';
  }
  function browseSettings() {
    details.querySelector('.pcAcross').onclick = ev => {
      const button = ev.target.closest('button');
      if (!button) return;
      if (button === byId('all')) {
        const all = rows.filter(t => t.family === selected).sort((a, b) => a.q - b.q || a.dx.localeCompare(b.dx) || a.site.localeCompare(b.site));
        download(selected + '_settings', [['program_id', 'program', 'disease', 'tissue', 'source_groups', 'case_units', 'reference_units', 'p', 'q', 'replication_result'], ...all.map(t => [t.family, programs[t.family].name, dx[t.dx].label, t.site, t.blocks, t.case, t.ref, t.p, t.q, sign(t) > 0 ? 'higher' : sign(t) < 0 ? 'lower' : 'not significant'])]);
        return;
      }
      const {
        setting,
        tissue,
        target
      } = button.dataset;
      if (!setting) return;
      const [d, s] = target === 'A' ? [da, sa] : [db, sb];
      push146 = true;
      if (single80()) {
        if (target === 'A') {
          da.value = setting;
          initSites(da, sa, tissue);
          solo146();
        } else setB146(setting, tissue);
      } else {
        d.value = setting;
        initSites(d, s, tissue);
      }
      differ();
      groupFilter = 'all';
      render();
      details.querySelector('h2').focus({
        preventScroll: true
      });
      details.scrollIntoView({
        block: 'nearest'
      });
    };
  }
  function forest(sources, max) {
    const y = i => 16 + i * 29,
      h = 29 * sources.length + 31,
      sx = x => 95 + 84 * x / max;
    const fmt = x => Number(x).toFixed(2);
    let graph = '<svg width="100%" height="' + h + '" viewBox="0 0 448 ' + h + '" role="group" aria-label="Standardized effects with 95 percent confidence intervals"><line x1="95" x2="95" y1="1" y2="' + (h - 27) + '" stroke="#516b87" stroke-dasharray="3 3"/>';
    graph += sources.map((r, i) => {
      const c = r.effect > 0 ? '#c14c30' : '#1c6599';
      return '<a href="' + e(sourceLink80(r)) + '" aria-label="' + e('Open ' + r.project) + '"><g transform="translate(0,' + y(i) + ')"><title>' + e(r.project) + ' · ' + e(r.group1) + ' vs ' + e(r.group0) + ' · ' + fmt(r.effect) + ' [' + fmt(r.lo) + ', ' + fmt(r.hi) + ']</title><line x1="' + sx(r.lo) + '" x2="' + sx(r.hi) + '" y1="0" y2="0" stroke="' + c + '" stroke-width="2"/><circle cx="' + sx(r.effect) + '" cy="0" r="4" fill="' + c + '"/><text x="193" y="4">' + e(r.project.split('/').at(-1)) + '</text><text x="442" y="4" text-anchor="end">' + fmt(r.effect) + ' [' + fmt(r.lo) + ', ' + fmt(r.hi) + ']</text></g></a>';
    }).join('');
    return graph + [-max, 0, max].map(v => '<text x="' + sx(v) + '" y="' + (h - 10) + '" text-anchor="' + (v < 0 ? 'start' : v > 0 ? 'end' : 'middle') + '">' + fmt(v) + '</text>').join('') + '</svg>';
  }
  function sourceLink80(r) {
    const back = new URL(location.href);
    for (const key of ['layer', 'gene', 'category', 'level', 'pop70']) back.searchParams.delete(key);
    return ur('/assay', {
      idx: r.id,
      from70: back.pathname + back.search
    });
  }
  function sourcePanel80(plots, settings, blocks, n, entry) {
    const single = single80();
    const hasHealth = x => /\bhealthy\b/i.test(x.group0);
    for (const [i, block] of blocks.entries()) {
      if (['case', 'ref'].some(field => block.reduce((sum, x) => sum + x[field], 0) !== settings[i][field]) || block.length !== settings[i].blocks || new Set(block.map(x => x.block)).size !== block.length || block.some(x => typeof x.group0 !== 'string' || typeof x.group1 !== 'string' || ![x.effect, x.lo, x.hi, x.p, x.q].every(Number.isFinite) || x.q < 0 || x.q > 1 || x.p < 0 || x.p > 1)) {
        throw Error('Source estimates do not match this selection.');
      }
    }
    function controls() {
      let html = '<div class="toolbar80">';
      if (single) {
        const second = rows.filter(t => t.dx === da.value && t.site === sa.value && t.family !== selected).map(t => [t.family, programs[t.family].name]).sort((a, b) => a[1].localeCompare(b[1]));
        html += '<label>Second program in this tissue<select id="programB80">' + opts(second, 'One program') + '</select></label>';
      }
      return html + '<label>Source studies<select id="ref80">' + options([['all', 'All references'], ['healthy', 'Explicitly healthy references']]) + '</select></label><button type="button" class="ask80">Ask HiMOAgent</button></div>' + (unavailable80 ? '<p role="alert">The second program was not tested in this setting.</p>' : '') + '<div class="results80"></div>';
    }
    function matched(sources) {
      if (sources.length < 2) return '';
      const pairs = sources[0].map(l => [l, sources[1].find(r => r.block === l.block)]).filter(p => p[1]);
      if (!pairs.length) return single ? '<div class="matched80">No shared source groups.</div>' : '';
      const label = pairs.length + ' shared source group' + (pairs.length === 1 ? '' : 's');
      const details = '<details class="pcShared"><summary>' + label + '</summary>' + pairs.map(([l, r]) => '<div>' + e(l.project) + ' ↔ ' + e(r.project) + '</div>').join('') + '</details>';
      if (!single) return details;
      const columns = ['block', 'project', 'contrast', 'group1', 'group0', 'unit', 'case', 'ref'];
      const shared = pairs.filter(([l, r]) => columns.every(field => l[field] === r[field]));
      const count = sign => {
        const agree = shared.filter(([l, r]) => sign * l.effect > 0 && sign * r.effect > 0);
        return agree.length + ' (' + agree.filter(([l, r]) => l.q < .05 && r.q < .05).length + ' at q &lt; 0.05 for both)';
      };
      return details + '<div class="matched80"><strong>' + shared.length + ' matched contrast' + (shared.length === 1 ? '' : 's') + '</strong>' + (shared.length ? '<span>Both higher ' + count(1) + '</span><span>Both lower ' + count(-1) + '</span>' : '') + '</div>';
    }
    function study(x) {
      return '<div class="pcStudy">' + a30(sourceLink80(x), x.project.split('/').at(-1)) + '<span>' + e(x.assay) + ' · P = ' + tnum(x.p) + ' · q = ' + tnum(x.q) + '</span><div>' + e(x.group1) + ' (' + x.case + ') vs ' + e(x.group0) + ' (' + x.ref + ') · ' + e(siteLabel(x.unit)) + (x.covariates === 'none' ? '' : x.covariates === 'pair' ? ' · paired' : ' · adjusted for ' + e(x.covariates.replaceAll('+', ', '))) + '</div></div>';
    }
    function tally(sources) {
      const up = sources.filter(x => x.effect > 0),
        down = sources.filter(x => x.effect < 0);
      const passes = values => values.filter(x => x.q < .05).length;
      return '<div class="tally80"><span class="pcUp"><b>' + up.length + ' higher</b> · ' + passes(up) + ' at q &lt; 0.05</span><span class="pcDown"><b>' + down.length + ' lower</b> · ' + passes(down) + ' at q &lt; 0.05</span></div>';
    }
    function result(sources, row, max) {
      const program = programs[row.family],
        name = dx[row.dx].label + ' · ' + siteLabel(row.site);
      const heading = single && secondary80 ? program.name + ' · ' + name : name;
      const summary = healthy80 ? sources.length + ' of ' + row.blocks + ' source groups with a healthy reference' : row.blocks + ' source groups · ' + row.case + ' vs ' + row.ref + ' units · Replication q = ' + tnum(row.q);
      const body = sources.length ? tally(sources) + '<div class="pcForest">' + forest(sources, max) + '</div>' + '<details><summary>Study records (' + sources.length + ')</summary>' + sources.map(study).join('') + '</details>' : '<p class="empty80">No reference is explicitly labeled healthy.</p>';
      const compare = single ? '' : '<button type="button" class="compare80" aria-label="Compare programs in ' + e(name) + '" data-dx="' + e(row.dx) + '" data-site="' + e(row.site) + '">Compare programs in ' + e(siteLabel(row.site)) + '</button>';
      return '<section data-program="' + e(row.family) + '"><h3>' + e(heading) + '</h3><div class="summary80">' + summary + '</div>' + body + compare + '</section>';
    }
    function refresh() {
      if (n !== run || !plots.isConnected) return;
      const sources = blocks.map(a => healthy80 ? a.filter(hasHealth) : a);
      const max = Math.max(.01, ...sources.flat().flatMap(x => [Math.abs(x.lo), Math.abs(x.hi)]));
      const note = healthy80 ? 'Only references labeled “healthy” are shown. Counts use each source test’s q. The program table retains all references.' : 'Higher and lower compare each case group with its named reference. Counts use each source test’s q.';
      const target = plots.querySelector('.results80');
      target.innerHTML = '<p class="note80">' + note + '</p>' + matched(sources) + sources.map((a, i) => result(a, settings[i], max)).join('') + '<button type="button" id="pc69sources">Source estimates TSV</button>';
      for (const button of target.querySelectorAll('.compare80')) button.onclick = () => {
        if (n !== run) return;
        push146 = true;
        da.value = db.value = button.dataset.dx;
        initSites(da, sa, button.dataset.site);
        initSites(db, sb, button.dataset.site);
        groupFilter = 'all';
        differ();
        render();
        const heading = details.querySelector('h2');
        heading?.focus({
          preventScroll: true
        });
        details.scrollIntoView({
          block: 'start'
        });
      };
      exported = [];
      for (const [i, a] of sources.entries()) {
        const row = settings[i],
          name = programs[row.family].name;
        for (const x of a) exported.push([row.family, name, dx[row.dx].label, row.site, healthy80 ? '' : row.q, x.project, x.assay, x.contrast, x.comparison, x.block, x.role, x.group1, x.group0, x.unit, x.covariates, x.case, x.ref, x.effect, x.lo, x.hi, x.p, x.q, x.features, row.q, healthy80 ? 'healthy' : 'all']);
      }
      const save = byId('sources');
      save.disabled = !exported.length;
      save.onclick = () => {
        if (n !== run) return;
        const name = selected + (secondary80 ? '_' + secondary80 : '') + (healthy80 ? '_healthy' : '') + '_effects';
        download(name, [['program_id', 'program', 'disease', 'tissue', 'recurrence_q', 'project', 'assay', 'contrast_id', 'contrast', 'source_group', 'study_role', 'case_label', 'reference_label', 'unit', 'covariates', 'case_units', 'reference_units', 'standardized_effect', 'ci_low', 'ci_high', 'p', 'source_test_q', 'features', 'all_references_recurrence_q', 'reference_filter'], ...exported]);
      };
      if (!plots.hidden) {
        const scope = {
          kind: 'bulk',
          a: da.value,
          siteA: sa.value,
          b: db.value,
          siteB: sb.value,
          program: selected
        };
        if (secondary80) scope.programB = secondary80;
        const cap = [selected, secondary80, label(da, sa), single ? '' : label(db, sb)].filter(Boolean).join(' · ');
        View71.set(plots, scope, cap, () => n === run && !plots.hidden && save.isConnected);
      }
    }
    plots.innerHTML = controls();
    const ref = $('#ref80');
    ref.value = healthy80 ? 'healthy' : 'all';
    ref.onchange = () => {
      if (n !== run) return;
      push146 = true;
      healthy80 = ref.value === 'healthy';
      sync();
      refresh();
    };
    if (single) {
      const second = $('#programB80');
      second.value = secondary80;
      second.onchange = () => {
        if (n !== run) return;
        unavailable80 = '';
        push146 = true;
        secondary80 = second.value;
        activate(entry).then(() => {
          if (n + 1 === run) $('#programB80')?.focus({
            preventScroll: true
          });
        });
      };
    }
    plots.querySelector('.ask80').onclick = () => window.askBulk80();
    refresh();
  }
  async function activate(r) {
    const n = ++run;
    if (single80()) donorView.reset();
    if (r?.unavailable146) secondary80 = '';
    if (lastPrimary80 && lastPrimary80 !== r?.id || secondary80 === r?.id || !r) secondary80 = '';
    lastPrimary80 = r?.id;
    byId('swap').disabled = single80() && !secondary80;
    selected = r?.id;
    sync();
    window.selectedProgram69 = selected;
    for (const tr of list.querySelectorAll('[data-pc]')) tr.querySelector('button').setAttribute('aria-pressed', String(tr.dataset.pc === selected));
    exported = [];
    if (r?.unavailable146) {
      donorView.reset();
      details.innerHTML = '<h2 tabindex="-1">' + e(programs[r.id].name) + '</h2><p id="notested146" role="status">No replication test in ' + e(dx[da.value].label) + ' · ' + e(siteLabel(sa.value)) + '.</p>' + moreSettings(r.id);
      browseSettings();
      return;
    }
    if (!r) {
      details.innerHTML = '';
      donorView.reset();
      sync();
      return;
    }
    const info = programs[selected],
      g = info.genes;
    details.innerHTML = '<h2 tabindex="-1">' + e(info.name) + '</h2><div class="pcLine">' + a30(ur('/replication', {
      tab: 'catalog',
      program: info.name
    }), 'Program evidence') + '<details><summary>' + g.length + ' genes</summary><div class="pcGenes">' + g.map(name => '<button type="button" class="member70" data-member="' + e(name) + '">' + e(name) + '</button>').join(' ') + '</div></details></div>' + moreSettings(selected) + '<p class="pcText">Standardized difference (95% CI) · Case − reference</p><div id="pc69plots" role="status">Loading source estimates…</div>';
    browseSettings();
    const plots = byId('plots');
    if (single80()) {
      for (const button of details.querySelectorAll('.member70')) {
        const gene = button.dataset.member;
        const link = el('a', e(gene));
        link.dataset.member85 = gene;
        button.replaceWith(link);
      }
      syncMembers85();
    } else donorView.render(details, plots, selected, info, query.value.trim(), [{
      dx: da.value,
      site: sa.value
    }, {
      dx: db.value,
      site: sb.value
    }]);
    try {
      const settings = single80() ? [r.left, current80(secondary80)].filter(Boolean) : [r.left, r.right].filter(Boolean);
      const blocks = await Promise.all(settings.map(row => {
        const u = ur('/api/source69', {
          dx: row.dx,
          site: row.site,
          program: row.family
        });
        if (!cache.has(u)) {
          if (cache.size >= 100) cache.delete(cache.keys().next().value);
          const task = get(u).catch(error => {
            if (cache.get(u) === task) cache.delete(u);
            throw error;
          });
          cache.set(u, task);
        }
        return cache.get(u);
      }));
      if (n !== run) return;
      sourcePanel80(plots, settings, blocks, n, r);
    } catch (err) {
      if (n === run) err30(plots, err);
    }
  }
  list.onclick = ev => {
    const tr = ev.target.closest('tr[data-pc]');
    if (!tr) return;
    push146 = true;
    activate(shown.find(x => x.id === tr.dataset.pc));
    if (innerWidth < 880) details.scrollIntoView({
      block: 'start'
    });
  };
  byId('save').onclick = () => {
    const part = (x, d, s) => [dx[d.value].label, s.value, ...(x ? [x.blocks, x.case, x.ref, x.p, x.q, x.q < .05 ? x.direction === 1 ? 'higher' : 'lower' : 'not significant'] : ['', '', '', '', '', 'not tested'])];
    const head = ['disease', 'tissue', 'sources', 'case_units', 'reference_units', 'p', 'q', 'result'];
    if (single80()) {
      download(dx[da.value].ab + '_programs', [['program_id', 'program', ...head], ...shown.map(r => [r.id, programs[r.id].name, ...part(r.left, da, sa)])]);
      return;
    }
    download(dx[da.value].ab + '_' + dx[db.value].ab + '_programs', [['program_id', 'program', ...['A', 'B'].flatMap(side => head.map(v => v + '_' + side))], ...shown.map(r => [r.id, programs[r.id].name, ...part(r.left, da, sa), ...part(r.right, db, sb)])]);
  };
  byId('share').onclick = async ev => {
    const t = ev.currentTarget;
    try {
      await navigator.clipboard.writeText(location.href);
      t.textContent = 'Copied';
      setTimeout(() => t.textContent = 'Copy link', 1800);
    } catch {
      prompt('Copy this link', location.href);
    }
  };
  // The legacy deep link encodes one public setting by repeating its canonical pair.
  // The controls instead use one picker for the optional comparison. The URL, plots,
  // downloads and agent keep their existing public identifiers.
  const groups146 = dxs.map(d => [d.disease_id, d.label + ' (' + d.ab + ')']);
  const sites146 = new Map(dxs.map(d => [d.disease_id, sites(d.disease_id)]));
  const swap146 = byId('swap'),
    single146 = document.createElement('button');
  single146.type = 'button';
  single146.id = 'only146';
  single146.textContent = 'Only A';
  single146.title = 'View disease A and its tissue alone';
  single146.setAttribute('aria-label', single146.title);
  form.append(single146);
  const jump146 = document.createElement('button');
  jump146.id = 'jump146';
  jump146.type = 'button';
  jump146.textContent = 'Studies ↓';
  byId('share').before(jump146);
  jump146.onclick = () => {
    const head = details.querySelector('h2');
    head?.focus({
      preventScroll: true
    });
    details.scrollIntoView({
      block: 'start'
    });
  };
  let key146 = '',
    push146 = false,
    typing146 = false;
  function setB146(code, site) {
    // Rebuild the underlying disease selector prior to setting its canonical value.
    if (key146 !== 'pair') db.innerHTML = options(groups146);
    key146 = '';
    db.value = code;
    initSites(db, sb, site);
  }
  function solo146() {
    setB146(da.value, sa.value);
  }
  function layout146() {
    const one = single80();
    const key = one ? da.value + '|' + sa.value : 'pair';
    const swapPrograms = one && !!secondary80;
    swap146.hidden = one && !swapPrograms;
    swap146.textContent = swapPrograms ? 'Swap programs' : '⇄';
    swap146.title = swapPrograms ? 'Swap programs' : 'Swap disease and tissue selections';
    swap146.setAttribute('aria-label', swap146.title);
    single146.hidden = one;
    jump146.disabled = !selected;
    if (key === key146) return;
    const keep = db.value;
    form.classList.toggle('solo146', one);
    sb.closest('label').hidden = one;
    da.closest('label').firstChild.textContent = one ? 'Disease' : 'Disease A';
    db.closest('label').firstChild.textContent = one ? 'Compare with' : 'Disease B';
    if (one) {
      // One choice per disease/tissue. Prefer the same tissue at the top.
      const same = [],
        other = [];
      for (const [d, name] of groups146) {
        const all = sites146.get(d),
          preferred = all.includes(sa.value) ? sa.value : all[0];
        for (const site of all) {
          if (d === da.value && site === sa.value) continue;
          const value = d !== da.value && site === preferred ? d : d + '|' + site;
          (site === sa.value ? same : other).push([value, name + ' · ' + siteLabel(site)]);
        }
      }
      const choices = (items, label) => items.length ? '<optgroup label="' + label + '">' + options(items) + '</optgroup>' : '';
      db.innerHTML = options([[keep, 'Add disease or tissue…']]) + choices(same, 'Same tissue') + choices(other, 'Other tissues');
    } else {
      db.innerHTML = options(groups146);
    }
    db.value = keep;
    key146 = key;
  }
  single146.onclick = () => {
    push146 = true;
    solo146();
    differ();
    groupFilter = 'all';
    render();
    db.focus({
      preventScroll: true
    });
  };
  form.onchange = ev => {
    const one = form.classList.contains('solo146');
    if (one) {
      if (ev.target === db) {
        const [code, explicit] = db.value.split('|');
        setB146(code, explicit || sa.value);
      } else {
        if (ev.target === da) initSites(da, sa, sa.value);
        solo146();
      }
    } else {
      if (ev.target === da) initSites(da, sa, da.value === db.value ? sites146.get(da.value).find(x => x !== sb.value) : sb.value);
      if (ev.target === db) initSites(db, sb, db.value === da.value ? sites146.get(db.value).find(x => x !== sa.value) : sa.value);
    }
    push146 = true;
    differ();
    groupFilter = 'all';
    render();
  };
  // Save discrete choices; text filtering adds one history entry per edit, not per keystroke.
  function remember146(url) {
    const advance = push146 && url !== location.pathname + location.search;
    push146 = false;
    if (advance) history.pushState({
      compare146: true
    }, '', url);else history.replaceState({
      ...history.state,
      compare146: true
    }, '', url);
    layout146();
  }
  window.addEventListener('popstate', ev => {
    if (!ev.state?.compare146 || location.pathname !== '/program-compare' || !form.isConnected) return;
    const saved = new URLSearchParams(location.search);
    const left = fromKey(saved.get('a')),
      right = fromKey(saved.get('b'));
    if (!left || !right) return;
    // A donor view reads its initial URL from the shared query object.
    donorView.reset();
    for (const k of [...par.keys()]) par.delete(k);
    for (const [k, v] of saved) par.append(k, v);
    donorView = Donor70.comparison(sync);
    push146 = false;
    typing146 = false;
    da.value = left;
    initSites(da, sa, saved.get('siteA'));
    setB146(right, saved.get('siteB'));
    selected = saved.get('program') || undefined;
    lastPrimary80 = undefined;
    secondary80 = saved.get('programB') || '';
    healthy80 = saved.get('ref80') === 'healthy';
    query.value = (saved.get('q') || '').slice(0, 90);
    groupFilter = saved.get('show') || 'all';
    differ();
    render();
  });
  byId('swap').onclick = () => {
    if (single80()) {
      if (secondary80) {
        push146 = true;
        const next = secondary80;
        secondary80 = selected;
        selected = lastPrimary80 = next;
        groupFilter = 'all';
        query.value = '';
        render();
      }
      return;
    }
    push146 = true;
    const x = da.value,
      y = sa.value;
    da.value = db.value;
    db.value = x;
    initSites(da, sa, sb.value);
    initSites(db, sb, y);
    differ();
    render();
  };
  match.onchange = () => {
    push146 = true;
    groupFilter = match.value;
    render();
  };
  query.onblur = () => {
    typing146 = false;
  };
  query.oninput = () => {
    push146 = !typing146;
    typing146 = true;
    groupFilter = 'all';
    render();
  };
  render();
}
