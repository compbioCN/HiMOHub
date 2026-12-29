'use strict';

const $ = s => document.getElementById(s),
  ui = (tag, t = '', cl = '') => {
    let e = document.createElement(tag);
    e.textContent = t;
    if (cl) e.className = cl;
    return e;
  };
const put = (p, ...els) => {
  p.replaceChildren(...els);
  return p;
};
function btn(label, f) {
  let b = ui('button', label, 'outline');
  b.onclick = f;
  return b;
}
function link(label, url) {
  let a = ui('a', label);
  a.href = url;
  return a;
}
function save(name, data, type) {
  let u = URL.createObjectURL(new Blob([data], {
      type
    })),
    a = link('', u);
  a.download = name;
  a.click();
  setTimeout(() => URL.revokeObjectURL(u), 2000);
}
function opts(el, rows) {
  put(el, ...rows.map(([t, v]) => new Option(t, v)));
}
async function get(url, body) {
  let r = await fetch(url, body ? {
    method: 'POST',
    body: JSON.stringify(body),
    headers: {
      'Content-Type': 'application/json'
    }
  } : {});
  if (!r.ok) throw Error((await r.text()).slice(0, 120));
  return r.json();
}
const examples = [['Program genes', 'Which genes represent the S100 response program?'], ['Regional tissue injury', 'Give local injury slopes for the IFN response axis in IBDome and MSCCR.'], ['Blood and tissue in remission', 'Compare tissue and blood S100A8/A9 AUROCs in endoscopic remission.'], ['Trace a cohort', 'Find the citation and original study for GSE193677.'], ['Recompute in Chinese', '排除最大来源前后，IFN response 在留出来源的跨细胞协同相关系数是多少？']];
examples.forEach(([s, v]) => $('examples').append(btn(s, () => {
  $('ask').value = v;
  $('ask').focus();
})));
const fmt = x => x == null || x === '' ? '—' : typeof x === 'number' ? Number(x.toPrecision(5)).toString() : String(x);
const reason = {
  identity: 'Individual records are unavailable.',
  forecast: 'This release cannot predict future outcomes.',
  causal: 'These data cannot establish a causal effect.',
  ambiguous: 'Please include a study, program or endpoint.',
  unavailable: 'The requested operation is outside this catalogue.'
};
function resultView(d) {
  const root = $('result');
  put(root);
  $('status').textContent = d.error ? 'No validated operation returned. Try a named program or use a study table.' : (d.trace.map(t => t.role).join(' → ') || d.mode) + '   ·   ' + d.results.length + ' results' + (d.elapsed ? '   ·   ' + d.elapsed + ' s' : '');
  d.results.forEach((r, i) => {
    let a = ui('article'),
      s = d.plan[i],
      k = s.tool;
    a.append(ui('b', k.toUpperCase() + '   ·   ' + d.sources[i]));
    if (k === 'refuse') a.append(ui('p', reason[r.reason]));else {
      if (k === 'clinical') a.append(ui('h3', 'Concurrent microscopic activity · MSCCR'), ui('p', 'Tissue AUROC ' + fmt(r.tissue) + ' and blood AUROC ' + fmt(r.blood) + ' in ' + r.people + ' individuals.'));
      if (k === 'coordination') a.append(ui('h3', r.program + ' · ' + (r.omit ? 'Excluding ' + r.omit : 'All eligible held-out sources')), ui('p', 'Mean r = ' + fmt(r.mean) + '   (95% CI ' + fmt(r.low) + ' to ' + fmt(r.high) + ')'));
      const kv = o => {
        let box = ui('div', '', 'keys');
        for (let [k, v] of Object.entries(o)) box.append(ui('b', k.replaceAll('_', ' ')), typeof v === 'object' && v ? kv(v) : /^https:\/\//.test(v) ? link('Open source', v) : ui('span', fmt(v)));
        return box;
      };
      a.append(kv(r));
    }
    root.append(a);
  });
  if (d.plan.length) root.append(put(ui('div', '', 'bar'), btn('Replay tools', () => run(d.plan)), btn('Save evidence JSON', () => save('HiMOAgent-' + d.version + '.json', JSON.stringify(d, null, 2), 'application/json')), link('View source tables', '/validation28')));
}
async function run(plan) {
  $('run').disabled = true;
  $('status').textContent = plan ? 'Recomputing…' : 'Checking tools and evidence…';
  put($('result'));
  try {
    resultView(await get(plan ? '/api/replay29' : '/api/agent29', plan ? {
      plan
    } : {
      question: $('ask').value,
      mode: $('mode').value
    }));
  } catch (e) {
    $('status').textContent = e.message;
  } finally {
    $('run').disabled = false;
  }
}
$('run').onclick = () => run();
let cat;
function update() {
  let q = $('search').value.toLowerCase(),
    s = cat.studies.filter(t => t.assay === $('assay').value && [t.project, t.name].join(' ').toLowerCase().includes(q));
  opts($('study'), s.map(t => [t.project + ' · ' + t.name, t.key]));
  $('count').textContent = s.length + ' entries';
  $('generate').disabled = !s.length;
  hint();
}
function hint() {
  let sc = $('assay').value === 'sc/snRNA';
  $('hint').textContent = sc ? 'Enter up to eight gene symbols. A missing measurement is left blank.' : 'Search a feature or leave blank for the first 50 rows. Numeric fields can be plotted separately.';
  put($('chart'));
}
function draw(root, rows, col, label) {
  const values = rows.filter(r => r[col] !== null && r[col] !== '' && isFinite(+r[col])),
    n = values.length;
  if (!n) {
    put(root, ui('p', 'No numeric values on this page.'));
    return;
  }
  const create = (tag, attr, text = '') => {
    let e = document.createElementNS('http://www.w3.org/2000/svg', tag);
    for (let [k, v] of Object.entries(attr)) e.setAttribute(k, v);
    e.textContent = text;
    return e;
  };
  const w = 820,
    h = n * 23 + 82,
    s = create('svg', {
      xmlns: 'http://www.w3.org/2000/svg',
      viewBox: '0 0 ' + w + ' ' + h,
      width: w,
      height: h,
      'font-family': 'Arial',
      'font-size': '15',
      fill: 'black'
    });
  const ci = ['effect', 'estimate', 'beta', 'difference', 'mean', 'gain'].includes(col) && values.every(v => v.lo != null && v.hi != null && v.lo !== '' && v.hi !== '' && +v.lo <= +v[col] && +v.hi >= +v[col]);
  const xs = values.flatMap(v => ci ? [+v.lo, +v.hi] : [+v[col]]),
    min = Math.min(...xs, 0),
    max = Math.max(...xs, 0) || +(min === 0),
    x = v => 294 + 425 * (v - min) / (max - min);
  s.append(create('text', {
    x: 8,
    y: 23,
    'font-weight': 'bold'
  }, label.slice(0, 56) + '  /  ' + col + (ci ? ' (95% CI)' : '')));
  for (let j = 0; j <= 4; j++) {
    let v = min + j * (max - min) / 4;
    s.append(create('line', {
      x1: x(v),
      x2: x(v),
      y1: 35,
      y2: h - 35,
      stroke: '#bfd1dd'
    }), create('text', {
      x: x(v),
      y: h - 12,
      'text-anchor': 'middle'
    }, Number(v.toPrecision(3))));
  }
  s.append(create('line', {
    x1: x(0),
    x2: x(0),
    y1: 35,
    y2: h - 35,
    stroke: 'black'
  }));
  values.forEach((r, i) => {
    let v = +r[col],
      y = 48 + i * 23,
      lab = r.lineage ? [r.gene, r.lineage].join(' ') : r.gene || r.feature || r.marker || r.name || r.probe || r.term || [r.study, r.program || r.panel || r.mode || r.axis].filter(Boolean).join(' ') || Object.values(r)[0];
    lab = String(lab);
    s.append(create('text', {
      x: 8,
      y: y + 5
    }, String(i + 1) + '. ' + lab.slice(0, 27)), create('text', {
      x: 807,
      y: y + 5,
      'text-anchor': 'end'
    }, Number(v.toPrecision(4))));
    if (ci) s.append(create('line', {
      x1: x(+r.lo),
      x2: x(+r.hi),
      y1: y,
      y2: y,
      stroke: 'black',
      'stroke-width': 1.4
    }), create('circle', {
      cx: x(v),
      cy: y,
      r: 5,
      fill: v < 0 ? '#726bae' : '#147c76'
    }));else s.append(create('rect', {
      x: Math.min(x(v), x(0)),
      y: y - 6,
      width: Math.abs(x(v) - x(0)),
      height: 12,
      fill: v < 0 ? '#726bae' : '#258e87'
    }));
  });
  put(root, s, btn('Save SVG', () => save('HiMOHub-' + col + '.svg', new XMLSerializer().serializeToString(s), 'image/svg+xml')));
}
let ids = {};
async function loadData(which, off = 0) {
  const study = which === 'chart',
    root = $(which),
    key = $(study ? 'study' : 'table').value,
    q = $(study ? 'feature' : 'filter').value.trim(),
    arg = new URLSearchParams({
      key,
      q,
      offset: off
    }),
    stamp = ids[which] = Symbol();
  put(root, ui('p', 'Loading…'));
  try {
    const d = await get('/api/himo29/' + (study ? 'plot' : 'table') + '?' + arg);
    if (ids[which] !== stamp) return;
    let data = d.data,
      rows = d.rows,
      title = [data.project, data.name].filter(Boolean).join(' · ');
    put(root, ui('h2', title), ui('p', [data.method, data.scale].filter(Boolean).join(' · ')));
    const nav = ui('div', '', 'bar');
    root.append(nav);
    if (!study) nav.append(link('Full table', '/api/himo29/table.tsv?key=' + encodeURIComponent(key)));
    if (!rows.length) {
      root.append(ui('p', 'No matching rows.'));
      return;
    }
    const fields = Object.keys(rows[0]),
      nums = fields.filter(k => rows.some(r => r[k] !== null && r[k] !== '' && isFinite(+r[k])) && rows.every(r => r[k] == null || isFinite(+r[k])));
    const safe = v => {
      let t = String(v ?? '').replace(/[\n\t\r]/g, ' ');
      return /^[=+@-]/.test(t) && !isFinite(+t) ? "'" + t : t;
    };
    nav.append(ui('b', off + 1 + '–' + (off + rows.length) + ' of ' + d.count), btn('Save rows', () => save(key + '-' + off + '.tsv', [fields, ...rows.map(r => fields.map(k => safe(r[k])))].map(r => r.join('\t')).join('\n'), 'text/tab-separated-values')));
    if (off > 0) nav.append(btn('Previous', () => loadData(which, off - 50)));
    if (off + rows.length < d.count) nav.append(btn('Next', () => loadData(which, off + 50)));
    if (nums.length) {
      let sel = ui('select'),
        container = ui('div');
      sel.setAttribute('aria-label', 'Numeric field');
      opts(sel, nums.map(k => [k, k]));
      sel.value = ['effect', 'estimate', 'difference', 'beta', 'mean', 'h4', 'rho', 'accuracy', 'p_min'].find(k => nums.includes(k)) || nums[0];
      nav.append(sel);
      root.append(container);
      sel.onchange = () => draw(container, rows, sel.value, title);
      sel.onchange();
    }
    let tab = ui('table');
    tab.append(put(ui('tr'), ...fields.map(k => ui('th', k))));
    rows.forEach(r => tab.append(put(ui('tr'), ...fields.map(k => ui('td', fmt(r[k]))))));
    root.append(put(ui('div', '', 'scroll'), tab));
  } catch (e) {
    put(root, ui('p', e.message));
  }
}
function route() {
  let page = location.hash.slice(1);
  if (/^fig(?:ure)?s?(?:$|[?/:])/i.test(page)) {
    page = 'data';
    history.replaceState({}, '', location.pathname + location.search + '#data');
  }
  if (!['data', 'plot'].includes(page)) page = 'query';
  document.querySelectorAll('section').forEach(s => s.hidden = s.id !== page);
  document.querySelectorAll('.tabs a').forEach(a => a.classList.toggle('active', a.hash === '#' + page));
  if (cat && page === 'data' && !$('out').children.length) loadData('out');
}
window.onhashchange = route;
route();
get('/api/himo29/catalog').then(d => {
  cat = d;
  opts($("program"), d.programs.map(v => [v, v]));
  $("program").value = "IFN response";
  opts($('assay'), [...new Set(d.studies.map(t => t.assay))].map(v => [v, v]));
  update();
  $('assay').onchange = () => {
    $('feature').value = $('assay').value === 'sc/snRNA' ? 'S100A8' : '';
    $('search').value = '';
    update();
  };
  $('search').oninput = update;
  $('study').onchange = hint;
  $('generate').onclick = () => loadData('chart');
  $('read').onclick = () => loadData('out');
  const files = new Map([['Results_29.xlsx', 'Results workbook'], ['Benchmark29.zip', 'Agent benchmark']]);
  for (const f of d.files || []) if (files.has(f)) $('files').append(link(files.get(f), '/latest/' + f));
  opts($('table'), d.tables.map(v => [v.replaceAll('_', ' '), v]));
  if (d.tables.includes('Inflammation29_injury')) $('table').value = 'Inflammation29_injury';
  $('table').onchange = () => {
    $('filter').value = '';
    loadData('out');
  };
  route();
}).catch(e => $('status').textContent = e.message);
$('recompute').onclick = async () => {
  let program = $('program').value;
  try {
    let d = await get('/api/replay29', {
        plan: ['', 'largest'].map(omit => ({
          tool: 'coordination',
          program,
          omit
        }))
      }),
      t = ui('table');
    t.append(put(ui('tr'), ...['Program', 'Omitted', 'Sources', 'Records', 'Mean r', '95% CI', 'P', 'BH q'].map(k => ui('th', k))));
    d.results.forEach(r => t.append(put(ui('tr'), ...[r.program, r.omit || 'None', r.sources, r.records, r.mean, fmt(r.low) + ' to ' + fmt(r.high), r.p, r.q].map(k => ui('td', fmt(k))))));
    put($('recomputed'), t, btn('Save recalculation', () => save('HiMOHub-omit.json', JSON.stringify(d, null, 2), 'application/json')));
  } catch (e) {
    $('recomputed').textContent = e.message;
  }
};
