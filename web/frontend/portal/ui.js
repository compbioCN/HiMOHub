'use strict';

const $ = s => document.querySelector(s),
  all = (s, p = document) => [...p.querySelectorAll(s)],
  main = $('#view'),
  enc = encodeURIComponent,
  par = new URLSearchParams(location.search),
  path = location.pathname;
let cat, dx, pro, meta;

// Values, matrix keys, colors and download records retain their project-specific identities.
// On the map use only the atlas name. Other views use profile counts to identify repeated names.
// Counts belong to the selected level and never identify a group.
const clusterLabels65 = {
  prepare: async () => {},
  strip: v => v,
  caption: v => v,
  name: v => v,
  table: (k, v) => v,
  group: r => r
};
function studyLevel67(value) {
  if (!['lineage', 'subtype', 'local'].includes(value)) return;
  for (const a of document.querySelectorAll('.studyNav30 a,.links42 a')) {
    const u = new URL(a.href, location.href);
    if (u.pathname !== '/study') continue;
    u.searchParams.set('group', value);
    a.href = u.pathname + u.search;
  }
}
const e = x => String(x ?? '').replace(/[<>&"']/g, k => ({
    '<': '&lt;',
    '>': '&gt;',
    '&': '&amp;',
    '"': '&quot;',
    "'": '&#39;'
  })[k]),
  fmt = x => x == null ? '—' : typeof x === 'number' ? x.toLocaleString('en-US', {
    maximumFractionDigits: 5
  }) : String(x),
  disp = x => typeof x === 'number' && x !== 0 && Math.abs(x) < .001 ? x.toExponential(2) : fmt(x),
  el = (t, h = '', c = '') => {
    let a = document.createElement(t);
    a.className = c;
    a.innerHTML = h;
    return a;
  },
  use = (k, s) => k.innerHTML = s,
  options = items => items.map(([v, t]) => '<option value="' + e(v) + '">' + e(t) + '</option>').join(''),
  opts = (a, t = '', v = '') => options([...(t ? [[v, t]] : []), ...a.map(x => Array.isArray(x) ? x : [x, x])]),
  ur = (p, x = {}) => {
    const qs = new URLSearchParams(Object.entries(x).filter(([k, v]) => v != null && v !== ''));
    return p + (qs.size ? '?' + qs : '');
  },
  a30 = (p, t, cl = '') => '<a href="' + e(p) + '" class="' + cl + '">' + e(t) + '</a>',
  b30 = (p, t, cl = '') => a30(p, t, 'b30 ' + cl),
  text30 = (id, t) => {
    let k = $(id);
    if (k) k.textContent = t;
  },
  sym30 = (name = 'gene', val = '', ph = 'Gene symbol') => '<input type="search" name="' + name + '" list="genes" maxlength="160" autocomplete="off" placeholder="' + ph + '" value="' + e(val) + '">',
  sel = (k, t, z) => '<label>' + e(t) + '<select name="' + e(k) + '">' + z + '</select></label>',
  unq = a => [...new Set(a)].sort((a, b) => a.localeCompare(b)),
  url30 = (o, r = par) => ur(path, {
    ...Object.fromEntries(r),
    ...o
  }),
  val30 = (f, p = par) => {
    for (const [k, v] of p) {
      let x = f.elements.namedItem(k);
      if (x && (x.tagName !== 'SELECT' || [...x.options].some(a => a.value === v))) x.value = v;
    }
  },
  nav30 = (items, cur) => '<div class="tabs30">' + items.map(([k, s, p]) => a30(p, s, k === cur ? 'on' : '')).join('') + '</div>',
  err30 = (k, x) => k.innerHTML = '<p class="error30" role="alert">' + e(x.message || x) + '</p>',
  start30 = (title, info = '', html = '', ext = '') => {
    document.title = title + ' | HiMOHub';
    if (window.hub58 && ['/diseases', '/datasets', '/gene', '/research', '/survival'].includes(path)) info = window.hub58.section() + info;
    main.innerHTML = (title ? '<div class="band30 ' + ext + '"><div class="wrap"><h1>' + e(title) + '</h1>' + info + '</div></div>' : '') + '<div class="wrap body30">' + html + '</div>';
  },
  get = async u => {
    let r = await fetch(u);
    if (!r.ok) throw Error((await r.text()).slice(0, 220) || 'Result unavailable');
    return r.json();
  },
  api = (k, o) => get(ur('/api/browse30/' + k, o)),
  scget = (id, view, o) => get(ur('/api/study14', {
    id,
    view,
    ...o
  })),
  shortid = x => x.startsWith('CELLxGENE/') ? 'CELLxGENE ' + x.split('/')[1].slice(0, 8) : x.includes('/') ? x.slice(x.indexOf('/') + 1) : x,
  studyURL = (id, kv = {}) => ur('/study', {
    id,
    ...kv
  }),
  projectURL = r => r.sc != null ? studyURL(r.sc) : ur('/assay', {
    idx: r.idx
  }),
  srow = i => cat.byId[cat.studies[i].idx],
  dnames = t => t.codes.map(c => dx[c]?.label || c).join(', '),
  ssrc = r => /^https?:\/\//i.test(r.url) ? a30(r.url, 'Source record') : '',
  studyLink = (id, kv = {}) => a30(studyURL(id, kv), shortid(srow(id).project), 'acc30'),
  geneLink = g => a30(ur('/gene', {
    gene: g
  }), g),
  pmids = t => t.pmid.map(p => a30('https://pubmed.ncbi.nlm.nih.gov/' + p + '/', p)).join(' · '),
  dl = (fn, body, type = 'text/tab-separated-values') => {
    let a = document.createElement('a');
    a.href = URL.createObjectURL(new Blob([body], {
      type
    }));
    a.download = fn;
    a.click();
    setTimeout(() => URL.revokeObjectURL(a.href), 4000);
  },
  saveRows = (fn, rows) => {
    if (!rows.length) return;
    let keys = Object.keys(rows[0]),
      clean = path === '/workspace' ? function workspaceCell272(v, key) {
        if (typeof v !== 'string') return v ?? '';
        const s = v.replace(/[\t\r\n]/g, ' ').replace(/^(\s*[=+@-])/, "'$1");
        if (!s.includes('"') || key === 'sample_ids' && s.startsWith('[') && s.endsWith(']') && !s.includes('\\"')) return s;
        return '"' + s.replaceAll('"', '""') + '"';
      } : x => typeof x === 'string' ? x.replace(/[\r\n\t]/g, ' ').replace(/^[=+@-]/, "'$&") : x ?? '';
    dl(fn + '.tsv', [keys, ...rows.map(t => keys.map(k => clean(t[k], k)))].map(x => x.join('\t')).join('\n'));
  },
  csvButton = (btn, fn, rows) => btn.onclick = () => saveRows(fn, rows()),
  table30 = (cols, rows, render = {}, sort = false) => '<div class="scroll30"><table class="grid30"><thead><tr>' + Object.entries(cols).map(([k, t]) => '<th>' + (sort ? '<button type="button" data-key="' + e(k) + '">' + e(t) + '</button>' : e(t)) + '</th>').join('') + '</tr></thead><tbody>' + rows.map(r => '<tr>' + Object.keys(cols).map(k => '<td>' + (Object.hasOwn(render, k) ? render[k](r) : e(disp(clusterLabels65.table(k, r[k])))) + '</td>').join('') + '</tr>').join('') + '</tbody></table></div>',
  pager30 = (n, pg, size) => {
    let last = Math.ceil(n / size) - 1;
    if (last < 1) return '';
    return '<div class="page30">' + [[pg - 1, '‹', !pg], ...[...new Set([0, pg - 1, pg, pg + 1, last])].filter(x => x >= 0 && x <= last).sort((a, b) => a - b).map(x => [x, x + 1]), [pg + 1, '›', pg === last]].map(([x, n, d]) => '<button data-page="' + x + '" type="button" ' + (d ? 'disabled' : '') + ' class="' + (n === pg + 1 ? 'cur' : '') + '">' + n + '</button>').join('') + '</div>';
  },
  pages30 = (root, rows, cols, render = {}, filename = 'HiMOHub', size = 20) => {
    if (!rows.length) {
      root.innerHTML = '<p>No matching results for this selection.</p>';
      return;
    }
    root.innerHTML = '<div class="bar30"><input type="search" aria-label="Filter results" placeholder="Filter results"><span></span><div class="end30"></div><button>Download TSV</button></div><div></div>';
    let [top, out] = root.children,
      [term, n, p, btn] = top.children,
      page = 0,
      d = 1,
      key = '',
      a;
    function show() {
      a = root.exactRows225?.slice() ?? rows.filter(r => !term.value || Object.values(r).some(v => String(v ?? '').toLowerCase().includes(term.value.trim().toLowerCase())));
      if (key) a.sort((l, r) => d * (typeof l[key] === 'number' ? l[key] - r[key] : String(l[key]).localeCompare(String(r[key]))));
      if (root.exportRows222) root.count225 = a.length;
      n.textContent = fmt(a.length) + (root.exportRows222 && a.length === 1 ? ' row' : ' rows');
      p.innerHTML = pager30(a.length, page, size);
      out.innerHTML = table30(cols, a.slice(page * size, page * size + size), render, true);
      for (let b of all('[data-key]', out)) b.onclick = () => {
        d = key === b.dataset.key ? -d : 1;
        key = b.dataset.key;
        page = 0;
        show();
      };
      for (let b of all('[data-page]', p)) b.onclick = () => {
        page = +b.dataset.page;
        show();
      };
      if (typeof root.updateTerms235 === 'function') {
        root.updateTerms235(a, term.value.trim(), key, d, () => {
          term.value = '';
          page = 0;
          key = '';
          d = 1;
          show();
        });
      }
    }
    term.oninput = () => {
      page = 0;
      show();
    };
    btn.onclick = () => saveRows(filename, typeof root.exportRows222 === 'function' ? root.exportRows222(a) : a);
    show();
  },
  load30 = async name => {
    let h = document.createElement('link');
    h.rel = 'stylesheet';
    h.href = '/v30/' + name + '.css';
    if (!["signature30", "cmp31"].includes(name)) document.head.append(h);
    await new Promise((ok, no) => {
      let s = document.createElement('script');
      s.src = '/v30/' + name + '.js';
      s.onload = ok;
      s.onerror = () => no(Error('Module unavailable'));
      document.body.append(s);
    });
  };
function group30(f, k, levels = false) {
  return sel(k, 'Annotation', options([['lineage', 'Atlas cell type'], ['subtype', 'Atlas subtype'], ['local', 'Project cell type'], ...(levels ? [] : Object.keys(f).filter(j => !['lineage', 'subtype', 'local'].includes(j)).map(j => [j, {
    general: 'Compartment',
    donor: 'Donor group',
    sex: 'Sex',
    arm: 'Study group',
    unit: 'Matrix unit',
    reference: 'Reference class'
  }[j] || f[j].title || j[0].toUpperCase() + j.slice(1)]))]));
}
function plotExport(root, file) {
  const s = root.querySelector('svg,canvas');
  if (!s) return;
  const b = el('button', s.tagName.toLowerCase() === 'svg' ? 'Download SVG' : 'Download PNG');
  b.onclick = () => {
    if (s.tagName.toLowerCase() === 'svg') {
      let a = s.cloneNode(true);
      a.setAttribute('xmlns', 'http://www.w3.org/2000/svg');
      a.setAttribute('font-family', 'Arial');
      a.setAttribute('font-size', '13');
      dl(file + '.svg', a.outerHTML, 'image/svg+xml');
    } else {
      const owner = s.closest('.volcano44');
      const canvas = typeof owner?.exportCanvas222 === 'function' ? owner.exportCanvas222(s) : s;
      canvas.toBlob(blob => dl(file + '.png', blob, 'image/png'));
    }
  };
  root.after(b);
}
document.addEventListener('input', ev => {
  if (ev.target.getAttribute('list') !== 'genes') return;
  const v = ev.target.value.trim().toUpperCase();
  if (!v || v.includes(',')) {
    $('#genes').innerHTML = '';
    return;
  }
  get('/api/suggest?q=' + enc(v)).then(a => {
    $('#genes').innerHTML = opts(a);
  }).catch(() => {});
});
$('#hamburger').onclick = () => $('#hamburger').setAttribute('aria-expanded', $('#links').classList.toggle('open'));
const current = {
  '/study': '/datasets',
  '/assay': '/datasets',
  '/compare': '/datasets',
  '/survival': '/gene'
}[path] || path;
all('#links a').filter(a => a.getAttribute('href') === current).forEach(a => a.setAttribute('aria-current', 'page'));
window.addEventListener('hashchange', () => {
  if (path === '/documentation' && document.getElementById(location.hash.slice(1))?.closest('.doc30')) return;
  if (/^(#evidence|#datasets|#assays|#expression|#home|#landscape|#analysis)\b/.test(location.hash)) location.replace('/classic' + location.hash);
});
