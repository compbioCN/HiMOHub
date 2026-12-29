/* Independent matrix views for the HiMOHub comparison page */
(() => {
  'use strict';

  const runs = new WeakMap();
  const esc = v => String(v ?? '').replace(/[&<>"']/g, t => ({
    '&': '&amp;',
    '<': '&lt;',
    '>': '&gt;',
    '"': '&quot;',
    "'": '&#39;'
  })[t]);
  const url = (path, param) => path + '?' + new URLSearchParams(param);
  const fmt = v => !Number.isFinite(v) ? '—' : v === 0 ? '0' : Math.abs(v) < .001 || Math.abs(v) >= 1e5 ? v.toExponential(2) : String(+v.toPrecision(4));
  const num = v => Number(v).toLocaleString('en-US');
  const opt = (v, t) => '<option value="' + esc(v) + '">' + esc(t) + '</option>';
  const link = (href, label) => '<a href="' + esc(href) + '" target="_blank" rel="noopener noreferrer">' + esc(label) + '</a>';
  const line = (x, y, a, b, w = 1, c = '#223d58') => '<line x1="' + x + '" y1="' + y + '" x2="' + a + '" y2="' + b + '" stroke="' + c + '" stroke-width="' + w + '"/>';
  const text = (x, y, t, a = 'middle') => '<text x="' + x + '" y="' + y + '" text-anchor="' + a + '">' + esc(t) + '</text>';
  function quantiles(values) {
    const z = values.filter(Number.isFinite).sort((a, b) => a - b);
    function q(p) {
      let n = (z.length - 1) * p,
        i = Math.floor(n);
      return z[i] + (z[Math.ceil(n)] - z[i]) * (n - i);
    }
    return !z.length ? null : {
      n: z.length,
      min: z[0],
      lo: q(.25),
      median: q(.5),
      hi: q(.75),
      max: z[z.length - 1],
      mean: z.reduce((a, b) => a + b, 0) / z.length
    };
  }
  function chart(vals, names, d, clr) {
    const l = 10,
      r = 400,
      mid = 33,
      span = d.max - d.min;
    const xp = x => span ? l + (r - l) * (x - d.min) / span : (l + r) / 2;
    let s = '<svg xmlns="http://www.w3.org/2000/svg" viewBox="0 0 410 84" role="img" aria-label="' + esc('Feature range ' + fmt(d.min) + ' to ' + fmt(d.max) + ', median ' + fmt(d.median)) + '">';
    if (span > 0) s += line(l, mid, r, mid, 1.1) + line(l, mid - 6, l, mid + 6) + line(r, mid - 6, r, mid + 6);
    s += '<rect x="' + xp(d.lo) + '" y="20" width="' + Math.max(.6, xp(d.hi) - xp(d.lo)) + '" height="26" fill="' + clr + '" fill-opacity=".14" stroke="' + clr + '" stroke-width="1.3"/>';
    // All values are represented. Large cohorts use 125 equal-width bins with distinct hover counts.
    if (vals.length > 350) {
      let a = new Map();
      vals.forEach(x => {
        if (!Number.isFinite(x)) return;
        let b = Math.round(xp(x) / 3.25);
        a.set(b, (a.get(b) || 0) + 1);
      });
      for (const [b, n] of a) {
        const y = Math.min(25, 3 + 3 * Math.log2(n));
        s += '<line x1="' + b * 3.25 + '" x2="' + b * 3.25 + '" y1="' + (mid - y) + '" y2="' + (mid + y) + '" stroke="' + clr + '" stroke-width="2.6" opacity=".72"><title>' + n + ' columns</title></line>';
      }
    } else vals.forEach((x, i) => {
      if (!Number.isFinite(x)) return;
      s += '<circle cx="' + xp(x) + '" cy="' + (mid + (vals.length > 1 ? 17 * Math.sin(i * 19.56 + 4) : 0)) + '" r="' + (vals.length > 100 ? 2.1 : 3) + '" fill="' + clr + '" fill-opacity=".7" stroke="white" stroke-width=".45"><title>' + esc((names[i] || 'Column ' + (i + 1)) + ' · ' + fmt(x)) + '</title></circle>';
    });
    s += line(xp(d.median), 15, xp(d.median), 51, 2, '#141c2c');
    s += window.plotFrame61.svg(2, 3, 406, 60);
    if (span) s += text(l, 79, fmt(d.min), 'start') + text(r, 79, fmt(d.max), 'end');else s += text(xp(d.median), 79, fmt(d.median));
    return s + '</svg>';
  }
  function tsv(name, data) {
    const field = x => {
      let s = x == null ? '' : String(x).replace(/[\r\n\t]/g, ' ');
      return typeof x === 'string' && /^[=+@-]/.test(s) ? "'" + s : s;
    };
    let blob = new Blob([data.map(r => r.map(field).join('\t')).join('\n') + '\n'], {
      type: 'text/tab-separated-values;charset=utf-8'
    });
    let a = document.createElement('a');
    a.href = URL.createObjectURL(blob);
    a.download = name;
    document.body.append(a);
    a.click();
    a.remove();
    setTimeout(() => URL.revokeObjectURL(a.href), 10000);
  }
  const style = '.cm31{font:15px/1.5 Arial,sans-serif;color:#182f47;min-width:0;margin:18px 0}.cm31 h2{margin:14px 0 7px}.cm31 .cm-tools,.cm31 .cm-links,.cm31 header{display:flex;align-items:center;flex-wrap:wrap;gap:6px 15px}.cm31 header{background:#e8f1f8;border-top:2px solid #305f89;padding:8px 13px;color:#13314b;font-size:15px;position:static;min-height:0;height:auto;box-shadow:none;width:auto}.cm31 header strong{font-size:16px}.cm31 article{margin:16px 0;background:#fff;border:1px solid #d6e0ec;border-top:0;box-shadow:none;border-radius:0;overflow:hidden}.cm31 .cm-body{display:grid;grid-template-columns:minmax(185px,1.25fr) minmax(260px,2fr) minmax(170px,1fr);align-items:center;gap:8px 24px;border-top:1px solid #dbe3ed;padding:10px 14px}.cm31 .cm-body>div{min-width:0;overflow-wrap:anywhere}.cm31 a,.cm31 button.cm-link{color:#07578d;text-decoration:underline;text-underline-offset:3px}.cm31 button.cm-link{display:inline;text-align:left;padding:0;background:none;border:0;height:auto;font:inherit;cursor:pointer;white-space:normal}.cm31 .cm-tools{margin:13px 0}.cm31 input[type=search]{width:min(100%,295px);min-width:100px}.cm31 input,.cm31 select{font:inherit;background:white;border:1px solid #a5b8cc;border-radius:4px;max-width:100%;padding:5px 7px;height:34px;color:#14324c}.cm31 .cm-tools input[type=checkbox]{height:16px;width:16px;vertical-align:middle}.cm31 .cm-tools label{display:inline-flex;align-items:center;gap:6px;margin:0}.cm31 select{width:100%;margin-bottom:4px;font-size:14px}.cm31 svg{display:block;width:100%;max-width:550px;font:13px Arial,sans-serif;fill:#142d45}.cm31 .cm-help,.cm31 .cm-links,.cm31 .cm-more{font-size:14px}.cm31 .cm-block{padding:13px}.cm31 .cm-info{padding:6px 8px;background:#f2f7fb}.cm31 .cm-warn{color:#923a19}.cm31 .cm-stat{overflow:auto;max-height:184px}.cm31 .cm-stat table{width:100%;margin:0;font-size:14px}.cm31 .cm-stat th,.cm31 .cm-stat td{text-align:left;padding:4px}.cm31 .cm-links{margin-top:5px}.cm31 [hidden]{display:none!important}.cm31 .cm-state{color:#163650;font-weight:600}.cm31 button:disabled{opacity:.5;cursor:default}@media(max-width:850px){.cm31 .cm-body{grid-template-columns:1fr;gap:6px}.cm31 .cm-tools{align-items:start}.cm31 .cm-tools label{max-width:100%;flex-wrap:wrap}.cm31 .cm-body svg{max-width:490px}}';
  window.cmp31 = async function (root, selrows, g) {
    if (!root) return;
    if (!document.getElementById('cm31-css')) {
      const css = document.createElement('style');
      css.id = 'cm31-css';
      css.textContent = style;
      document.head.append(css);
    }
    runs.get(root)?.abort();
    root.classList.add('cm31');
    let index = typeof products31 !== 'undefined' && Object.keys(products31).length ? products31 : await fetch('/api/mx31?view=index').then(x => x.json());
    if (!selrows.some(r => index[r.idx]?.bk || index[r.idx]?.mx || ['Bulk RNA', 'Microarray'].includes(r.assay))) {
      root.replaceChildren();
      return;
    }
    const tokens = Array.isArray(g) ? g.map(String) : String(g || '').split(/[,;\n]+/).map(s => s.trim()).filter(Boolean);
    root.innerHTML = '<h2>Compare measured features</h2><form class="cm-tools"><label>Gene, probe or feature <input type="search" maxlength="110" name="term" value="' + esc(tokens[0] || '') + '" required></label>' + (tokens.length > 1 ? '<select style="width:auto" aria-label="Selected feature">' + tokens.map(x => opt(x, x)).join('') + '</select>' : '') + '<label><input name="exact" type="checkbox">Exact matches only</label><button type="submit" class="primary">Find feature</button><button type="button" class="cm-link" data-export disabled>Export displayed rows</button><span role="status" class="cm-state"></span></form><div class="cm-help">Each matrix has its own units and range. Boxes show quartiles and the median. Points represent measured columns. Large matrices use binned counts. Cohorts and model subsets can overlap.</div><div data-list></div>';
    const form = root.querySelector('form'),
      list = root.querySelector('[data-list]'),
      report = root.querySelector('[role=status]'),
      out = root.querySelector('[data-export]'),
      cache = new Map();
    let ledger = [];
    out.onclick = () => tsv('HiMOHub-study-comparison.tsv', [['Registry', 'Project', 'Assay', 'Matrix', 'Title', 'Query', 'Feature', 'Match', 'Scale', 'Column type', 'Columns', 'Measured', 'Mean', 'Q1', 'Median', 'Q3', 'Minimum', 'Maximum', 'Status', 'Source'], ...ledger.map(r => [r.study.idx, r.study.project, r.study.assay, r.key, r.title, r.term, r.feature, r.kind, r.scale, r.unit, r.n, r.summary?.n, r.summary?.mean, r.summary?.lo, r.summary?.median, r.summary?.hi, r.summary?.min, r.summary?.max, r.status, r.study.url])]);
    async function search() {
      const q = form.elements.term.value.trim(),
        exact = form.elements.exact.checked;
      if (!q) {
        report.textContent = 'Enter one feature name.';
        return;
      }
      runs.get(root)?.abort();
      const ctrl = new AbortController();
      runs.set(root, ctrl);
      const active = () => !ctrl.signal.aborted;
      async function api(apiName, args) {
        const r = await fetch(url('/api/' + apiName, args), {
          signal: ctrl.signal
        });
        const o = await r.json().catch(() => null);
        if (!r.ok || !o || o.error) {
          let err = Error(o?.error || o?.detail || 'Request failed (HTTP ' + r.status + ').');
          err.code = r.status;
          throw err;
        }
        return o;
      }
      const local = async (type, idx, key = '') => {
        const h = type + idx + ':' + key;
        if (cache.has(h)) return cache.get(h);
        const v = await api(type, {
          idx,
          view: 'info',
          ...(key ? {
            key
          } : {})
        });
        cache.set(h, v);
        return v;
      };
      ledger = [];
      out.disabled = true;
      report.textContent = 'Checking matrices…';
      list.replaceChildren();
      const jobs = [];
      for (const study of selrows) {
        const idx = study.idx,
          caps = index[idx] || {},
          source = /^https?:\/\//i.test(study.url || '') ? link(study.url, 'Source') : '',
          parent = document.createElement('article');
        const jump = study.sc != null ? url('/study', {
          id: study.sc,
          gene: q
        }) : caps.sp ? url('/spatial', {
          project: study.project,
          gene: q
        }) : url('/assay', {
          idx,
          gene: q
        });
        parent.innerHTML = '<header><strong>' + esc(study.project) + '</strong> ' + esc(study.assay) + ' ' + link(jump, 'Study') + ' ' + source + '</header>';
        list.append(parent);
        if (!caps.bk && !caps.mx) {
          const msg = study.sc != null ? 'Single-cell expression is reported separately.' : caps.sp ? 'Use the spatial expression view.' : study.tables?.length ? 'Only published or derived result tables are available.' : 'No expression or assay matrix is linked to this entry.';
          const el = document.createElement('div');
          el.className = 'cm-block';
          el.textContent = msg;
          parent.append(el);
          ledger.push({
            study,
            term: q,
            status: msg
          });
          continue;
        }
        for (const type of ['bk31', 'mx31']) if (caps[type.slice(0, 2)]) {
          let box = document.createElement('div');
          box.innerHTML = '<div class="cm-block">Reading available matrices…</div>';
          parent.append(box);
          jobs.push({
            study,
            idx,
            type,
            box
          });
        }
      }
      async function worker() {
        while (jobs.length && active()) {
          const job = jobs.shift();
          try {
            await run(job);
          } catch (e) {
            if (active()) {
              job.box.innerHTML = '<div class="cm-block cm-warn">' + esc(e.message) + '</div>';
              ledger.push({
                study: job.study,
                term: q,
                status: 'Study data unavailable'
              });
            }
          }
        }
      }
      async function run({
        study,
        idx,
        type,
        box
      }) {
        const doc = await local(type, idx);
        if (!active()) return;
        const bulk = type === 'bk31';
        box.replaceChildren();
        if (!doc.matrices.length) {
          box.innerHTML = '<div class="cm-block">Deposited group comparisons only. No individual columns are available. ' + link(url('/assay', {
            idx
          }), 'Open comparisons') + '</div>';
          ledger.push({
            study,
            term: q,
            status: 'Contrasts only'
          });
          return;
        }
        for (let j = 0; j < doc.matrices.length && active(); j++) {
          const m = doc.matrices[j],
            key = m.key,
            unit = bulk ? m.source ? 'source columns' : 'model columns' : m.unit,
            title = bulk ? m.label : m.title,
            scale = bulk ? m.units : m.scale;
          const row = {
            study,
            key,
            unit,
            title,
            scale,
            n: m.n,
            term: q,
            status: 'Searching'
          };
          ledger.push(row);
          const panel = document.createElement('div');
          panel.className = 'cm-body';
          box.append(panel);
          const go = (v = q, x) => link(url('/assay', bulk ? {
            idx,
            key,
            gene: v
          } : {
            idx,
            matrix: key,
            q: v,
            ...(x === undefined ? {} : {
              x
            })
          }), 'Inspect');
          panel.innerHTML = '<div><strong>' + esc(title) + '</strong><div>' + esc(scale) + '</div><div class="cm-more">' + num(bulk ? m.measured : m.m) + ' features · ' + num(m.n) + ' ' + esc(unit) + '</div><div class="cm-links">' + go() + ' ' + link(url('/api/' + type + '/download', {
            view: 'matrix',
            idx,
            key
          }), 'Matrix TSV') + '</div></div><div>Searching…</div><div></div>';
          const draw = panel.children[1],
            summary = panel.children[2];
          let serial = 0;
          function fail(e) {
            if (active()) {
              row.status = 'Query failed';
              row.summary = null;
              draw.innerHTML = '<span class="cm-warn">' + esc(e.message) + '</span>';
              summary.replaceChildren();
            }
          }
          try {
            let matches = [],
              total = 0;
            if (bulk) {
              const found = await api(type, {
                idx,
                key,
                view: 'features',
                term: q
              });
              total = found.n;
              for (const x of found.rows) {
                const a = x[0],
                  b = x[1],
                  v = b && b.toUpperCase().includes(q.toUpperCase()) ? b : a;
                if (!matches.some(i => i.v === v)) matches.push({
                  v,
                  desc: v === a ? a : b + ' · gene'
                });
              }
              if (total > found.rows.length && !matches.some(i => i.v.toUpperCase() === q.toUpperCase()) && !q.toUpperCase().startsWith('SET.')) {
                try {
                  const hit = await api(type, {
                    idx,
                    key,
                    view: 'trace',
                    gene: q
                  });
                  if (hit.series) matches.unshift({
                    v: q,
                    desc: q,
                    hit
                  });
                } catch (e) {
                  if (e.code >= 500) throw e;
                }
              }
            } else {
              let found = await api(type, {
                idx,
                key,
                view: 'rows',
                q
              });
              total = found.count;
              matches = found.rows.map(t => ({
                v: t.feature,
                desc: t.feature + ' · row ' + (t.row + 1),
                x: t.row
              }));
            }
            if (!active()) return;
            const same = t => t.v.toUpperCase() === q.toUpperCase();
            matches.sort((a, b) => Number(same(b)) - Number(same(a)));
            const more = total > (bulk ? 30 : 50);
            if (exact) matches = matches.filter(same);
            if (!matches.length) {
              row.status = more ? 'No exact match in preview. Refine the query.' : total ? 'No exact name match.' : 'No matching feature in this matrix.';
              draw.innerHTML = '<span class="cm-info">' + esc(row.status) + '</span>';
              summary.innerHTML = total ? num(total) + ' name matches' : bulk && !m.mapped_genes ? 'Search by feature ID.' : unit === 'tracks' ? 'Search by genomic interval.' : 'Search the source feature labels.';
              continue;
            }
            draw.innerHTML = '<div data-options>' + (matches.length > 1 ? '<select aria-label="Feature in ' + esc(key) + '">' + matches.map((t, i) => opt(i, t.desc)).join('') + '</select>' : '<b>' + esc(matches[0].v) + '</b>') + '</div><div data-plot></div>';
            const graph = draw.querySelector('[data-plot]'),
              picker = draw.querySelector('select');
            async function show(choice) {
              let token = ++serial;
              const hit = matches[choice];
              row.feature = hit.v;
              row.kind = same(hit) ? 'Exact' : 'Contains';
              row.summary = null;
              row.status = 'Loading';
              graph.textContent = 'Loading measured values…';
              summary.replaceChildren();
              const trace = hit.hit || (await api(type, {
                idx,
                key,
                view: 'trace',
                ...(bulk ? {
                  gene: hit.v
                } : {
                  x: hit.x
                })
              }));
              if (!active() || serial !== token) return;
              const d = bulk ? key === doc.meta.key ? doc.meta : (await local(type, idx, key)).meta : key === doc.info.key ? doc.info : (await local(type, idx, key)).info;
              if (!active() || serial !== token) return;
              const xs = bulk ? trace.series[0] : trace.values[0],
                labels = bulk ? d.samples.map(t => t.id) : d.labels;
              const a = quantiles(xs),
                special = ['statistics', 'ratios', 'group summaries'].includes(unit);
              row.summary = special ? null : a;
              row.status = a ? 'Shown' : 'No finite values';
              const cap = row.kind + ' match' + (total > 1 ? ' · ' + num(total) + ' matching rows' : '') + (more ? ' · preview only' : '');
              graph.innerHTML = '<div class="cm-more">' + esc(cap) + (bulk && trace.counts[0] > 1 ? ' · Median of ' + trace.counts[0] + ' features' : '') + '</div>';
              if (!a) graph.insertAdjacentHTML('beforeend', '<div>No numeric values were reported.</div>');else if (special) {
                graph.insertAdjacentHTML('beforeend', '<div class="cm-stat"><table><thead><tr><th>Column</th><th>Reported value</th></tr></thead><tbody>' + xs.map((x, u) => '<tr><td>' + esc(labels[u]) + '</td><td>' + fmt(x) + '</td></tr>').join('') + '</tbody></table></div>');
              } else graph.insertAdjacentHTML('beforeend', chart(xs, labels, a, bulk ? '#276D9F' : '#60A897'));
              summary.innerHTML = (a && !special ? '<div><b>Median ' + fmt(a.median) + '</b></div><div>Quartiles ' + fmt(a.lo) + ' to ' + fmt(a.hi) + '</div><div>Mean ' + fmt(a.mean) + '</div>' : '') + '<div>' + num(a?.n || 0) + ' of ' + num(m.n) + ' reported</div><div class="cm-links">' + go(hit.v, hit.x) + '<button type="button" class="cm-link">Values TSV</button></div>';
              summary.querySelector('button').onclick = () => tsv('HiMOHub-' + key + '-values.tsv', [['Project', 'Matrix', 'Feature', 'Scale', 'Column', 'Value'], ...labels.map((label, i) => [study.project, key, hit.v, scale, label, xs[i]])]);
            }
            if (picker) picker.onchange = () => show(+picker.value).catch(fail);
            await show(0);
          } catch (e) {
            fail(e);
          }
        }
      }
      await Promise.all(Array.from({
        length: Math.min(3, jobs.length)
      }, worker));
      if (active()) {
        const n = ledger.filter(r => r.key).length,
          h = ledger.filter(r => r.status === 'Shown').length;
        report.textContent = n ? num(h) + ' of ' + num(n) + ' matrices with values' : 'No sample matrices available';
        out.disabled = !ledger.length;
      }
    }
    form.onsubmit = e => {
      e.preventDefault();
      search().catch(e => {
        report.textContent = e.message;
      });
    };
    const pick = form.querySelector('select');
    if (pick) pick.onchange = () => {
      form.elements.term.value = pick.value;
      form.requestSubmit();
    };
    form.elements.exact.onchange = () => form.requestSubmit();
    await search();
  };
})();
