'use strict';

const clinicalQuery42 = (id, view, data = {}) => get(ur('/api/clinical42', {
  id,
  view,
  ...data
}));
function scOrClinical42(id, op, h) {
  if (op === 'map' && (h.group.startsWith('r_') || h.group.endsWith('46'))) return clinicalQuery42(id, 'map', {
    ...h,
    by: h.group
  });
  return scget(id, op, h);
}
async function addFields42(id, f, metadata) {
  const meta = metadata || (await clinicalQuery42(id, 'info'));
  if (id === 204) {
    delete f.fields.reference;
    delete f.fields.arm;
    delete f.fields.disease;
  }
  for (let [k, r] of Object.entries(meta.fields)) if (k.startsWith('r_') || k.endsWith('46')) {
    f.fields[k] = r.labels.map((label, j) => ({
      label,
      n: r.totals[j]
    }));
    f.fields[k].title = r.title;
  }
}
function strip42(t, id, tab, g) {
  const x = t.clinical42,
    u = (k, txt, params = {}) => tab === k ? '' : a30(studyURL(id, {
      tab: k,
      ...params
    }), txt);
  if (!['overview', 'map'].includes(tab)) return '';
  const links = [];
  if (t.contrasts || x.multiple) links.push(u('genes', 'Compare expression'), u('proportions', 'Compare proportions'));
  links.push(u('pair', 'Gene correlation'), u('tf', 'Transcription factors'), u('cci', 'Cell communication'), t.paths44 ? u('order', 'Pseudotime') : '', u('gsea', 'GSEA'));
  return '<div class="links42"><strong>Study tools</strong>' + links.filter(Boolean).join('') + '</div>';
}
function chart42(root, labels, rows, colors, name, donor, expression) {
  const prob = v => !Number.isFinite(v) ? '–' : v === 0 ? '<1e−300' : +v.toPrecision(3);
  const methods = donor ? [...new Set(rows.map(r => r.method).filter(Boolean))].join(' · ') : '';
  const num = v => v == null ? 'NA' : v === 0 ? '0' : v < .01 ? v.toExponential(1) : v.toFixed(2);
  // Reserve space for values without extending a percentage axis beyond 100.
  const high = Math.max(.001, ...rows.flatMap(r => r.values));
  const max = expression ? high * 1.2 : Math.min(100, high * 1.2),
    start = Math.min(345, Math.max(166, ...rows.map(r => clusterLabels65.caption(r.label).length * 7.5 + 18)));
  const step = 16 * labels.length + 13,
    width = donor ? 380 : 525,
    right = start + width,
    h = step * rows.length + 59;
  const unit = expression ? 'Mean log expression' : donor ? 'Mean donor proportion (%)' : 'Profile share (%)';
  let s = tx30(4, 19, 'Population', 'start', 'font-weight="bold"') + tx30(start, 19, unit, 'start', 'font-weight="bold"');
  if (donor) s += tx30(right + 138, 19, 'Δ (pp)', 'end', 'font-weight="bold"') + tx30(right + 217, 19, 'P', 'end', 'font-weight="bold"') + tx30(right + 296, 19, 'BH q', 'end', 'font-weight="bold"');
  for (let j = 0; j <= 4; j++) {
    let x = start + width * j / 4;
    s += (j > 0 && j < 4 ? line30(x, 45, x, h - 8, '#dae5ee') : '') + tx30(x, 38, +(max * j / 4).toPrecision(3), 'middle');
  }
  rows.forEach((r, j) => {
    const y = 47 + step * j,
      cy = y + step / 2;
    s += tx30(start - 13, cy, tip30(r.label, 45), 'end');
    if (donor) {
      s += tx30(right + 138, cy, (r.effect > 0 ? '+' : '') + r.effect.toFixed(2), 'end');
      s += tx30(right + 217, cy, prob(r.p), 'end') + tx30(right + 296, cy, prob(r.q), 'end', Number.isFinite(r.q) && r.q < .05 ? 'font-weight="bold"' : '');
    }
    r.values.forEach((v, k) => {
      let dy = y + 3 + k * 16,
        w = (v || 0) / max * width;
      s += rect30(start, dy, w, 12, colors[k], clusterLabels65.caption(r.label) + ' · ' + labels[k] + ' · ' + num(v), window.plotFrame61.bar) + tx30(w + 55 >= width ? right + 6 : start + w + 6, dy + 11, num(v));
    });
    s += line30(3, y + step - 2, right + (donor ? 301 : 72), y + step - 2, '#e6eef3');
  });
  s += window.plotFrame61.svg(start, 45, width, h - 53);
  const w = right + (donor ? 311 : 84);
  const key = labels.map((t, k) => rect30(5, k * 20 + 3, 13, 13, colors[k]) + tx30(26, k * 20 + 14, t)).join('');
  const line = labels.length * 20 + 6;
  if (methods) s += tx30(right + 296, 38, methods, 'end');
  plot30(root, svg30(w, h, s), name);
  if (root.classList.contains('abChart44')) root.insertAdjacentHTML('afterbegin', '<div class="keyab44">' + labels.map((t, k) => '<span><i style="background:' + colors[k] + '"></i>' + e(t) + '</span>').join('') + '</div>');
  // Include the group key when saving a standalone SVG, even with the HTML legend outside the plot.
  const full = svg30(w, h + line, key + '<g transform="translate(0,' + line + ')">' + s + '</g>');
  root.querySelector('button').onclick = () => dl(name + '.svg', full, 'image/svg+xml');
  if (window.Box59) {
    const png = el('button', 'Download PNG');
    png.type = 'button';
    png.onclick = async () => {
      const svg = new DOMParser().parseFromString(full, 'image/svg+xml').documentElement;
      try {
        await Box59.save(svg, name, 'png');
      } catch {
        png.textContent = 'Retry PNG';
      }
    };
    root.append(png);
  }
}
async function composition42(root, id, f, tab = 'composition') {
  const info = await clinicalQuery42(id, 'info'),
    fields = info.fields,
    project = cat.studies[id];
  const info169 = info.abundance ? await get(ur('/api/donor15', {
    view: 'info',
    id
  })) : null;
  const designs113 = String(info169?.id) === String(id) && Array.isArray(info169?.contrasts) ? info169.contrasts.filter(c => Array.isArray(c.models)) : [];
  const allTests = designs113.filter(c => c.prop_n);
  const splits = Object.entries(fields).map(([k, r]) => [k, r.title + (k === 'all' ? '' : ' (' + r.labels.length + ')')]);
  const metrics = [...(allTests.length ? [['donor', 'Donor proportions']] : []), ['pooled', 'Profile proportions'], ['gene', 'Gene expression']];
  const contrast = allTests.length ? sel('contrast', 'Donor comparison', opts(allTests.map(c => [c.key, c.title]))) : '';
  const intro = tab === 'composition' ? '' : tab === 'genes' ? 'Donor-level expression tests are unavailable.' : 'Donor-level abundance tests are unavailable.';
  root.innerHTML = '<div class="panel42">' + (info.note ? '<p class="note42">' + e(info.note) + '</p>' : '') + (intro ? '<p class="note42">' + e(intro + ' ' + (info.reason || '') + ' Group means only.') + '</p>' : '') + '<form class="bar30 controls42">' + sel('metric', 'Measure', opts(metrics)) + contrast + sel('by', 'Group by', opts(splits)) + sel('group', 'Population', opts([['lineage', 'Cell type'], ['subtype', 'Subtype'], ['local', 'Project cell type']])) + '<label>Gene' + sym30('gene', par.get('gene') || '', 'e.g. S100A8') + '</label><button class="primary">Plot</button></form><div class="panel42body" aria-live="polite"></div></div>';
  const form = root.querySelector('form'),
    u = form.elements,
    body = root.querySelector('.panel42body');
  // Build the outgoing comparison from the displayed grouping, not the first
  // donor model in the project. A donor contrast and a metadata field are distinct.
  const actions113 = el('div', '', 'row30');
  form.after(actions113);
  const nav113 = [...document.querySelectorAll('.studyNav30 a,.links42 a')].map(a => {
    const url = new URL(a.href, location.href);
    return [a, url.searchParams.get('tab'), url.pathname];
  }).filter(([, tab, path]) => path === '/study' && ['genes', 'proportions'].includes(tab));
  function links113(level, by, test, displayed, gene) {
    actions113.replaceChildren();
    const reset = () => {
      for (const [a, tab] of nav113) a.href = studyURL(id, {
        tab,
        group: level,
        from113: 'choose'
      });
    };
    reset();
    if (!displayed || !['lineage', 'subtype', 'local'].includes(level)) return;
    let expression, proportion, options;
    if (test) {
      if (level === 'local') return;
      const exact = (tab, designs) => {
        const menu = comparisonMenu44(designs, fields).find(m => m.data?.some(c => c.key === test.key));
        if (!menu) return;
        const a = menu.labels.indexOf(test.case),
          b = menu.labels.indexOf(test.ref);
        const c = menu.data.find(x => x.case === test.case && x.ref === test.ref || x.case === test.ref && x.ref === test.case);
        if (a < 0 || b < 0 || a === b || c?.key !== test.key) return;
        return {
          tab,
          by: menu.key,
          a,
          b,
          group: level,
          from113: 'donor',
          cid113: test.key
        };
      };
      proportion = exact('proportions', allTests);
      expression = exact('genes', designs113.filter(c => c.models.length));
      const allowed = level === 'subtype' ? 'subtype' : 'class';
      options = test.models.filter(m => m.level === 'all' || m.level === allowed).sort((a, b) => Number(b.level === 'all') - Number(a.level === 'all')).map(m => [m.key, m.label]);
      if (!options.length || options[0][0] !== test.models.find(m => m.level === 'all')?.key) expression = null;
    } else {
      if (!Object.hasOwn(fields, by) || fields[by].labels.length < 2) return;
      const exact = {
        by,
        group: level,
        from113: 'metadata'
      };
      if (fields[by].labels.length === 2) Object.assign(exact, {
        a: 0,
        b: 1
      });
      proportion = {
        ...exact,
        tab: 'proportions'
      };
      expression = {
        ...exact,
        tab: 'genes',
        gene
      };
      options = [['', 'All profiles'], ...f.fields[level].flatMap((item, i) => displayed.has(item.label) ? [[level + ':' + i, item.label]] : [])];
    }
    const put = (kind, link, href) => {
      link.href = href;
      for (const [a, tab] of nav113) if (tab === kind) a.href = href;
    };
    if (proportion) {
      const link = el('a', 'Compare proportions', 'b30');
      put('proportions', link, studyURL(id, {
        ...proportion,
        population: level
      }));
      actions113.append(link);
    }
    if (expression) {
      const area = el('label', 'Expression population '),
        which = document.createElement('select');
      which.dataset.population113 = '';
      which.style.maxWidth = 'min(100%,23rem)';
      for (const [value, label] of options) which.add(new Option(label, value));
      const link = el('a', 'Compare expression', 'b30');
      const sync = () => {
        const value = which.value;
        const data = {
          ...expression,
          population: value
        };
        if (test) Object.assign(data, {
          model: value,
          reverse71: 0
        });
        put('genes', link, studyURL(id, data));
      };
      which.onchange = sync;
      sync();
      area.append(which);
      area.style.minWidth = '0';
      actions113.append(area, link);
    }
  }
  function pairedLinks169(test, data, selected) {
    const items = Paired169.list(id, test, data);
    const which = actions113.querySelector('[data-population113]');
    const links = [...actions113.querySelectorAll('a')];
    const find = tab => links.find(a => new URL(a.href).searchParams.get('tab') === tab);
    const expression = find('genes'),
      fractions = find('proportions');
    if (!which || !expression || !fractions || !items.length) {
      if (selected) {
        links113('lineage', null, null, null);
        actions113.textContent = 'Selected cell type unavailable.';
      }
      return;
    }
    const sync = which.onchange,
      original = fractions.getAttribute('href');
    const box = document.createElement('span');
    box.setAttribute('aria-live', 'polite');
    actions113.append(box);
    for (const x of items) if (!x.model) which.add(new Option(x.p.label + ' (proportions only)', x.key));
    which.onchange = () => {
      const x = items.find(t => t.key === which.value);
      const model = test.models.find(m => m.key === which.value);
      box.replaceChildren();
      if (!model) {
        expression.hidden = true;
        expression.style.display = 'none';
        expression.removeAttribute('href');
        for (const [a, tab] of nav113) if (tab === 'genes') a.href = studyURL(id, {
          tab,
          group: 'lineage',
          from113: 'choose'
        });
      } else {
        expression.hidden = false;
        expression.style.display = '';
        sync();
      }
      if (x) Paired169.write(box, x);
      const url = new URL(original, location.origin);
      if (x) url.searchParams.set('class169', x.key);
      fractions.href = url.pathname + url.search;
      for (const [a, tab] of nav113) if (tab === 'proportions') a.href = fractions.href;
      Paired169.save(x?.key);
      if (!model && !x) box.textContent = 'Selected cell type unavailable. Choose a cell type.';
    };
    if (selected) {
      if (items.some(x => x.key === selected)) which.value = selected;else which.selectedIndex = -1;
      which.onchange();
    }
  }
  u.by.value = info.default;
  if (tab === 'genes' || par.has('gene') && tab !== 'proportions') u.metric.value = 'gene';else if (par.has('by') || par.get('group') === 'local' || tab === 'proportions') u.metric.value = 'pooled';
  val30(form);
  if (tab !== 'composition' && !par.has('metric')) u.metric.value = tab === 'genes' ? 'gene' : 'pooled';
  let seq = 0;
  const toggle = (el, on) => {
    if (el) {
      el.parentNode.hidden = !on;
      el.disabled = !on;
    }
  };
  async function update() {
    const token = ++seq,
      by = u.by.value,
      metric = u.metric.value,
      donor = metric === 'donor',
      expr = metric === 'gene';
    toggle(u.by, !donor);
    toggle(u.contrast, donor);
    toggle(u.gene, expr);
    u.group.options[2].disabled = donor;
    if (donor && u.group.value === 'local') u.group.value = 'lineage';
    const level = u.group.value,
      selTest = donor ? allTests.find(c => c.key === u.contrast.value) : null;
    if (donor && !selTest) {
      links113(level, by, null, null);
      body.textContent = 'Choose an available donor comparison.';
      return;
    }
    const prior169 = actions113.querySelector('[data-paired169]')?.dataset.paired169;
    const selected169 = token === 1 ? par.get('class169') : prior169?.startsWith(selTest?.key + '__') ? prior169 : null;
    const gene = expr ? u.gene.value.trim() : '';
    studyLevel67(level);
    links113(level, by, selTest, null);
    const params = {
      tab,
      metric,
      group: level,
      by: !donor ? by : null,
      contrast: selTest?.key,
      gene
    };
    history.replaceState(null, '', studyURL(id, params));
    if (expr && !gene) {
      body.innerHTML = '<p>Enter a measured gene to compare expression across groups.</p><div class="row30">' + f.genes.slice(0, 6).map(g => b30(studyURL(id, {
        ...params,
        gene: g
      }), g)).join('') + '</div>';
      return;
    }
    body.textContent = 'Loading comparison…';
    try {
      let data = donor ? await get(ur('/api/donor15', {
        id,
        view: 'proportions',
        contrast: selTest.key
      })) : await clinicalQuery42(id, 'summary', {
        by,
        level,
        gene
      });
      if (token !== seq) return;
      let labels,
        legend,
        note,
        title,
        rows,
        cols,
        table,
        actions = [],
        file = 'HiMOHub_' + id + '_' + level + '_' + (donor ? selTest.key : by) + (expr ? '_' + data.gene : '');
      if (donor) {
        const c = selTest;
        labels = [c.case, c.ref];
        legend = labels.map((a, j) => a + ' (n = ' + [c.n_case, c.n_ref][j] + ')');
        table = data.rows.filter(v => v.level === (level === 'lineage' ? 'class' : 'subtype'));
        if (!table.length) {
          body.innerHTML = '<p>This contrast has no eligible ' + (level === 'lineage' ? 'cell types' : 'subtypes') + '.</p>' + b30(studyURL(id, {
            ...params,
            group: data.rows[0]?.level === 'class' ? 'lineage' : 'subtype'
          }), 'View tested populations');
          return;
        }
        rows = table.map(v => ({
          ...v,
          values: [v.case_mean, v.ref_mean]
        }));
        title = level === 'lineage' ? 'Cell types' : 'Subtypes';
        note = (c.paired ? 'Paired donors. ' : '') + (c.tier !== 'Primary' ? 'Exploratory comparison. ' : '') + (level === 'lineage' ? 'Each donor’s named profiles form the denominator.' : 'Each donor’s parent cell type forms the denominator.') + ' Δ in percentage points.';
        cols = {
          label: 'Population',
          denominator: 'Denominator',
          n_case: 'N₁',
          n_ref: 'N₂',
          case_mean: c.case + ' (%)',
          ref_mean: c.ref + ' (%)',
          effect: 'Δ (pp)',
          lo: '95% CI low',
          hi: '95% CI high',
          p: 'P',
          q: 'BH q',
          method: 'Test'
        };
        actions.push(a30(studyURL(id, {
          tab: 'composition',
          metric: 'pooled',
          by: info.default,
          group: level
        }), 'View source groups'), a30(ur('/api/donor15.tsv', {
          id,
          view: 'proportions',
          contrast: c.key
        }), 'All tested populations (TSV)'));
      } else {
        const m = data.groups;
        labels = m.labels;
        legend = labels.map((v, k) => v + ' (' + fmt(m.totals[k]) + ' profiles)');
        title = (expr ? data.gene + ' expression' : 'Cell composition') + (by === 'all' ? '' : ' by ' + m.title.toLowerCase());
        note = (by === 'all' && !info.multiple ? 'No second documented group. ' : '') + (m.role === 'technical' ? 'Technical split. ' : '') + (expr ? 'Mean log1p expression per 10,000 in measured profiles · ' : 'Percentage of named profiles · ') + (m.omitted ? fmt(m.omitted) + ' profiles without a label are excluded. ' : '') + 'Pooled by group.';
        const pops = f.fields[level];
        table = [];
        rows = pops.map((p, j) => {
          let total = 0;
          const values = labels.map((group, k) => {
            const n = data.counts[k][j],
              measured = expr ? data.measured[k][j] : n,
              pct = n * 100 / m.totals[k],
              v = expr ? measured ? data.sums[k][j] / measured : null : pct;
            total += n;
            table.push({
              population: p.label,
              group,
              profiles: n,
              total: m.totals[k],
              pct,
              ...(expr ? {
                gene: data.gene,
                measured,
                mean: v,
                detected: measured ? 100 * data.positive[k][j] / measured : null
              } : {})
            });
            return v;
          });
          return {
            label: p.label,
            values,
            total
          };
        }).filter(a => a.total).sort((a, b) => b.total - a.total);
        cols = {
          population: 'Population',
          group: m.title,
          profiles: 'Profiles',
          total: 'Group total',
          pct: 'Profiles (%)',
          ...(expr ? {
            gene: 'Gene',
            measured: 'Measured',
            mean: 'Mean log expression',
            detected: 'Detected (%)'
          } : {})
        };
        if ((by.startsWith('r_') || by.endsWith('46')) && labels.length <= 80) actions.push(a30(studyURL(id, {
          tab: 'map',
          group: by
        }), 'Map these groups'));
        if (expr && project.contrasts) actions.push(a30(studyURL(id, {
          tab: 'genes',
          gene: data.gene,
          from113: 'choose'
        }), 'Select a donor model for ' + data.gene));
      }
      links113(level, by, selTest, new Set(rows.map(r => r.label)), expr ? data.gene : '');
      if (donor && level === 'lineage' && Paired169.eligible(id, selTest)) pairedLinks169(selTest, data, selected169);
      const colors = donor ? [HimoPalette.red, HimoPalette.blue] : colors42(labels);
      body.innerHTML = '<div class="head42"><h3>' + e(title) + '</h3><div class="row30">' + actions.join('') + '</div></div><p>' + e(note) + '</p>' + '<div class="key42"></div><div class="chart42"></div><div class="pager42"></div>' + (!donor ? '<details class="src42"><summary>Group source</summary>' + e(data.groups.source) + '</details>' : '') + '<div class="table42"></div>';
      const node = key => body.querySelector('.' + key + '42');
      const heat = labels.length > 5,
        step = heat ? 32 : labels.length > 2 ? 12 : 18,
        span = 20;
      let from = 0,
        first = 0;
      function render() {
        const part = rows.slice(from, from + step),
          end = Math.min(first + span, labels.length);
        const name = file + '_' + (from + 1) + '_' + (first + 1);
        if (heat) {
          const measurement = new Map(table.map(r => [JSON.stringify([r.population, r.group]), expr ? r.measured : r.profiles]));
          const matrix = part.flatMap(p => p.values.slice(first, end).map((v, k) => ({
            row: p.label,
            col: labels[first + k],
            mean: v,
            pct: v,
            measured: measurement.get(JSON.stringify([p.label, labels[first + k]]))
          })));
          matrix30(node('chart'), matrix, 'heat', expr ? 'mean' : 'pct', name);
        } else {
          node('key').innerHTML = legend.map((v, k) => '<span><i style="background:' + colors[k] + '"></i>' + e(v) + '</span>').join('');
          chart42(node('chart'), legend, part, colors, name, donor, expr);
        }
        let div = node('pager');
        div.replaceChildren();
        function pager(key, a, b, total, step, cb) {
          if (total <= step) return;
          for (const x of [-1, 0, 1]) {
            if (x === 0) {
              div.append(el('span', key + ' ' + (a + 1) + '–' + b + ' of ' + total));
              continue;
            }
            let btn = el('button', x === 1 ? 'Next' : 'Previous');
            btn.disabled = x === 1 ? b === total : a === 0;
            btn.onclick = () => {
              cb(a + step * x);
              render();
            };
            div.append(btn);
          }
        }
        pager('Populations', from, from + part.length, rows.length, step, x => from = x);
        pager('Groups', first, end, labels.length, span, x => first = x);
      }
      render();
      pages30(node('table'), table, cols, {}, file);
    } catch (x) {
      if (token === seq) err30(body, x);
    }
  }
  form.onsubmit = ev => {
    ev.preventDefault();
    update();
  };
  for (let sel of form.querySelectorAll('select')) sel.onchange = update;
  if ((par.has('contrast') || par.get('metric') === 'donor' || par.has('class169')) && (['id', 'metric', 'group', 'contrast', 'class169'].some(k => par.getAll(k).length > 1) || !allTests.length || u.metric.value !== 'donor' || par.has('contrast') && allTests.filter(c => c.key === par.get('contrast')).length !== 1 || par.has('class169') && (!par.has('contrast') || u.group.value !== 'lineage' || par.has('k')))) {
    if (u.contrast) u.contrast.selectedIndex = -1;
    links113(u.group.value, u.by.value, null, null);
    body.textContent = 'This donor comparison is unavailable. Choose an available comparison.';
    return;
  }
  update();
}
async function groupLinks42(root, id) {
  const info = await clinicalQuery42(id, 'info');
  const rows = Object.entries(info.fields).map(([key, m]) => ({
    key,
    title: m.title,
    levels: m.labels.length,
    groups: m.labels.slice(0, 5).join(' · ') + (m.labels.length > 5 ? ' …' : ''),
    n: m.totals.reduce((a, b) => a + b, 0),
    omitted: m.omitted ?? 0,
    source: m.source
  })).filter(r => r.key !== 'all' || !info.multiple);
  root.innerHTML = (info.note ? '<p>' + e(info.note) + '</p>' : '') + '<div class="row30">' + a30('/v42/groups/' + id + '.tsv', 'All group counts (TSV)') + (info.abundance ? a30(studyURL(id, {
    tab: 'composition'
  }), 'Donor proportions') : '') + '</div>' + table30({
    title: 'Compare by',
    levels: 'Groups',
    groups: 'Source labels',
    n: 'Labeled profiles',
    omitted: 'Unlabeled',
    source: 'Source'
  }, rows, {
    title: r => a30(studyURL(id, {
      tab: 'composition',
      by: r.key,
      metric: 'pooled'
    }), r.title)
  });
}
function colors42(names) {
  if (names.length > 5) return HimoPalette.forLabels(names);
  const lookup = {
    control: '#276D9F',
    normal: '#276D9F',
    case: '#E05F48',
    'study control': '#276D9F',
    healthy: '#276D9F',
    'healthy control': '#276D9F',
    reference: '#276D9F',
    disease: '#E05F48',
    inflamed: '#E05F48'
  };
  let seen = new Set();
  const cols = names.map(v => {
    let c = Object.hasOwn(lookup, v.toLowerCase()) ? lookup[v.toLowerCase()] : null;
    if (c && seen.has(c)) return null;
    if (c) seen.add(c);
    return c;
  });
  const extra = ['#726BAE', '#60A897', '#EA945A', '#276D9F', '#E05F48', '#86A667'].filter(c => !seen.has(c));
  return cols.map(c => c || extra.shift());
}
