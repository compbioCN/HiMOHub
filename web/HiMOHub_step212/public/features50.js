'use strict';

// Local explorer. The matrix stays in the worker. Request only the two displayed rows.
;
(() => {
  const finite = Number.isFinite;
  const listeners = new WeakMap();
  const names = {
    bulk: 'Gene',
    counts: 'Gene',
    cluster: 'Gene',
    protein: 'Protein',
    beta: 'CpG or region',
    metabolite: 'Metabolite or lipid',
    microbe: 'Taxon',
    other: 'Feature'
  };
  const short = (v, n) => Array.from(v).length > n ? Array.from(v).slice(0, n - 1).join('') + '…' : v;
  const number = v => finite(v) ? String(+v.toPrecision(5)) : 'NA';
  function ranks(v) {
    const out = [],
      sorted = v.map((x, i) => i).sort((i, j) => v[i] - v[j]);
    for (let i = 0, j; i < v.length; i = j) {
      j = i + 1;
      while (j < v.length && v[sorted[i]] === v[sorted[j]]) j++;
      for (let k = i; k < j; k++) out[sorted[k]] = (i + j + 1) / 2;
    }
    return out;
  }
  function spearman(pairs) {
    if (pairs.length < 3) return null;
    const x = ranks(pairs.map(t => t.x)),
      y = ranks(pairs.map(t => t.y)),
      m = (x.length + 1) / 2;
    let xx = 0,
      yy = 0,
      xy = 0;
    for (let i = 0; i < x.length; i++) {
      const u = x[i] - m,
        v = y[i] - m;
      xx += u * u;
      yy += v * v;
      xy += u * v;
    }
    return xx && yy ? xy / Math.sqrt(xx * yy) : null;
  }
  function quantile(sorted, p) {
    const t = (sorted.length - 1) * p,
      i = Math.floor(t);
    return sorted[i] + (t - i) * ((sorted[i + 1] ?? sorted[i]) - sorted[i]);
  }
  function scale(values, a, b) {
    const min = Math.min(...values),
      max = Math.max(...values);
    const delta = max - min || Math.abs(min) || 1;
    const pad = delta * (max > min ? .08 : .25) || 1;
    const lo = min - pad,
      hi = max + pad;
    const raw = (hi - lo) / 4,
      magnitude = 10 ** Math.floor(Math.log10(raw));
    const step = ([1, 2, 2.5, 5, 10].find(k => k * magnitude >= raw) || 10) * magnitude;
    const ticks = [];
    for (let j = 0; j < 6; j++) {
      const v = (Math.ceil(lo / step) + j) * step;
      if (!finite(v) || v > hi) break;
      if (v >= lo && !ticks.includes(v)) ticks.push(v);
    }
    // High-precision measurements with nearly identical values get offset labels.
    const offset = Math.abs(min) > delta * 1000 ? min : 0;
    return {
      pos: v => a + (b - a) * ((v - lo) / (hi - lo)),
      ticks,
      offset,
      label: v => String(+(v - offset).toPrecision(4))
    };
  }
  if (typeof module !== 'undefined') module.exports = {
    spearman,
    quantile,
    scale
  };
  if (typeof window === 'undefined') return;
  const line = (x, y, u, v, stroke = '#d6e1eb', w = 1) => '<line x1="' + x + '" y1="' + y + '" x2="' + u + '" y2="' + v + '" stroke="' + stroke + '" stroke-width="' + w + '"/>';
  const text = (x, y, s, anchor = 'middle', extra = '') => '<text x="' + x + '" y="' + y + '" text-anchor="' + anchor + '" ' + extra + '>' + e(s) + '</text>';
  const measure = document.createElement('canvas').getContext('2d');
  measure.font = '14px Arial';
  function fit(str, px) {
    if (measure.measureText(str).width <= px) return str;
    let n = Math.min(str.length, Math.floor(px / 4));
    while (n > 1 && measure.measureText(short(str, n)).width > px) n--;
    return short(str, n);
  }
  function svg(h, title, content) {
    return '<svg xmlns="http://www.w3.org/2000/svg" role="img" viewBox="0 0 520 ' + h + '" width="520" height="' + h + '" font-family="Arial, sans-serif" font-size="14" fill="black"><title>' + e(title) + '</title><rect width="100%" height="100%" fill="white"/>' + content + '</svg>';
  }
  function point(r, x, y, label) {
    return '<circle data-row="' + r.i + '" cx="' + x + '" cy="' + y + '" r="4.8" stroke="#102846" stroke-width=".6" fill="' + r.color + '" fill-opacity=".85"><title>' + e(label) + '</title></circle>';
  }
  function xTicks(s, top, bot) {
    return s.ticks.map(v => line(s.pos(v), top, s.pos(v), bot) + text(s.pos(v), bot + 20, s.label(v))).join('');
  }
  function axisLabel(name, unit, s, px) {
    const suffix = ' (' + unit + ')' + (s.offset ? ' − ' + s.offset : '');
    return fit(name.split(' · ')[0], Math.max(20, px - measure.measureText(suffix).width)) + suffix;
  }
  // The worker has already selected the arms and their contributing matrix columns.
  // Match its finite within-arm means and complete-pair rule. No second test.
  function donorPlot206(fit, raw, first) {
    const {
      model: m,
      row: r
    } = fit;
    const mean = a => a.reduce((s, v) => s + v, 0) / a.length;
    const aggregate = (indices, arm) => {
      const points = indices.map(j => raw[j]).filter(x => finite(x.x));
      if (!points.length) return null;
      const a = points[0];
      return {
        group: a.group,
        donor: a.donor,
        sample: a.donor,
        color: a.color,
        arm,
        indices: points.map(x => x.i),
        samples: points.map(x => x.sample),
        x: mean(points.map(x => x.x))
      };
    };
    const arms = [m.one, m.two].map((groups, i) => groups.map(ix => aggregate(ix, i + 1)));
    const [one, two] = arms.map((a, i) => a.filter((v, j) => v && (!m.paired || arms[1 - i][j])));
    const reversed = one[0]?.group !== first;
    // workspace47 sends na and nb in display order. Means and effect stay in test order.
    const [n1, n2] = reversed ? [r.nb, r.na] : [r.na, r.nb];
    if (one.length !== n1 || two.length !== n2 || mean(one.map(x => x.x)) !== r.a || mean(two.map(x => x.x)) !== r.b || r.samples_a != null && one.reduce((s, x) => s + x.samples.length, 0) !== r.samples_a || r.samples_b != null && two.reduce((s, x) => s + x.samples.length, 0) !== r.samples_b || m.paired && one.some((x, j) => x.donor !== two[j].donor)) return null;
    const rows = reversed ? two.concat(one) : one.concat(two);
    const points = new Map();
    rows.forEach((v, i) => {
      v.i = 'd' + i;
      for (const j of v.indices) points.set(String(j), v.i);
    });
    const header = m.paired ? n1 + ' paired donors' : rows.length + ' donors';
    const output = (feature, unit) => rows.map(x => ({
      feature,
      donor: x.donor,
      group: x.group,
      arm: x.arm,
      donor_mean: x.x,
      unit,
      contributing_samples: x.samples.length,
      sample_ids: JSON.stringify(x.samples),
      test: m.paired ? 'paired t' : 'Welch t',
      group_1: one[0].group,
      group_2: two[0].group,
      donors_1: n1,
      donors_2: n2,
      tested_pairs: m.paired ? n1 : null,
      mean_1: r.a,
      mean_2: r.b,
      group_1_minus_2: r.effect,
      p: r.p,
      bh_q: r.q
    }));
    return {
      rows,
      points,
      header,
      output
    };
  }
  function profile(rows, name, unit, cluster, grouped, stat) {
    const all = rows.filter(r => finite(r.x)),
      n = all.length;
    if (!n) return null;
    const individual = !grouped && rows.length <= 12;
    const by = r => individual ? r.sample : grouped ? r.group : 'All samples';
    const keys = Array.from(new Set(rows.map(by)));
    const top = stat ? 88 : 46,
      bot = Math.max(stat ? 309 : 267, top + keys.length * (individual ? 27 : 42)),
      left = 147,
      right = 480;
    const s = scale(all.map(r => r.x), left, right),
      X = s.pos;
    let html = text(left, 23, stat?.header || n + ' ' + (cluster ? 'cluster' : 'sample') + (n > 1 ? 's' : ''), 'start', 'font-weight="bold"');
    if (stat) html += text(260, 47, stat.test) + text(260, 70, stat.values, 'middle', 'font-weight="bold"');
    html += xTicks(s, top, bot);
    if (!individual && keys.some(key => all.filter(r => by(r) === key).length >= 3)) html += text(right, 23, 'Median and IQR', 'end');
    for (const [k, key] of keys.entries()) {
      const a = all.filter(r => by(r) === key),
        vals = a.map(t => t.x).sort((a, b) => a - b);
      const step = (bot - top) / keys.length,
        y = top + (k + .5) * step;
      html += '<g><title>' + e(key) + '</title>' + text(left - 12, y + (individual ? 5 : -5), fit(key, 126), 'end');
      if (!individual) html += text(left - 12, y + 13, 'n = ' + a.length, 'end');
      html += '</g>';
      html += line(left, y, right, y);
      if (a.length >= 3) {
        const low = X(quantile(vals, .25)),
          high = X(quantile(vals, .75)),
          mid = X(quantile(vals, .5));
        const half = Math.min(20, step * .3);
        html += '<rect x="' + low + '" y="' + (y - half) + '" width="' + (high - low) + '" height="' + 2 * half + '" fill="' + a[0].color + '" fill-opacity=".24" stroke="#112b47"/>' + line(mid, y - half, mid, y + half, 'black', 2);
      }
      a.forEach((r, i) => {
        const jitter = a.length < 2 ? 0 : ((i * .61803398875 + .5) % 1 - .5) * Math.min(step * .65, 110, 16 * Math.sqrt(a.length));
        html += point(r, X(r.x), y + jitter, r.sample + ' · ' + name + ' ' + number(r.x));
      });
    }
    html += window.plotFrame61.svg(left, top, right - left, bot - top);
    html += text((left + right) / 2, bot + 47, axisLabel(name, unit, s, 330));
    return svg(bot + 59, name + ' across ' + (stat?.header ? 'donors' : cluster ? 'clusters' : 'samples'), html);
  }
  function scatter(pairs, a, b, unit, grouped, sampleCaption = false) {
    if (!pairs.length) return null;
    const top = 46,
      bot = 267,
      left = 96,
      right = 480;
    const x = scale(pairs.map(t => t.x), left, right),
      y = scale(pairs.map(t => t.y), bot, top);
    const rho = spearman(pairs);
    const stat = rho == null ? pairs.length < 3 ? 'At least 3 pairs needed for ρ' : 'ρ undefined for constant values' : 'Spearman ρ = ' + rho.toFixed(3);
    let html = text(left, 23, stat, 'start', 'font-weight="bold"') + text(right, 23, 'n = ' + pairs.length + (sampleCaption ? ' samples' : ''), 'end');
    html += xTicks(x, top, bot);
    for (const v of y.ticks) html += line(left, y.pos(v), right, y.pos(v)) + text(left - 9, y.pos(v) + 5, y.label(v), 'end');
    html += window.plotFrame61.svg(left, top, right - left, bot - top);
    html += text((left + right) / 2, bot + 47, axisLabel(a, unit, x, 360));
    html += text(17, 157, axisLabel(b, unit, y, 291), 'middle', 'transform="rotate(-90 17 157)"');
    for (const r of pairs) html += point(r, x.pos(r.x), y.pos(r.y), r.sample + (r.group ? ' · ' + r.group : '') + ' · ' + number(r.x) + ', ' + number(r.y));
    const groups = grouped ? [...new Set(pairs.map(r => r.group))] : [];
    for (const [i, key] of groups.entries()) {
      const members = pairs.filter(t => t.group === key);
      const x = 31 + i % 2 * 240,
        y = 339 + Math.floor(i / 2) * 26;
      const tag = ' (n = ' + members.length + ')';
      html += '<g><title>' + e(key) + '</title><circle cx="' + x + '" cy="' + (y - 5) + '" r="5" fill="' + members[0].color + '" stroke="#102846" stroke-width=".6"/>' + text(x + 12, y, fit(key, 209 - measure.measureText(tag).width) + tag, 'start') + '</g>';
    }
    return svg(326 + 26 * Math.ceil(groups.length / 2), a + ' and ' + b, html);
  }
  function panel(host, title, raw, fn) {
    const box = document.createElement('section');
    box.innerHTML = '<div><h3>' + e(title) + '</h3>' + (raw ? '<button type="button" aria-label="Download ' + e(title) + ' SVG">SVG</button>' : '') + '</div>' + (raw ? '<div class="vis50">' + raw + '</div>' : '<p>No complete observations for this selection.</p>');
    if (raw) box.querySelector('button').onclick = () => dl('HiMOHub_' + fn + '.svg', raw, 'image/svg+xml;charset=utf-8');
    if (raw && window.Box59) {
      const png = document.createElement('button');
      png.type = 'button';
      png.textContent = 'PNG';
      png.setAttribute('aria-label', 'Download ' + title + ' PNG');
      png.onclick = async () => {
        try {
          await Box59.save(new DOMParser().parseFromString(raw, 'image/svg+xml').documentElement, 'HiMOHub_' + fn, 'png');
        } catch {
          png.textContent = 'Retry PNG';
        }
      };
      box.firstElementChild.append(png);
    }
    box.querySelector('h3').style.flex = '1 1 0';
    for (const btn of box.querySelectorAll('button')) btn.style.whiteSpace = 'nowrap';
    host.appendChild(box);
    return box;
  }
  function setOptions(inp, list, genes) {
    const q = inp.value.trim().toLowerCase();
    const opts = [];
    for (const g of genes) {
      if (!q || g.toLowerCase().includes(q)) opts.push(new Option(g, g));
      if (opts.length >= 50) break;
    }
    list.replaceChildren(...opts);
  }
  window.distribution50 = (rows, label) => profile(rows, label, 'all samples', false, true);
  window.features50 = (body, stored, worker, currentComparison, currentPair212) => {
    const {
      genes,
      samples,
      annotation,
      kind,
      unit
    } = stored;
    const cluster = kind === 'cluster',
      pair = genes.length >= 2;
    const levels = [...new Set((annotation?.rows || []).map(t => t.group))];
    const colors = HimoPalette.forLabels(levels);
    const group = levels.length > 1;
    const host = document.createElement('section');
    host.className = 'features50';
    body.replaceChildren(host);
    const get = q => host.querySelector(q);
    const input = (label, id) => '<label>' + e(label) + '<input type="search" id="' + id + '" list="' + id + 'List" autocomplete="off" spellcheck="false" required maxlength="200"><datalist id="' + id + 'List"></datalist></label>';
    host.innerHTML = '<form class="form50">' + input(names[kind] + (pair ? ' 1' : ''), 'fx50') + (pair ? '<button type="button" id="swap50" aria-label="Swap features">⇄</button>' + input(names[kind] + ' 2', 'fy50') : '') + (group ? '<label>Group<select id="subset50"><option value="">All groups</option>' + levels.map((g, i) => '<option value="' + i + '">' + e(g) + '</option>').join('') + '</select></label>' : '') + '<button class="primary">Plot</button><button id="tsv50" disabled type="button">Download TSV</button></form>' + '<div role="status" id="message50"></div><div class="plot50"></div><div id="values50"></div>';
    const x = get('#fx50'),
      y = get('#fy50'),
      save = get('#tsv50'),
      msg = get('#message50'),
      plots = get('.plot50'),
      values = get('#values50');
    // Keep the all-group display descriptive. Only an explicitly chosen, completed
    // contrast may put test results next to a subset of a multigroup matrix.
    let comparison212 = null;
    if (levels.length > 2 && !cluster) {
      const menu = get('#subset50');
      function offer212() {
        const groups = currentPair212?.();
        if (!groups || groups.length !== 2 || groups[0] === groups[1] || groups.some(g => !levels.includes(g))) return;
        comparison212 = groups;
        const option = new Option('Compare · ' + groups.join(' vs '), 'pair212');
        menu.add(option, 1);
      }
      if (currentPair212?.()) offer212();else menu.addEventListener('contrast212', offer212, {
        once: true
      });
    }
    const def = stored.suggested || [];
    x.value = genes[def[0]] || genes[0];
    if (y) y.value = genes[def[1]] || genes.find(g => g !== x.value);
    function clear() {
      listeners.get(worker)?.abort();
      save.disabled = true;
      save.onclick = null;
      plots.replaceChildren();
      values.replaceChildren();
      msg.textContent = '';
    }
    for (const item of [x, y].filter(Boolean)) {
      const list = get('#' + item.id + 'List');
      setOptions({
        value: ''
      }, list, genes);
      item.oninput = () => {
        clear();
        setOptions(item, list, genes);
      };
      item.onfocus = () => item.select();
    }
    function render(d, raw206 = false) {
      plots.replaceChildren();
      const a = genes[d.x],
        b = genes[d.y];
      const subset = get('#subset50')?.value ?? '';
      const scope212 = subset === 'pair212' ? comparison212 : null;
      const all212 = samples.map((sample, i) => {
        const meta = annotation?.rows[i];
        return {
          i,
          sample,
          group: meta?.group || '',
          donor: annotation?.donors ? meta.donor : '',
          x: d.vx[i],
          y: d.vy[i],
          color: meta && (scope212 || levels.length <= 10) ? colors[levels.indexOf(meta.group)] : HimoPalette.blue
        };
      });
      // The worker indexes the original columns. Preserve that order for aggregation
      // and use the chosen comparison order for the rows that are drawn/exported.
      const rows = scope212 ? scope212.flatMap(g => all212.filter(r => r.group === g)) : all212.filter(r => subset === '' || r.group === levels[Number(subset)]);
      const stratified = !!scope212 || levels.length <= 10 && !!annotation;
      msg.textContent = '';
      plots.classList.toggle('single50', !pair);
      // Display only a completed, matching two-group test from the local comparison tab.
      const fit = scope212 ? currentComparison?.(a, scope212) : subset === '' && levels.length === 2 && !cluster ? currentComparison?.(a) : null;
      if (scope212 && !fit) msg.textContent = 'No test for this feature in the selected comparison. Showing samples.';
      const row = fit?.row;
      let stat = '';
      if (finite(row?.p) && finite(row?.q)) {
        const test = fit.model.paired ? 'Paired t test · ' + row.na + ' pairs' : 'Welch t test · ' + row.na + ' vs ' + row.nb + (fit.model.donors ? ' donors' : ' samples');
        stat = {
          test,
          values: Box59.probability(row.p) + ' · ' + Box59.probability(row.q, 'BH q')
        };
      }
      const donor = !!(stat && fit.model.donors);
      const plot = donor ? donorPlot206(fit, all212, rows[0].group) : null;
      if (donor && !plot) msg.textContent = 'Donor means did not match the current test. Reopen Compare groups.';
      const tested = plot && !raw206;
      if (donor) stat = tested ? {
        ...stat,
        header: plot.header
      } : '';
      const left = panel(plots, a, profile(tested ? plot.rows : rows, a, unit, cluster, stratified, stat), 'profile');
      save.textContent = plot ? 'Samples TSV' : 'Download TSV';
      if (plot) {
        const controls = document.createElement('div');
        controls.className = 'bar30';
        controls.innerHTML = '<select id="view206" aria-label="Profile points"><option value="donors">Donors in test</option><option value="samples">All samples</option></select><button type="button" id="units206">Donors TSV</button>';
        left.append(controls);
        const picker = controls.firstElementChild;
        if (scope212) picker.options[1].text = 'All samples in selected groups';
        picker.value = tested ? 'donors' : 'samples';
        picker.onchange = () => {
          render(d, picker.value === 'samples');
          get('#view206').focus({
            preventScroll: true
          });
        };
        controls.lastElementChild.onclick = () => saveRows('HiMOHub_tested_donors', plot.output(a, unit));
      }
      const complete = rows.filter(r => finite(r.x) && finite(r.y));
      if (pair) panel(plots, a + ' × ' + b, scatter(complete, a, b, unit, stratified, !!plot), 'correlation');
      save.disabled = false;
      save.onclick = () => saveRows('HiMOHub_profile', rows.map(r => ({
        [cluster ? 'cluster' : 'sample']: r.sample,
        ...(annotation ? {
          group: r.group
        } : {}),
        ...(annotation?.donors ? {
          donor: r.donor
        } : {}),
        feature_1: a,
        value_1: r.x,
        ...(pair ? {
          feature_2: b,
          value_2: r.y
        } : {}),
        unit
      })));
      const columns = {
        sample: cluster ? 'Cluster' : 'Sample',
        ...(annotation ? {
          group: 'Group'
        } : {}),
        ...(annotation?.donors ? {
          donor: 'Donor'
        } : {}),
        x: a,
        ...(pair ? {
          y: b
        } : {})
      };
      const repeated = annotation?.donors && new Set(rows.map(r => r.donor)).size < rows.length;
      const note = (tested ? 'One point per donor per group.' + (plot.rows.some(x => x.indices.length > 1) ? ' Repeats are averaged.' : '') + (fit.model.paired ? ' Only complete pairs are shown. ' : ' ') : '') + (pair ? 'Spearman ρ uses ' + (cluster ? 'clusters' : 'samples') + ' measured for both features.' + (repeated && !tested ? ' Repeats count separately in the correlation.' : '') : '');
      values.innerHTML = '<p>' + e(note) + '</p><details><summary>' + (cluster ? 'Cluster' : 'Sample') + ' values (' + rows.length + ')</summary>' + table30(columns, rows) + '</details>';
      let prev = [];
      plots.onpointerover = event => {
        for (const node of prev) node.classList.remove('marked50');
        prev = [];
        const id = event.target.dataset?.row;
        const match = j => tested ? plot.points.get(j) ?? j : j;
        if (id != null) for (const node of plots.querySelectorAll('[data-row]')) if (match(node.dataset.row) === match(id)) {
          node.classList.add('marked50');
          prev.push(node);
        }
      };
      plots.onpointerleave = () => {
        for (const node of prev) node.classList.remove('marked50');
        prev = [];
      };
    }
    function match(value) {
      const id = value.trim(),
        exact = genes.indexOf(id);
      if (exact !== -1) return exact;
      const lower = id.toLowerCase();
      let found = -1;
      for (let i = 0; i < genes.length; i++) if (genes[i].toLowerCase() === lower) {
        if (found !== -1) return -1;
        found = i;
      }
      return found;
    }
    function plot() {
      clear();
      const ix = match(x.value),
        iy = pair ? match(y.value) : ix;
      if (ix < 0 || iy < 0) {
        msg.textContent = 'Select an exact feature ID from the matrix.';
        return;
      }
      if (pair && ix === iy) {
        msg.textContent = 'Select two different features.';
        return;
      }
      x.value = genes[ix];
      if (pair) y.value = genes[iy];
      const controller = new AbortController();
      listeners.set(worker, controller);
      msg.textContent = 'Reading values…';
      worker.addEventListener('message', ({
        data: d
      }) => {
        if (!host.isConnected) {
          controller.abort();
          return;
        }
        if (d.cmd === 'error' && d.action === 'features50') {
          controller.abort();
          msg.textContent = d.message;
          return;
        }
        if (d.cmd !== 'features50' || d.x !== ix || d.y !== iy) return;
        controller.abort();
        render(d);
      }, {
        signal: controller.signal
      });
      worker.postMessage({
        cmd: 'features50',
        x: ix,
        y: iy
      });
    }
    get('form').onsubmit = ev => {
      ev.preventDefault();
      plot();
    };
    if (pair) get('#swap50').onclick = () => {
      const s = x.value;
      x.value = y.value;
      y.value = s;
      plot();
    };
    if (group) get('#subset50').onchange = plot;
    plot();
  };
})();
