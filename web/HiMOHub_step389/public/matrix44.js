'use strict';

window.matrix44 = (() => {
  const endpoint = '/api/matrix44',
    manual = 'Custom columns';
  const human = v => ({
    healthy_label: 'Healthy',
    control_label: 'Control',
    case_untyped: 'Case (unspecified)',
    case: 'Case'
  })[v] || v;
  const api = p => get(ur(endpoint, p));
  function compact(numbers) {
    const sorted = [...numbers].sort((a, b) => a - b),
      parts = [];
    for (let i = 0; i < sorted.length; i++) {
      let start = sorted[i];
      while (sorted[i + 1] === sorted[i] + 1) i++;
      parts.push(start === sorted[i] ? String(start) : start + '-' + sorted[i]);
    }
    return parts.join(',');
  }
  // Data from "compare" or "lookup" only. A source row identifies a feature at this matrix level.
  function correlation(root, p, z, lookup, replay) {
    const legalId = x => /^[1-9][0-9]{0,9}$/.test(x) && Number(x) <= 2147483647;
    const feature = r => {
      const gene = String(r.gene || ''),
        id = String(r.feature || '');
      if (z.level === 'gene' && gene) return gene;
      return [gene, id !== gene ? id : ''].filter(Boolean).join(' · ') || '#' + r.row;
    };
    const quick = z.rows.slice(0, 48),
      sampled = (z.selection ?? z.total) > z.rows.length;
    const isPublic = p.field !== manual && !!z.view72?.url;
    let generation = 0,
      controller,
      disposed = false,
      axes = [],
      armed = false;
    root.innerHTML = '<h3>Correlation by group</h3><div class="picker75"></div><div class="pairStatus75" role="status"></div><div class="m44pair"></div>';
    const [, bar, note, target] = root.children;
    const plot = el('button', 'Plot', 'primary plot75');
    plot.type = 'button';
    plot.disabled = true;
    function address(x, y) {
      if (!isPublic || !root.isConnected) return;
      const here = new URL(location.href);
      if (x && y) {
        const src = new URL(z.view72.url, location.origin);
        if (src.origin !== here.origin || src.pathname !== '/assay' || src.searchParams.get('selected') !== p.key) return;
        for (const key of ['idx', 'mode', 'selected', 'field', 'a', 'b', 'rows', 'key', 'matrix', 'level']) {
          if (src.searchParams.has(key)) here.searchParams.set(key, src.searchParams.get(key));else here.searchParams.delete(key);
        }
        here.searchParams.set('cx75', x.row);
        here.searchParams.set('cy75', y.row);
      } else {
        if (!here.searchParams.has('cx75') && !here.searchParams.has('cy75')) return;
        here.searchParams.delete('cx75');
        here.searchParams.delete('cy75');
      }
      history.replaceState(history.state, '', here.pathname + here.search + here.hash);
    }
    function update() {
      const [x, y] = axes.map(a => a.value());
      const equal = !!(x && y && x.row === y.row);
      plot.disabled = !x || !y || equal || !!controller;
      if (equal) note.textContent = 'Choose two different features.';
      lookup?.refresh75?.();
    }
    function invalidate() {
      ++generation;
      controller?.abort();
      controller = null;
      if (armed) {
        window.clearCorrelation75?.();
        armed = false;
      }
      target.replaceChildren();
      note.textContent = '';
      address();
    }
    function local(q, offset, size) {
      const key = q.toLowerCase();
      const rows = q.startsWith('#') ? z.rows.filter(r => r.row === Number(q.slice(1))) : z.rows.filter(r => {
        const f = String(r.feature || '').toLowerCase();
        if (String(r.gene || '').toLowerCase() === key || f === key) return true;
        return z.level === 'gene' && f.split('|').includes(key) || f.split(' · ').includes(key);
      });
      if (sampled && !lookup && !q.startsWith('#')) return {
        unavailable: true
      };
      if (sampled && !lookup && !rows.length) return {
        unavailable: true
      };
      return {
        rows: rows.slice(offset, offset + size),
        total: rows.length,
        offset,
        limit: size
      };
    }
    function picker(axis) {
      const host = el('div', '', 'axis75');
      const hint = sampled && !lookup ? 'Preview row, e.g. #25' : 'Gene, feature ID or #row';
      host.innerHTML = '<label>Feature ' + axis + '<select name="pair' + axis + '"></select></label>' + '<form role="search"><input type="search" aria-label="Find feature ' + axis + '" enterkeyhint="search" name="find' + axis + '" placeholder="' + hint + '" autocomplete="off" spellcheck="false">' + '<button type="submit" class="find75">Find</button></form>' + '<div class="axisState75"><span role="status"></span><div></div></div>';
      bar.append(host);
      const [label, form, status] = host.children,
        select = label.firstElementChild,
        input = form.firstElementChild,
        [message, nav] = status.children;
      let entries = [],
        picked = null,
        run = 0,
        pending,
        request;
      function cancel() {
        ++run;
        clearTimeout(pending);
        request?.abort();
        request = null;
      }
      function optionsFor(rows, title, chosen) {
        entries = rows;
        select.replaceChildren(new Option(title, ''));
        for (const r of rows) {
          const opt = new Option(tip30(feature(r), 64) + ' (#' + r.row + ')', String(r.row));
          opt.title = feature(r) + ' (#' + r.row + ')';
          select.add(opt);
        }
        picked = chosen || null;
        select.value = chosen ? String(chosen.row) : '';
        select.title = chosen ? feature(chosen) : title;
        select.disabled = !rows.length;
      }
      function reset(chosen = null) {
        const rows = chosen && !quick.some(r => r.row === chosen.row) ? [chosen, ...quick] : quick;
        optionsFor(rows, 'Choose a top result or search below', chosen);
        nav.replaceChildren();
        message.textContent = '';
      }
      function assign(r) {
        invalidate();
        cancel();
        reset(r);
        input.value = '';
        update();
      }
      function edit() {
        invalidate();
        cancel();
        if (!input.value.trim()) reset();else {
          optionsFor([], 'Find an exact match');
          message.textContent = '';
          nav.replaceChildren();
        }
        update();
      }
      async function search(offset = 0, focus = false) {
        const q = input.value.trim();
        if (!q) return false;
        cancel();
        const id = run,
          limit = 25;
        const valid = () => id === run && root.isConnected && !disposed && input.value.trim() === q;
        if (q.startsWith('#') && !legalId(q.slice(1))) {
          message.textContent = 'Enter a source row starting at #1.';
          return false;
        }
        if (Array.from(q).length > 110 || /[\u0000-\u001f\u007f-\u009f]/.test(q)) {
          message.textContent = 'Enter one identifier up to 110 characters.';
          return false;
        }
        request = new AbortController();
        message.textContent = 'Finding matches…';
        try {
          const result = lookup ? await lookup.search(q, offset, limit, request.signal) : local(q, offset, limit);
          if (!valid()) return false;
          if (result.expired || result.unavailable) {
            message.textContent = result.expired ? 'Search expired. Run Compare again.' : 'Full search unavailable. Choose a preview row.';
            return false;
          }
          const {
            rows,
            total
          } = result;
          if (!Array.isArray(rows) || result.offset !== offset || result.limit !== limit || !Number.isSafeInteger(total) || total < 0 || total > z.total || rows.length !== Math.min(total - offset, limit) || rows.some(r => !Number.isSafeInteger(r.row) || r.row < 1) || q.startsWith('#') && total > 0 && (total !== 1 || rows[0].row !== Number(q.slice(1)))) throw Error('Invalid result');
          nav.replaceChildren();
          if (!total) {
            message.textContent = 'No exact match in this comparison.';
            return false;
          }
          optionsFor(rows, total === 1 ? 'Exact match' : 'Choose one of ' + fmt(total) + ' matches', total === 1 ? rows[0] : null);
          message.textContent = total === 1 ? '' : total <= limit ? 'Choose a source ID above.' : fmt(offset + 1) + '–' + fmt(offset + rows.length) + ' of ' + fmt(total);
          if (total > limit) for (const [caption, next] of [['Previous', offset - limit], ['Next', offset + limit]]) {
            const b = el('button', caption);
            b.type = 'button';
            b.disabled = next < 0 || next >= total;
            b.onclick = () => {
              edit();
              search(next, true);
            };
            nav.append(b);
          }
          if (focus && total > 1) select.focus({
            preventScroll: true
          });
          return !!picked;
        } catch (err) {
          if (valid() && err.name !== 'AbortError') message.textContent = 'Search failed. Try again.';
          return false;
        } finally {
          if (valid()) {
            request = null;
            update();
          }
        }
      }
      input.oninput = ev => {
        edit();
        if (input.value.trim() && !ev.isComposing) pending = setTimeout(search, 280);
      };
      input.oncompositionend = () => {
        edit();
        pending = setTimeout(search, 280);
      };
      input.onkeydown = ev => {
        if (ev.key === 'Escape') {
          ev.preventDefault();
          input.value = '';
          edit();
        }
      };
      form.onsubmit = ev => {
        ev.preventDefault();
        edit();
        search(0, true);
      };
      select.onchange = () => {
        invalidate();
        cancel();
        picked = entries.find(r => String(r.row) === select.value) || null;
        select.title = picked ? feature(picked) : '';
        if (picked) message.textContent = '';
        update();
      };
      reset();
      return {
        value: () => picked,
        assign,
        cancel,
        restore: id => {
          input.value = '#' + id;
          optionsFor([], 'Checking linked row');
          return search();
        }
      };
    }
    axes = ['X', 'Y'].map(picker);
    bar.append(plot);
    if (lookup) {
      lookup.use75 = (axis, r) => {
        if (!root.isConnected || disposed) return;
        axes[axis === 'X' ? 0 : 1].assign(r);
      };
      lookup.selected75 = axis => axes[axis === 'X' ? 0 : 1].value()?.row;
      lookup.jump75 = () => {
        const focus = axes[0].value() ? axes[1].value() && !plot.disabled ? plot : bar.querySelector('[name=findY]') : bar.querySelector('[name=findX]');
        root.scrollIntoView({
          block: 'center'
        });
        focus.focus({
          preventScroll: true
        });
      };
    }
    function dispose() {
      if (disposed) return;
      observer.disconnect();
      disposed = true;
      invalidate();
      for (const axis of axes) axis.cancel();
    }
    const observer = new MutationObserver(() => {
      if (!root.isConnected) dispose();
    });
    observer.observe(document.body, {
      childList: true,
      subtree: true
    });
    async function show() {
      const [x, y] = axes.map(a => a.value());
      if (disposed || !root.isConnected || !x || !y || x.row === y.row) return;
      invalidate();
      const version = generation;
      controller = new AbortController();
      const current = () => root.isConnected && !disposed && version === generation;
      update();
      note.textContent = 'Computing correlations…';
      try {
        const response = await fetch(ur(endpoint, {
          ...p,
          view: 'correlation',
          x: x.row,
          y: y.row
        }), {
          signal: controller.signal,
          referrerPolicy: 'no-referrer',
          cache: 'no-store'
        });
        if (!response.ok) throw Error('Correlation unavailable');
        const r = await response.json();
        if (!current()) return;
        note.textContent = '';
        const view = isPublic && r.view75?.source === 'correlation' && r.view75.token ? r.view75 : null;
        drawPair75(target, p, z, r, x, y, feature, view, () => {
          if (!current() || !view) return;
          armed = true;
          window.askCorrelation75(view);
        });
        address(x, y);
      } catch (error) {
        if (current() && error.name !== 'AbortError') {
          target.replaceChildren();
          note.textContent = 'This pair could not be plotted. Check the selection or run Compare again.';
        }
      } finally {
        if (current()) {
          controller = null;
          update();
        }
      }
    }
    plot.onclick = show;
    if (replay) {
      const [xs, ys] = replay;
      if (!isPublic || xs.length !== 1 || ys.length !== 1 || !legalId(xs[0]) || !legalId(ys[0]) || xs[0] === ys[0]) {
        note.textContent = 'The link needs two distinct source rows from this comparison.';
      } else {
        const version = generation;
        Promise.all([axes[0].restore(xs[0]), axes[1].restore(ys[0])]).then(found => {
          if (disposed || !root.isConnected || version !== generation) return;
          if (found.every(Boolean)) show();else note.textContent = 'Linked rows unavailable. Choose two features to plot.';
        });
      }
    }
    return dispose;
  }
  function drawPair75(target, p, z, r, x, y, feature, view, ask) {
    const labels = [human(z.summary.first), human(z.summary.second)];
    const groups = [r.one, r.two];
    const colors = HimoPalette.forLabels([...labels].sort());
    const palette = labels.map(n => colors[[...labels].sort().indexOf(n)]);
    if (palette[0] === palette[1]) palette[1] = HimoPalette.purple;
    const available = value => Number.isFinite(value) ? value : null;
    const s = z.summary;
    const unit = s.unit || (s.paired ? 'pairs' : s.missingDonor ? 'measurements' : s.missingDonor === 0 ? 'donors' : '');
    const rows = groups.map((g, i) => {
      const total = s['n' + (i + 1)],
        n = g.n;
      const size = unit && Number.isSafeInteger(total) && total >= n ? total : null;
      const r = available(g.r),
        p = available(g.p),
        rho = available(g.rho),
        spearmanP = available(g.spearmanP);
      const method = rho == null || spearmanP == null || g.spearmanMethod === 'unavailable' ? '' : g.spearmanMethod === 'exact' ? 'exact' : 'approximate';
      const constant = j => g.points.length === n && g.points.every(point => point[j] === g.points[0][j]);
      const reason = n === 0 ? 'No complete X/Y values' : n < 3 ? 'Fewer than 3 complete observations' : r === null || rho === null ? constant(0) && constant(1) ? 'Constant X and Y' : constant(0) ? 'Constant X' : constant(1) ? 'Constant Y' : 'Not estimable' : '';
      return {
        group: labels[i],
        n,
        size,
        r,
        p,
        rho,
        spearmanP,
        method,
        reason
      };
    });
    const points = groups.flatMap(g => g.points);
    const file = p.key + '_' + (z.level || 'feature') + '_correlation_' + x.row + '_' + y.row;
    const fields = {
      group: 'Group',
      n: 'n',
      r: 'Pearson r',
      p: 'P',
      rho: 'Spearman ρ',
      spearmanP: 'P'
    };
    const format = value => value == null ? '—' : e(disp(value));
    const render = {
      group: t => '<span class="m44dot" style="background:' + palette[labels.indexOf(t.group)] + '"></span>' + e(t.group) + (t.reason ? '<span class="reason75">' + e(t.reason) + '</span>' : ''),
      n: t => fmt(t.n) + (t.size == null ? '' : '/' + fmt(t.size)),
      r: t => format(t.r),
      p: t => t.p == null ? '—' : pval(t.p),
      rho: t => format(t.rho),
      spearmanP: t => t.spearmanP == null ? '—' : pval(t.spearmanP)
    };
    const xname = feature(x),
      yname = feature(y);
    const chart = el('div', '', 'plotPair75'),
      summary = el('div', '', 'summary75');
    target.replaceChildren(chart, summary);
    const counted = rows.every(row => row.size !== null);
    const desc = [counted ? 'n = complete X/Y observations / ' + unit + ' per group' : 'n = complete X/Y observations per group', s.collapsed ? 'Repeated measurements averaged per donor within each group' : '', s.paired ? 'Matched groups, correlations calculated separately' : '', rows.some(row => row.p != null || row.spearmanP != null) ? 'Unadjusted two-sided P' : ''];
    const methods = new Set(rows.map(row => row.method).filter(Boolean));
    if (methods.size === 1 && rows.every(row => row.method)) desc.push(methods.has('exact') ? 'Spearman P by exact permutation' : 'Spearman P is approximate');else if (methods.size) render.spearmanP = t => (t.spearmanP == null ? '—' : pval(t.spearmanP)) + (t.method ? '<span class="reason75">' + (t.method === 'exact' ? 'Exact permutation' : 'Approximate') + '</span>' : '');
    summary.innerHTML = table30(fields, rows, render) + '<p>' + e(desc.filter(Boolean).join(' · ')) + '</p>';
    for (const tr of summary.querySelectorAll('tbody tr')) {
      for (const [i, td] of Array.from(tr.cells).entries()) td.dataset.title = Object.values(fields)[i];
    }
    const buttons = el('div', '', 'buttons75'),
      download = el('button', 'Summary TSV', 'tsv75');
    download.type = 'button';
    download.onclick = () => saveRows(file, rows.map(row => ({
      matrix: p.key,
      level: z.level || 'feature',
      field: p.field,
      x_row: x.row,
      x_gene: x.gene || '',
      x_feature: x.feature || '',
      y_row: y.row,
      y_gene: y.gene || '',
      y_feature: y.feature || '',
      group: row.group,
      unit,
      complete_n: row.n,
      group_n: row.size,
      missing_xy_n: row.size == null ? null : row.size - row.n,
      paired_groups: s.paired,
      donor_averaging: s.collapsed,
      reason: row.reason,
      pearson_r: row.r,
      pearson_p: row.p,
      spearman_rho: row.rho,
      spearman_p: row.spearmanP,
      spearman_method: row.method,
      p_sides: row.reason ? null : 2,
      p_adjustment: row.reason ? '' : 'None'
    })));
    buttons.append(download);
    summary.append(buttons);
    if (view) {
      const agent = el('button', 'Ask HiMOAgent', 'ask75');
      agent.type = 'button';
      agent.onclick = ask;
      buttons.append(agent);
    }
    if (!points.length) {
      chart.textContent = 'No complete observations for this pair.';
      return;
    }
    function axis(j, start, width) {
      let min = Infinity,
        max = -Infinity;
      for (const pt of points) {
        min = Math.min(min, pt[j]);
        max = Math.max(max, pt[j]);
      }
      const pad = (max - min) * .05 || .5;
      return [value => start + width * (value - min + pad) / (max - min + 2 * pad), Array.from({
        length: 5
      }, (_, k) => min - pad + (max - min + 2 * pad) * k / 4)];
    }
    const [X, xt] = axis(0, 95, 397),
      [Y, yt] = axis(1, 248, -222);
    // Measure the legend in SVG units so exported labels remain legible on a narrow screen.
    const ctx = document.createElement('canvas').getContext('2d');
    ctx.font = '17px Arial';
    const measure = text => ctx.measureText(text).width;
    const entries = rows.map(row => row.group + ' (n = ' + fmt(row.n) + ')');
    const widths = entries.map(entry => measure(entry) + 25);
    const span = widths[0] + widths[1] + 25,
      inline = span <= 490;
    let svg = '<title>' + e(xname + ' vs ' + yname) + '</title><g class="legend75" font-size="17">';
    let height = 0;
    entries.forEach((entry, i) => {
      const left = inline ? (530 - span) / 2 + (i ? widths[0] + 25 : 0) : 21;
      let y = (inline ? 0 : height) + 20;
      svg += '<rect x="' + left + '" y="' + (y - 12) + '" width="12" height="12" rx="6" fill="' + palette[i] + '"/>';
      let line = '';
      for (const char of entry) {
        if (measure(line + char) > 463) {
          const space = line.lastIndexOf(' '),
            end = space >= line.length * .55 ? space : line.length;
          svg += tx30(left + 19, y, line.slice(0, end));
          y += 22;
          line = line.slice(end).trimStart();
        }
        line += char;
      }
      svg += tx30(left + 19, y, line);
      height = y + 4;
    });
    svg += '</g><g transform="translate(0 ' + height + ')" font-size="15">';
    for (const u of xt.slice(1, -1)) svg += line30(X(u), 26, X(u), 248, '#e1eaf3');
    for (const v of yt.slice(1, -1)) svg += line30(95, Y(v), 492, Y(v), '#e1eaf3');
    svg += window.plotFrame61.svg(95, 26, 397, 222);
    for (const u of xt) svg += tx30(X(u), 269, disp(+u.toPrecision(3)), 'middle');
    for (const v of yt) svg += tx30(88, Y(v) + 4, disp(+v.toPrecision(3)), 'end');
    function fitLabel(text, width) {
      let label = text;
      while (measure(label + '…') > width) label = label.slice(0, -1);
      return label === text ? label : label + '…';
    }
    svg += tx30(290, 299, fitLabel(xname, 449), 'middle', 'font-size="16"') + tx30(17, 136, fitLabel(yname, 263), 'middle', 'font-size="16" transform="rotate(-90 17 136)"');
    groups.forEach((g, j) => g.points.forEach(([vx, vy]) => {
      svg += '<circle cx="' + X(vx) + '" cy="' + Y(vy) + '" r="4.5" opacity=".8" fill="' + palette[j] + '"><title>' + e(labels[j] + ' · ' + disp(vx) + ' / ' + disp(vy)) + '</title></circle>';
    }));
    plot30(chart, svg30(530, 310 + height, svg + '</g>'), file);
  }
  // Only the GSE20881 public group sets independently reconciled to the GEO source.
  const scope278 = {
    "Disease": {
      "healthy": {
        "samples": 73,
        "donors": 30,
        "inflamed": 0,
        "uninflamed": 0,
        "both": 0,
        "treated": 0,
        "new": 0,
        "mask": "1ffffffffffffffffff"
      },
      "crohns disease": {
        "samples": 99,
        "donors": 48,
        "inflamed": 41,
        "uninflamed": 58,
        "both": 8,
        "treated": 43,
        "new": 5,
        "mask": "ffffffffffffffffffffffffe000000000000000000"
      }
    },
    "Disease · colon": {
      "healthy": {
        "samples": 67,
        "donors": 30,
        "inflamed": 0,
        "uninflamed": 0,
        "both": 0,
        "treated": 0,
        "new": 0,
        "mask": "1fffffffffe07ffffff"
      },
      "crohns disease": {
        "samples": 82,
        "donors": 44,
        "inflamed": 34,
        "uninflamed": 48,
        "both": 5,
        "treated": 39,
        "new": 5,
        "mask": "ffffffffffff80003fffffffe000000000000000000"
      }
    },
    "Disease · ileum": {
      "healthy": {
        "samples": 6,
        "donors": 6,
        "inflamed": 0,
        "uninflamed": 0,
        "both": 0,
        "treated": 0,
        "new": 0,
        "mask": "1f8000000"
      },
      "crohns disease": {
        "samples": 17,
        "donors": 17,
        "inflamed": 7,
        "uninflamed": 10,
        "both": 0,
        "treated": 16,
        "new": 1,
        "mask": "7fffc00000000000000000000000000"
      }
    },
    "Response": {
      "responder": {
        "samples": 56,
        "donors": 27,
        "inflamed": 13,
        "uninflamed": 43,
        "both": 5,
        "treated": 27,
        "new": 0,
        "aza": [8, 18, 1],
        "mask": "5982fa3a2fd2a7ab5cab5b53e000000000000000000"
      },
      "non_responder": {
        "samples": 30,
        "donors": 16,
        "inflamed": 18,
        "uninflamed": 12,
        "both": 2,
        "treated": 16,
        "new": 0,
        "aza": [8, 5, 3],
        "mask": "862501c5900d5814a04484a40000000000000000000"
      }
    },
    "Response · colon": {
      "responder": {
        "samples": 46,
        "donors": 25,
        "inflamed": 11,
        "uninflamed": 35,
        "both": 3,
        "treated": 25,
        "new": 0,
        "aza": [6, 18, 1],
        "mask": "5982fa3a2fd280001cab5b53e000000000000000000"
      },
      "non_responder": {
        "samples": 24,
        "donors": 14,
        "inflamed": 14,
        "uninflamed": 10,
        "both": 1,
        "treated": 14,
        "new": 0,
        "aza": [7, 5, 2],
        "mask": "862501c5900d0000204484a40000000000000000000"
      }
    },
    "Response · ileum": {
      "responder": {
        "samples": 10,
        "donors": 10,
        "inflamed": 2,
        "uninflamed": 8,
        "both": 0,
        "treated": 10,
        "new": 0,
        "aza": [4, 6, 0],
        "mask": "27ab400000000000000000000000000"
      },
      "non_responder": {
        "samples": 6,
        "donors": 6,
        "inflamed": 4,
        "uninflamed": 2,
        "both": 0,
        "treated": 6,
        "new": 0,
        "aza": [3, 1, 2],
        "mask": "5814800000000000000000000000000"
      }
    }
  };
  function groupContext278(root, form, p, data, field, first, second) {
    if (p.key !== 'm1073_700da58c89f0' || String(p.idx) !== '1073') return;
    const previous = form.querySelector('[data-scope278]');
    if (previous?.dataset.scope278 === JSON.stringify([field, first, second])) return;
    previous?.remove();
    if (data.n !== 172 || !Object.hasOwn(scope278, field) || first === second) return;
    const cards = scope278[field],
      active = data.fields[field],
      names = [first, second];
    if (!active || Object.keys(active).length !== 2) return;
    for (const name of names) {
      const arm = active[name];
      if (!Object.hasOwn(cards, name) || !Array.isArray(arm) || arm.length !== cards[name].samples) return;
      let mask = 0n;
      for (const i of arm) {
        if (!Number.isInteger(i) || i < 1 || i > 172) return;
        mask |= 1n << BigInt(i - 1);
      }
      if (mask.toString(16) !== cards[name].mask) return;
    }
    const title = {
      'crohns disease': 'Crohn’s disease',
      healthy: 'Healthy controls',
      responder: 'Responder · remission',
      non_responder: 'Non-responder · treatment failure'
    };
    const n = k => cards[first][k] + cards[second][k];
    const response = field.startsWith('Response'),
      part = field.split(' · ')[1];
    const detail = el('section', '', 'biopsies278');
    detail.dataset.scope278 = JSON.stringify([field, first, second]);
    detail.setAttribute('aria-label', 'Biopsy groups at collection');
    const heading = response ? 'Standard care at biopsy' : 'Disease at biopsy';
    const explain = response ? 'GEO links response to remission or treatment failure under non-biologic standard care. Newly diagnosed, untreated cases are excluded.' : 'The Crohn’s disease group includes ' + cards['crohns disease'].treated + ' treated and ' + cards['crohns disease'].new + ' newly diagnosed, untreated donor codes.';
    const region = part === 'ileum' ? 'Terminal ileum' : part === 'colon' ? 'Ascending, descending and sigmoid colon' : 'Colon and terminal ileum';
    const local = n('both');
    const overlap = local ? local + ' donor ' + (local === 1 ? 'code contributes' : 'codes contribute') + ' both inflamed and uninflamed biopsies.' : '';
    const row = (name, i) => {
      const c = cards[name];
      return '<div class="arm278" data-arm278="' + e(name) + '"><strong>' + (i + 1) + '. ' + title[name] + '</strong>' + '<span>' + c.donors + ' donor codes · ' + c.samples + ' biopsies</span><span>' + (name === 'healthy' ? 'Inflammation status not reported' : c.inflamed + ' inflamed · ' + c.uninflamed + ' uninflamed') + '</span></div>';
    };
    const azas = response ? '<div>AZA treated (GEO), donor codes marked yes / no / unknown · ' + names.map(name => (name === 'responder' ? 'Remission' : 'Treatment failure') + ' ' + cards[name].aza.join(' / ')).join(' · ') + '.</div>' : '';
    const plot = part && root.closest('.bk31')?.querySelector('button[data-panel=expression]');
    detail.innerHTML = '<style>.biopsies278{border-top:1px solid #c8d9e7;padding:9px 0 3px;margin-top:10px;color:#142b42;line-height:1.45;font-size:14px;overflow-wrap:anywhere;max-width:100%}.biopsies278 .title278{display:flex;gap:4px 14px;flex-wrap:wrap;align-items:baseline;margin:0 0 6px}.biopsies278 .arm278{display:grid;grid-template-columns:minmax(0,1.15fr) repeat(2,minmax(0,1fr));gap:2px 12px;background:white;padding:5px 8px;border-top:1px solid #e0e9f0}.biopsies278 button[data-expression278]{background:none;border:0;color:#11588e;text-decoration:underline;padding:0;cursor:pointer;font-size:inherit;min-height:0;margin-left:auto}.biopsies278 summary{color:#155a8c;cursor:pointer;width:fit-content;padding:4px 0}.biopsies278 details>div{margin-bottom:4px}.biopsies278 a{text-decoration:underline}@media(max-width:840px){.biopsies278 .arm278{grid-template-columns:1fr}.biopsies278 button[data-expression278]{margin-left:0}}</style>' + '<div class="title278"><strong>' + heading + ' · Cross-sectional</strong><span>' + n('donors') + ' donor codes · ' + n('samples') + ' biopsies</span>' + (plot ? '<button type="button" data-expression278>View expression</button>' : '') + '</div>' + names.map(row).join('') + '<details><summary>Treatment, sampling and sources</summary>' + '<div>' + explain + ' Each donor code has one recorded procedure date.</div>' + '<div>' + region + '. Inflammation describes individual biopsies. ' + overlap + '</div>' + azas + '<div>Counts use the 78 distinct patient codes in the deposited matrix. The publication reports 84 participants. Repeated biopsies are averaged within each donor and group for comparison.</div>' + '<a target="_blank" rel="noopener noreferrer" href="https://www.ncbi.nlm.nih.gov/geo/query/acc.cgi?acc=GSE20881">GEO GSE20881</a> · ' + '<a target="_blank" rel="noopener noreferrer" href="https://pubmed.ncbi.nlm.nih.gov/20848455/">Noble et al. · PMID 20848455</a></details>';
    if (plot) detail.querySelector('[data-expression278]').onclick = () => plot.click();
    form.querySelector('.m44advanced').before(detail);
  }
  function biopsies286(host, p) {
    const panel = el('details', '', 'biopsy286');
    panel.innerHTML = '<style>.biopsy286{font:15px/1.45 Arial,sans-serif;margin:0 0 16px;min-width:0;border-top:2px solid #1a629a;border-bottom:1px solid #c6d8e8;color:#102842;overflow-wrap:anywhere} .biopsy286>summary{font-size:16px;font-weight:700;color:#174f80;padding:11px 4px;cursor:pointer} .biopsy286 .tools286{display:flex;gap:8px;flex-wrap:wrap;align-items:center;margin:6px 0 12px} .biopsy286 input,.biopsy286 select,.biopsy286 button,.biopsy286 .link286{font:inherit;box-sizing:border-box;max-width:100%;min-width:0;min-height:38px;padding:7px 10px;border:1px solid #8daecc;background:white;border-radius:4px;color:#125687;cursor:pointer} .biopsy286 input{width:148px;cursor:text;color:#121e32} .biopsy286 .primary286{background:#125d93;color:white;border-color:#125d93} .biopsy286 .head286{display:flex;align-items:baseline;flex-wrap:wrap;column-gap:14px;margin:14px 0 5px} .biopsy286 .head286 strong{font-size:17px} .biopsy286 .trail286{padding:6px 0 10px} .biopsy286 .item286{display:grid;grid-template-columns:minmax(12em,1.7fr) minmax(6em,.78fr) minmax(150px,1.15fr) minmax(11.5em,1.4fr) minmax(7em,1fr) minmax(6.5em,.75fr);gap:4px 10px;align-items:center;padding:6px 8px;border-top:1px solid #d9e4ee;font-size:14px;line-height:1.45;font-variant-numeric:tabular-nums;color:black} .biopsy286 .label286{background:#eaf4fc;line-height:1.3;color:#0d2f4d;font-weight:700} .biopsy286 .tick286{display:flex;justify-content:space-between;font-weight:400} .biopsy286 .item286 svg{display:block;width:100%;height:27px} .biopsy286 .item286 .tag286{display:block} .biopsy286 .item286 .row286{font-weight:700} .biopsy286 .item286 .val286{white-space:nowrap} .biopsy286 .item286 a{display:inline-block;color:#05578f;text-decoration:underline;margin-right:7px} .biopsy286 .item286 a:hover,.biopsy286 .link286:hover{color:#003459} .biopsy286 .item286:hover{background-color:#eff8fe} .biopsy286 .item286 .small286{display:none} .biopsy286 .note286{margin:10px 0 15px;padding:8px 0;border-top:1px solid #c9deee} .biopsy286 .note286 summary{cursor:pointer;color:#124f83} @media(max-width:1080px){ .biopsy286 .item286{grid-template-columns:minmax(0,1.2fr) minmax(0,1fr) minmax(0,.9fr);gap:4px 10px} .biopsy286 .item286 .small286{display:inline} .biopsy286 .item286 .tag286{display:inline-block} .biopsy286 .label286{display:none} .biopsy286 .item286 .comp286{grid-column:1/3} .biopsy286 .item286 .n286{text-align:right} .biopsy286 .item286 .span286{grid-column:1/2} .biopsy286 .item286 .actions286{grid-column:1/-1} .biopsy286 .item286 .val286{white-space:normal} } @media(max-width:650px){ .biopsy286 .item286{grid-template-columns:1fr 1fr;gap:3px} .biopsy286 .item286 .n286,.biopsy286 .item286 .span286{grid-column:1/-1;text-align:left} .biopsy286 .tools286 select{width:100%} .biopsy286 .item286 .actions286 a{padding:4px 5px 4px 0} } .biopsy286 .tick286{display:grid;grid-template-columns:1fr 1fr 1fr;text-align:center} .biopsy286 .tick286 span:first-child{text-align:left} .biopsy286 .tick286 span:last-child{text-align:right} .biopsy286 .phone286{display:none} @media(max-width:1080px){ .biopsy286 .phone286{display:block;color:black;border-top:1px solid #c9deee;padding:6px 8px} .biopsy286 .phone286 .tick286{font-size:13px} }</style><summary>Gene effects across intestinal biopsies</summary>' + '<form class="tools286"><input name="symbol" required aria-label="Gene symbol" maxlength="64" value="S100A8" autocomplete="off">' + '<button type="submit" class="primary286">Compare sites</button>' + '<select name="arms" aria-label="Compare biopsy groups"></select>' + '<button type="button" name="flip">Reverse groups</button></form>' + '<div class="info286" role="status"></div><div class="data286"></div>';
    host.prepend(panel);
    const tools = panel.querySelector('form'),
      output = panel.querySelector('.data286'),
      info = panel.querySelector('.info286');
    const {
      symbol,
      arms,
      flip
    } = tools.elements;
    const qs = new URLSearchParams(location.search);
    const pairs = {
      'cd-uc': 'CD − UC',
      'cd-control': 'CD − Control',
      'uc-control': 'UC − Control',
      'cd-healthy': 'CD − Healthy',
      response: 'Remission − Treatment failure',
      inflammation: 'Inflamed − Uninflamed',
      all: 'All comparisons'
    };
    const origin = p.key.startsWith('m1073_');
    let pair = origin ? 'response' : 'cd-uc',
      reverse = false,
      seq = 0,
      ready = false,
      current = null;
    const num = v => v == null ? '–' : v === 0 ? '0' : v < .05 && Number(v.toPrecision(3)) >= .05 ? String(v) : String(+v.toPrecision(3));
    const reverseName = (k, r) => r && k !== 'all' ? pairs[k].split(' − ').reverse().join(' − ') : pairs[k];
    function options() {
      arms.replaceChildren(...Object.keys(pairs).map(k => new Option(reverseName(k, reverse), k)));
      arms.value = pair;
    }
    function key(r) {
      if (r.family !== 'disease') return r.family;
      return (reverse ? [r.label2, r.label1] : [r.label1, r.label2]).join('-').toLowerCase();
    }
    function controls(disabled) {
      flip.disabled = arms.disabled = disabled;
    }
    function forest(r, bound) {
      if (r.status !== 'tested') return '<span>' + e(r.reason || 'No estimate') + '</span>';
      const at = x => 100 + x * 99 / bound,
        u = at(r.lo),
        v = at(r.hi),
        m = at(r.effect);
      const color = r.effect > 0 ? '#bb432a' : r.effect < 0 ? '#145d93' : '#111';
      return '<svg role="img" aria-label="Effect ' + r.effect + ', 95% interval ' + r.lo + ' to ' + r.hi + '" viewBox="0 0 200 27" preserveAspectRatio="none">' + '<path stroke="#889cac" stroke-dasharray="3 2" d="M100 0V27"/>' + '<path stroke="' + color + '" stroke-width="2" d="M' + u + ' 9v9m0 -4.5H' + v + 'M' + v + ' 9v9"/>' + '<rect x="' + (m - 4) + '" y="9.5" width="8" height="8" fill="' + color + '" stroke="#fff"/></svg>';
    }
    function item(r, bound) {
      const ok = r.status === 'tested',
        name = r.label1 + ' − ' + r.label2,
        condition = r.condition === 'CD' ? 'Crohn’s disease' : r.condition;
      const n = r.n1 == null ? '–' : r.paired ? r.n1 + ' pairs' : r.n1 + ' vs ' + r.n2;
      const chart = forest(r, bound);
      return '<div class="item286" data-effect286="' + e(r.field) + '">' + '<div class="comp286"><span class="row286">' + e(r.site.charAt(0).toUpperCase() + r.site.slice(1)) + ' · ' + e(condition) + '</span> <span class="tag286">' + e(name) + '</span></div>' + '<div class="n286"><span class="small286">Donors </span>' + n + '</div>' + '<div class="span286">' + chart + '</div>' + '<div class="val286">' + (ok ? '<span class="small286">Δ </span><b>' + num(r.effect) + '</b> [' + num(r.lo) + ', ' + num(r.hi) + ']' : '–') + '</div>' + '<div class="val286">' + (ok ? 'P ' + num(r.p) + ' <span class="tag286">BH q ' + num(r.q) + '</span>' : '–') + '</div>' + '<div class="actions286"><a target="_blank" rel="noopener" href="' + e(r.url) + '">Test</a>' + (r.plot ? '<a title="All groups in this stratum" rel="noopener" target="_blank" href="' + e(r.plot) + '">Plot groups</a>' : '') + '</div></div>';
    }
    function link289(output, z, ordered, url) {
      if (!z.overlaps?.length) return;
      const entries = z.overlaps.map(t => ({
        t,
        a: z.rows[t.left],
        b: z.rows[t.right]
      })).filter(r => ordered.includes(r.a) && ordered.includes(r.b)).sort((r, s) => Number(r.a.site !== r.b.site) - Number(s.a.site !== s.b.site) || ordered.indexOf(r.a) - ordered.indexOf(s.a) || ordered.indexOf(r.b) - ordered.indexOf(s.b));
      if (!entries.length) return;
      const holder = el('div', '', 'cohort289');
      holder.style.cssText = 'margin:4px 0 14px;border-left:3px solid #1b6a91;padding:7px 12px;background:#f1f7fc';
      const title = el('div', '', '');
      const choices = el('details', '', '');
      choices.innerHTML = '<summary style="cursor:pointer;color:#115785;font-weight:bold">Compare donor overlap</summary>';
      holder.append(title, choices);
      output.prepend(holder);
      const id = r => r.t.left + '-' + r.t.right;
      const requested = qs.get('overlap289');
      const label = x => x.condition === 'CD' ? x.site + ' · CD' : x.site + ' · ' + x.condition;
      const note = el('div', '', '');
      choices.append(note);
      let active = entries.find(r => id(r) === requested) || entries.find(r => r.t.observed) || entries[0];
      function describe() {
        const {
            t,
            a,
            b
          } = active,
          d = t.observed;
        const link = info.querySelector('[data-link286]');
        if (link) link.setAttribute('href', url + '&overlap289=' + id(active));
        if (!d) {
          title.textContent = 'No shared-donor calculation for ' + z.gene + ' on ' + a.project + '.';
          note.textContent = 'This gene has no mapped row in the study.';
          return;
        }
        const heading = a.project + ' · ' + a.label1 + ' − ' + a.label2;
        title.innerHTML = '<strong>' + d.shared + ' shared ' + (d.shared === 1 ? 'donor' : 'donors') + ' · ' + d.union + ' unique donors</strong> · ' + e(heading) + '<div>' + e(label(a)) + ' (' + d.nLeft + ') ↔ ' + e(label(b)) + ' (' + d.nRight + ') · ' + d.biopsiesShared + ' shared biopsies</div>';
        let details = ['Observed for ' + z.gene + ' · ' + d.shared + ' shared donors. Full groups · ' + t.design.shared + ' shared donors.'];
        if (!a.paired && !b.paired) details.push(a.label1 + ' · ' + d.shared1 + ' shared. ' + a.label2 + ' · ' + d.shared2 + ' shared.');
        if (d.changed) details.push('Different biopsy sets for ' + d.changed + ' shared donors, including ' + d.disjoint + ' with no biopsy in common.');
        if (d.repeatToSingle || d.singleToRepeat) details.push('Repeat → single biopsy · ' + d.repeatToSingle + '. Single → repeat · ' + d.singleToRepeat + '.');
        if (!t.testedBoth) details.push('At least one contrast has too few donors for this gene. Counts describe observations only.');
        note.textContent = details.join(' ');
      }
      function rows289() {
        const metrics = Object.keys(entries[0].t.design);
        return entries.map(({
          a,
          b,
          t
        }) => {
          const r = {
            gene: z.gene,
            project: a.project,
            arm1: a.label1,
            arm2: a.label2,
            left: a.field,
            right: b.field,
            both_tested: t.testedBoth
          };
          for (const type of ['observed', 'design']) for (const m of metrics) r[type + '_' + m] = t[type]?.[m] ?? null;
          r.view = url + '&overlap289=' + id({
            t
          });
          return r;
        });
      }
      choices.ontoggle = () => {
        choices.querySelector('.tools289')?.remove();
        if (!choices.open) return;
        const tools = el('div', '', 'tools286 tools289');
        const select = document.createElement('select');
        select.dataset.pair289 = '';
        select.setAttribute('aria-label', 'Compare donors between biopsy subsets');
        select.style.cssText = 'flex:1 1 280px;text-overflow:ellipsis';
        for (const r of entries) select.add(new Option(r.a.project + ' · ' + r.a.label1 + ' − ' + r.a.label2 + ' · ' + label(r.a) + ' ↔ ' + label(r.b), id(r)));
        select.value = id(active);
        select.onchange = () => {
          active = entries.find(r => id(r) === select.value);
          describe();
        };
        const button = document.createElement('button');
        button.type = 'button';
        button.dataset.export289 = '';
        button.textContent = 'Overlap TSV (' + entries.length + ')';
        button.onclick = () => saveRows('HiMOHub_' + z.gene + '_donor_overlap', rows289());
        tools.append(select, button);
        note.before(tools);
      };
      describe();
    }
    function display() {
      const z = current;
      if (!z || !panel.isConnected) return;
      options();
      const rows = z.rows.filter(r => pair === 'all' || key(r) === pair);
      const order = r => [r.idx === String(p.idx) ? 0 : 1, Object.keys(pairs).indexOf(key(r)), r.site].join('|');
      rows.sort((a, b) => order(a).localeCompare(order(b)));
      const n = rows.filter(r => r.status === 'tested').length;
      const q = new URLSearchParams({
        idx: p.idx,
        key: p.key,
        mode: 'contrast',
        biopsy286: z.gene,
        arms286: pair
      });
      if (reverse) q.set('reverse286', '1');
      const url = '/assay?' + q.toString();
      info.innerHTML = '<div class="tools286"><strong>' + e(z.gene) + ' · ' + n + ' of ' + rows.length + ' contrasts tested</strong><button type="button" data-tsv286>Download TSV</button>' + '<a class="link286" data-link286 href="' + e(url) + '">Link to results</a></div>';
      info.querySelector('[data-tsv286]').onclick = () => saveRows('HiMOHub_' + z.gene + '_biopsies', rows.map(r => ({
        gene: z.gene,
        ...r,
        view: url
      })));
      let body = '';
      for (const id of [String(p.idx), origin ? '1366' : '1073']) {
        const matches = rows.filter(r => r.idx === id);
        if (!matches.length) continue;
        const ref = matches[0];
        body += '<div class="head286"><strong><a href="' + e(ref.source) + '" target="_blank" rel="noopener noreferrer">' + e(ref.project) + '</a></strong>' + e(ref.unit) + '</div>';
        if (ref.status === 'unmapped') {
          body += '<div class="trail286">' + e(z.gene) + ' is not mapped on ' + e(ref.platform) + '.</div>';
          continue;
        }
        const largest = Math.max(0, ...matches.flatMap(r => [Math.abs(r.lo || 0), Math.abs(r.hi || 0)]));
        const bound = largest ? Number((largest * 1.05).toPrecision(3)) : 1;
        body += '<div class="phone286">Δ [95% CI] · Axis −' + num(bound) + ' to ' + num(bound) + '</div>';
        body += '<div class="item286 label286"><span>Site and groups</span><span>Donors</span><div class="tick286"><span>−' + num(bound) + '</span><span>0</span><span>' + num(bound) + '</span></div><span>Δ [95% CI]</span><span>P and BH q</span><span>Open</span></div>';
        body += matches.map(r => item(r, bound)).join('');
      }
      output.innerHTML = body + '<details class="note286"><summary>Estimates and sources</summary>' + 'Δ is the first group mean minus the second in the study’s own units. Each study has its own axis. A square marks the estimate, a line its 95% confidence interval. The dashed line marks zero. ' + 'Counts include donors with observed values for this gene. Repeat biopsies are averaged within group and donor. Tests use Welch’s t or, for complete pairs, a paired t test. BH q adjusts across tested genes within each contrast. ' + 'Biopsy strata can share donors. Differences across strata have no interaction test here. Treatment response describes the status at sampling. Plot opens all groups in that stratum.</details>';
      link289(output, z, rows, url);
    }
    async function fetchGene() {
      const gene = symbol.value.trim().toUpperCase(),
        ticket = ++seq;
      current = null;
      output.replaceChildren();
      controls(true);
      if (!/^[A-Z0-9][A-Z0-9_.-]{0,63}$/.test(gene)) {
        info.textContent = 'Enter one gene symbol.';
        return;
      }
      info.textContent = 'Loading ' + gene + '…';
      try {
        const z = await api({
          view: 'effects286',
          gene,
          reverse: reverse ? '1' : '0'
        });
        if (ticket !== seq || !panel.isConnected) return;
        if (z.gene !== gene || Boolean(z.reverse) !== reverse || z.rows?.length !== 26) throw Error('Missing comparison data.');
        current = z;
        controls(false);
        display();
      } catch (err) {
        if (ticket === seq) info.textContent = 'Could not load the comparisons. Try again.';
      }
    }
    symbol.oninput = () => {
      seq++;
      current = null;
      controls(true);
      output.replaceChildren();
      info.textContent = '';
    };
    tools.onsubmit = ev => {
      ev.preventDefault();
      fetchGene();
    };
    arms.onchange = () => {
      pair = arms.value;
      display();
    };
    flip.onclick = () => {
      reverse = !reverse;
      fetchGene();
    };
    options();
    panel.ontoggle = () => {
      if (ready || !panel.open) return;
      ready = true;
      if (qs.has('biopsy286')) {
        const part = qs.get('arms286') || pair;
        if (!Object.hasOwn(pairs, part) || !['0', '1'].includes(qs.get('reverse286') || '0') || ['biopsy286', 'arms286', 'reverse286'].some(k => qs.getAll(k).length > 1)) {
          info.textContent = 'Invalid biopsy link. Choose a comparison and run it again.';
          symbol.value = '';
          controls(true);
          return;
        }
        symbol.value = qs.get('biopsy286');
        pair = part;
        reverse = qs.get('reverse286') === '1';
        options();
      }
      fetchGene();
    };
    if (qs.has('biopsy286')) panel.open = true;
  }

  // The server emits an /assay replay only for validated, named public contrasts.
  // Never build a link out of text the user typed, custom arms or upload fields.
  function replay302(p, args, z) {
    const view = z.view72;
    if (args.field === manual || !view?.token || !view.url || location.pathname !== '/assay') return;
    const src = new URL(view.url, location.origin);
    if (src.origin !== location.origin || src.pathname !== '/assay') return;
    const q = src.searchParams,
      keys = ['idx', 'mode', 'selected', 'key', 'matrix', 'level', 'rows', 'field', 'a', 'b'];
    const expects = {
      idx: String(p.idx),
      mode: 'contrast',
      selected: p.key,
      level: args.level || '',
      rows: args.rows || '',
      field: args.field,
      a: args.a,
      b: args.b
    };
    if (keys.some(k => q.getAll(k).length > 1) || Object.keys(expects).some(k => (q.get(k) || '') !== expects[k])) return;
    if (q.has('key') === q.has('matrix') || (q.get('key') || q.get('matrix')) !== p.key) return;
    // Preserve manually selected feature lists as local-only unless already
    // shared in this exact form. A stale response must never move another view.
    const now = new URL(location.href);
    if (now.searchParams.get('idx') !== String(p.idx) || args.rows && now.searchParams.get('rows') !== args.rows) return;
    return function share() {
      const here = new URL(location.href);
      if (here.pathname !== '/assay' || here.searchParams.get('idx') !== String(p.idx)) return false;
      for (const k of keys) {
        if (q.has(k)) here.searchParams.set(k, q.get(k));else here.searchParams.delete(k);
      }
      if (here.href !== location.href) history.replaceState(history.state, '', here.pathname + here.search + here.hash);
      return true;
    };
  }
  // An exact mapped gene missing from the full test table has no row to highlight.
  function reason326(root, table, z, args) {
    const fields = ['Response', 'Response · colon', 'Response · ileum'],
      k = fields.indexOf(args.field);
    const labels = ['All sites', 'Colon', 'Terminal ileum'];
    const {
        key,
        a,
        b
      } = args,
      sum = z.summary;
    if (k < 0 || key !== 'm1073_700da58c89f0' || String(args.idx) !== '1073' || args.level !== 'gene' || z.level !== 'gene' || args.rows || z.total !== [13575, 13566, 13529][k] || z.rows.length !== z.total || sum.field !== fields[k] || sum.first !== a || sum.second !== b || sum.method !== 'Welch t test' || sum.paired || sum.missingDonor || sum.unit !== 'donors' || a === b || ![a, b].every(g => ['responder', 'non_responder'].includes(g))) return;
    // S278 validates the exact source-column sets against the published selection.
    const scope = root.closest('.matrix44')?.querySelector('[data-scope278]');
    if (scope?.dataset.scope278 !== JSON.stringify([fields[k], a, b])) return;
    const cards = scope278[fields[k]];
    if (cards[a].samples !== sum.columns1 || cards[b].samples !== sum.columns2 || cards[a].donors !== sum.n1 || cards[b].donors !== sum.n2) return;
    const raw = {
      "ABCG8": [[13, 5, 15, 6], [8, 4, 8, 4], [7, 2, 7, 2]],
      "ADAM2": [[14, 10, 19, 17], [14, 7, 17, 13], [2, 4, 2, 4]],
      "ADAM30": [[2, 2, 2, 3], [0, 1, 0, 1], [2, 2, 2, 2]],
      "ADH7": [[6, 3, 7, 4], [6, 3, 7, 3], [0, 1, 0, 1]],
      "ANGPTL3": [[7, 1, 9, 1], [7, 1, 9, 1], [0, 0, 0, 0]],
      "ANKRD30A": [[3, 1, 3, 1], [3, 1, 3, 1], [0, 0, 0, 0]],
      "ARMC3": [[8, 3, 10, 5], [7, 3, 8, 4], [2, 1, 2, 1]],
      "ATP13A5": [[11, 2, 12, 2], [11, 2, 12, 2], [0, 0, 0, 0]],
      "C10orf67": [[8, 10, 10, 11], [8, 8, 10, 8], [0, 3, 0, 3]],
      "C14orf39": [[11, 2, 12, 3], [9, 2, 10, 2], [2, 1, 2, 1]],
      "C3orf36": [[4, 1, 5, 1], [3, 1, 4, 1], [1, 0, 1, 0]],
      "C3orf49": [[15, 2, 17, 2], [14, 0, 16, 0], [1, 2, 1, 2]],
      "CAPN11": [[20, 9, 27, 10], [16, 8, 20, 8], [7, 2, 7, 2]],
      "CASQ2": [[8, 5, 10, 5], [7, 5, 8, 5], [2, 0, 2, 0]],
      "CCDC65": [[9, 7, 11, 9], [7, 7, 9, 7], [2, 2, 2, 2]],
      "CCL22": [[19, 6, 21, 8], [15, 5, 17, 7], [4, 1, 4, 1]],
      "CCNA1": [[8, 3, 8, 3], [8, 1, 8, 1], [0, 2, 0, 2]],
      "COX7B2": [[6, 2, 6, 2], [6, 2, 6, 2], [0, 0, 0, 0]],
      "CRISP3": [[3, 3, 3, 3], [0, 2, 0, 2], [3, 1, 3, 1]],
      "CXorf58": [[4, 1, 5, 1], [3, 0, 4, 0], [1, 1, 1, 1]],
      "DEFB125": [[10, 3, 11, 3], [9, 2, 9, 2], [2, 1, 2, 1]],
      "DNAH14": [[7, 3, 8, 3], [5, 1, 6, 1], [2, 2, 2, 2]],
      "DSCR10": [[2, 2, 2, 3], [2, 2, 2, 3], [0, 0, 0, 0]],
      "DSPP": [[16, 5, 24, 10], [15, 5, 22, 9], [2, 1, 2, 1]],
      "DYDC1": [[2, 5, 3, 5], [2, 4, 3, 4], [0, 1, 0, 1]],
      "FGF22": [[4, 9, 4, 9], [3, 6, 3, 6], [1, 3, 1, 3]],
      "FUT9": [[4, 0, 4, 0], [4, 0, 4, 0], [0, 0, 0, 0]],
      "GLIPR1L1": [[11, 6, 15, 11], [10, 5, 13, 8], [2, 3, 2, 3]],
      "HCG22": [[6, 3, 6, 4], [5, 3, 5, 4], [1, 0, 1, 0]],
      "HIPK3": [[21, 10, 28, 16], [20, 9, 26, 11], [2, 5, 2, 5]],
      "HRH4": [[7, 3, 9, 4], [6, 2, 6, 2], [3, 2, 3, 2]],
      "HTR1F": [[15, 7, 17, 10], [14, 6, 15, 8], [2, 2, 2, 2]],
      "IFNA14": [[12, 8, 15, 8], [11, 6, 12, 6], [3, 2, 3, 2]],
      "IFNA8": [[12, 3, 15, 3], [10, 2, 12, 2], [3, 1, 3, 1]],
      "IL13": [[18, 4, 19, 5], [15, 4, 16, 4], [3, 1, 3, 1]],
      "KCNA1": [[14, 2, 16, 2], [13, 2, 15, 2], [1, 0, 1, 0]],
      "KCNB2": [[3, 0, 3, 0], [3, 0, 3, 0], [0, 0, 0, 0]],
      "KRT26": [[3, 1, 3, 1], [1, 1, 1, 1], [2, 0, 2, 0]],
      "KRTAP9-8": [[7, 1, 9, 1], [5, 1, 6, 1], [3, 0, 3, 0]],
      "LEP": [[8, 6, 10, 7], [6, 6, 8, 7], [2, 0, 2, 0]],
      "LIPF": [[14, 2, 19, 2], [12, 2, 16, 2], [3, 0, 3, 0]],
      "LRP2": [[12, 9, 17, 13], [10, 9, 14, 13], [3, 0, 3, 0]],
      "MAML3": [[19, 6, 26, 9], [17, 5, 23, 7], [3, 2, 3, 2]],
      "MGC4859": [[1, 2, 1, 2], [1, 2, 1, 2], [0, 0, 0, 0]],
      "MYH1": [[18, 1, 20, 1], [15, 1, 16, 1], [4, 0, 4, 0]],
      "MYH4": [[6, 3, 8, 4], [6, 2, 8, 2], [0, 2, 0, 2]],
      "NEGR1": [[16, 6, 23, 10], [15, 6, 19, 9], [4, 1, 4, 1]],
      "ODF1": [[6, 6, 6, 8], [5, 5, 5, 6], [1, 2, 1, 2]],
      "OMD": [[13, 5, 16, 7], [13, 5, 16, 5], [0, 2, 0, 2]],
      "OR2L13": [[1, 0, 1, 0], [1, 0, 1, 0], [0, 0, 0, 0]],
      "PCDHB19P": [[1, 2, 1, 2], [0, 2, 0, 2], [1, 0, 1, 0]],
      "PCDHGB6": [[8, 3, 8, 4], [7, 3, 7, 4], [1, 0, 1, 0]],
      "PCDHGB7": [[5, 6, 5, 6], [2, 4, 2, 4], [3, 2, 3, 2]],
      "PCDHGB8P": [[5, 2, 6, 2], [3, 2, 4, 2], [2, 0, 2, 0]],
      "PSMA8": [[9, 6, 10, 7], [7, 5, 8, 6], [2, 1, 2, 1]],
      "RGS9BP": [[19, 13, 33, 19], [18, 12, 29, 17], [4, 2, 4, 2]],
      "RPE65": [[10, 4, 10, 4], [6, 3, 6, 3], [4, 1, 4, 1]],
      "RXRG": [[21, 8, 23, 11], [20, 6, 22, 8], [1, 3, 1, 3]],
      "SLC6A3": [[1, 1, 1, 1], [1, 1, 1, 1], [0, 0, 0, 0]],
      "SLCO1C1": [[17, 10, 23, 16], [16, 10, 19, 14], [4, 2, 4, 2]],
      "SOX14": [[5, 2, 5, 3], [4, 2, 4, 2], [1, 1, 1, 1]],
      "SRY": [[6, 2, 6, 2], [4, 2, 4, 2], [2, 0, 2, 0]],
      "TBR1": [[2, 4, 2, 4], [1, 4, 1, 4], [1, 0, 1, 0]],
      "TBX22": [[10, 6, 13, 7], [9, 6, 11, 6], [2, 1, 2, 1]],
      "TEKT1": [[0, 1, 0, 1], [0, 0, 0, 0], [0, 1, 0, 1]],
      "TMC3": [[5, 7, 5, 8], [5, 7, 5, 8], [0, 0, 0, 0]],
      "TRIM55": [[11, 8, 14, 12], [11, 6, 12, 10], [2, 2, 2, 2]],
      "TTPA": [[18, 8, 29, 14], [17, 8, 26, 12], [3, 2, 3, 2]],
      "TTTY3": [[18, 6, 27, 10], [15, 5, 22, 8], [5, 2, 5, 2]],
      "TTTY7": [[9, 6, 11, 10], [7, 6, 9, 8], [2, 2, 2, 2]],
      "TTTY8": [[1, 1, 1, 1], [1, 1, 1, 1], [0, 0, 0, 0]],
      "WFDC10A": [[1, 1, 1, 1], [1, 1, 1, 1], [0, 0, 0, 0]],
      "WNT16": [[12, 4, 15, 4], [10, 2, 11, 2], [4, 2, 4, 2]],
      "ZNF354C": [[24, 10, 31, 16], [20, 10, 26, 14], [5, 2, 5, 2]],
      "ZNF441": [[15, 9, 24, 10], [13, 8, 19, 8], [5, 2, 5, 2]]
    };
    const reverse = a === 'non_responder';
    const allowed = new Map(Object.keys(raw).map(g => [g.toUpperCase(), g]));
    const title = {
      responder: 'Responders',
      non_responder: 'Non-responders'
    };
    const note = document.createElement('section');
    note.setAttribute('role', 'status');
    note.style.cssText = 'margin:8px 0;padding:9px 11px;color:#152f48;font-size:14px;background:#f2f7fc;border-left:3px solid #2474ac;line-height:1.48;overflow-wrap:anywhere;white-space:normal';
    const tools = table.firstElementChild,
      save = tools.lastElementChild;
    const result = tools.nextElementSibling;
    note.hidden = true;
    tools.after(note);
    // pages30 refreshes the row list in its existing target listener. This
    // listener runs afterwards, including synthetic input on a shared link.
    let pending = false;
    table.querySelector('input[type=search]').addEventListener('input', () => {
      if (!pending || !note.isConnected || !result || result.querySelector('tbody tr')) return;
      note.hidden = false;
      note.dataset.reason326 = 'no-match';
      if (save) save.disabled = true;
      line('No exact mapped gene or matching test row. Check the symbol or search the source probes.');
    });
    function line(text, bold = false) {
      const d = document.createElement(bold ? 'strong' : 'div');
      d.textContent = text;
      note.append(d);
      return d;
    }
    return function show(text, match) {
      pending = false;
      note.replaceChildren();
      note.hidden = true;
      delete note.dataset.reason326;
      if (result) result.hidden = false;
      if (save) save.disabled = false;
      if (match || !/^[a-z0-9][a-z0-9_.-]{0,38}$/i.test(text)) return;
      const gene = allowed.get(text.toUpperCase()),
        counts = gene && raw[gene];
      if (!counts) {
        // Leave free-text filtering intact and avoid claiming that a prefix is a symbol.
        pending = text.length >= 3;
        return;
      }
      const observed = counts[k];
      if (Math.min(observed[0], observed[1]) >= 3) return;
      const order = reverse ? [1, 0] : [0, 1];
      note.dataset.reason326 = gene;
      note.hidden = false;
      if (result) result.hidden = true;
      if (save) save.disabled = true;
      line(gene + ' · ' + labels[k] + ' · Not tested', true);
      line('Each group needs at least 3 donor codes with a measured value.');
      for (const [i, arm] of [a, b].entries()) {
        const j = order[i],
          m = observed[j],
          n = observed[j + 2];
        line(title[arm] + ' · ' + m + ' of ' + cards[arm].donors + ' donor codes · ' + n + ' of ' + cards[arm].samples + ' biopsies');
      }
      const links = [];
      for (let i = 0; i < fields.length; i++) {
        if (i === k || Math.min(counts[i][0], counts[i][1]) < 3) continue;
        const suffix = order.map(j => counts[i][j]).join(' vs ');
        const q = new URLSearchParams({
          idx: '1073',
          key,
          selected: key,
          field: fields[i],
          mode: 'contrast',
          level: 'gene',
          a,
          b,
          find74: gene
        });
        const link = document.createElement('a');
        link.href = '/assay?' + q;
        link.textContent = labels[i] + ' (' + suffix + ')';
        link.style.cssText = 'display:inline-block;text-decoration:underline;padding:4px 0';
        links.push(link);
      }
      if (!links.length) line('No test in any of the three site selections.');else {
        const row = line('Tested in the same study · ');
        links.forEach((link, j) => {
          if (j) row.append(' · ');
          row.append(link);
        });
      }
      return gene;
    };
  }
  function local302(z, write, args) {
    // Match the public comparison's exact feature names. Partial text still
    // filters locally through pages30 and never reaches the URL or chat.
    const safe = /^(?:[A-Za-z0-9][A-Za-z0-9_.-]{0,109}|#[1-9][0-9]{0,9})$/;
    const key = s => String(s ?? '').trim().toUpperCase();
    const ids = new Map();
    function add(id, r) {
      const name = String(id ?? '').trim();
      if (!safe.test(name)) return;
      const normalized = key(name);
      let record = ids.get(normalized);
      if (!record) {
        record = {
          name,
          rows: []
        };
        ids.set(normalized, record);
      }
      if (record.rows.at(-1) !== r) record.rows.push(r);
    }
    // Most visitors open the unfiltered comparison. Build the ID index only
    // for an actual candidate, and reuse it when the user edits the query.
    function find(text) {
      if (!safe.test(text)) return;
      if (!ids.size) {
        for (const r of z.rows) {
          add(r.gene, r);
          add('#' + r.row, r);
          const text = String(r.feature || '');
          add(text, r);
          if (z.level === 'gene' && text.includes('|')) for (const t of text.split('|')) add(t, r);
          if (text.includes(' · ')) for (const t of text.split(' · ')) add(t, r);
        }
      }
      return ids.get(key(text));
    }
    const markers = {
      level: z.level,
      matches: [],
      preview: new Set()
    };
    function bind(root, initial) {
      const table = root.querySelector('.table44'),
        f = table?.querySelector('input[type=search]');
      if (!f) return;
      const info326 = reason326(root, table, z, args);
      let previous = info326 ? null : undefined;
      f.addEventListener('input', event => {
        if (!f.isConnected) return;
        const text = f.value.trim();
        const match = event.isComposing ? undefined : find(text);
        const missing = info326?.(event.isComposing ? '' : text, match);
        table.exactRows225 = missing ? [] : match?.rows || null;
        const next = missing || match;
        if (next === previous) return;
        previous = next;
        write(missing || match?.name || '');
        markers.matches = (match?.rows || []).filter(r => Number.isFinite(r.effect) && Number.isFinite(r.p) && r.p >= 0 && r.p <= 1);
        markers.preview = new Set(markers.matches.map(r => r.row));
        markers.repaint?.();
        const exact = match?.name || '';
        let name = '';
        if (match && /^[a-z0-9][a-z0-9_.-]{0,38}$/i.test(exact)) {
          if (z.level === 'gene' && match.rows.every(r => key(r.gene) === key(exact))) name = exact;
          if (z.level === 'probe' && match.rows.every(r => [key(r.feature), key(r.gene)].includes(key(exact)))) name = exact;
        }
        if (!name && match?.rows.length === 1) {
          const r = match.rows[0];
          const label = z.level === 'gene' ? r.gene : z.level === 'probe' ? r.feature : '';
          if (label && /^[a-z0-9][a-z0-9_.-]{0,38}$/i.test(label) && ids.get(key(label))?.rows.length === 1) name = label;
        }
        root.dispatchEvent(new CustomEvent('lookup74', {
          bubbles: true,
          detail: name
        }));
      }, true);
      const set = text => {
        f.value = text;
        f.dispatchEvent(new Event('input'));
      };
      markers.choose = r => {
        const value = r && (z.level === 'probe' ? r.feature : r.gene || r.feature);
        const next = value && safe.test(value) ? String(value) : r ? '#' + r.row : '';
        set(key(f.value) === key(next) ? '' : next);
      };
      f.addEventListener('keydown', ev => {
        if (ev.key === 'Escape' && !ev.isComposing && f.value) {
          ev.preventDefault();
          set('');
        }
      });
      if (initial) set(initial);
    }
    return {
      markers,
      bind
    };
  }
  return async function matrix44(root, p, cols, chosen = new Set(), pick111 = null, carry274 = null) {
    const par = new URLSearchParams(location.search);
    const host = el('div', 'Loading available groups…', 'matrix44');
    root.replaceChildren(host);
    const find = q => host.querySelector(q);
    try {
      const data = await api({
        ...p,
        view: 'groups'
      });
      if (!host.isConnected) return;
      // A typed transfer is used only for mapped source microarrays. Other callers
      // of matrix44 use their original selection and URL behavior.
      const scoped111 = pick111 && pick111.key === p.key && data.array && data.genes && !data.model ? pick111 : null;
      if (pick111 && !scoped111) throw Error('The selected rows belong to another matrix.');
      if (scoped111 && chosen.size) {
        const bound = scoped111.level === 'gene' ? data.genes : data.features;
        if (!['gene', 'probe'].includes(scoped111.level) || chosen.size > 250 || [...chosen].some(j => !Number.isSafeInteger(j) || j < 1 || j > bound || !scoped111.picks.has(j))) {
          throw Error('Re-select the rows in Features.');
        }
      }
      const categories = Object.keys(data.fields);
      const saved = (cat.byId[p.idx]?.tables || []).map(k => meta?.[k]).filter(t => t && t.case > 0 && t.ref > 0 && !t.descriptive);
      const savedMenu = () => el('div', '<strong>Saved comparisons</strong>' + saved.map(t => a30(tableURL(t.key) + '#saved47', window.label47(t))).join(''), 'savedLinks47');
      if (!categories.length && data.manual === false) {
        host.replaceChildren(el('p', e(data.reason || 'No compatible groups.')));
        if (saved.length) host.append(savedMenu());
        return;
      }
      host.innerHTML = '<form class="m44form"><div class="m44bar">' + sel('field', 'Compare by', options([...categories.map(t => [t, data.array && t === 'Study analysis' ? 'Study subset' : t]), ...(data.manual === false ? [] : [[manual, 'Custom selection']])])) + '<div data-arm="a"></div><button type="button" class="m44swap" title="Swap groups" aria-label="Swap groups">⇄</button><div data-arm="b"></div><button class="primary" type="submit">Compare</button></div>' + (data.array && data.genes && !data.model ? '<div class="bar30" style="margin:10px 0 0">' + sel('level', 'Test by', options([['gene', 'Genes (' + fmt(data.genes) + ')'], ['probe', 'Source probes (' + fmt(data.features) + ')']])) + '</div>' : '') + '<p class="m44source"></p><details class="m44advanced" ' + (chosen.size ? 'open' : '') + '><summary>Features and methods</summary><label>Feature row numbers <input name="rows" type="text" placeholder="All rows" value="' + e(compact(chosen)) + '"></label>' + (data.array ? '<p>' + (data.genes ? 'Gene values use the median of mapped features within each sample. Only mapped genes enter gene tests. ' + (data.model ? '' : 'Source probes include unmapped rows. ') : 'Gene assignments unavailable. Tests use the original features. ') + 'Use row numbers from the corresponding matrix to display up to 250 rows. BH correction always includes all testable rows at the chosen level. The difference is group 1 minus group 2. Each test needs three observations per group or three complete pairs.</p>' : '<p>Leave blank to test all rows or select up to 250 by row number. Enter numbers or ranges separated by commas. The difference is Group 1 minus Group 2 on the displayed scale. Tests require three observed units per group or three complete pairs. Missing values are excluded. BH correction uses every testable row in the selection.</p>') + '</details></form>' + '<div class="m44status" role="status"></div><div class="m44out"></div><details class="m44key"><summary>Group membership</summary><div></div></details>';
      const form = find('form'),
        field = form.elements.field,
        out = find('.m44out'),
        status = find('.m44status'),
        run = find('[type=submit]');
      let ticket = 0,
        first = '',
        second = '',
        custom = [new Set(), new Set()];
      if (['m1073_700da58c89f0', 'm1366_a640176abfc2'].includes(p.key)) biopsies286(host, p);
      const current = () => field.value === manual;
      let restore74 = '',
        active74,
        restore75,
        dispose75;
      const provided75 = new URLSearchParams(location.search);
      const linked75 = ['cx75', 'cy75'].map(k => provided75.getAll(k));
      function address74(q = '') {
        const u = new URL(location.href);
        if (q) u.searchParams.set('find74', q);else if (u.searchParams.has('find74')) u.searchParams.delete('find74');else return;
        history.replaceState(history.state, '', u.pathname + u.search + u.hash);
      }
      function dispose74() {
        dispose75?.();
        dispose75 = null;
        const address = new URL(location.href);
        if (address.searchParams.has('cx75') || address.searchParams.has('cy75')) {
          address.searchParams.delete('cx75');
          address.searchParams.delete('cy75');
          history.replaceState(history.state, '', address.pathname + address.search + address.hash);
        }
        active74?.dispose?.();
        active74 = null;
        address74();
      }
      const arm = i => find('[data-arm="' + (i ? 'b' : 'a') + '"]');
      const cards282 = {
        "m1073_700da58c89f0": {
          "Response · colon · inflamed": {
            "responder": [8, 11],
            "non_responder": [9, 14]
          },
          "Response · colon · uninflamed": {
            "responder": [20, 35],
            "non_responder": [6, 10]
          },
          "Inflammation · ileum · CD": {
            "Inflamed": [7, 7],
            "Uninflamed": [10, 10]
          },
          "Response · ascending colon · inflamed": {
            "responder": [4, 4],
            "non_responder": [4, 4]
          },
          "Response · ascending colon · uninflamed": {
            "responder": [7, 7],
            "non_responder": [3, 3]
          },
          "Response · descending colon · uninflamed": {
            "responder": [13, 13],
            "non_responder": [3, 3]
          },
          "Response · sigmoid colon · inflamed": {
            "responder": [5, 5],
            "non_responder": [4, 4]
          },
          "Response · sigmoid colon · uninflamed": {
            "responder": [15, 15],
            "non_responder": [4, 4]
          }
        },
        "m1366_a640176abfc2": {
          "Disease · ileum · uninflamed": {
            "Control": [6, 6],
            "CD": [11, 11],
            "UC": [9, 10]
          },
          "Inflammation · ileum · CD · paired": {
            "Inflamed": [3, 3],
            "Uninflamed": [3, 3]
          },
          "Disease · rectum · inflamed": {
            "CD": [5, 5],
            "UC": [24, 26]
          },
          "Disease · rectum · uninflamed": {
            "Control": [15, 16],
            "CD": [7, 8],
            "UC": [13, 14]
          },
          "Inflammation · rectum · CD": {
            "Inflamed": [5, 5],
            "Uninflamed": [7, 8]
          }
        }
      };
      function segment304() {
        if (p.key !== 'm1028_e9b6e8552663') return;
        const f = field.value,
          signature = JSON.stringify([f, first, second]);
        const old = form.querySelector('[data-ctx304]');
        if (old?.dataset.ctx304 === signature) return;
        old?.remove();
        if (first === second || current()) return;
        const source = {
          "items": {
            "Sigmoid colon · UC uninflamed": {
              "case": "UC uninflamed",
              "ref": "Control uninflamed",
              "original_case": "Ulcerative colitis",
              "original_ref": "Healthy control",
              "segment": "sigmoid colon",
              "scope": "all",
              "common_batches": ["1", "3", "5", "7"],
              "counts": {
                "UC uninflamed": {
                  "1": 7,
                  "2": 3,
                  "3": 3,
                  "4": 3,
                  "5": 5,
                  "6": 1,
                  "7": 5,
                  "8": 2,
                  "re": 2
                },
                "Control uninflamed": {
                  "1": 2,
                  "3": 4,
                  "5": 3,
                  "7": 2
                }
              },
              "alternate": "Sigmoid colon · UC uninflamed · shared batches",
              "original": "Disease · colon"
            },
            "Sigmoid colon · UC inflamed": {
              "case": "UC inflamed",
              "ref": "Control uninflamed",
              "original_case": "Ulcerative colitis",
              "original_ref": "Healthy control",
              "segment": "sigmoid colon",
              "scope": "all",
              "common_batches": ["1", "3", "5", "7"],
              "counts": {
                "UC inflamed": {
                  "1": 3,
                  "2": 1,
                  "3": 3,
                  "4": 5,
                  "5": 1,
                  "6": 5,
                  "7": 2,
                  "8": 1,
                  "re": 1
                },
                "Control uninflamed": {
                  "1": 2,
                  "3": 4,
                  "5": 3,
                  "7": 2
                }
              },
              "alternate": "Sigmoid colon · UC inflamed · shared batches",
              "original": "Disease · colon"
            },
            "Ascending/descending colon · CD uninflamed": {
              "case": "CD uninflamed",
              "ref": "Control uninflamed",
              "original_case": "Crohn's disease",
              "original_ref": "Healthy control",
              "segment": "ascending/descending colon",
              "scope": "all",
              "common_batches": ["1", "3", "5", "7"],
              "counts": {
                "CD uninflamed": {
                  "1": 5,
                  "2": 11,
                  "3": 6,
                  "4": 11,
                  "5": 10,
                  "6": 8,
                  "7": 8,
                  "8": 9,
                  "re": 4
                },
                "Control uninflamed": {
                  "1": 2,
                  "3": 5,
                  "5": 3,
                  "7": 2
                }
              },
              "alternate": "Ascending/descending colon · CD uninflamed · shared batches",
              "original": "Disease · colon"
            },
            "Terminal ileum · CD uninflamed": {
              "case": "CD uninflamed",
              "ref": "Control uninflamed",
              "original_case": "Crohn's disease",
              "original_ref": "Healthy control",
              "segment": "terminal ileum",
              "scope": "all",
              "common_batches": ["3", "5", "7"],
              "counts": {
                "CD uninflamed": {
                  "1": 2,
                  "2": 5,
                  "3": 6,
                  "4": 7,
                  "5": 8,
                  "6": 5,
                  "7": 6,
                  "8": 7,
                  "re": 3
                },
                "Control uninflamed": {
                  "3": 3,
                  "5": 3,
                  "7": 2
                }
              },
              "alternate": "Terminal ileum · CD uninflamed · shared batches",
              "original": "Disease · ileum"
            },
            "Terminal ileum · CD inflamed": {
              "case": "CD inflamed",
              "ref": "Control uninflamed",
              "original_case": "Crohn's disease",
              "original_ref": "Healthy control",
              "segment": "terminal ileum",
              "scope": "all",
              "common_batches": ["3", "5", "7"],
              "counts": {
                "CD inflamed": {
                  "1": 1,
                  "2": 5,
                  "3": 3,
                  "4": 4,
                  "5": 5,
                  "6": 5,
                  "7": 2,
                  "8": 5,
                  "re": 3
                },
                "Control uninflamed": {
                  "3": 3,
                  "5": 3,
                  "7": 2
                }
              },
              "alternate": "Terminal ileum · CD inflamed · shared batches",
              "original": "Disease · ileum"
            },
            "Sigmoid colon · UC uninflamed · shared batches": {
              "case": "UC uninflamed",
              "ref": "Control uninflamed",
              "original_case": "Ulcerative colitis",
              "original_ref": "Healthy control",
              "segment": "sigmoid colon",
              "scope": "shared",
              "common_batches": ["1", "3", "5", "7"],
              "counts": {
                "UC uninflamed": {
                  "1": 7,
                  "3": 3,
                  "5": 5,
                  "7": 5
                },
                "Control uninflamed": {
                  "1": 2,
                  "3": 4,
                  "5": 3,
                  "7": 2
                }
              },
              "alternate": "Sigmoid colon · UC uninflamed",
              "original": "Disease · colon"
            },
            "Sigmoid colon · UC inflamed · shared batches": {
              "case": "UC inflamed",
              "ref": "Control uninflamed",
              "original_case": "Ulcerative colitis",
              "original_ref": "Healthy control",
              "segment": "sigmoid colon",
              "scope": "shared",
              "common_batches": ["1", "3", "5", "7"],
              "counts": {
                "UC inflamed": {
                  "1": 3,
                  "3": 3,
                  "5": 1,
                  "7": 2
                },
                "Control uninflamed": {
                  "1": 2,
                  "3": 4,
                  "5": 3,
                  "7": 2
                }
              },
              "alternate": "Sigmoid colon · UC inflamed",
              "original": "Disease · colon"
            },
            "Ascending/descending colon · CD uninflamed · shared batches": {
              "case": "CD uninflamed",
              "ref": "Control uninflamed",
              "original_case": "Crohn's disease",
              "original_ref": "Healthy control",
              "segment": "ascending/descending colon",
              "scope": "shared",
              "common_batches": ["1", "3", "5", "7"],
              "counts": {
                "CD uninflamed": {
                  "1": 5,
                  "3": 6,
                  "5": 10,
                  "7": 8
                },
                "Control uninflamed": {
                  "1": 2,
                  "3": 5,
                  "5": 3,
                  "7": 2
                }
              },
              "alternate": "Ascending/descending colon · CD uninflamed",
              "original": "Disease · colon"
            },
            "Terminal ileum · CD uninflamed · shared batches": {
              "case": "CD uninflamed",
              "ref": "Control uninflamed",
              "original_case": "Crohn's disease",
              "original_ref": "Healthy control",
              "segment": "terminal ileum",
              "scope": "shared",
              "common_batches": ["3", "5", "7"],
              "counts": {
                "CD uninflamed": {
                  "3": 6,
                  "5": 8,
                  "7": 6
                },
                "Control uninflamed": {
                  "3": 3,
                  "5": 3,
                  "7": 2
                }
              },
              "alternate": "Terminal ileum · CD uninflamed",
              "original": "Disease · ileum"
            },
            "Terminal ileum · CD inflamed · shared batches": {
              "case": "CD inflamed",
              "ref": "Control uninflamed",
              "original_case": "Crohn's disease",
              "original_ref": "Healthy control",
              "segment": "terminal ileum",
              "scope": "shared",
              "common_batches": ["3", "5", "7"],
              "counts": {
                "CD inflamed": {
                  "3": 3,
                  "5": 5,
                  "7": 2
                },
                "Control uninflamed": {
                  "3": 3,
                  "5": 3,
                  "7": 2
                }
              },
              "alternate": "Terminal ileum · CD inflamed",
              "original": "Disease · ileum"
            }
          },
          "parents": {
            "Disease": {
              "Ulcerative colitis": [["ascending/descending colon", "inflamed", 1], ["ascending/descending colon", "uninflamed", 1], ["sigmoid colon", "inflamed", 22], ["sigmoid colon", "uninflamed", 31]],
              "Crohn's disease": [["ascending/descending colon", "inflamed", 14], ["ascending/descending colon", "uninflamed", 72], ["terminal ileum", "inflamed", 33], ["terminal ileum", "uninflamed", 49]],
              "Healthy control": [["ascending/descending colon", "uninflamed", 12], ["sigmoid colon", "uninflamed", 11], ["terminal ileum", "uninflamed", 8]]
            },
            "Disease · colon": {
              "Ulcerative colitis": [["ascending/descending colon", "inflamed", 1], ["ascending/descending colon", "uninflamed", 1], ["sigmoid colon", "inflamed", 22], ["sigmoid colon", "uninflamed", 31]],
              "Crohn's disease": [["ascending/descending colon", "inflamed", 14], ["ascending/descending colon", "uninflamed", 72]],
              "Healthy control": [["ascending/descending colon", "uninflamed", 12], ["sigmoid colon", "uninflamed", 11]]
            },
            "Disease · ileum": {
              "Crohn's disease": [["terminal ileum", "inflamed", 33], ["terminal ileum", "uninflamed", 49]],
              "Healthy control": [["terminal ileum", "uninflamed", 8]]
            }
          },
          "url": "https://www.ncbi.nlm.nih.gov/geo/query/acc.cgi?acc=GSE179285"
        };
        const subset = source.items[f],
          parent = source.parents[f];
        if (!subset && !parent) return;
        const arms = [first, second];
        if (!arms.every(a => Array.isArray(data.fields[f]?.[a]))) return;
        const labels = arms.map(a => a + ' (' + data.fields[f][a].length + ')');
        const box = el('section', '', '');
        box.dataset.ctx304 = signature;
        box.style.cssText = 'border-top:1px solid #c8d9e7;padding:8px 0 2px;margin-top:10px;font-size:14px;line-height:1.5;overflow-wrap:anywhere;min-width:0';
        const flex = 'display:flex;align-items:center;gap:3px 15px;flex-wrap:wrap;min-width:0';
        const head = subset ? subset.segment + (subset.scope === 'shared' ? ' · batches ' + subset.common_batches.join(', ') : ' · all batches') : 'GSE179285 · ' + f;
        box.innerHTML = '<div style="' + flex + '"><strong style="text-transform:none">' + e(head) + '</strong><span>Biopsy counts · Donor IDs unavailable</span></div>' + '<div style="' + flex + '" data-label304>' + labels.map(a => '<span>' + e(a) + '</span>').join('') + '</div>';
        const actions = el('div', '', '');
        actions.style.cssText = flex;
        box.append(actions);
        const button = (text, activate) => {
          const item = el('button', '', '');
          item.type = 'button';
          item.style.cssText = 'font:inherit;color:#11588e;background:none;border:none;cursor:pointer;text-decoration:underline;padding:4px 0;text-align:left;white-space:normal;overflow-wrap:anywhere;max-width:100%';
          item.textContent = text;
          item.onclick = activate;
          actions.append(item);
          return item;
        };
        const changeTo = (name, one, two, text) => {
          if (!data.fields[name] || ![one, two].every(x => Object.hasOwn(data.fields[name], x))) return;
          button(text, () => {
            const term = out.querySelector('.m44shared .table44 input[type=search]')?.value.trim() || '';
            field.value = name;
            first = one;
            second = two;
            controls();
            if (!run.disabled) {
              if (/^[a-z0-9_.-]{1,60}$/i.test(term)) restore74 = term;
              form.requestSubmit();
            }
          }).dataset.change304 = name;
        };
        const detail = el('details', '', '');
        detail.innerHTML = '<summary style="color:#155a8c;cursor:pointer;width:fit-content">Sampling and source</summary>';
        const line = text => {
          const p = el('div', '', '');
          p.textContent = text;
          detail.append(p);
        };
        if (subset) {
          const forward = first === subset.case;
          changeTo(subset.alternate, first, second, subset.scope === 'shared' ? 'All batches' : 'Shared batches only');
          changeTo(subset.original, forward ? subset.original_case : subset.original_ref, forward ? subset.original_ref : subset.original_case, 'Full tissue comparison');
          const plot = root.closest('.bk31')?.querySelector('button[data-panel=expression]');
          if (plot) button('View expression', () => plot.click()).dataset.expr304 = '';
          for (const a of arms) {
            const counts = Object.entries(subset.counts[a]).map(([n, m]) => n + ' (' + m + ')');
            line(a + ' · batch (measurements) · ' + counts.join(' · '));
          }
          line('Both groups have measurements in batches ' + subset.common_batches.join(', ') + '. The shared-batch view pools those batches without batch adjustment.');
          if (subset.case.endsWith(' inflamed')) line('Disease and inflammation status differ between groups.');
        } else {
          for (const [name, entry] of Object.entries(source.items)) {
            if (entry.scope !== 'all' || f !== entry.original || !arms.includes(entry.original_case) || !arms.includes(entry.original_ref)) continue;
            const forward = first === entry.original_case;
            changeTo(name, forward ? entry.case : entry.ref, forward ? entry.ref : entry.case, name);
          }
          for (const a of arms) {
            if (!Object.hasOwn(parent, a)) continue;
            line(a + ' · ' + parent[a].map(([site, state, n]) => site + ' ' + state + ' (' + n + ')').join(' · '));
          }
        }
        line('These are measurements. The study collected repeated biopsies. The public groups cannot identify complete donor pairs.');
        const ref = el('a', '', '');
        ref.href = source.url;
        ref.target = '_blank';
        ref.rel = 'noopener noreferrer';
        ref.textContent = 'GEO GSE179285';
        detail.append(ref);
        box.append(detail);
        form.querySelector('.m44advanced').before(box);
      }
      function pathology282() {
        const f = field.value;
        const old = form.querySelector('[data-ctx282]');
        const sig = JSON.stringify([f, first, second]);
        if (old?.dataset.ctx282 === sig) return;
        old?.remove();
        const cards = cards282[p.key]?.[f];
        if (!cards || !Object.hasOwn(cards, first) || !Object.hasOwn(cards, second) || first === second) return;
        const [kind, site, level, matched] = f.split(' · '),
          response = kind === 'Response';
        const cohort = p.key.startsWith('m1366_') ? 'GSE66407' : 'GSE20881';
        const group = a => a === 'responder' ? 'Remission' : a === 'non_responder' ? 'Treatment failure' : a;
        const subject = response ? 'Standard care at biopsy' : kind === 'Disease' ? 'Diagnosis' : 'Crohn’s disease';
        const row = a => '<span><strong>' + e(group(a)) + '</strong> · ' + cards[a][0] + ' donors · ' + cards[a][1] + ' biopsies</span>';
        const notes = [matched ? '3 complete donor pairs in the ileum. The other 14 donors contributed to one arm only.' : 'Independent donor groups. Repeat biopsies are averaged within each donor and group.'];
        if (response) {
          notes.push('Response was recorded at biopsy. Untreated cases are excluded.');
          if (site === 'colon') notes.push('Ascending, descending and sigmoid colon are pooled. Use the segment groups to examine individual sites.');
        }
        if (f === 'Disease · rectum · uninflamed' || f === 'Disease · rectum · inflamed') notes.push('One UC biopsy has no recorded inflammation status and is excluded.');
        if (f === 'Disease · ileum · uninflamed' && [first, second].includes('Control') && [first, second].includes('UC')) notes.push('Control and UC use the same biopsies as the full ileum comparison.');
        const plot = root.closest('.bk31')?.querySelector('button[data-panel=expression]');
        const block = el('section', '', '');
        block.dataset.ctx282 = sig;
        block.style.cssText = 'border-top:1px solid #c8d9e7;padding:8px 0 2px;margin-top:10px;font-size:14px;line-height:1.5;overflow-wrap:anywhere;min-width:0';
        const line = 'display:flex;flex-wrap:wrap;gap:3px 16px;align-items:baseline';
        block.innerHTML = '<div style="' + line + '"><strong>' + subject + ' · ' + e(site) + ' · ' + (kind === 'Inflammation' ? matched ? '3 donor pairs' : 'Independent groups' : e(level)) + '</strong>' + (plot ? '<button type="button" style="background:none;border:0;color:#11588e;text-decoration:underline;cursor:pointer;font:inherit;padding:2px 0" data-expr282>View expression</button>' : '') + '</div><div style="' + line + '">' + row(first) + row(second) + '</div>' + '<details><summary style="color:#155a8c;cursor:pointer;width:fit-content">Sampling and source</summary>' + notes.join(' ') + ' <a href="https://www.ncbi.nlm.nih.gov/geo/query/acc.cgi?acc=' + cohort + '" target="_blank" rel="noopener noreferrer">GEO ' + cohort + '</a></details>';
        if (plot) block.querySelector('button').onclick = () => plot.click();
        form.querySelector('.m44advanced').before(block);
      }
      function reset() {
        groupContext278(root, form, p, data, field.value, first, second);
        pathology282();
        segment304();
        dispose74();
        window.View71?.clear();
        ++ticket;
        out.replaceChildren();
        status.textContent = '';
        if (!current()) for (const s of [form.elements.a, form.elements.b]) {
          const other = s === form.elements.a ? second : first;
          for (const op of s.options) op.disabled = (data.incompatible || []).some(([f, a, b]) => field.value === f && (op.value === a && other === b || op.value === b && other === a));
        }
        const issue = (data.incompatible || []).find(([f, a, b]) => field.value === f && (first === a && second === b || first === b && second === a));
        run.disabled = Boolean(issue) || current() && custom.some(s => s.size < 3);
        if (issue) status.textContent = issue[3];
      }
      function key() {
        const lookup = new Map();
        if (current()) custom.forEach((s, i) => s.forEach(j => lookup.set(j, 'Group ' + (i + 1))));else for (const [label, ids] of Object.entries(data.fields[field.value])) for (const j of ids) lookup.set(j, label);
        pages30(find('.m44key div'), cols.map(c => ({
          n: c.n,
          label: c.label,
          arm: lookup.get(c.n) || '—',
          measured: c.measured
        })), {
          n: 'Column',
          label: 'Label',
          arm: current() ? 'Assignment' : field.value,
          measured: 'Observed'
        }, {}, p.key + '_groups', 12);
      }
      function updateCustom() {
        for (let i = 0; i < 2; i++) {
          const box = arm(i);
          box.querySelector('summary').textContent = custom[i].size ? fmt(custom[i].size) + ' selected' : 'Select measurements';
          for (const item of box.querySelectorAll('[data-col]')) {
            const num = Number(item.dataset.col);
            item.disabled = custom[1 - i].has(num);
            item.checked = custom[i].has(num);
          }
        }
        reset();
        if (find('.m44key').open) key();
      }
      function controls() {
        find('.m44source').toggleAttribute('data-donor389', Boolean(data.source389?.[field.value]));
        find('.m44source').textContent = data.context?.[field.value] || (current() ? 'Select at least three independent measurements per group.' : [first, second].some(v => /^none(_reported)?$/i.test(v)) ? 'Unspecified labels do not establish healthy or untreated status.' : '');
        if (data.source389?.[field.value]) {
          const link = document.createElement('a');
          link.textContent = 'Donor map TSV';
          link.href = '/api/bk31/download?' + new URLSearchParams({
            idx: p.idx,
            key: p.key,
            view: 'trace',
            field: field.value,
            data389: 'assignments'
          });
          find('.m44source').append(' ', link);
        }
        for (let i = 0; i < 2; i++) {
          const box = arm(i),
            label = 'Group ' + (i + 1);
          if (current()) {
            box.innerHTML = '<span>' + label + '</span><details class="m44custom"><summary aria-label="' + label + '"></summary><div><button type="button">Clear</button>' + cols.map(c => '<label><input type="checkbox" data-col="' + c.n + '"> ' + c.n + ' · ' + e(c.label) + '</label>').join('') + '</div></details>';
            box.querySelector('button').onclick = () => {
              custom[i].clear();
              updateCustom();
            };
            box.onchange = ev => {
              const j = Number(ev.target.dataset.col);
              if (j) ev.target.checked ? custom[i].add(j) : custom[i].delete(j);
              updateCustom();
            };
            box.querySelector('details').ontoggle = ev => {
              if (ev.currentTarget.open && current()) arm(1 - i).querySelector('details').open = false;
            };
          } else {
            box.onchange = null;
            const choices = Object.keys(data.fields[field.value]).map(label => [label, human(label)]);
            box.innerHTML = sel(i ? 'b' : 'a', label, options(choices));
            const ch = box.querySelector('select');
            ch.value = i ? second : first;
            ch.onchange = () => {
              if (ch.value === (i ? first : second)) [first, second] = [second, first];else if (i) second = ch.value;else first = ch.value;
              form.elements.a.value = first;
              form.elements.b.value = second;
              reset();
            };
          }
        }
        if (current()) updateCustom();else reset();
        if (find('.m44key').open) key();
      }
      function change() {
        if (!current()) {
          const labels = Object.keys(data.fields[field.value]);
          const ref = labels.find(s => /^(control[s]?|healthy( control)?|normal|hc|reference|baseline|pre|placebo|healthy_label)$/i.test(s));
          second = ref || labels[1];
          const allowed = (a, b) => a !== b && !(data.incompatible || []).some(([f, x, y]) => field.value === f && (x === a && y === b || x === b && y === a));
          second = [second, ...labels].find(b => labels.some(a => allowed(a, b))) || second;
          first = labels.find(t => allowed(t, second)) || labels.find(t => t !== second);
        }
        controls();
      }
      find('.m44key').ontoggle = ev => {
        if (ev.currentTarget.open) key();
      };
      form.elements.rows.oninput = reset;
      const level = form.elements.level;
      if (level) {
        level.value = scoped111 && (scoped111.local || chosen.size) ? scoped111.level : chosen.size || par.get('level') === 'probe' ? 'probe' : 'gene';
        if (scoped111) scoped111.level = level.value;
        level.onchange = () => {
          const rerun = !!out.childElementCount;
          form.elements.rows.value = '';
          reset();
          if (rerun && !run.disabled) form.requestSubmit();
        };
      }
      let sync111 = () => {};
      if (scoped111) {
        const selected = document.createElement('div'),
          name = document.createElement('span');
        const clear = document.createElement('button');
        selected.className = 'bk-line';
        clear.type = 'button';
        clear.textContent = 'Clear selection';
        clear.dataset.clear111 = '';
        selected.append(name, clear);
        form.querySelector('.m44advanced').before(selected);
        const reflect = () => {
          const unit = level.value === 'gene' ? 'Gene' : 'Probe',
            n = scoped111.picks.size;
          form.querySelector('.m44advanced label').firstChild.nodeValue = unit + ' row numbers ';
          selected.hidden = !form.elements.rows.value.trim();
          selected.style.display = selected.hidden ? 'none' : '';
          if (selected.hidden) return;
          const labels = [...scoped111.picks.values()];
          name.textContent = n ? n + ' ' + unit.toLowerCase() + (n === 1 ? '' : 's') + ' · ' + labels.slice(0, 4).join(', ') + (n > 4 ? ' +' + (n - 4) : '') : 'Selected ' + unit.toLowerCase() + ' rows';
          name.style.overflowWrap = 'anywhere';
        };
        sync111 = reflect;
        const release = () => {
          scoped111.picks.clear();
          scoped111.local = true;
          if (scoped111.level !== level.value) {
            scoped111.level = level.value;
            scoped111.offset = 0;
          }
          reflect();
        };
        form.elements.rows.addEventListener('input', release);
        level.addEventListener('change', release);
        clear.onclick = () => {
          const rerun = !!out.childElementCount;
          form.elements.rows.value = '';
          release();
          reset();
          if (rerun && !run.disabled) form.requestSubmit();
        };
        reflect();
      }
      field.onchange = change;
      find('.m44swap').onclick = () => {
        if (current()) custom.reverse();else [first, second] = [second, first];
        controls();
      };
      form.onsubmit = async ev => {
        ev.preventDefault();
        const id = ++ticket;
        const initial = restore74,
          pair75 = restore75;
        restore75 = null;
        restore74 = '';
        dispose74();
        for (const d of form.querySelectorAll('details')) d.open = false;
        run.disabled = true;
        const args = {
          ...p,
          view: 'compare',
          field: field.value,
          a: current() ? compact(custom[0]) : first,
          b: current() ? compact(custom[1]) : second,
          rows: form.elements.rows.value.replace(/\s+/g, '')
        };
        if (level) args.level = level.value;
        out.replaceChildren();
        status.textContent = 'Testing the selected groups…';
        try {
          const z = await api(args);
          if (id !== ticket || !host.isConnected) return;
          const c = z.summary,
            name = human(c.first) + ' − ' + human(c.second);
          status.textContent = '';
          const scope = c.paired ? 'Paired t test · ' + fmt(c.n1) + ' complete pairs' : (c.method || 'Welch t test') + ' · ' + fmt(c.n1) + ' vs ' + fmt(c.n2) + ' ' + (c.unit || (c.missingDonor ? 'measurements' : 'donors'));
          const sampled = (z.selection ?? z.total) > z.rows.length;
          const share302 = !current() && replay302(p, args, z);
          if (share302 && par.get('selected') === p.key) share302();
          const local = !sampled && share302 && z.rows.length ? local302(z, q => {
            if (id === ticket && host.isConnected && (!q || share302())) address74(q);
          }, args) : null;
          if (sampled && z.tally?.token && z.tally.lookup !== false) {
            const canLink = !!z.view72 && !current() && par.get('selected') === p.key && par.get('field') === args.field && par.get('a') === args.a && par.get('b') === args.b && (par.get('level') || 'gene') === (args.level || 'gene') && (par.get('rows') || '') === args.rows;
            const token = z.tally.token;
            active74 = {
              total: z.total,
              level: z.level,
              initial: !current() ? initial : '',
              matches: [],
              address: q => {
                if (canLink && id === ticket && host.isConnected) address74(q);
              },
              async search(q, offset, limit, signal) {
                const r = await fetch(ur(endpoint, {
                  view: 'lookup',
                  token,
                  q,
                  offset,
                  limit
                }), {
                  signal,
                  cache: 'no-store',
                  referrerPolicy: 'no-referrer'
                });
                if (!r.ok) throw Error('Lookup failed');
                return r.json();
              }
            };
          }
          const note = [!data.source389?.[c.field] && c.source389 || '', c.collapsed ? 'Repeat measurements averaged per donor and group.' : '', c.unmatched ? fmt(c.unmatched) + ' unmatched observations excluded.' : '', c.missingDonor && (!c.method || z.level) ? c.paired ? 'Only complete pairs used.' : 'Unlinked measurements treated as independent.' : '', z.level && z.selection < z.total ? (scoped111?.picks.size > z.selection ? fmt(z.selection) + ' of ' + fmt(scoped111.picks.size) + ' selected rows were testable. ' : 'Showing ' + fmt(z.selection) + ' selected ' + (z.selection === 1 ? 'row. ' : 'rows. ')) + 'BH correction includes all ' + fmt(z.total) + ' tests.' : '', sampled && !active74 ? 'Filter applies to the preview. Use Full comparison TSV for all rows.' : ''].filter(Boolean).join(' ');
          const subset = z.total > z.rows.length;
          const count = fmt(z.total) + (z.level ? z.level === 'gene' ? ' genes' : ' source features' : '') + ' tested';
          out.innerHTML = '<div class="chartmeta47"><strong>' + e(scope) + '</strong><span>' + count + ' · <span class="counts63"></span>' + (subset ? ' · ' + fmt(z.rows.length) + (sampled ? ' in preview' : ' plotted') : '') + '</span>' + (data.array && z.level && args.rows ? b30(ur(endpoint + '/download', args), 'Selected rows TSV') + ' ' + b30(ur(endpoint + '/download', {
            ...args,
            rows: ''
          }), 'Full comparison TSV') : b30(ur(endpoint + '/download', args), 'Full comparison TSV')) + '</div>' + (note ? '<p>' + e(note) + '</p>' : '') + '<div class="m44shared"></div><div class="m44corr"></div>';
          const lib = library => api({
            ...args,
            view: 'enrich',
            library
          });
          const scale = z.level && z.unit.length > 27 ? 'expression' : z.unit;
          // Exact totals and directions use all tests, independent of the preview and lookup overlay.
          const cache = new Map([[0.05, z.tally]]);
          const allCounts = subset ? async cutoff => {
            if (!z.tally) return;
            if (!cache.has(cutoff) && z.tally.token) {
              cache.set(cutoff, api({
                view: 'tally',
                token: z.tally.token,
                cutoff
              }).catch(() => {
                cache.delete(cutoff);
              }));
            }
            const tally = await cache.get(cutoff);
            if (tally?.total === z.total && [tally.p, tally.q].every(n => Number.isInteger(n) && n >= 0 && n <= z.total)) return tally;
          } : null;
          if (allCounts) allCounts.sampled = sampled;
          window.renderComparison44(find('.m44shared'), {
            rows: z.rows,
            lookup: active74,
            query: sampled || local ? '' : initial,
            markers302: local?.markers,
            context: 'matrix/' + p.key + '/' + (z.level || 'feature'),
            summary: out.querySelector('.counts63'),
            allCounts,
            level: z.level,
            unit: 'Δ ' + scale,
            title: name,
            file: p.key + (z.level ? '_' + z.level : '') + '_contrast',
            ora: z.ora,
            libraryLoader: z.ora ? lib : null
          });
          if (sampled && !active74) {
            const input = find('.m44shared .table44 input[type=search]');
            if (input) {
              input.placeholder = 'Filter preview';
              input.setAttribute('aria-label', 'Filter preview');
            }
          }
          if (z.view72) View71.bind(find('.m44shared'), z.view72, z.ora);else View71.clear();
          local?.bind(find('.m44shared'), initial);
          if (z.rows.length > 1) dispose75 = correlation(find('.m44corr'), args, z, active74, pair75);else if (pair75) find('.m44corr').textContent = 'Two testable rows are required for the linked correlation.';
        } catch (err) {
          if (id === ticket) err30(status, err);
        } finally {
          if (id === ticket) run.disabled = false;
        }
      };
      const stored = saved;
      if (categories.length && stored.length && !categories.some(x => /disease|diagnosis|study contrast|sample group|condition/i.test(x))) host.prepend(savedMenu());
      if (!categories.length && stored.length && !chosen.size) {
        const card = el('div', '<strong>Saved comparisons</strong>' + stored.map(t => a30(tableURL(t.key) + '#saved47', window.label47(t))).join(''), 'savedLinks47');
        form.before(card);
        const more = el('details', '<summary>Compare a custom selection</summary>', 'manual47');
        card.after(more);
        more.append(form, status, out, find('.m44key'));
      }
      // A reading-only tab switch may restore the exact public result. Keep the
      // original handoff whenever another tab changed a group or picked new rows.
      const resume302 = carry274 && par.has('find74') && par.get('selected') === p.key && !chosen.size && !scoped111?.local && ['field', 'a', 'b'].every(k => carry274[k] && par.get(k) === carry274[k]);
      if (carry274 && !resume302 && categories.includes(carry274.field)) {
        const {
          field: f,
          a,
          b
        } = carry274;
        const unchanged = scoped111?.groups?.field === f && a && b && scoped111.groups.a === a && scoped111.groups.b === b;
        if (!unchanged || !(scoped111.local || chosen.size)) {
          field.value = f;
          if (a && a !== b && [a, b].every(t => Object.hasOwn(data.fields[f], t))) {
            first = a;
            second = b;
            controls();
          } else change();
          return;
        }
      }
      if (scoped111 && (scoped111.local || chosen.size)) {
        const from = scoped111.groups;
        const requested = scoped111.request;
        scoped111.request = false;
        if (from?.field === manual && data.manual !== false) {
          field.value = manual;
          custom = from.custom.map(list => new Set(list));
          controls();
        } else if (from && categories.includes(from.field) && from.a !== from.b && [from.a, from.b].every(s => Object.hasOwn(data.fields[from.field], s))) {
          field.value = from.field;
          first = from.a;
          second = from.b;
          controls();
        } else if (from) {
          change();
          status.textContent = 'Choose the groups for this matrix.';
          return;
        } else {
          change();
        }
        // Only replay a previously visible comparison, never silently choose new arms.
        if (requested && from && !run.disabled) form.requestSubmit();
        return;
      }
      const preset = par.get('field'),
        g1 = par.get('a'),
        g2 = par.get('b');
      const linked = par.has('selected') && !chosen.size;
      if (linked) {
        const same = par.get('selected') === p.key;
        const replayRows = par.get('rows') || '';
        const target = par.get('level');
        const actual = level?.value || (data.array ? data.genes ? 'gene' : 'probe' : '');
        const unique = ['idx', 'selected', 'field', 'a', 'b', 'rows', 'level', 'key', 'matrix'].every(k => par.getAll(k).length <= 1);
        const labels = categories.includes(preset) && g1 !== g2 && [g1, g2].every(x => x !== null && Object.hasOwn(data.fields[preset], x));
        const rowsOK = !replayRows || /^[0-9]+(?:-[0-9]+)?(?:,[0-9]+(?:-[0-9]+)?)*$/.test(replayRows);
        if (!same || !unique || !labels || target && target !== actual || !rowsOK) {
          change();
          status.textContent = 'The linked comparison is unavailable for this matrix. Select groups and compare.';
          return;
        }
        field.value = preset;
        first = g1;
        second = g2;
        if (replayRows) {
          form.elements.rows.value = replayRows;
          sync111();
          form.querySelector('.m44advanced').open = true;
        }
        controls();
        if (!run.disabled) {
          if (preset !== manual && linked75.some(v => v.length) && provided75.get('selected') === p.key) restore75 = linked75;
          if (preset !== manual && par.getAll('find74').length === 1) restore74 = par.get('find74').trim();
          form.requestSubmit();
        }
      } else {
        change();
        if (Object.keys(data.context || {}).length && !current() && !run.disabled && !chosen.size) form.requestSubmit();
      }
    } catch (err) {
      err30(host, err);
    }
  };
})();
