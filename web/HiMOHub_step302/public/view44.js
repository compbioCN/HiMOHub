'use strict';

const LIB44 = [['bp', 'GO biological process'], ['cc', 'GO cellular component'], ['mf', 'GO molecular function'], ['reactome', 'Reactome'], ['kegg', 'KEGG MEDICUS'], ['hallmark', 'Hallmark'], ['tf', 'ChEA human TF targets']];
function volcano44(out, rows, unit, file, descriptive, summary, allCounts, context, lookup) {
  const ok = rows.filter(r => Number.isFinite(r.effect) && (descriptive ? Number.isFinite(r.a) && Number.isFinite(r.b) : Number.isFinite(r.p) && r.p >= 0 && r.p <= 1));
  if (!ok.length) {
    out.textContent = 'No plottable features.';
    return;
  }
  if (descriptive) return draw44(out, ok, unit, file, true);
  const hasQ = ok.some(r => Number.isFinite(r.q) && r.q >= 0 && r.q <= 1);
  const controls = el('div'),
    panel = el('div');
  out.replaceChildren(controls, panel);
  let revision = 0;
  window.significance63(controls, rule => {
    const version = ++revision;
    let raw = 0,
      adjusted = 0;
    for (const row of ok) {
      if (row.p < rule.cutoff) raw++;
      if (Number.isFinite(row.q) && row.q >= 0 && row.q < rule.cutoff) adjusted++;
    }
    const report = (p, q) => fmt(rule.metric === 'p' ? p : q) + ' at ' + rule.rule + (hasQ ? ' · ' + fmt(rule.metric === 'p' ? q : p) + ' at ' + (rule.metric === 'p' ? 'BH q' : 'Raw P') + ' < ' + rule.cutoff : '');
    controls.querySelector('input').dataset.applied = String(rule.cutoff);
    out.dispatchEvent(new Event('rule72'));
    summary.textContent = (allCounts ? 'Plotted only · ' : '') + report(raw, adjusted);
    if (allCounts) allCounts(rule.cutoff).then(tally => {
      if (!tally || version !== revision || !summary.isConnected) return;
      const higher = tally[rule.metric + '_up'],
        lower = tally[rule.metric + '_down'];
      const directions = allCounts.sampled && [higher, lower].every(n => Number.isInteger(n) && n >= 0) && higher + lower <= tally[rule.metric];
      summary.textContent = report(tally.p, tally.q) + (directions ? ' · ' + rule.label + ': ' + fmt(higher) + ' higher in group 1 · ' + fmt(lower) + ' higher in group 2' : '');
    });
    function repaint() {
      const plot = el('div');
      panel.replaceChildren(plot);
      const batch220 = !lookup && ok.length >= 8192 && typeof context === 'string' && context.startsWith('upload/') && out.closest('#wk47 #diff47');
      if (!batch220) {
        draw44(plot, ok, unit, file, false, rule, lookup);
        return;
      }
      const pending = el('div');
      pending.textContent = 'Drawing ' + fmt(ok.length) + ' points…';
      pending.setAttribute('role', 'status');
      pending.style.aspectRatio = '600 / 479';
      plot.append(pending);
      setTimeout(() => {
        if (plot.isConnected) draw44(plot, ok, unit, file, false, rule, lookup, true);
      }, 0);
    }
    if (lookup) lookup.repaint = repaint;else if (typeof context === 'string' && context.startsWith('study/')) out.repaint225 = repaint;
    repaint();
  }, {
    hasQ,
    context
  });
}
function draw44(out, ok, unit, file, descriptive, rule, lookup, batch220 = false) {
  const focus225 = !lookup && out.closest('.volcano44')?.focused225;
  const hits = lookup?.matches || (focus225 ? [focus225] : []);
  const extra = lookup && hits.length ? hits.filter(r => !lookup.preview.has(r.row)) : [];
  const pointers = [];
  const title = descriptive ? 'Mean–difference plot' : 'Volcano plot';
  const c = el('canvas'),
    W = 600,
    H = 479,
    L = 76,
    T = 66,
    B = 419,
    R = 576;
  if (lookup || focus225) {
    c.dataset.matches = String(hits.length);
    c.dataset.added = String(extra.length);
  }
  c.width = W * 2;
  c.height = H * 2;
  c.style.width = '100%';
  c.setAttribute('aria-label', title);
  c.setAttribute('role', 'img');
  const g = c.getContext('2d');
  g.scale(2, 2);
  g.fillStyle = 'white';
  g.fillRect(0, 0, W, H);
  const text = (u, v, t, align = 'center', color = '#0b2140', bold = false, size = 15, limit = 530) => {
    g.fillStyle = color;
    g.font = (bold ? 'bold ' : '') + size + 'px Arial';
    g.textAlign = align;
    g.fillText(t, u, v, limit);
  };
  function line(x, y, X, Y, color = '#e3ebf1') {
    g.beginPath();
    g.moveTo(x, y);
    g.lineTo(X, Y);
    g.strokeStyle = color;
    g.stroke();
  }
  // Each point is the same gene as in the table. Only eligible donor tests have P values.
  const xv = descriptive ? r => (r.a + r.b) / 2 : r => r.effect;
  const yv = descriptive ? r => r.effect : r => -Math.log10(Math.max(1e-300, r.p));
  let maxX = .0001,
    minX = 0,
    maxY = .0001,
    minY = 0;
  for (const r of extra.length ? ok.concat(extra) : ok) {
    minX = Math.min(minX, xv(r));
    maxX = Math.max(maxX, xv(r));
    minY = Math.min(minY, yv(r));
    maxY = Math.max(maxY, yv(r));
  }
  if (descriptive) {
    minX *= 1.1;
    maxX *= 1.07;
    maxY = 1.2 * Math.max(maxY, -minY);
    minY = -maxY;
  } else {
    maxX = 1.09 * Math.max(maxX, -minX);
    minX = -maxX;
    maxY = Math.max(1, maxY * 1.16);
  }
  const px = x => L + (R - L) * (x - minX) / (maxX - minX),
    py = y => B - (B - T) * (y - minY) / (maxY - minY);
  const tick = x => +x.toPrecision(3);
  for (let i = 0; i <= 4; i++) {
    const u = minX + (maxX - minX) * i / 4,
      v = minY + (maxY - minY) * i / 4;
    if (i > 0 && i < 4) {
      line(px(u), T, px(u), B);
      line(L, py(v), R, py(v));
    }
    text(px(u), B + 22, tick(u));
    text(L - 9, py(v) + 4, tick(v), 'right', '#0b2140', false, 14, 42);
  }
  g.setLineDash([5, 4]);
  if (descriptive) line(L, py(0), R, py(0), '#10335b');else {
    line(px(0), T, px(0), B, '#70849a');
    const cutoff = -Math.log10(rule.cutoff);
    if (rule.metric === 'p' && cutoff > 0 && cutoff < maxY) line(L, py(cutoff), R, py(cutoff), '#526b87');
  }
  g.setLineDash([]);
  text((R + L) / 2, H - 7, descriptive ? 'Average of group means' : unit, 'center', '#101e35', false, 16, 478);
  g.save();
  g.translate(18, (B + T) / 2);
  g.rotate(-Math.PI / 2);
  text(0, 0, descriptive ? unit + ' (1 − 2)' : '−log₁₀(P)', 'center', '#101e35', false, 16, 340);
  g.restore();
  const cols = ['#d85740', '#236ba2', '#97acc1'];
  const category = r => (descriptive || rule.passes(r.p, r.q)) && r.effect !== 0 ? r.effect > 0 ? 0 : 1 : 2;
  text(12, 21, lookup ? 'Volcano plot · preview' : title, 'left', '#101e35', true, 19, lookup ? 222 : 530);
  const counts = [0, 0, 0],
    points = [],
    highlighted = [];
  for (let i = ok.length - 1; i >= 0; i--) {
    const r = ok[i],
      x = px(xv(r)),
      y = py(yv(r)),
      k = category(r);
    counts[k]++;
    const target = k === 2 || descriptive ? points : highlighted;
    target.push({
      x,
      y,
      r,
      k
    });
  }
  const labels = descriptive ? ['Higher in group 1', 'Higher in group 2'] : ['Higher in group 1', 'Higher in group 2', 'Other'].map((s, i) => s + ' (' + fmt(counts[i]) + ')');
  if (!descriptive) {
    const key = rule.rule + ' · ' + fmt(counts[0] + counts[1]) + ' of ' + fmt(ok.length) + ' highlighted';
    text(R, 21, key, 'right', '#101e35', false, 16, lookup ? 330 : 410);
    c.setAttribute('aria-description', key + ' · ' + labels.join(' · '));
  }
  labels.forEach((t, i) => {
    const x = [36, 238, 440][i];
    g.fillStyle = cols[i];
    g.fillRect(x, 38, 11, 11);
    text(x + 16, 49, t, 'left', '#0b2140', false, 15, 181);
  });
  // Draw the selected points last even when the table is sorted independently.
  function dot220({
    x,
    y,
    k
  }) {
    g.globalAlpha = k === 2 ? .48 : descriptive ? .60 : .8;
    g.fillStyle = cols[k];
    g.beginPath();
    g.arc(x, y, 2.2, 0, 2 * Math.PI);
    g.fill();
  }
  if (!batch220) {
    for (const group of [points, highlighted]) for (const point of group) dot220(point);
    finish220();
  } else {
    // Paint into the detached canvas in the original order. Changing the
    // comparison or threshold detaches this plot and cancels the next block.
    let i = 0;
    function block() {
      if (!out.isConnected) return;
      const end = Math.min(i + 6144, ok.length);
      for (; i < end; i++) dot220(i < points.length ? points[i] : highlighted[i - points.length]);
      if (i < ok.length) setTimeout(block, 0);else finish220();
    }
    setTimeout(block, 0);
  }
  function finish220() {
    g.globalAlpha = 1;
    window.plotFrame61.canvas(g, L, T, R - L, B - T);
    const boxes = [];
    const markerName = r => String(lookup?.level === 'probe' && r.feature ? r.feature : r.gene || r.feature || '');
    for (const r of hits) {
      const x = px(xv(r)),
        y = py(yv(r)),
        k = category(r);
      pointers.push({
        x,
        y,
        r,
        k
      });
      g.save();
      g.beginPath();
      g.arc(x, y, 6, 0, Math.PI * 2);
      g.fillStyle = '#fff';
      g.fill();
      g.strokeStyle = '#0c2345';
      g.lineWidth = 2;
      g.stroke();
      g.beginPath();
      g.arc(x, y, 3.4, 0, Math.PI * 2);
      g.fillStyle = cols[k];
      g.fill();
      g.restore();
    }
    if (hits.length) {
      const matchText = fmt(hits.length) + (hits.length === 1 ? ' match' : ' matches') + ' circled';
      c.setAttribute('aria-description', c.getAttribute('aria-description') + ' · ' + matchText + ' · ' + hits.map(markerName).join(', '));
      g.save();
      g.font = 'bold 14px Arial';
      const width = g.measureText(matchText).width + 15;
      g.fillStyle = '#fff';
      g.fillRect(L + 1, T + 1, width, 21);
      text(L + 7, T + 16, matchText, 'left', '#0c2345', true, 14);
      boxes.push([L, L + width, T + 16]);
      g.restore();
    }
    if (hits.length) {
      let placed = 0;
      const labels = [];
      for (const {
        x,
        y,
        r
      } of pointers) {
        const label = tip30(markerName(r), 22);
        if (!label || placed >= 8) continue;
        g.font = 'bold 14px Arial';
        const w = g.measureText(label).width + 10;
        const free = (u, v) => u > L + 2 && u + w < R - 1 && v >= T + 16 && v + 5 < B && !boxes.some(a => a[0] < u + w + 3 && a[1] + 3 > u && Math.abs(a[2] - v) < 20) && !pointers.some(a => a.x + 10 > u && a.x - 10 < u + w && a.y + 10 > v - 12 && a.y - 10 < v + 5);
        const sides = x < (L + R) / 2 ? [1, -1] : [-1, 1];
        let pos;
        for (const dy of [0, -22, 22, -44, 44, -66, 66, -88, 88]) {
          for (const dir of sides) {
            const u = x + (dir > 0 ? 20 : -20 - w),
              v = y + 4 + dy;
            if (free(u, v)) {
              pos = [u, v, dir];
              break;
            }
          }
          if (pos) break;
        }
        if (!pos) continue;
        const [u, v, dir] = pos;
        boxes.push([u, u + w, v]);
        labels.push({
          label,
          u,
          v,
          w
        });
        g.save();
        g.lineWidth = 1.1;
        line(x + dir * 7, y, u + (dir === 1 ? 0 : w), v - 4, '#173855');
        g.restore();
        placed++;
      }
      c.dataset.labels = String(placed);
      for (const {
        label,
        u,
        v,
        w
      } of labels) {
        g.save();
        g.font = 'bold 14px Arial';
        g.lineWidth = 3.5;
        g.strokeStyle = '#fff';
        g.textAlign = 'center';
        g.strokeText(label, u + w / 2, v);
        text(u + w / 2, v, label, 'center', '#101e35', true, 14);
        g.restore();
      }
    } else for (const {
      x,
      y,
      r,
      k
    } of hits.length ? pointers : (descriptive ? points : highlighted).reverse()) {
      if (boxes.length >= (hits.length ? 9 : 8)) break;
      if (k === 2 && !hits.length || descriptive && Math.abs(r.effect) < maxY * .18) continue;
      const label = tip30(markerName(r), hits.length ? 24 : 17);
      if (!label) continue;
      g.font = 'bold 14px Arial';
      const w = g.measureText(label).width + 12,
        u = Math.min(R - w, Math.max(L + 2, x - w / 2)),
        v = y + (descriptive && r.effect < 0 ? 17 : -7);
      if (v < T + 12 || v > B - 1 || boxes.some(a => a[0] < u + w && a[1] > u && Math.abs(a[2] - v) < 18)) continue;
      g.lineWidth = 3;
      g.strokeStyle = '#ffffff';
      g.textAlign = 'center';
      g.strokeText(label, u + w / 2, v);
      text(u + w / 2, v, label, 'center', '#101e35', true, 14);
      boxes.push([u, u + w, v]);
    }
    out.replaceChildren(c);
    const status = el('div', '', 'point44');
    status.style.minHeight = '1.6em';
    status.style.overflowWrap = 'anywhere';
    out.append(status);
    function nearest(ev) {
      const box = c.getBoundingClientRect(),
        x = (ev.clientX - box.left) * W / box.width,
        y = (ev.clientY - box.top) * H / box.height;
      for (const p of pointers) if ((p.x - x) ** 2 + (p.y - y) ** 2 < 64) return p.r;
      let best = 81,
        t;
      for (const group of [highlighted, points]) for (const p of group) {
        const d = (p.x - x) ** 2 + (p.y - y) ** 2;
        if (d < best) {
          best = d;
          t = p.r;
        }
      }
      return t;
    }
    c.onpointermove = ev => {
      const t = nearest(ev);
      c.style.cursor = t ? 'pointer' : 'default';
      status.textContent = t ? [lookup ? [...new Set([t.gene, t.feature].filter(Boolean))].join(' · ') : t.gene || t.feature, unit + ' ' + disp(t.effect), ...(descriptive ? [disp(t.a) + ' vs ' + disp(t.b)] : ['P ' + disp(t.p), 'BH q ' + disp(t.q)])].join('   ·   ') : '';
    };
    c.onpointerleave = () => {
      status.textContent = '';
    };
    c.onclick = ev => {
      const r = nearest(ev),
        filter = out.closest('.twocol44')?.querySelector('.table44 input[type=search]');
      if (lookup) {
        lookup.choose(r);
        return;
      }
      if (filter?.choose225) {
        filter.choose225(r?.gene);
        return;
      }
      if (filter) {
        const txt = String(r?.gene || r?.feature || '');
        filter.value = filter.value === txt ? '' : txt;
        filter.dispatchEvent(new Event('input'));
      }
    };
    plotExport(out, file + (descriptive ? '_mean_difference' : '_volcano_' + rule.suffix));
  }
}
function term44(s) {
  return s.replace(/^(GOBP|GOCC|GOMF|KEGG_MEDICUS|HALLMARK|REACTOME)_/, '').replaceAll('_', ' ');
}
function dots44(root, rows, file) {
  const top = rows.slice(0, 10),
    highest = Math.max(...top.map(t => t.fold)) * 1.08;
  const W = 640,
    L = 358,
    R = 619,
    dy = 35,
    H = dy * top.length + 94;
  let x = t => L + (R - L) * t / highest,
    max = Math.max(...top.map(t => t.hits)),
    radius = v => 2 + 7 * Math.sqrt(v / max);
  let s = tx30(3, 15, 'Gene set', 'start', 'font-weight="bold"') + tx30(L, 15, 'Overlapping genes', 'start', 'font-weight="bold"');
  const dot = (u, v, r, c, h) => '<circle cx="' + u + '" cy="' + v + '" r="' + r + '" fill="' + c + '"><title>' + e(h) + '</title></circle>';
  [1, max].forEach((v, i) => s += dot(505 + i * 58, 11, radius(v), '#6773af', v) + tx30(517 + i * 58, 15, v));
  for (let j = 0; j < 5; j++) s += (j > 0 && j < 4 ? line30(x(highest * j / 4), 30, x(highest * j / 4), H - 62) : '') + tx30(x(highest * j / 4), H - 44, +(highest * j / 4).toPrecision(2), 'middle');
  top.forEach((d, i) => {
    const y = 47 + dy * i,
      label = term44(d.term),
      name = /^[A-Z0-9 ]+$/.test(label) ? label.charAt(0) + label.slice(1).toLowerCase() : label;
    let pos = name.lastIndexOf(' ', 45);
    if (pos < 10) pos = 43;
    s += '<g><title>' + e(label) + '</title>' + tx30(L - 12, y + (name.length > 46 ? -3 : 4), name.length > 46 ? name.slice(0, pos) : name, 'end') + (name.length > 46 ? tx30(L - 12, y + 11, tip30(name.slice(pos).trim(), 44), 'end') : '') + '</g>';
    s += line30(L, y, R, y, '#e3ebf1') + dot(x(d.fold), y, radius(d.hits), d.q < .05 ? '#d85740' : '#286b9f', label + ' · BH q ' + disp(d.q) + ' · ' + d.hits + ' genes');
  });
  s += window.plotFrame61.svg(L, 30, R - L, H - 62 - 30);
  s += tx30((L + R) / 2, H - 14, 'Fold enrichment', 'middle') + dot(14, H - 19, 6, '#d85740', '') + tx30(26, H - 14, 'BH q < 0.05') + dot(142, H - 19, 6, '#286b9f', '') + tx30(155, H - 14, 'BH q ≥ 0.05');
  plot30(root, svg30(W, H, s), file);
}
function enrich44(box, data, file) {
  const heading = box.querySelector('.method44'),
    output = box.querySelector('.answer44');
  heading.textContent = fmt(data.background) + ' background genes · Input genes at BH q < 0.05 · ' + fmt(data.up_n) + ' higher in group 1 · ' + fmt(data.down_n) + ' higher in group 2 · Hypergeometric test, BH by direction';
  output.replaceChildren();
  if (!data.up_n && !data.down_n) {
    output.textContent = 'No eligible genes at BH q < 0.05. Changing plot colors does not change the enrichment input.';
    return;
  }
  for (let dir of ['up', 'down']) {
    const rows = data[dir];
    output.append(el('h3', (dir === 'up' ? 'Higher in group 1' : 'Higher in group 2') + ' · ' + fmt(rows.filter(z => z.q < .05).length) + ' enriched sets at BH q < 0.05'));
    if (!rows.length) {
      output.append(el('p', 'No overlap with eligible gene sets.'));
      continue;
    }
    const section = el('div', '<div></div><div></div>', 'twocol44 terms44');
    output.append(section);
    const fn = file + '_' + data.library + '_' + dir;
    pages30(section.firstChild, rows, {
      term: 'Term',
      hits: 'Genes',
      ratio: 'Ratio',
      fold: 'Fold',
      p: 'P',
      q: 'BH q',
      genes: 'Overlap'
    }, {
      term: r => '<span title="' + e(r.term) + '">' + (r.url ? '<a target="_blank" rel="noopener" href="' + e(r.url) + '">' + e(term44(r.term)) + '</a>' : e(term44(r.term))) + '</span>',
      p: r => pval(r.p),
      q: r => pval(r.q),
      genes: r => '<details><summary>List</summary>' + e(r.genes) + '</details>'
    }, fn, 6);
    dots44(section.lastChild, rows, fn);
  }
}
function renderComparison44(root, {
  rows = [],
  unit = 'log₂ FC',
  title = '',
  file = 'HiMOHub',
  ora,
  libraryLoader,
  query = '',
  descriptive = false,
  plotRows,
  level,
  summary,
  allCounts,
  context,
  lookup,
  markers302
} = {}) {
  root.innerHTML = (title ? '<h3>' + e(title) + '</h3>' : '') + '<div class="twocol44"><div class="table44"></div><div><div class="volcano44"></div></div></div>';
  if (!rows.length) {
    root.textContent = 'No testable features in the selected groups.';
    return;
  }
  const cols = {
    gene: 'Gene',
    feature: 'Feature',
    effect: unit,
    p: 'P',
    q: 'BH q',
    a: 'Mean 1',
    b: 'Mean 2',
    lo: '95% CI low',
    hi: '95% CI high',
    na: descriptive ? 'Profiles 1' : 'n₁',
    nb: descriptive ? 'Profiles 2' : 'n₂',
    pct1: 'Detected 1 (%)',
    pct2: 'Detected 2 (%)',
    mean: 'Average',
    t: 't'
  };
  if (descriptive && rows.every(r => r.na === rows[0].na && r.nb === rows[0].nb)) {
    delete cols.na;
    delete cols.nb;
  }
  if (level === 'gene') {
    delete cols.feature;
    if (rows.some(r => r.gene !== r.feature)) cols.feature = 'Source IDs';
  } else if (level === 'probe') cols.feature = 'Source ID';
  const show = Object.fromEntries(Object.entries(cols).filter(([k]) => rows.some(r => r[k] != null && r[k] !== '')));
  const format44 = {
    gene: r => e(r.gene || '—'),
    feature: r => '<span title="' + e(r.feature) + '">' + e(tip30(String(r.feature || ''), 26)) + '</span>',
    p: r => pval(r.p),
    q: r => pval(r.q),
    effect: r => '<b style="color:' + (r.effect < 0 ? '#236ba2' : '#ba4231') + '">' + e(disp(r.effect)) + '</b>'
  };
  const table = root.querySelector('.table44');
  if (lookup) {
    lookup.preview = new Set(rows.map(r => r.row));
    table74(table, rows, show, format44, file, lookup);
  } else pages30(table, rows, show, format44, file, 9);
  if (query) {
    const f = root.querySelector('input[type=search]');
    f.value = query;
    f.dispatchEvent(new Event('input'));
  }
  if (!descriptive && !summary) {
    summary = el('span');
    root.querySelector('.twocol44').before(summary);
  }
  if (summary) summary.setAttribute('aria-live', 'polite');
  volcano44(root.querySelector('.volcano44'), plotRows || rows, unit, file, descriptive, summary, allCounts, context, lookup || markers302);
  if (lookup?.initial) lookup.restore(lookup.initial);
  if (ora) {
    const div = el('section', '<div class="bar30"><h2>Functional enrichment</h2>' + sel('library', 'Gene set library', opts(LIB44)) + '</div><p class="method44"></p><div class="answer44"></div>', 'ora44');
    root.append(div);
    const l = div.querySelector('select');
    l.value = ora.library;
    if (!libraryLoader) l.disabled = true;
    l.onchange = async () => {
      l.disabled = true;
      l.dataset.loading = '1';
      div.querySelector('.answer44').textContent = 'Testing gene sets…';
      try {
        const data = await libraryLoader(l.value);
        enrich44(div, data, file);
        delete l.dataset.loading;
        l.dispatchEvent(new CustomEvent('result72', {
          detail: data
        }));
      } catch (err) {
        err30(div.querySelector('.answer44'), err);
      } finally {
        l.disabled = false;
      }
    };
    enrich44(div, ora, file);
  }
}
window.renderComparison44 = renderComparison44;

// Here "row" is the one-based source index, not a position in the sorted preview.
function table74(root, preview, cols, render, file, lookup) {
  root.classList.add('lookup74');
  root.innerHTML = '<form class="search74" role="search"><input type="search" autocomplete="off" spellcheck="false" enterkeyhint="search" placeholder="Exact gene, feature ID or #row">' + '<button class="primary" type="submit">Find</button><button class="clear74" type="button">Clear</button></form>' + '<div class="nav74"><span role="status" class="status74" aria-live="polite"></span><div class="pages74"></div><button type="button" class="export74">Preview TSV</button></div>' + '<div class="results74"></div>';
  const [form, nav, grid] = root.children,
    [input,, clear] = form.children,
    [note, pages, save] = nav.children;
  input.setAttribute('aria-label', 'Search all ' + fmt(lookup.total) + ' tests by exact gene, feature ID or #row');
  const pageSize = 25,
    previewSize = 9;
  let pending,
    controller,
    ticket = 0,
    offset = 0,
    size = previewSize,
    total = preview.length;
  let results = preview,
    order = '',
    direction = 1,
    query = '';
  const abort = () => {
    ++ticket;
    clearTimeout(pending);
    controller?.abort();
    controller = null;
  };
  lookup.dispose = abort;
  function highlight(rows) {
    const key = rows.length && /^(?:[A-Za-z0-9][A-Za-z0-9_.-]{0,38}|#[1-9][0-9]{0,7})$/.test(query) ? query : '';
    root.dispatchEvent(new CustomEvent('lookup74', {
      bubbles: true,
      detail: key
    }));
    if (lookup.matches.length || rows.length) {
      lookup.matches = rows;
      lookup.repaint?.();
    }
  }
  function message(text, busy = false) {
    root.setAttribute('aria-busy', String(busy));
    note.textContent = text;
    pages.replaceChildren();
    grid.replaceChildren();
    save.hidden = true;
  }
  function draw() {
    const remote = !!query,
      partial = remote && total > results.length;
    const last = partial ? ' · ' + fmt(offset + 1) + '–' + fmt(offset + results.length) : '';
    const label = remote ? fmt(total) + (total === 1 ? ' match' : ' matches') + ' in ' + fmt(lookup.total) + last : fmt(total) + ' preview rows';
    message(label);
    save.hidden = false;
    save.textContent = partial ? 'Page TSV' : remote ? 'Matches TSV' : 'Preview TSV';
    save.onclick = () => saveRows(file + (partial ? '_matches_' + (offset + 1) + '-' + (offset + results.length) : remote ? '_matches' : '_preview'), results);
    pages.innerHTML = pager30(total, Math.floor(offset / size), size);
    for (const b of pages.querySelectorAll('[data-page]')) {
      const n = Number(b.dataset.page);
      b.setAttribute('aria-label', 'Page ' + (n + 1));
      if (b.classList.contains('cur')) b.setAttribute('aria-current', 'page');
      b.onclick = () => {
        if (n * size === offset) return;
        if (remote) request(query, n * size, true);else {
          offset = n * size;
          draw();
          pages.querySelector('.cur')?.focus({
            preventScroll: true
          });
        }
      };
    }
    const shown = remote ? results : results.slice(offset, offset + size);
    const labels = remote ? {
      row: 'Row',
      ...cols
    } : cols;
    grid.innerHTML = table30(labels, shown, {
      ...render,
      row: r => '#' + r.row
    }, !partial);
    // Keep all source columns accessible, including the row number, interval and group sizes.
    if (remote) {
      const headers = Object.keys(labels);
      const t = grid.querySelector('table');
      if (t) {
        t.classList.add('exact74');
        t.tHead.rows[0].append(el('th', 'Correlation'));
        for (const [index, tr] of Array.from(t.tBodies[0].rows).entries()) {
          const cell = tr.insertCell();
          cell.className = 'tools75';
          const r = shown[index];
          for (const axis of ['X', 'Y']) {
            const pick = el('button', 'Use as ' + axis, 'use' + axis + '75');
            pick.type = 'button';
            pick.title = 'Set ' + axis + ' to row #' + r.row + ' in Correlation by group';
            pick.dataset.axis = axis;
            pick.dataset.row = r.row;
            pick.onclick = () => lookup.use75?.(axis, r);
            cell.append(pick);
          }
          const jump = el('button', 'View pair', 'jump75');
          jump.type = 'button';
          jump.onclick = () => lookup.jump75?.();
          cell.append(jump);
        }
        lookup.refresh75 = () => {
          for (const button of t.querySelectorAll('.tools75 button[data-row]')) {
            button.setAttribute('aria-pressed', String(lookup.selected75?.(button.dataset.axis) === Number(button.dataset.row)));
          }
        };
        lookup.refresh75();
        for (const row of t.tBodies[0].rows) {
          for (const [ix, cell] of Array.from(row.cells).entries()) {
            const key = headers[ix];
            if (!key) continue;
            cell.dataset.col = key;
            cell.dataset.title = {
              lo: 'CI low',
              hi: 'CI high',
              effect: 'Δ',
              feature: 'ID'
            }[key] || labels[key];
            if (key === 'effect') cell.title = labels[key];
          }
        }
      }
    }
    if (remote) grid.querySelector('.scroll30').tabIndex = 0;
    for (const b of grid.querySelectorAll('[data-key]')) {
      const key = b.dataset.key;
      if (key === order) b.closest('th').setAttribute('aria-sort', direction === 1 ? 'ascending' : 'descending');
      b.onclick = () => {
        direction = key === order ? -direction : 1;
        order = key;
        offset = 0;
        results = results.slice().sort((a, b) => direction * (typeof a[key] === 'number' ? a[key] - b[key] : String(a[key] ?? '').localeCompare(String(b[key] ?? ''))));
        draw();
        grid.querySelector('[data-key="' + key + '"]')?.focus({
          preventScroll: true
        });
      };
    }
  }
  async function request(q, start = 0, moveFocus = false) {
    abort();
    const id = ticket,
      active = () => id === ticket && root.isConnected && input.value.trim() === q;
    if (!active()) return;
    highlight([]);
    message('Searching ' + fmt(lookup.total) + ' tests…', true);
    controller = new AbortController();
    try {
      const data = await lookup.search(q, start, pageSize, controller.signal);
      if (!active()) return;
      if (data.expired || data.unavailable) {
        message(data.expired ? 'Search expired. Run Compare again.' : 'Full search unavailable. Use Full comparison TSV.');
        return;
      }
      if (!Array.isArray(data.rows) || !Number.isSafeInteger(data.total) || data.total < 0 || data.total > lookup.total || data.offset !== start || data.limit !== pageSize || data.rows.length !== Math.min(pageSize, data.total - start) || data.rows.some(r => !Number.isSafeInteger(r.row) || r.row < 1 || !Number.isFinite(r.effect) || !Number.isFinite(r.p) || r.p < 0 || r.p > 1) || new Set(data.rows.map(r => r.row)).size !== data.rows.length) throw Error('Incomplete result');
      lookup.address(q);
      if (!data.total) {
        message('No exact matches in ' + fmt(lookup.total) + ' tests.');
        return;
      }
      query = q;
      results = data.rows;
      total = data.total;
      size = pageSize;
      offset = start;
      order = '';
      draw();
      highlight(results);
      if (moveFocus) pages.querySelector('.cur')?.focus({
        preventScroll: true
      });
    } catch (err) {
      if (active() && err.name !== 'AbortError') message('Search failed. Try again or use Full comparison TSV.');
    }
  }
  function change(immediate = false) {
    abort();
    lookup.address('');
    const q = input.value.trim();
    if (!q) {
      query = '';
      offset = 0;
      size = previewSize;
      order = '';
      total = preview.length;
      results = preview;
      draw();
      highlight([]);
      return;
    }
    highlight([]);
    if (Array.from(q).length > 110 || /[\u0000-\u001f\u007f-\u009f]/.test(q)) {
      message('Enter one identifier up to 110 characters.');
      return;
    }
    if (q.startsWith('#') && (!/^#[0-9]{1,10}$/.test(q) || +q.slice(1) < 1 || +q.slice(1) > 2147483647)) {
      message('Use a row number starting at #1.');
      return;
    }
    if (immediate) return request(q);
    message('Searching ' + fmt(lookup.total) + ' tests…', true);
    pending = setTimeout(() => request(q), 250);
  }
  lookup.restore = q => {
    input.value = q;
    change(true);
  };
  lookup.choose = row => {
    const text = String(!row ? '' : lookup.level === 'probe' && row.feature ? row.feature : row.gene || row.feature || '#' + row.row);
    input.value = input.value.trim() === text ? '' : text.length > 110 ? '#' + row.row : text;
    change(true);
  };
  form.onsubmit = ev => {
    ev.preventDefault();
    change(true);
  };
  input.oninput = ev => {
    if (!ev.isComposing) change();
  };
  input.oncompositionend = () => change();
  input.onkeydown = ev => {
    if (ev.key === 'Escape') {
      ev.preventDefault();
      clear.click();
    }
  };
  clear.onclick = () => {
    input.value = '';
    change();
    input.focus({
      preventScroll: true
    });
  };
  draw();
}
