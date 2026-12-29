'use strict';

const colors30 = HimoPalette.base,
  color30 = HimoPalette.cat,
  infoColor = HimoPalette.get,
  shade30 = HimoPalette.gradient,
  svg30 = (w, h, z) => '<svg xmlns="http://www.w3.org/2000/svg" width="' + w + '" height="' + h + '" viewBox="0 0 ' + w + ' ' + h + '" font-family="Arial" font-size="13" fill="#112440">' + z + '</svg>',
  tx30 = (x, y, s, anchor = 'start', extra = '') => '<text x="' + x + '" y="' + y + '" text-anchor="' + anchor + '" ' + extra + '>' + e(s) + '</text>',
  line30 = (x, y, x1, y1, c = '#baccdd') => '<line x1="' + x + '" y1="' + y + '" x2="' + x1 + '" y2="' + y1 + '" stroke="' + c + '"/>',
  rect30 = (x, y, w, h, c, t = '', attrs = '') => '<rect x="' + x + '" y="' + y + '" width="' + w + '" height="' + h + '" fill="' + c + '"' + attrs + '><title>' + e(t) + '</title></rect>',
  tip30 = (s, n = 42) => {
    s = clusterLabels65.caption(s);
    return s.length <= n ? s : s.slice(0, n - 1) + '…';
  },
  plot30 = (root, s, name) => {
    root.innerHTML = '<div class="plot30">' + s + '</div>';
    plotExport(root.firstChild, name);
  };
function matrix30(root, rows, type, measure, name = 'expression', limitMax = 0, axes = null) {
  if (!rows.length) {
    root.textContent = 'No measurements.';
    return;
  }
  const y = axes?.y || [...new Set(rows.map(t => t.row))],
    x = axes?.x || [...new Set(rows.map(t => t.col))],
    mx = Math.max(.001, limitMax, ...rows.map(r => r[measure] ?? 0)),
    v = measure === 'pct' ? 100 : mx;
  let l = Math.min(330, Math.max(120, 10 + 7 * Math.max(...y.map(k => k.length)))),
    dy = 26,
    w = Math.min(98, Math.max(34, 660 / x.length)),
    t = Math.min(210, Math.max(88, 15 + 6.4 * Math.max(...x.map(k => k.length)))),
    h = t + y.length * dy + 15,
    s = '';
  s += tx30(4, 16, measure === 'mean' ? 'Mean log expression' : measure === 'pct' ? 'Profiles (%)' : 'Value');
  for (let i = 0; i < 80; i++) s += rect30(4 + i * 1.7, 24, 1.76, 9, shade30(i, 79));
  s += tx30(4, 48, '0') + tx30(141, 48, disp(+v.toPrecision(3)), 'end');
  if (type === 'dot') s += tx30(4, 69, 'Size = detection (%)');
  x.forEach((c, j) => s += tx30(0, 0, tip30(c, 31), 'start', 'transform="translate(' + (l + w * (j + .5)) + ',' + (t - 9) + ') rotate(-49)"'));
  y.forEach((c, j) => {
    s += tx30(l - 10, t + dy * j + 18, tip30(c, 47), 'end');
    if (type === 'dot') s += line30(l, t + dy * (j + .5), l + w * x.length, t + dy * (j + .5), '#edf1f8');
  });
  for (let a of rows) {
    let p = l + w * x.indexOf(a.col),
      q = t + dy * y.indexOf(a.row),
      z = a[measure],
      title = clusterLabels65.caption(a.row) + ' · ' + clusterLabels65.caption(a.col) + ' · ' + (z == null ? 'not measured' : disp(z)) + ' · n = ' + fmt(a.measured);
    if (z == null) {
      s += tx30(p + w * .5, q + 17, '×', 'middle');
      continue;
    }
    if (type === 'dot') s += '<circle cx="' + (p + w * .5) + '" cy="' + (q + dy / 2) + '" r="' + (1.5 + Math.sqrt(Math.max(a.pct, 0) / 100) * 10) + '" fill="' + shade30(z, v) + '" stroke="#7391b2" stroke-width=".4"><title>' + e(title) + '</title></circle>';else s += rect30(p, q, w - 1, dy - 1, shade30(z, v), title);
  }
  if (x.length && y.length) s += window.plotFrame61.svg(l, t, w * x.length - 1, dy * y.length - 1);
  plot30(root, svg30(Math.max(250, l + w * x.length + t * .95), h, s), name);
}
// Use CSS pixels for layout and a high-resolution backing store for the PNG.
function axes42(ctx, w, h) {
  const len = w < 440 ? 50 : 64,
    x = 25,
    y = h - 26;
  ctx.save();
  ctx.strokeStyle = ctx.fillStyle = '#131c2e';
  ctx.lineWidth = 1.5;
  ctx.beginPath();
  ctx.moveTo(x, y - len + 5);
  ctx.lineTo(x, y);
  ctx.lineTo(x + len - 5, y);
  ctx.stroke();
  ctx.beginPath();
  ctx.moveTo(x + len, y);
  ctx.lineTo(x + len - 8, y - 3.7);
  ctx.lineTo(x + len - 8, y + 3.7);
  ctx.closePath();
  ctx.moveTo(x, y - len);
  ctx.lineTo(x - 3.7, y - len + 8);
  ctx.lineTo(x + 3.7, y - len + 8);
  ctx.closePath();
  ctx.fill();
  ctx.textAlign = 'center';
  ctx.textBaseline = 'middle';
  ctx.font = (w < 440 ? 11 : 13) + 'px Arial';
  ctx.fillText('UMAP 1', x + len / 2, y + 15);
  ctx.translate(x - 15, y - len / 2);
  ctx.rotate(-Math.PI / 2);
  ctx.fillText('UMAP 2', 0, 0);
  ctx.restore();
}

// Label an observed point near the densest visible part of each population.
// A mean coordinate can land in the gap between disconnected clusters.
function umapLabels42(ctx, w, h, visible, labels) {
  const small = w < 500,
    font = small ? 11 : 13,
    lh = font + 2,
    bin = Math.max(8, Math.round(h / 34));
  // Broader local mass keeps the label on the main island of a split type.
  const kernel = [];
  for (let j = -5; j <= 5; j++) for (let k = -5; k <= 5; k++) {
    const r2 = j * j + k * k;
    if (r2 <= 25) kernel.push([j + 10000 * k, Math.exp(-r2 / 13)]);
  }
  const groups = [],
    placed = [],
    avoid = [{
      l: 0,
      r: 95,
      b: h,
      t: h - 96
    }];
  ctx.save();
  ctx.font = '600 ' + font + 'px Arial';
  ctx.textAlign = 'center';
  ctx.textBaseline = 'middle';
  for (const [i, pts] of visible) {
    if (!labels[i]) continue;
    const bins = new Map();
    for (const [x, y] of pts) {
      const key = Math.floor(x / bin) + 10000 * Math.floor(y / bin);
      bins.set(key, (bins.get(key) || 0) + 1);
    }
    let peak = -1,
      mode = 0;
    for (const key of bins.keys()) {
      let score = 0;
      for (const [off, weight] of kernel) score += weight * (bins.get(key + off) || 0);
      if (score > peak) {
        peak = score;
        mode = key;
      }
    }
    const x0 = (mode % 10000 + .5) * bin,
      y0 = (Math.floor(mode / 10000) + .5) * bin;
    let nearest = Infinity,
      x,
      y;
    for (const [u, v] of pts) {
      let cost = (u - x0) ** 2 + (v - y0) ** 2;
      if (cost < nearest) {
        nearest = cost;
        x = u;
        y = v;
      }
    }
    groups.push({
      i,
      x,
      y,
      n: pts.length
    });
  }
  groups.sort((a, b) => b.n - a.n || a.i - b.i);
  const verbose = groups.filter(a => String(labels[a.i]).length > 23).length > groups.length * .4;
  const cap = verbose ? Math.min(22, Math.max(6, Math.floor(w * h / 24500))) : Math.min(32, Math.max(10, Math.floor(w * h / 7100)));
  for (const {
    i,
    x,
    y,
    n
  } of groups) {
    if (placed.length >= cap) break;
    const lines = [''],
      threshold = Math.min(w - 34, small ? 116 : 158);
    for (const word of String(labels[i]).split(/\s+/)) {
      const idx = lines.length - 1,
        phrase = lines[idx] ? lines[idx] + ' ' + word : word;
      if (lines[idx] && ctx.measureText(phrase).width > threshold) lines.push(word);else lines[idx] = phrase;
    }
    const width = Math.min(w - 16, Math.max(...lines.map(t => ctx.measureText(t).width)) + 12),
      height = lines.length * lh + 7;
    // Short leaders keep tiny or overlapping groups visible without hiding nearby labels.
    let best = null;
    const options = [[0, 0]];
    for (let r = 7; r <= Math.min(101, .17 * w); r += 14) {
      const a = width / 2 + r,
        b = height / 2 + r;
      options.push([0, -b], [0, b], [a, 0], [-a, 0], [a, -b], [-a, -b], [a, b], [-a, b]);
    }
    for (const [u, v] of options) {
      const cx = Math.max(3 + width / 2, Math.min(w - 3 - width / 2, x + u));
      const cy = Math.max(3 + height / 2, Math.min(h - 3 - height / 2, y + v));
      const l = cx - width / 2,
        t = cy - height / 2,
        r = l + width,
        b = t + height;
      if (avoid.some(a => l < a.r && r > a.l && t < a.b && b > a.t)) continue;
      const ex = Math.min(r - 2, Math.max(l + 2, x)),
        ey = Math.min(b - 2, Math.max(t + 2, y));
      const distance = Math.hypot(x - ex, y - ey);
      if (n < Math.min(90, Math.max(32, (width - 40) * 1.1)) && distance < 5) continue;
      if (placed.some(a => a.x > l && a.x < r && a.y > t && a.y < b)) continue;
      // Do not run a leader across another label.
      if (distance > 5 && placed.some(a => {
        for (let s = .2; s < 1; s += .2) {
          const ax = x + (ex - x) * s,
            ay = y + (ey - y) * s;
          if (ax > a.l && ax < a.r && ay > a.t && ay < a.b) return true;
        }
        return false;
      })) continue;
      let cost = distance + .15 * Math.hypot(cx - x, cy - y);
      for (const a of groups.slice(0, cap)) {
        if (a.i !== i && a.x > l && a.x < r && a.y > t && a.y < b) cost += 24;
      }
      if (!best || cost < best.cost) best = {
        cx,
        cy,
        l,
        t,
        r,
        b,
        x,
        y,
        i,
        lines,
        width,
        ex,
        ey,
        distance,
        cost
      };
      if (cost === 0) break;
    }
    if (best) {
      placed.push(best);
      avoid.push(best);
    }
  }
  ctx.lineCap = 'round';
  ctx.lineJoin = 'round';
  for (const a of placed) {
    if (a.distance < 4) continue;
    ctx.beginPath();
    ctx.moveTo(a.x, a.y);
    ctx.lineTo(a.ex, a.ey);
    ctx.strokeStyle = '#ffffffdd';
    ctx.lineWidth = 2.6;
    ctx.stroke();
    ctx.strokeStyle = '#283440';
    ctx.lineWidth = .9;
    ctx.stroke();
  }
  for (const a of placed) {
    ctx.fillStyle = '#111820';
    ctx.strokeStyle = '#ffffffed';
    ctx.lineWidth = 3.4;
    a.lines.forEach((s, j) => {
      const y = a.cy + lh * (j - (a.lines.length - 1) / 2);
      ctx.strokeText(s, a.cx, y, a.width - 11);
      ctx.fillText(s, a.cx, y, a.width - 11);
    });
  }
  ctx.restore();
  return placed;
}
function umapCanvas42(can, d, colors, controls, note, buttons, show, compact = false) {
  const ctx = can.getContext('2d'),
    n = d.x.length,
    labels = d.labels.map(clusterLabels65.strip);
  const colored77 = buttons.length && d.values.length && d.focus77 && typeof d.focus77 === 'object' && !Array.isArray(d.focus77);
  const xs = colored77 ? d.x.slice() : d.x,
    ys = colored77 ? d.y.slice() : d.y;
  if (colored77) d = {
    ...d,
    group: d.group.slice(),
    values: d.values.slice()
  };
  const bounds = v => {
    let lo = Infinity,
      hi = -Infinity;
    for (const a of v) {
      if (a < lo) lo = a;
      if (a > hi) hi = a;
    }
    return [(hi + lo) / 2, Math.max(.001, hi - lo)];
  };
  let [cx, sx] = bounds(xs),
    [cy, sy] = bounds(ys);
  const ord = d.group.map((k, j) => j);
  const add73 = new Map();
  const header73 = can.closest('.chart30')?.querySelector('.spread>div');
  const original73 = header73?.textContent;
  if (d.focus73 && !d.values.length && buttons.length) {
    d = {
      ...d,
      group: d.group.slice()
    };
    const palette = HimoPalette.forLabels(d.labels);
    for (const [key, rare] of Object.entries(d.focus73)) {
      const index = Number(key);
      if (d.counts[index] !== rare.x.length || rare.x.length !== rare.y.length || d.group.includes(index)) continue;
      const extra = [];
      for (let i = 0; i < rare.x.length; i++) {
        extra.push(xs.length);
        xs.push(rare.x[i]);
        ys.push(rare.y[i]);
        d.group.push(index);
        colors.push(palette[index]);
      }
      add73.set(index, extra);
    }
  }
  if (d.values.length && !d.signed) ord.sort((i, j) => (d.values[i] ?? -1) - (d.values[j] ?? -1));
  let w,
    h,
    scale,
    mx,
    my,
    ci = -1,
    z = 1,
    dx = 0,
    dy = 0,
    last = null,
    frame = 0,
    placed = [];
  // Supplemental points are never part of the original preview, its count, or its order.
  const base77 = [cx, sx, cy, sy];
  const peak77 = colored77 ? d.values.reduce((hi, v) => Math.max(hi, v ?? 0), 0) : 0;
  const geometry77 = new Map();
  function frame77(index) {
    const extra = add73.get(index);
    can.dataset.focus77 = index < 0 ? '' : String(index);
    can.dataset.restored = String(extra?.length || 0);
    can.signal77 = geometry77.get(index);
    [cx, sx, cy, sy] = can.signal77?.bounds || base77;
    if (w) scale = Math.min((w - 80) / sx, (h - 81) / sy);
  }
  if (colored77) {
    can.dataset.restored = '0';
    can.validate77 = rows => {
      const existing = new Set(ord.map(j => d.group[j]));
      for (const [key, points] of Object.entries(d.focus77)) {
        const index = Number(key),
          row = rows[index];
        if (!row || String(index) !== key || index !== row.index || d.labels[index] !== row.label || d.counts[index] !== row.profiles || row.profiles <= 0 || existing.has(index) || !points) continue;
        const {
          x,
          y,
          values
        } = points;
        if ([x, y, values].some(a => !Array.isArray(a) || a.length !== row.profiles) || x.some(v => !Number.isFinite(v)) || y.some(v => !Number.isFinite(v)) || values.some(v => v !== null && (!Number.isFinite(v) || v < 0))) continue;
        const measured = values.filter(v => v !== null),
          nonzero = measured.filter(v => v > 0);
        const mean = measured.length ? measured.reduce((a, b) => a + b, 0) / measured.length : null;
        if (measured.length !== row.measured || row.positive !== null && row.positive !== nonzero.length || (mean === null ? row.mean !== null : !Number.isFinite(row.mean) || Math.abs(mean - row.mean) > .000051 + Math.abs(mean) * .000002)) continue;
        const [ax, aw] = bounds(x),
          [ay, ah] = bounds(y);
        const extend = (a, s, b, t) => {
          const lo = Math.min(a - s / 2, b - t / 2),
            hi = Math.max(a + s / 2, b + t / 2);
          return [(lo + hi) / 2, hi - lo];
        };
        const range = [...extend(base77[0], base77[1], ax, aw), ...extend(base77[2], base77[3], ay, ah)];
        if (!range.every(Number.isFinite)) continue;
        const top = measured.reduce((max, v) => Math.max(max, v), peak77);
        geometry77.set(index, {
          bounds: range,
          top,
          missing: row.profiles - measured.length,
          zero: measured.length - nonzero.length,
          positive: nonzero.length
        });
        const extra = [];
        for (let j = 0; j < values.length; j++) {
          const value = values[j];
          extra.push(xs.length);
          xs.push(x[j]);
          ys.push(y[j]);
          d.group.push(index);
          d.values.push(value);
          colors.push(value === null ? '#bda997' : value === 0 ? '#f4f6fa' : shade30(value / top, 1));
        }
        add73.set(index, extra.sort((a, b) => (d.values[a] ?? -1) - (d.values[b] ?? -1)));
      }
      delete can.validate77;
      if (add73.has(ci)) {
        z = 1;
        dx = dy = 0;
        focus(ci);
      }
    };
  }
  let press69 = null;
  const bins69 = new Map(),
    stride69 = 100000;
  function nearest69(x, y) {
    const ix = Math.floor(x / 14),
      iy = Math.floor(y / 14);
    let id = -1,
      mn = 105;
    for (let a = ix - 1; a <= ix + 1; a++) for (let b = iy - 1; b <= iy + 1; b++) {
      const ids = bins69.get(a * stride69 + b);
      if (!ids) continue;
      for (const j of ids) {
        const dist = (x - X(j)) ** 2 + (y - Y(j)) ** 2;
        if (dist < mn || dist === mn && (j >= n && d.values.length ? j > id : j < id)) {
          id = j;
          mn = dist;
        }
      }
    }
    return id;
  }
  const X = j => mx + dx + z * (xs[j] - cx) * scale,
    Y = j => my + dy - z * (ys[j] - cy) * scale;
  const action = (name, title, caption) => {
    const b = document.createElement('button');
    b.type = 'button';
    b.title = title;
    b.setAttribute('aria-label', title);
    b.textContent = caption;
    b.setAttribute('data-umap-' + name, '');
    controls.append(b);
    return b;
  };
  const toggle = action('labels', 'Group labels', 'Labels');
  const minus = action('out', 'Zoom out', '−'),
    plus = action('in', 'Zoom in', '+');
  const reset = action('reset', 'Reset view', 'Reset view');
  const tally = document.createElement('span');
  controls.append(tally);
  tally.style.cssText = 'font-size:13px;order:10';
  can.style.cssText = 'display:block;width:100%;height:auto;max-height:none;touch-action:none;cursor:crosshair';
  note.style.cssText = 'min-height:21px;line-height:21px;margin:2px 0';
  let first120 = true;
  function draw() {
    if (!w) return;
    first120 = false;
    dx = Math.max(-w * (z - 1) / 2, Math.min(w * (z - 1) / 2, dx));
    dy = Math.max(-h * (z - 1) / 2, Math.min(h * (z - 1) / 2, dy));
    ctx.fillStyle = 'white';
    ctx.fillRect(0, 0, w, h);
    const radius = Math.min(4.6, Math.max(1.45, 239 / Math.sqrt(n))) * Math.sqrt(z) * (w < 460 ? .74 : 1);
    const visible = new Map();
    ctx.globalAlpha = .9;
    ctx.save();
    ctx.beginPath();
    ctx.rect(33, 3, w - 36, h - 36);
    ctx.clip();
    bins69.clear();
    let visible77 = 0;
    function point69(j) {
      const x = X(j),
        y = Y(j);
      if (x < 33 || y < 3 || x > w - 3 || y > h - 33) return;
      const i = d.group[j],
        active = ci < 0 || i === ci;
      ctx.fillStyle = active ? colors[j] : '#e6edf4';
      ctx.beginPath();
      ctx.arc(x, y, j >= n ? Math.max(radius, d.values.length ? 4 : 3.6) : radius, 0, 2 * Math.PI);
      ctx.fill();
      if (active && colored77) visible77++;
      if (j >= n && d.values.length) {
        ctx.strokeStyle = '#163957';
        ctx.lineWidth = 1.2;
        ctx.stroke();
      }
      if (active && labels[i]) {
        const k = Math.floor(x / 14) * stride69 + Math.floor(y / 14);
        if (!bins69.has(k)) bins69.set(k, []);
        bins69.get(k).push(j);
      }
      if (show && active && labels[i]) {
        if (!visible.has(i)) visible.set(i, []);
        visible.get(i).push([x, y]);
      }
    }
    if (ci < 0) {
      for (const j of ord) point69(j);
    } else {
      for (const j of ord) if (d.group[j] !== ci) point69(j);
      for (const j of ord) if (d.group[j] === ci) point69(j);
      if (add73.has(ci)) for (const j of add73.get(ci)) point69(j);
    }
    ctx.restore();
    ctx.globalAlpha = 1;
    axes42(ctx, w, h);
    placed = show ? umapLabels42(ctx, w, h, visible, labels) : [];
    can.dataset.labelCount = placed.length;
    if (colored77 && can.dataset.visible77 !== String(visible77)) {
      can.dataset.visible77 = String(visible77);
      can.dispatchEvent(new Event('visible77'));
    }
    toggle.setAttribute('aria-pressed', String(show));
    toggle.style.background = show ? '#e6f3ff' : 'white';
    toggle.textContent = show ? 'Hide labels' : 'Show labels';
    toggle.title = toggle.textContent;
    minus.disabled = z <= 1;
    plus.disabled = z >= 12;
    tally.textContent = ci >= 0 && !d.group.includes(ci) ? 'Group absent from displayed points' : show && visible.size > placed.length ? placed.length + ' of ' + visible.size + ' visible groups labeled · Zoom in' + (buttons.length ? ' or select a group' : '') : '';
  }
  function resize() {
    if (!can.clientWidth || can.clientWidth === w) return;
    const oldScale = scale;
    w = can.clientWidth;
    h = Math.round(Math.max(314, Math.min(compact ? 405 : 540, w * .68)));
    const pixels = Math.max(2, 1480 / w);
    can.width = Math.round(w * pixels);
    can.height = Math.round(h * pixels);
    ctx.setTransform(can.width / w, 0, 0, can.height / h, 0, 0);
    mx = w / 2 + 14;
    my = h / 2 - 13;
    scale = Math.min((w - 80) / sx, (h - 81) / sy);
    if (oldScale) {
      dx *= scale / oldScale;
      dy *= scale / oldScale;
    }
    // The synchronous focus restoration draws the selected cells in this same turn.
    if (first120) queueMicrotask(() => {
      if (first120 && can.isConnected) draw();
    });else draw();
  }
  function schedule() {
    if (!frame) frame = requestAnimationFrame(() => {
      frame = 0;
      draw();
    });
  }
  function zoom(f, x = mx, y = my) {
    const next = Math.max(1, Math.min(12, z * f));
    dx = (x - mx) * (1 - next / z) + dx * next / z;
    dy = (y - my) * (1 - next / z) + dy * next / z;
    z = next;
    if (z === 1) dx = dy = 0;
    schedule();
  }
  function focus(index) {
    ci = index;
    if (colored77) frame77(ci);
    if (add73.size && !d.values.length) {
      const extra = add73.get(ci)?.length || 0;
      can.dataset.restored = String(extra);
      if (header73) header73.textContent = extra ? fmt(n) + ' preview + ' + fmt(extra) + ' selected · ' + fmt(d.n) + ' total' : original73;
    }
    buttons.forEach((b, j) => {
      b.classList.toggle('on', j === ci);
      b.setAttribute('aria-pressed', String(j === ci));
    });
    note.textContent = ci < 0 ? '' : labels[ci];
    draw();
  }
  buttons.forEach((b, j) => {
    b.setAttribute('aria-pressed', 'false');
    b.onclick = () => {
      z = 1;
      dx = dy = 0;
      focus(j === ci ? -1 : j);
    };
  });
  toggle.onclick = () => {
    show = !show;
    draw();
  };
  reset.onclick = () => {
    z = 1;
    dx = dy = 0;
    focus(-1);
  };
  plus.onclick = () => zoom(1.5);
  minus.onclick = () => zoom(1 / 1.5);
  const pos = ev => {
    const b = can.getBoundingClientRect();
    return [(ev.clientX - b.left) * w / b.width, (ev.clientY - b.top) * h / b.height];
  };
  can.onpointerdown = ev => {
    if (!ev.isPrimary || ev.button !== 0) return;
    last = pos(ev);
    press69 = last;
    can.setPointerCapture(ev.pointerId);
  };
  can.onpointerup = ev => {
    const start = press69;
    press69 = last = null;
    if (!buttons.length || d.values.length && !can.closest("#plot")?.querySelector(".expression76") || !start || !ev.isPrimary) return;
    const [x, y] = pos(ev);
    if (Math.hypot(x - start[0], y - start[1]) >= 4) return;
    const hit = placed.find(a => x >= a.l && x <= a.r && y >= a.t && y <= a.b);
    const j = hit ? hit.i : d.group[nearest69(x, y)];
    if (j != null && buttons[j]) {
      buttons[j].click();
      const k = buttons[j].closest('.mapkey');
      if (k) k.scrollTop += buttons[j].getBoundingClientRect().top - k.getBoundingClientRect().top - 50;
    }
  };
  can.onpointercancel = can.onlostpointercapture = () => {
    press69 = last = null;
  };
  can.onpointerleave = () => {
    note.textContent = ci < 0 ? '' : labels[ci];
  };
  can.onpointermove = ev => {
    const [x, y] = pos(ev);
    if (last) {
      if (press69 && Math.hypot(x - press69[0], y - press69[1]) >= 4) press69 = null;
      if (z > 1) {
        dx += x - last[0];
        dy += y - last[1];
        schedule();
      }
      last = [x, y];
      return;
    }
    const id = nearest69(x, y);
    const hit = placed.find(a => x >= a.l && x <= a.r && y >= a.t && y <= a.b);
    note.textContent = id >= 0 ? (labels[d.group[id]] || '') + (d.values.length ? ' · ' + (d.values[id] == null ? 'Not measured' : disp(d.values[id])) : '') : hit ? labels[hit.i] : ci < 0 ? '' : labels[ci];
  };
  if (!compact) can.onwheel = ev => {
    ev.preventDefault();
    zoom(ev.deltaY > 0 ? .85 : 1.2, ...pos(ev));
  };
  resize();
  new ResizeObserver(resize).observe(can);
}
function map30(root, d, f, small = false, scale = 0) {
  const m = d.values.length,
    label = d.gene ? e(d.gene) : 'Cell annotation';
  const top = scale || d.values.reduce((a, v) => Math.max(a, v ?? 0), .001);
  const swatches = HimoPalette.forLabels(d.labels);
  const colors = d.group.map((k, j) => m ? d.values[j] == null ? '#bda997' : d.values[j] === 0 ? '#f4f6fa' : shade30(d.values[j], top) : swatches[k]);
  const legend = d.labels.map((t, i) => '<button type="button" data-i="' + i + '"><i class="swatch" style="background:' + swatches[i] + '"></i>' + e(clusterLabels65.name(t)) + '<b>' + fmt(d.counts[i]) + '</b></button>').join('');
  root.innerHTML = '<div class="spread"><h3>' + label + '</h3><div>' + fmt(d.shown) + ' displayed · ' + fmt(d.n) + ' total</div></div>' + '<div class="' + (small ? '' : 'mapwrap') + '"><div style="min-width:0"><canvas class="scaled" role="img" aria-label="' + label + ' UMAP"></canvas><div class="note30"></div></div><div class="mapkey" ' + (small ? 'hidden' : '') + '>' + legend + '</div></div>' + (m ? '<div class="row30" style="margin-bottom:12px"><span>0</span><i style="width:140px;height:11px;background:linear-gradient(90deg,#ffffff,#276D9F)"></i><span>' + disp(+top.toPrecision(3)) + ' · ' + fmt(d.measured) + ' measured</span></div>' : '') + '<div class="row30" data-umap-tools></div>';
  const wrap = root.firstElementChild.nextElementSibling,
    controls = root.querySelector('[data-umap-tools]');
  controls.style.marginTop = '10px';
  umapCanvas42(root.querySelector('canvas'), d, colors, controls, root.querySelector('.note30'), small ? [] : all('[data-i]', root), !m, small);
  plotExport(wrap, 'HiMOHub_' + d.id + '_' + (d.gene || 'annotation'));
  controls.append(wrap.nextElementSibling);
}
function violin30(root, d, title) {
  let a = d.rows,
    w = 68,
    t = 30,
    h = 215,
    s = '';
  for (let j = 0; j <= 4; j++) {
    let y = t + h * j / 4;
    s += (j > 0 && j < 4 ? line30(55, y, 60 + w * a.length, y, '#dfebf3') : '') + tx30(45, y + 5, (d.maximum * (1 - j / 4)).toFixed(2), 'end');
  }
  a.forEach((r, i) => {
    let x = 60 + w * (i + .5),
      mx = Math.max(...r.hist, 1),
      b = r.hist.map((n, j) => [w * .45 * Math.sqrt(n / mx), t + h - (j + .5) * h / r.hist.length]);
    let p = [...b.map(([d, y]) => [x - d, y]), ...b.reverse().map(([d, y]) => [x + d, y])];
    if (r.n) s += '<polygon fill="' + color30(i, r.label) + '" opacity=".8" points="' + p.map(v => v.join(',')).join(' ') + '"><title>' + e(clusterLabels65.caption(r.label)) + ' · median ' + disp(r.q50) + ' · n = ' + r.n + '</title></polygon>' + line30(x - 12, t + h - r.q50 / d.maximum * h, x + 12, t + h - r.q50 / d.maximum * h, '#141e30');else s += tx30(x, t + h / 2, 'NA', 'middle');
    s += tx30(0, 0, tip30(r.label, 35), 'end', 'transform="translate(' + (x + 3) + ',261) rotate(-45)"');
  });
  s += window.plotFrame61.svg(55, t, 5 + w * a.length, h);
  plot30(root, svg30(168 + w * a.length, 440, tx30(6, 15, title + ' · log expression') + s), 'HiMOHub_violin_' + d.id);
}
function scatter30(root, pts, xname, yname) {
  if (!pts.length) return;
  const X = Math.max(.001, ...pts.map(p => p.x)),
    Y = Math.max(.001, ...pts.map(p => p.y));
  let s = tx30(41, 15, yname) + tx30(315, 339, xname, 'middle');
  for (let i = 0; i <= 4; i++) {
    let x = 55 + i * 122,
      y = 293 - i * 66;
    s += (i > 0 && i < 4 ? line30(55, y, 543, y, '#e1e9f4') : '') + tx30(47, y + 4, (Y * i / 4).toFixed(2), 'end') + tx30(x, 313, (X * i / 4).toFixed(2), 'middle');
  }
  s += window.plotFrame61.svg(55, 29, 488, 264);
  for (let p of pts) s += '<a href="/study?id=' + p.id + '"><circle cx="' + (55 + 488 * p.x / X) + '" cy="' + (293 - 264 * p.y / Y) + '" r="4.3" fill="#276D9F" fill-opacity=".7"><title>' + e(srow(p.id).project) + ' · ' + disp(p.x) + ', ' + disp(p.y) + '</title></circle></a>';
  plot30(root, svg30(570, 349, s), 'HiMOHub_correlation');
}
function pair30(root, a, names) {
  const h = a.h,
    M = h.length,
    sz = 9,
    x0 = 54,
    y0 = 24,
    max = Math.max(1, ...h.flat());
  let s = tx30(8, 14, names[1]) + tx30(260, 476, names[0], 'middle');
  for (let i = 0; i < M; i++) for (let j = 0; j < M; j++) if (h[i][j]) s += rect30(x0 + i * sz, y0 + (M - j - 1) * sz, sz, sz, shade30(Math.log1p(h[i][j]), Math.log1p(max)), h[i][j] + ' profiles');
  for (let i = 0; i <= M; i += 9) s += tx30(x0 + sz * i, y0 + M * sz + 23, a.x[i].toFixed(2), 'middle') + tx30(x0 - 6, y0 + (M - i) * sz + 3, a.y[i].toFixed(2), 'end');
  s += window.plotFrame61.svg(x0, y0, M * sz, M * sz);
  plot30(root, svg30(496, 490, s), 'HiMOHub_density');
}
function composition30(root, a) {
  const groups = unq(a.map(r => r.stratum)),
    names = unq(a.map(r => r.population));
  let s = '';
  groups.forEach((k, j) => {
    let x = 185;
    s += tx30(176, 34 * j + 22, tip30(k, 23), 'end');
    for (let t of a.filter(t => t.stratum === k)) {
      let w = 6.6 * t.pct;
      s += rect30(x, 34 * j + 6, w, 22, color30(names.indexOf(t.population), t.population), clusterLabels65.caption(t.population) + ' · ' + fmt(t.pct) + '%', w >= 1 ? window.plotFrame61.bar : '');
      x += w;
    }
  });
  if (groups.length) s += window.plotFrame61.svg(185, 1, 660, 34 * groups.length - 2);
  plot30(root, svg30(850, 34 * groups.length + 6, s), 'HiMOHub_composition');
  root.insertAdjacentHTML('beforeend', '<div class="row30">' + names.map((t, j) => '<span><i class="swatch" style="background:' + color30(j, t) + '"></i> ' + e(clusterLabels65.caption(t)) + '</span>').join('') + '</div>');
}
