'use strict';

// Both the classic and current viewers use the same stored model results.
window.saved63 = (() => {
  const colors = ['#236ba2', '#d85740', '#97acc1'];
  const names = ['Lower', 'Higher', 'Other'];
  const category = (rule, x, p, q) => rule.passes(p, q) && x !== 0 ? x < 0 ? 0 : 1 : 2;
  const negLog = p => -Math.log10(Math.max(1e-300, p));
  const number = v => Number.isFinite(v) ? String(+v.toPrecision(4)) : '—';
  const safeKey = key => String(key).replace(/[^A-Za-z0-9_.-]+/g, '_');
  const tooltip = (name, x, p, q) => name + ' · Effect ' + number(x) + ' · P ' + number(p) + ' · BH q ' + number(q);
  function save(url, name) {
    const a = document.createElement('a');
    a.download = 'HiMOHub_' + safeKey(name);
    a.href = url;
    a.click();
    setTimeout(() => URL.revokeObjectURL(url), 2500);
  }
  function assay(plot, meta, z, points, total, stats, field, search) {
    const controls = el('div'),
      graph = el('div');
    const title = el('div', '<h3 class="a14grow">Volcano plot</h3><button type="button">SVG</button>', 'a14bar');
    const summary = el('span');
    const numbers = meta.querySelector('.a14counts');
    numbers.firstChild.after(summary);
    if (field) numbers.firstChild.innerHTML = '<b>' + fmt(total) + '</b>Matching rows';
    const preview = points.length < total;
    const bottom = el('p', preview ? fmt(points.length) + ' of ' + fmt(total) + ' rows shown. Counts include all matching rows.' : '');
    plot.replaceChildren(title, controls, graph, bottom);
    const X = Math.max(1e-7, ...points.map(r => Math.abs(r[0]))),
      Y = Math.max(1, ...points.map(r => r[1])) * 1.09;
    const L = 76,
      R = 638,
      T = 67,
      B = 365;
    const px = x => (L + R) / 2 + (R - L) * x / (2.12 * X),
      py = y => B - (B - T) * y / Y;
    const line = (x1, y1, x2, y2, col = '#e2e9f0', dash = '') => '<line x1="' + x1 + '" y1="' + y1 + '" x2="' + x2 + '" y2="' + y2 + '" stroke="' + col + '" stroke-dasharray="' + dash + '"/>';
    const text = (x, y, s, anchor = 'middle') => '<text x="' + x + '" y="' + y + '" text-anchor="' + anchor + '">' + e(s) + '</text>';
    const tick = v => +v.toPrecision(3);
    const cache = new Map([[stats.cutoff, stats]]);
    let sequence = 0;
    async function count(rule) {
      // The preview is sampled. Never use a preview count as a full-table result.
      const current = ++sequence;
      summary.textContent = '';
      try {
        if (!cache.has(rule.cutoff)) {
          const u = new URLSearchParams({
            view: 'volcano-counts',
            key: z.key,
            q: field,
            cutoff: rule.cutoff
          });
          const result = await get('/api/omics14?' + u);
          if (current !== sequence) return;
          cache.set(rule.cutoff, result);
        }
        const n = cache.get(rule.cutoff)[rule.metric];
        summary.innerHTML = '<b>' + fmt(n) + '</b>' + e(rule.rule);
      } catch (err) {
        if (current === sequence) summary.textContent = 'Count unavailable';
      }
    }
    window.significance63(controls, rule => {
      count(rule);
      const ordered = [[], [], []];
      points.forEach(r => ordered[category(rule, r[0], r[4], r[5])].push(r));
      const legend = rule.rule + ' · ' + fmt(ordered[0].length + ordered[1].length) + ' of ' + fmt(points.length) + (preview ? ' plotted rows highlighted' : ' rows highlighted');
      let svg = '<svg viewBox="0 0 666 426" xmlns="http://www.w3.org/2000/svg" font-family="Arial,sans-serif" font-size="15" fill="#101e35" role="img" aria-label="' + e('Volcano plot · ' + legend) + '"><rect width="666" height="426" fill="white"/>';
      svg += text(333, 18, legend);
      for (let k = 0; k < 3; k++) {
        const x = 97 + k * 184;
        svg += '<rect x="' + x + '" y="35" width="11" height="11" fill="' + colors[k] + '"/>' + text(x + 16, 46, names[k] + ' (' + fmt(ordered[k].length) + ')', 'start');
      }
      for (let i = 0; i < 5; i++) {
        const u = X * (i - 2) / 2,
          v = Y * i / 4;
        if (i > 0 && i < 4) svg += line(L, py(v), R, py(v));
        svg += text(L - 9, py(v) + 5, tick(v), 'end') + line(px(u), B, px(u), B + 5, '#191b38') + text(px(u), B + 23, tick(u));
      }
      svg += line(px(0), T, px(0), B, '#97a6b8', '5 4');
      // Both modes use the raw P axis. An adjusted cutoff is not a raw P line.
      const cutoff = negLog(rule.cutoff);
      if (rule.metric === 'p' && cutoff > 0 && cutoff < Y) svg += line(L, py(cutoff), R, py(cutoff), '#526b87', '5 4');
      svg += text((L + R) / 2, B + 53, 'Effect') + '<text text-anchor="middle" transform="translate(19,216) rotate(-90)">−log₁₀(P)</text>';
      for (const k of [2, 0, 1]) {
        for (const [x, y, name,, p, q] of ordered[k]) {
          svg += '<circle cx="' + px(x).toFixed(3) + '" cy="' + py(y).toFixed(3) + '" r="' + (points.length < 80 ? 5 : k === 2 ? 2.6 : 3.3) + '" fill="' + colors[k] + '" opacity="' + (k === 2 ? .5 : .82) + '" data-feature="' + e(name) + '"><title>' + e(tooltip(name, x, p, q)) + '</title></circle>';
        }
      }
      svg += window.plotFrame61.svg(L, T, R - L, B - T);
      const labels = [];
      for (const [x, y, s] of ordered[0].concat(ordered[1]).sort((a, b) => b[1] - a[1])) {
        if (labels.length >= 4) break;
        if (!s || s.length > 17) continue;
        const u = px(x),
          v = py(y) + (py(y) < T + 22 ? 22 : -9);
        if (v > B - 63 || labels.some(([a, b]) => Math.abs(a - u) < 175 && Math.abs(b - v) < 23)) continue;
        svg += '<g stroke="#fff" stroke-width="3" paint-order="stroke">' + text(u, v, s, u < L + 86 ? 'start' : u > R - 86 ? 'end' : 'middle') + '</g>';
        labels.push([u, v]);
      }
      svg += '</svg>';
      graph.innerHTML = svg;
      graph.onclick = ev => {
        if (ev.target.dataset.feature) search(ev.target.dataset.feature.slice(0, 80));
      };
      title.querySelector('button').onclick = () => save(URL.createObjectURL(new Blob([svg], {
        type: 'image/svg+xml'
      })), z.key + '_volcano_' + rule.suffix + '.svg');
    }, {
      context: 'result/' + z.key
    });
  }
  async function donor(parent, id, model, search) {
    const d = await api15('volcano', {
      id,
      model,
      stats: 1
    });
    if (!parent.isConnected || search.value.trim() || parent.dataset.model !== model) return;
    const rows = d.data.filter(r => Number.isFinite(r[1]) && Number.isFinite(r[2]) && r[2] >= 0 && r[2] <= 1);
    if (!rows.length) return;
    const area = el('div', '<div class="v15"><h3>Volcano plot</h3><div class="options63"></div><canvas width="1120" height="820" aria-label="Volcano plot" role="img"></canvas><div class="hoverVol"></div><button type="button">Download PNG</button></div><div class="right15"></div>', 'both15');
    while (parent.firstChild) area.lastChild.append(parent.firstChild);
    parent.append(area);
    const canvas = area.querySelector('canvas'),
      g = canvas.getContext('2d'),
      tip = area.querySelector('.hoverVol');
    const X = Math.ceil(Math.max(1, ...rows.map(r => Math.abs(r[1])))),
      Y = Math.max(1, ...rows.map(r => negLog(r[2]))) * 1.1;
    const L = 63,
      R = 535,
      T = 63,
      B = 352;
    const x = v => (L + R) / 2 + (R - L) * v / (2.1 * X),
      y = v => B - (B - T) * v / Y;
    const points = rows.map(r => ({
      r,
      u: x(r[1]),
      v: y(negLog(r[2]))
    }));
    function text(u, v, s, align = 'center', width = 450) {
      g.fillStyle = '#102342';
      g.textAlign = align;
      g.fillText(s, u, v, width);
    }
    function line(u, v, a, b, c) {
      g.strokeStyle = c;
      g.beginPath();
      g.moveTo(u, v);
      g.lineTo(a, b);
      g.stroke();
    }
    function locate(ev) {
      const rect = canvas.getBoundingClientRect(),
        u = (ev.clientX - rect.left) * 560 / rect.width,
        v = (ev.clientY - rect.top) * 410 / rect.height;
      let result,
        best = 75;
      for (const p of points) {
        const dist = (p.u - u) ** 2 + (p.v - v) ** 2;
        if (dist < best) {
          best = dist;
          result = p.r;
        }
      }
      return result;
    }
    const reset = () => tip.textContent = 'Select a point to look up the gene.';
    canvas.onmouseleave = reset;
    canvas.onmousemove = ev => {
      const r = locate(ev);
      if (r) tip.textContent = tooltip(...r);else reset();
    };
    canvas.onclick = ev => {
      const r = locate(ev);
      if (r) {
        search.value = r[0];
        search.oninput();
      }
    };
    window.significance63(area.querySelector('.options63'), rule => {
      reset();
      const ordered = [[], [], []];
      points.forEach(p => ordered[category(rule, p.r[1], p.r[2], p.r[3])].push(p));
      const legend = rule.rule + ' · ' + fmt(ordered[0].length + ordered[1].length) + ' of ' + fmt(points.length) + ' genes highlighted';
      canvas.setAttribute('aria-description', legend);
      g.save();
      g.scale(2, 2);
      g.fillStyle = '#fff';
      g.fillRect(0, 0, 560, 410);
      g.font = '15px Arial';
      text(280, 18, legend);
      for (let k = 0; k < 3; k++) {
        const u = 63 + k * 164;
        g.fillStyle = colors[k];
        g.fillRect(u, 34, 11, 11);
        text(u + 16, 45, names[k] + ' (' + fmt(ordered[k].length) + ')', 'left', 136);
      }
      for (let i = 0; i < 5; i++) {
        const u = X * (i - 2) / 2,
          v = Y * i / 4;
        if (i > 0 && i < 4) line(L, y(v), R, y(v), '#dce5ec');
        text(x(u), B + 22, u);
        text(L - 7, y(v) + 5, +v.toPrecision(3), 'right', 34);
      }
      g.setLineDash([5, 4]);
      line(x(0), T, x(0), B, '#97a6b8');
      const cutoff = negLog(rule.cutoff);
      if (rule.metric === 'p' && cutoff > 0 && cutoff < Y) line(L, y(cutoff), R, y(cutoff), '#526b87');
      g.setLineDash([]);
      text((L + R) / 2, B + 47, 'log₂ fold change');
      g.save();
      g.translate(16, (B + T) / 2);
      g.rotate(-Math.PI / 2);
      text(0, 0, '−log₁₀(P)');
      g.restore();
      for (const k of [2, 0, 1]) {
        g.globalAlpha = k === 2 ? .5 : .8;
        g.fillStyle = colors[k];
        for (const p of ordered[k]) {
          g.beginPath();
          g.arc(p.u, p.v, 2.1, 0, Math.PI * 2);
          g.fill();
        }
      }
      g.globalAlpha = 1;
      window.plotFrame61.canvas(g, L, T, R - L, B - T);
      g.font = 'bold 13px Arial';
      g.lineWidth = 3;
      g.strokeStyle = 'white';
      g.textAlign = 'center';
      const labels = [];
      for (const p of ordered[0].concat(ordered[1]).sort((a, b) => a.v - b.v).slice(0, 48)) {
        const u = Math.max(L + 40, Math.min(R - 40, p.u)),
          v = p.v - 8;
        if (v > B - 80 || labels.some(([a, b]) => Math.abs(a - u) < 81 && Math.abs(b - v) < 17)) continue;
        g.strokeText(p.r[0], u, v, 79);
        text(u, v, p.r[0], 'center', 79);
        labels.push([u, v]);
        if (labels.length >= 6) break;
      }
      g.restore();
      area.querySelector('button').onclick = () => canvas.toBlob(blob => {
        if (blob) save(URL.createObjectURL(blob), model + '_volcano_' + rule.suffix + '.png');
      });
    }, {
      context: 'donor/' + id + '/' + model,
      hasQ: rows.some(r => Number.isFinite(r[3]) && r[3] >= 0 && r[3] <= 1)
    });
  }
  return {
    assay,
    donor
  };
})();
