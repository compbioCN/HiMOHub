/* Inference comes from the study service. Only descriptive quartiles are drawn here. */
'use strict';

(() => {
  const esc = s => String(s ?? '').replace(/[&<>"']/g, k => ({
    '&': '&amp;',
    '<': '&lt;',
    '>': '&gt;',
    '"': '&quot;',
    "'": '&#39;'
  })[k]);
  const name = s => String(s).replaceAll('_', ' ');
  const number = v => v === 0 ? '0' : Math.abs(v) < .001 || Math.abs(v) >= 1e5 ? v.toExponential(2) : String(+v.toPrecision(4));
  const isP = p => Number.isFinite(p) && p >= 0 && p <= 1;
  const probability = (p, key = 'P') => !isP(p) ? key + ' unavailable' : key + (p === 0 ? ' < 1e−300' : ' = ' + number(p));
  const fileName = s => String(s).replace(/[^a-zA-Z0-9_.-]+/g, '_').slice(0, 140);
  const button = (text, click) => {
    const b = document.createElement('button');
    b.type = 'button';
    b.textContent = text;
    b.onclick = click;
    return b;
  };
  function download(blob, filename) {
    const url = URL.createObjectURL(blob),
      link = document.createElement('a');
    link.href = url;
    link.download = filename;
    link.click();
    setTimeout(() => URL.revokeObjectURL(url), 5000);
  }
  async function save(svg, filename, format) {
    const node = svg.cloneNode(true),
      {
        width,
        height
      } = node.viewBox.baseVal;
    node.setAttribute('width', width);
    node.setAttribute('height', height);
    const source = new Blob([new XMLSerializer().serializeToString(node)], {
      type: 'image/svg+xml;charset=utf-8'
    });
    if (format === 'svg') return download(source, fileName(filename) + '.svg');
    const image = new Image();
    image.src = await new Promise((resolve, reject) => {
      const reader = new FileReader();
      reader.onload = () => resolve(reader.result);
      reader.onerror = () => reject(reader.error);
      reader.readAsDataURL(source);
    });
    await image.decode();
    const canvas = document.createElement('canvas'),
      scale = Math.min(3, 7200 / Math.max(width, height));
    canvas.width = Math.round(width * scale);
    canvas.height = Math.round(height * scale);
    const ctx = canvas.getContext('2d');
    ctx.fillStyle = '#fff';
    ctx.fillRect(0, 0, canvas.width, canvas.height);
    ctx.drawImage(image, 0, 0, canvas.width, canvas.height);
    const png = await new Promise(resolve => canvas.toBlob(resolve, 'image/png'));
    if (!png) throw Error('PNG conversion failed');
    download(png, fileName(filename) + '.png');
  }
  function saveTests(tests, stats, field, label, filename) {
    const clean = t => String(t ?? '').replace(/[\r\n\t]/g, ' ').replace(/^[+=@-]/, "'$&");
    const rows = [['feature', 'field', 'group_1', 'group_2', 'n1', 'n2', 'unit', 'test', 'P', 'adjustment', 'adjusted_P', 'note']];
    for (const t of tests) rows.push([label, field, t.a, t.b, t.n1, t.n2, t.unit, t.method || stats.method, t.p, tests.length > 1 ? stats.adjustment : '', tests.length > 1 ? t.q : '', stats.note]);
    download(new Blob([rows.map(r => r.map(clean).join('\t')).join('\n') + '\n'], {
      type: 'text/tab-separated-values;charset=utf-8'
    }), fileName(filename) + '_group_tests.tsv');
  }
  const text = (x, y, s, size = 14, style = '') => '<text x="' + x + '" y="' + y + '" font-size="' + size + '" ' + style + '>' + esc(s) + '</text>';
  const line = (x, y, X, Y, c = '#192d43', w = 1) => '<line x1="' + x + '" x2="' + X + '" y1="' + y + '" y2="' + Y + '" stroke="' + c + '" stroke-width="' + w + '"/>';
  const ctx = document.createElement('canvas').getContext('2d');
  function wrap(text, max, size = 14) {
    ctx.font = size + 'px Arial';
    let result = [],
      line = '';
    for (const word of String(text).split(/\s+/)) {
      let s = line ? line + ' ' + word : word;
      if (ctx.measureText(s).width <= max) {
        line = s;
        continue;
      }
      if (line) result.push(line);
      line = '';
      for (const c of word) {
        if (ctx.measureText(line + c).width > max) {
          result.push(line);
          line = '';
        }
        line += c;
      }
    }
    if (line) result.push(line);
    return result;
  }
  function groupColors(samples, field) {
    const labels = [...new Set(samples.map(r => field ? r[field] || 'Unlinked' : 'All samples'))].sort();
    const p = HimoPalette,
      palette = [p.blue, p.red, p.teal, p.purple, p.base[3], p.base[6], ...p.base];
    const colors = new Map(),
      taken = new Set();
    for (const g of labels) {
      const color = g === 'Unlinked' ? '#8B9CA9' : p.get(g) || (/\b(control|controls|healthy)\b/i.test(g) ? p.groups[0] : null);
      if (color && !taken.has(color)) {
        colors.set(g, color);
        taken.add(color);
      }
    }
    let j = 0;
    for (const g of labels) if (!colors.has(g)) {
      const color = palette.find(c => !taken.has(c)) || p.cat(j++);
      colors.set(g, color);
      taken.add(color);
    }
    return colors;
  }
  function render(root, {
    samples,
    values,
    label,
    field,
    units,
    filename,
    stats
  }) {
    root.replaceChildren();
    const unknown = 'Unlinked';
    const groups = new Map();
    for (let i = 0; i < samples.length; i++) {
      if (!Number.isFinite(values[i])) continue;
      const key = field ? String(samples[i][field] || unknown) : 'All samples';
      if (!groups.has(key)) groups.set(key, []);
      groups.get(key).push({
        id: samples[i].id,
        v: values[i]
      });
    }
    if (!groups.size) {
      root.textContent = 'No measured values.';
      return;
    }
    if (groups.size > 11) {
      root.textContent = 'Choose a grouping with at most 11 levels.';
      return;
    }
    const labels = [...groups.keys()].sort((a, b) => (a === unknown) - (b === unknown) || a.localeCompare(b, 'en', {
      numeric: true
    }));
    const n = labels.length;
    const rows = [...groups.values()].flat();
    const tests = (stats?.pairs || []).filter(t => isP(t.p) && groups.has(t.a) && groups.has(t.b) && t.a !== unknown && t.b !== unknown);
    const correction = stats?.adjustment || 'Holm';
    const testName = t => t.method || stats?.method || (t.paired ? 'Paired t test' : 'Welch t test');
    const summary = t => {
      const sizes = labels.indexOf(t.a) < labels.indexOf(t.b) ? [t.n1, t.n2] : [t.n2, t.n1];
      return [testName(t), t.paired ? t.n1 + ' pairs' : sizes.join(' vs ') + (t.unit ? ' ' + t.unit : '')].join(' · ');
    };
    const adjusted = t => tests.length > 1 && isP(t.q);
    const bracketText = t => probability(t.p) + (adjusted(t) ? '  ·  ' + probability(t.q, correction + ' P') : '');
    const idx = t => [labels.indexOf(t.a), labels.indexOf(t.b)].sort((a, b) => a - b);
    // Offer all tests in display order, never cherry-pick the smallest P.
    tests.sort((a, b) => idx(a)[0] - idx(b)[0] || idx(a)[1] - idx(b)[1]);
    const palette = HimoPalette;
    const colors = groupColors(samples, field);
    const figure = document.createElement('div');
    figure.className = 'bk-chart box59';
    figure.style.cssText = 'overflow-x:auto;max-width:100%';
    const controls = document.createElement('div');
    controls.className = 'bk-line';
    const select = document.createElement('select');
    if (tests.length > 1) {
      const label = document.createElement('label');
      label.textContent = 'Show test ';
      if (tests.length <= 3) select.add(new Option('All pairs', 'all'));
      tests.forEach((t, i) => select.add(new Option(name(t.a) + ' vs ' + name(t.b), i)));
      select.add(new Option('Hide tests', 'hide'));
      label.style.maxWidth = '100%';
      label.style.flex = '0 1 auto';
      select.style.maxWidth = 'min(100%,270px)';
      label.append(select);
      controls.append(label);
      select.onchange = draw;
    }
    const status = document.createElement('span');
    status.setAttribute('role', 'status');
    for (const kind of ['png', 'svg']) {
      controls.append(button('Download ' + kind.toUpperCase(), async () => {
        status.textContent = '';
        try {
          await save(figure.querySelector('svg'), filename, kind);
        } catch {
          status.textContent = 'Could not export ' + kind.toUpperCase() + '. Try another format.';
        }
      }));
    }
    if (tests.length) controls.append(button('Tests TSV', () => saveTests(tests, stats, field, label, filename)));
    controls.append(status);
    root.append(figure, controls);
    if (tests.length > 1) {
      const details = document.createElement('details');
      const row = t => [name(t.a), name(t.b), t.n1, t.n2, t.unit || '', testName(t), number(t.p), isP(t.q) ? number(t.q) : '—'];
      details.innerHTML = '<summary style="cursor:pointer">All comparisons (' + tests.length + ')</summary>' + '<div class="bk-scroll"><table><thead><tr><th>Group 1</th><th>Group 2</th><th>n₁</th><th>n₂</th><th>Unit</th><th>Test</th><th>P</th><th>' + esc(correction) + ' P</th></tr></thead><tbody>' + tests.map(t => '<tr>' + row(t).map(v => '<td>' + esc(v) + '</td>').join('') + '</tr>').join('') + '</tbody></table></div>';
      root.append(details);
    }
    const notes = [...new Set([stats?.note, stats?.reason].filter(Boolean))];
    if (groups.has(unknown) && !notes.some(s => /unlinked|unassigned|unlabelled|excluded|missing group/i.test(s))) notes.push('Unlinked measurements are not tested.');
    if (!tests.length && field && !notes.length) notes.push('No eligible group comparison.');
    if (notes.length) {
      const note = document.createElement('div');
      note.className = 'bk-note';
      note.textContent = notes.join(' ');
      root.append(note);
    }
    function draw() {
      const shown = select.value === 'hide' ? [] : select.value === 'all' ? tests : tests.slice(+select.value, +select.value + 1);
      const method = shown.length === 1 ? summary(shown[0]) : shown.length > 1 ? stats?.method || 'Pairwise tests' : '';
      const width = Math.max(430, 85 + n * 108, Math.min(700, figure.clientWidth || 700)),
        left = 85,
        right = width - 20,
        dx = (right - left) / n,
        at = i => left + (i + .5) * dx;
      const title = wrap(label, width - 70, 19),
        subtitle = wrap(method, width - 60, 14);
      const start = title.length * 24 + subtitle.length * 18 + 12,
        top = start + shown.length * 34 + 8,
        bottom = top + 269;
      let svg = '';
      title.forEach((t, i) => svg += text(width / 2, 20 + 24 * i, t, 18, 'font-weight="bold"'));
      subtitle.forEach((t, i) => svg += text(width / 2, 17 + title.length * 24 + i * 18, t, 14));
      // Each pair gets a separate line. Brackets never cover the data.
      shown.forEach((t, k) => {
        const [i, j] = idx(t),
          x = at(i),
          X = at(j),
          y = start + k * 34 + 18;
        const txt = bracketText(t);
        ctx.font = 'bold 14px Arial';
        const pad = ctx.measureText(txt).width / 2 + 6,
          mid = Math.max(pad, Math.min(width - pad, (x + X) / 2));
        svg += '<g data-box-test="true"><title>' + esc(name(t.a) + ' vs ' + name(t.b) + ' · ' + summary(t)) + '</title>' + line(x, y, x, y + 7) + line(x, y, X, y) + line(X, y, X, y + 7) + text(mid, y - 5, txt, 14, 'font-weight="bold"') + '</g>';
      });
      let lo = Infinity,
        hi = -Infinity;
      rows.forEach(r => {
        lo = Math.min(lo, r.v);
        hi = Math.max(hi, r.v);
      });
      const pad = (hi - lo || Math.max(1, Math.abs(hi) * .1)) * .07;
      hi += pad;
      lo -= pad;
      const Y = v => bottom - (bottom - top) * (v - lo) / (hi - lo);
      const step = (hi - lo) / 5,
        power = 10 ** Math.floor(Math.log10(step)),
        tick = power * [1, 2, 2.5, 5, 10].find(k => k * power >= step);
      const first = Math.ceil(lo / tick);
      for (let i = 0; i < 7 && tick * (i + first) <= hi; i++) {
        const v = tick * (i + first),
          y = Y(v);
        svg += line(left, y, right, y, '#E3EAF1') + line(left - 4, y, left, y) + text(left - 8, y + 5, number(v), 13, 'text-anchor="end"');
      }
      svg += window.plotFrame61.svg(left, top, right - left, bottom - top);
      const scale = units === 'GEO series matrix values, original units' ? 'Expression (original units)' : units;
      const axis = wrap(scale, 250, 14);
      axis.forEach((s, i) => svg += text(0, 0, s, 14, 'transform="translate(' + (16 + 15 * i) + ' ' + (top + bottom) / 2 + ') rotate(-90)"'));
      const names = labels.map(g => wrap(name(g), dx - 12, 14));
      const height = bottom + Math.max(...names.map(a => a.length)) * 17 + 38;
      labels.forEach((g, i) => {
        const data = groups.get(g),
          vals = data.map(r => r.v).sort((a, b) => a - b);
        const c = colors.get(g),
          stroke = palette.mix(c, '#112240', .24);
        const q = p => {
          const j = (vals.length - 1) * p,
            k = Math.floor(j);
          return Y(vals[k] + (j - k) * ((vals[k + 1] ?? vals[k]) - vals[k]));
        };
        const x = at(i),
          h = Math.min(43, dx * .28);
        svg += line(x, q(0), x, q(1), stroke, 1.5);
        for (const y of [q(0), q(1)]) svg += line(x - h * .36, y, x + h * .36, y, stroke, 1.5);
        svg += '<rect x="' + (x - h) + '" y="' + q(.75) + '" width="' + 2 * h + '" height="' + (q(.25) - q(.75)) + '" fill="' + c + '" fill-opacity=".09" stroke="' + stroke + '" stroke-width="1.7"/>';
        data.forEach((r, j) => {
          const xj = x + ((j * .61803398875 + .5) % 1 - .5) * h * 1.76;
          svg += '<circle cx="' + xj + '" cy="' + Y(r.v) + '" r="' + (rows.length > 800 ? 2.45 : 4.1) + '" fill="' + c + '" stroke="#fff" stroke-width=".5" fill-opacity=".82"><title>' + esc([r.id, name(g), number(r.v)].join(' · ')) + '</title></circle>';
        });
        svg += line(x - h, q(.5), x + h, q(.5), stroke, 2.6);
        names[i].forEach((s, j) => svg += text(x, bottom + 21 + j * 17, s));
        svg += text(x, height - 9, 'n = ' + data.length, 13);
      });
      const alt = [label, field ? name(field) : '', method, ...shown.map(t => name(t.a) + ' vs ' + name(t.b) + ' ' + bracketText(t))].filter(Boolean).join(' · ');
      figure.innerHTML = '<svg xmlns="http://www.w3.org/2000/svg" viewBox="0 0 ' + width + ' ' + height + '" style="min-width:' + Math.floor((85 + n * 108) * .8) + 'px" font-family="Arial,sans-serif" fill="#10243d" text-anchor="middle" role="img" aria-label="' + esc(alt) + '"><rect x="0" y="0" width="' + width + '" height="' + height + '" fill="#fff"/>' + svg + '</svg>';
    }
    draw();
    let previous = figure.clientWidth;
    new ResizeObserver(() => {
      if (figure.clientWidth === previous) return;
      previous = figure.clientWidth;
      draw();
    }).observe(figure);
  }
  window.Box59 = Object.freeze({
    render,
    probability,
    save,
    groupColors
  });
})();
