/* HiMOHub bulk expression and within-study correlations. No third-party dependencies. */
(() => {
  'use strict';

  const path = '/api/sc30',
    download = path + '/download',
    c = {
      case: '#E05F48',
      reference: '#276D9F',
      change: '#60A897'
    },
    esc = x => String(x ?? '').replace(/[&<>"']/g, t => ({
      '&': '&amp;',
      '<': '&lt;',
      '>': '&gt;',
      '"': '&quot;',
      "'": '&#39;'
    })[t]),
    url = (p, args) => p + '?' + new URLSearchParams(args),
    num = x => x == null ? '—' : +x === 0 ? '0' : Math.abs(x) < 0.001 ? x.toExponential(2) : String(+x.toPrecision(4)),
    prob = x => x === 0 ? '&lt;1e−300' : num(x),
    get = async args => {
      let r = await fetch(url(path, args));
      if (!r.ok) throw Error((await r.text()).slice(0, 200));
      return r.json();
    },
    table = (labels, rows) => '<table><thead><tr>' + labels.map(t => '<th>' + esc(t) + '</th>').join('') + '</tr></thead><tbody>' + rows.map(arr => '<tr>' + arr.map(v => '<td>' + v + '</td>').join('') + '</tr>').join('') + '</tbody></table>',
    dot = k => '<span class="hb-dot" style="background:' + c[k] + '"></span>',
    tag = (t, x, y, pos = 'middle', extra = '') => '<text x="' + x + '" y="' + y + '" text-anchor="' + pos + '" ' + extra + '>' + esc(t) + '</text>',
    line = (x, y, a, b, color = '#21354a', width = 1) => '<line x1="' + x + '" y1="' + y + '" x2="' + a + '" y2="' + b + '" stroke="' + color + '" stroke-width="' + width + '"/>',
    point = (x, y, k, t, r) => '<circle cx="' + x + '" cy="' + y + '" r="' + r + '" fill="' + c[k] + '" fill-opacity=".72" stroke="#fff" stroke-width=".45"><title>' + esc(t) + '</title></circle>';
  function scale(values, x0, x1) {
    let lo = Math.min(...values),
      hi = Math.max(...values);
    let range = hi - lo || Math.max(.1, Math.abs(hi) * .15);
    lo -= range * .073;
    hi += range * .073;
    if (lo < 0 && Math.min(...values) === 0) lo = 0;
    const s = x => x0 + (x - lo) / (hi - lo) * (x1 - x0);
    const step = (hi - lo) / 5,
      exp = 10 ** Math.floor(Math.log10(step));
    const tickSpacing = exp * [1, 2, 2.5, 5, 10].find(d => d * exp >= step);
    s.ticks = [];
    for (let a = Math.ceil(lo / tickSpacing); a <= Math.floor(hi / tickSpacing); a++) s.ticks.push(a * tickSpacing);
    return s;
  }
  function chart(d, mode) {
    const m = d.meta,
      keys = ['reference', 'case'],
      scatter = mode === 'scatter' || mode === 'change',
      g = mode === 'y' ? 1 : 0,
      gene = d.genes[g],
      val = g ? 'y' : 'x',
      isChange = mode === 'change',
      x0 = 85,
      x1 = 496,
      y0 = 304,
      a = d.effects[gene],
      testable = !scatter && Number.isFinite(a?.p),
      y1 = testable ? 74 : 24,
      rows = isChange ? d.rows.slice(m.n_reference).map((r, i) => ({
        x: r.x - d.rows[i].x,
        y: r.y - d.rows[i].y,
        unit: 'Pair ' + (i + 1),
        arm: 'change'
      })) : d.rows,
      ykey = scatter ? 'y' : val,
      ys = scale(rows.map(r => r[ykey]).concat(isChange ? [0] : []), y0, y1),
      size = rows.length > 100 ? 3.1 : 4.8;
    let svg = '<svg xmlns="http://www.w3.org/2000/svg" viewBox="0 0 530 366" role="img" aria-label="' + esc(scatter ? 'Gene correlation' : 'Expression of ' + gene) + '" font-family="Arial, sans-serif" font-size="14" fill="#102644"><rect width="530" height="366" fill="white"/>';
    for (let t of ys.ticks) svg += line(x0 - 5, ys(t), x1, ys(t), '#d8e2eb') + tag(num(t), x0 - 9, ys(t) + 5, 'end');
    svg += window.plotFrame61.svg(x0, y1, x1 - x0, y0 - y1);
    const xlabel = (isChange ? 'Δ ' : '') + d.genes[0],
      ylabel = scatter ? (isChange ? 'Δ ' : '') + d.genes[1] : gene;
    svg += tag(ylabel, 0, 0, 'middle', 'font-size="16" font-weight="bold" transform="translate(18 165) rotate(-90)"');
    if (scatter) {
      const xs = scale(rows.map(r => r.x).concat(isChange ? [0] : []), x0, x1);
      for (const t of xs.ticks) svg += line(xs(t), y0, xs(t), y0 + 5) + tag(num(t), xs(t), y0 + 22);
      svg += tag(xlabel, (x0 + x1) / 2, 351, 'middle', 'font-size="16" font-weight="bold"');
      if (isChange && xs(0) > x0) svg += line(xs(0), y0, xs(0), y1, '#9aadc0');
      if (isChange && ys(0) < y0) svg += line(x0, ys(0), x1, ys(0), '#9aadc0');
      rows.forEach(r => {
        svg += point(xs(r.x), ys(r.y), r.arm, r.unit + ' · ' + num(r.x) + ', ' + num(r.y), size);
      });
    } else {
      const center = j => x0 + (x1 - x0) * (.25 + .5 * j);
      if (testable) {
        const p = Box59.probability(a.p) + (Number.isFinite(a.q) ? '  ·  ' + Box59.probability(a.q, 'BH q') : '');
        svg += tag(m.method.replace(' · none', '').replaceAll('+', ', '), (x0 + x1) / 2, 19) + tag(p, (x0 + x1) / 2, 42, 'middle', 'font-weight="bold"') + line(center(0), 51, center(1), 51) + line(center(0), 51, center(0), 59) + line(center(1), 51, center(1), 59);
      }
      if (m.paired) rows.slice(m.n_reference).forEach((r, i) => {
        svg += line(center(0), ys(rows[i][val]), center(1), ys(r[val]), '#adc1d0');
      });
      keys.forEach((k, j) => {
        const x = center(j),
          b = d.box[gene][k],
          q1 = ys(b.lower),
          q3 = ys(b.upper),
          color = c[k];
        svg += line(x, ys(b.low), x, ys(b.high), color, 1.5);
        for (const y of [ys(b.low), ys(b.high)]) svg += line(x - 13, y, x + 13, y, color, 1.6);
        svg += '<rect x="' + (x - 45) + '" y="' + q3 + '" width="90" height="' + (q1 - q3) + '" fill="white" stroke="' + color + '" stroke-width="1.8"/>';
        svg += tag(k === 'reference' ? 'Reference' : 'Case', x, 328) + tag('n = ' + b.n, x, 349);
        rows.filter(r => r.arm === k).forEach((r, i) => {
          let jit = m.paired ? 0 : ((i * .61803398875 + .5) % 1 - .5) * 74;
          svg += point(x + jit, ys(r[val]), k, r.unit + ' · ' + num(r[val]), size);
        });
        svg += line(x - 45, ys(b.median), x + 45, ys(b.median), color, 2.5);
      });
    }
    return svg + '</svg>';
  }
  function summary(d, mode) {
    const m = d.meta,
      keys = ['reference', 'case'],
      g = d.genes[mode === 'y' ? 1 : 0],
      a = d.effects[g];
    let out = '';
    if (mode === 'scatter' || mode === 'change') {
      const ks = mode === 'change' ? ['change'] : ['reference', 'case', ...(!m.paired ? ['combined'] : [])];
      out = '<b>Spearman correlation</b>' + table(['Group', 'n', 'ρ', 'P'], ks.map(k => {
        let v = d.corr[k];
        return [{
          case: 'Case',
          reference: 'Reference',
          combined: 'Combined',
          change: 'Paired change'
        }[k], v.n, num(v.rho), prob(v.p)];
      }));
      out += '<p>' + ks.map(k => ({
        case: 'Case',
        reference: 'Reference',
        combined: 'Combined',
        change: 'Difference'
      })[k] + ' · ' + esc(d.corr[k].method)).join('<br>') + '</p>';
      if (mode === 'change') out += '<p>Each point is the case value minus the matched reference value for the same pair.</p>';else if (!m.paired) out += '<p>The combined correlation includes differences between groups.</p>';
      out += '<p>Two-sided P values for the selected pair, unadjusted for multiple testing.</p>';
    } else {
      out = '<b>' + esc(g) + ' expression</b>' + table(['Group', 'Median', 'Q1', 'Q3'], keys.map(k => {
        const b = d.box[g][k];
        return [k === 'case' ? 'Case' : 'Reference', num(b.median), num(b.lower), num(b.upper)];
      }));
      out += '<p>Boxes show quartiles and the median. Whiskers extend to the most extreme observations within 1.5 IQR.</p>';
      if (a) out += '<b>Case minus reference</b>' + table(['Effect', '95% CI', 'P', 'FDR'], [[num(a.effect), num(a.lo) + ' to ' + num(a.hi), prob(a.p), prob(a.q)]]) + '<p>' + esc(m.method.replace(' · none', '').replace(' · ', ' adjusted for ').replaceAll('+', ', ')) + ' · BH adjustment across tested genes in this comparison.</p>';else out += '<p>This gene has no fitted contrast in the released table.</p>';
    }
    return out;
  }
  let n = 0;
  window.bulk30 = async (root, key, gene = '') => {
    if (!root || !key) return;
    const id = 'hb30-' + ++n,
      panel = document.createElement('section');
    panel.className = 'hb30';
    if (!/^b(?:\d+|[A-Za-z_0-9]+)$/.test(key)) {
      root.replaceChildren();
      return;
    }
    root.replaceChildren(panel);
    let [gene1 = '', gene2 = ''] = String(gene || '').trim().split(/[,;\s]+/);
    const links = url(download, {
      view: 'bulk_matrix',
      key
    });
    panel.innerHTML = '<div class="hb-head"><h3>Expression by analysis unit</h3><a class="b30" href="' + esc(links) + '">Full matrix · TSV.gz</a></div><form>' + [gene1, gene2].map((v, i) => '<label>' + (i ? 'Second gene (optional)' : 'Gene') + '<input type="search" list="' + id + '-' + i + '" maxlength="70" autocomplete="off" placeholder="' + (i ? 'e.g. LYZ' : 'Gene symbol') + '" value="' + esc(v) + '"><datalist id="' + id + '-' + i + '"></datalist></label>').join('') + '<button class="primary">Plot</button><button type="button" class="hb-clear">Reset</button></form><div class="hb-out" aria-live="polite"></div>';
    const form = panel.querySelector('form'),
      out = panel.querySelector('.hb-out'),
      inputs = Array.from(form.querySelectorAll('input'));
    inputs.forEach(input => {
      let timer;
      input.oninput = () => {
        clearTimeout(timer);
        const query = input.value.trim();
        timer = setTimeout(async () => {
          try {
            const r = await get({
              view: 'bulk_genes',
              key,
              q: query
            });
            if (input.value.trim() === query) input.nextElementSibling.innerHTML = r.genes.map(x => '<option value="' + esc(x) + '"></option>').join('');
          } catch {}
        }, 140);
      };
    });
    let version = 0;
    async function run() {
      let stamp = ++version;
      let gene = inputs.map(x => x.value.trim()).filter(Boolean).join(',');
      out.textContent = 'Loading expression…';
      let d;
      try {
        d = await get({
          view: 'bulk',
          key,
          gene
        });
      } catch (err) {
        if (version === stamp) out.innerHTML = '<p class="hb-error">' + esc(err.message) + '</p>';
        return;
      }
      if (version !== stamp) return;
      const m = d.meta;
      inputs.forEach((x, i) => {
        x.value = d.genes[i] || '';
      });
      const chartModes = d.genes.length > 1 ? {
        scatter: 'Correlation',
        ...(m.paired ? {
          change: 'Paired change'
        } : {}),
        x: d.genes[0],
        y: d.genes[1]
      } : {
        x: d.genes[0]
      };
      const data = url(download, {
        view: 'bulk',
        key,
        gene: d.genes.join(',')
      });
      function draw(mode) {
        const svg = chart(d, mode);
        out.innerHTML = '<div class="hb-key"><span>' + dot('reference') + 'Reference · ' + esc(m.reference) + '</span><span>' + dot('case') + 'Case · ' + esc(m.case) + '</span></div><div>' + esc(m.scale) + ' · ' + esc(m.platform) + ' · ' + esc(m.unit.replaceAll('_', ' ')) + (m.paired ? ' · paired' : '') + '</div>' + (d.genes.length > 1 ? '<div class="hb-toggle">' + Object.entries(chartModes).map(([k, t]) => '<button type="button" aria-pressed="' + (mode === k) + '" data-plot="' + k + '">' + esc(t) + '</button>').join('') + '</div>' : '') + '<div class="hb-grid"><div>' + svg + '</div><div class="hb-inner">' + summary(d, mode) + '<div class="hb-links"><a class="b30" href="' + esc(data) + '">Expression · TSV</a><button type="button" class="hb-png">Download PNG</button><button type="button" class="hb-svg">Download SVG</button></div></div></div>';
        out.querySelectorAll('[data-plot]').forEach(el => {
          el.onclick = () => draw(el.dataset.plot);
        });
        for (const ext of ['png', 'svg']) out.querySelector('.hb-' + ext).onclick = async ev => {
          const legend = mode === 'change' ? [['change', 'Case minus paired reference']] : [['reference', m.reference], ['case', m.case]];
          let foot = legend.map(([k, t], j) => '<circle cx="85" cy="' + (377 + 22 * j) + '" fill="' + c[k] + '" r="5"/>' + tag(t, 99, 382 + 22 * j, 'start')).join('');
          foot += tag(m.project + ' · ' + m.scale, 80, 428, 'start');
          const exported = svg.replace('viewBox="0 0 530 366"', 'viewBox="0 0 530 442" width="530" height="442"').replace('height="366"', 'height="442"').replace('</svg>', foot + '</svg>');
          const image = new DOMParser().parseFromString(exported, 'image/svg+xml').documentElement;
          const target = ev.currentTarget;
          try {
            await Box59.save(image, 'HiMOHub_' + key + '_' + mode + '_' + d.genes.join('_'), ext);
          } catch {
            target.textContent = 'Retry ' + ext.toUpperCase();
          }
        };
      }
      draw(d.genes.length > 1 ? 'scatter' : 'x');
    }
    form.onsubmit = ev => {
      ev.preventDefault();
      run();
    };
    panel.querySelector('.hb-clear').onclick = () => {
      inputs.forEach(x => x.value = '');
      run();
    };
    await run();
  };
})();
