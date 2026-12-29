(() => {
  'use strict';

  const views = {
    activity: 'TF activity',
    chip: 'ChIP reference',
    sets: 'Pathways',
    signals: 'Ligand–receptor pathways'
  };
  const res = {
    lineage: 'Cell type',
    subtype: 'Cell subtype',
    local: 'Project cell type'
  };
  const esc = t => String(t ?? '').replace(/[&<>"']/g, c => ({
    '&': '&amp;',
    '<': '&lt;',
    '>': '&gt;',
    '"': '&quot;',
    "'": '&#39;'
  })[c]);
  const int = x => x == null ? '—' : x.toLocaleString('en-US');
  const num = x => x == null ? '—' : (+x).toFixed(3);
  const pv = x => x == null ? '—' : x <= 1e-300 ? '≤1e−300' : x < .001 ? x.toExponential(2) : x.toPrecision(3);
  const title = t => String(t || '').replace(/^(REACTOME_|WP_|BIOCARTA_)/, '').replaceAll('_', ' ');
  const short = (t, w = 31) => t.length > w ? t.slice(0, w - 1) + '…' : t;
  const sign = v => v > 0 ? '#E05F48' : '#276D9F';
  const col = (z, m = 2.4) => {
    if (z == null) return '#e2e8ef';
    const r = Math.min(1, Math.abs(z) / (m || 1)),
      end = z < 0 ? [39, 109, 159] : [224, 95, 72];
    return 'rgb(' + end.map((x, k) => Math.round(251 + (x - 251) * r)).join(',') + ')';
  };
  const formSelect = (key, label, opts, v) => '<label>' + esc(label) + '<select name="' + key + '">' + opts.map(([a, b]) => '<option value="' + esc(a) + '" ' + (String(a) === String(v) ? 'selected' : '') + '>' + esc(b) + '</option>').join('') + '</select></label>';
  const input = (k, label, v, hint) => '<label>' + label + '<input type="search" name="' + k + '" value="' + esc(v) + '" placeholder="' + esc(hint) + '" autocomplete="off" maxlength="100"></label>';
  const list = vals => vals.map(v => [v, v]);
  const link = (p, ex, caption, opts = {}) => '<a class="x31-download" href="' + esc('/api/ex31/download?' + new URLSearchParams({
    ...p,
    export: ex,
    ...opts
  })) + '">' + esc(caption) + '</a>';
  const get = async p => {
    const response = await fetch('/api/ex31?' + new URLSearchParams(p));
    if (!response.ok) {
      const data = await response.json().catch(() => ({}));
      throw new Error(data.detail || data.error || 'The selection could not be loaded.');
    }
    return response.json();
  };
  function nav(r) {
    return '<div class="x31-nav">' + Object.entries(views).map(([k, v]) => '<button type="button" data-tab="' + k + '" aria-pressed="' + (k === r.view) + '">' + v + '</button>').join('') + link({
      id: r.id
    }, 'pdf', 'Study plots PDF') + '</div>';
  }
  function filter(r, p) {
    const opts = r.groups.map(v => [v.index, r.group === 'local' ? v.label : v.label + ' (' + int(v.n) + ')']);
    const interaction = r.view === 'signals';
    let z = formSelect('group', 'Group by', Object.entries(res), r.group);
    if (interaction) {
      z += formSelect('sender', 'Sender', opts, r.sender) + formSelect('receiver', 'Receiver', opts, r.receiver);
      z += formSelect('family', 'Interaction type', list(r.families), r.family) + formSelect('path', 'Signalling pathway', list(r.pathways), r.path);
      z += input('q', 'Ligand, receptor or pathway', p.q, 'e.g. CXCL, CD44');
      z += formSelect('strict', 'Detection enrichment', [['0', 'All expressed pairs'], ['1', 'BH q < 0.05']], r.strict ? '1' : '0');
    } else {
      z += formSelect('label', 'Selected group', opts, r.label);
      if (r.families.length > 1) z += formSelect('family', 'Reference', list(r.families), r.family);
      const n = r.view === 'sets' ? 'Pathway or signature' : 'Transcription factor';
      z += input('q', n, p.q, r.view === 'sets' ? 'e.g. interferon' : 'e.g. STAT1');
      z += input('target', r.view === 'sets' ? 'Member gene' : 'Target gene', p.target, 'HGNC symbol');
      z += formSelect('direction', 'Score', [['all', 'Both directions'], ['up', 'Positive'], ['down', 'Negative']], p.direction || 'all');
    }
    return '<form class="x31-filter">' + z + '<div><button class="primary" type="submit">Apply</button> <button type="button" data-reset>Reset</button></div></form>';
  }
  function legend(name, m, blue = false) {
    return '<div class="x31-legend"><span>' + esc(name) + '</span> ' + (blue ? 0 : '−' + m) + '<i class="' + (blue ? 'blue' : '') + '"></i> ' + m + (blue || name === 'Signed target z' || name === 'Mean activity' ? '' : '<span class="x31-miss">No test</span>') + '</div>';
  }
  function table(parent, cols, rows, n = 10) {
    if (!parent) return;
    let ix = 0;
    const draw = () => {
      const l = ix * n,
        h = Math.min(l + n, rows.length);
      parent.innerHTML = '<div class="x31-scroll"><table><thead><tr>' + cols.map(t => '<th>' + t + '</th>').join('') + '</tr></thead><tbody>' + rows.slice(l, h).map(v => '<tr>' + v.map(t => '<td>' + t + '</td>').join('') + '</tr>').join('') + '</tbody></table></div>' + '<div class="x31-actions">' + int(l + 1) + '–' + int(h) + ' of ' + int(rows.length) + (rows.length > n ? '<button data-step="-1" ' + (!ix ? 'disabled' : '') + '>Previous</button><button data-step="1" ' + (h >= rows.length ? 'disabled' : '') + '>Next</button>' : '') + '</div>';
      parent.querySelectorAll('[data-step]').forEach(b => b.onclick = () => {
        ix += +b.dataset.step;
        draw();
      });
    };
    draw();
  }
  function plot(base, width, height, part) {
    const c = document.createElement('canvas');
    c.width = width * 2;
    c.height = height * 2;
    c.style.width = width + 'px';
    c.setAttribute('role', 'img');
    c.setAttribute('aria-label', part);
    base.appendChild(c);
    const g = c.getContext('2d');
    g.scale(2, 2);
    g.fillStyle = 'white';
    g.fillRect(0, 0, width, height);
    g.font = '13px Arial';
    g.fillStyle = 'black';
    return [c, g];
  }
  function tooltip(root, c, find, onclick) {
    const b = root.querySelector('.x31-note');
    function at(ev) {
      const q = c.getBoundingClientRect();
      return find((ev.clientX - q.left) * c.width / (2 * q.width), (ev.clientY - q.top) * c.height / (2 * q.height));
    }
    c.style.cursor = 'pointer';
    c.onmousemove = ev => {
      const q = at(ev);
      b.hidden = !q;
      if (!q) return;
      b.textContent = q.tip;
      b.style.left = Math.min(innerWidth - 272, ev.clientX + 8) + 'px';
      b.style.top = Math.min(innerHeight - 82, ev.clientY + 16) + 'px';
    };
    c.onmouseleave = () => {
      b.hidden = true;
    };
    c.onclick = ev => {
      const q = at(ev);
      if (q) {
        b.hidden = true;
        onclick(q);
      }
    };
  }
  function grid(root, slot, r, network, change) {
    const dots = r.view === 'signals' && !network;
    const mat = network ? r.matrix : r.heat.map(x => x.values);
    if (!mat.length) return;
    const cols = r.groups.map(x => x.label);
    const labels = network ? cols : r.heat.map(h => title(h.name));
    const m = cols.length,
      n = labels.length;
    const found = Math.max(...mat.map(z => Math.max(0, ...z.map(v => Math.abs(v || 0))))) || 1;
    const top = network ? found : Math.max(.01, Math.ceil(found * 100) / 100);
    const dx = m > 75 ? 13 : m > 32 ? 18 : Math.min(46, Math.max(23, Math.floor((slot.clientWidth - 260) / m)));
    const dy = network ? Math.min(24, dx) : 24;
    const x0 = network ? 182 : r.view === 'activity' ? 115 : 258,
      y0 = 148;
    const w = x0 + dx * m + 16,
      h = y0 + dy * n + 10;
    const [c, g] = plot(slot, w, h, network ? 'Directed interaction count matrix' : dots ? 'Ligand–receptor weights' : 'Group enrichment heatmap');
    g.font = '12px Arial';
    g.textBaseline = 'middle';
    for (let x = 0; x < m; x++) {
      g.save();
      g.translate(x0 + (x + .5) * dx, y0 - 8);
      g.rotate(-Math.PI * .38);
      g.fillStyle = r.groups[x].index === (r.label ?? r.receiver) ? '#075fa8' : 'black';
      g.fillText(short(cols[x], 22), 0, 0, 135);
      g.restore();
    }
    for (let y = 0; y < n; y++) {
      const yy = y0 + (y + .5) * dy;
      g.textAlign = 'right';
      g.fillStyle = 'black';
      g.fillText(short(labels[y], Math.floor((x0 - 12) / 6.3)), x0 - 9, yy, x0 - 14);
      for (let x = 0; x < m; x++) {
        const xx = x0 + (x + .5) * dx,
          v = mat[y][x];
        const z = Math.sqrt(Math.abs(v || 0) / top);
        if (dots) {
          g.fillStyle = '#dbe6ef';
          g.fillRect(xx - 1, yy - 1, 2, 2);
          if (!v) continue;
          g.fillStyle = col(-z * z, 1);
          g.beginPath();
          g.arc(xx, yy, Math.min(dx, dy) * .44 * z, 0, 2 * Math.PI);
          g.fill();
        } else {
          g.fillStyle = network ? col(-z * z, 1) : col(v, top);
          g.fillRect(x0 + x * dx, y0 + y * dy, dx - 1, dy - 1);
          if (network && dx >= 34 && v > 0) {
            g.fillStyle = z > .82 ? 'white' : 'black';
            g.textAlign = 'center';
            g.fillText(int(v), xx, yy, dx - 4);
          }
        }
      }
    }
    if (m && n) window.plotFrame61.canvas(g, x0 - 2, y0 - 2, dx * m + 3, dy * n + 3);
    const y = network ? r.groups.findIndex(v => v.index === r.sender) : 0,
      x = r.groups.findIndex(v => v.index === (r.label ?? r.receiver));
    if (x >= 0 && y >= 0) {
      g.strokeStyle = '#191c3d';
      g.lineWidth = 2;
      g.strokeRect(x0 + dx * x, y0 + dy * y, dx - 1, dy - 1);
    }
    slot.insertAdjacentHTML('afterend', legend(network ? 'Expressed pairs' : dots ? 'Pair score' : r.view === 'activity' ? 'Mean activity' : r.view === 'sets' ? 'NES' : 'Rank z', top, dots || network));
    tooltip(root, c, (x, y) => {
      const i = Math.floor((x - x0) / dx),
        j = Math.floor((y - y0) / dy);
      if (i < 0 || j < 0 || i >= m || j >= n) return;
      const v = mat[j][i];
      return {
        i,
        j,
        tip: labels[j] + ' · ' + cols[i] + ' · ' + (network ? int(v) : num(v))
      };
    }, ({
      i,
      j
    }) => {
      if (network) change({
        sender: r.groups[j].index,
        receiver: r.groups[i].index,
        pair: null
      });else if (dots) change({
        receiver: r.groups[i].index,
        pair: mat[j][i] > 0 ? r.heat[j].index : null
      });else if (mat[j][i] != null) change({
        term: r.heat[j].index,
        label: r.groups[i].index,
        direction: 'all'
      });
    });
  }
  function drawMap(slot, r, groups) {
    const [c] = plot(slot, 468, 340, r.name + ' target activity UMAP');
    const labels = [];
    for (const t of groups) labels[t.index] = t.label;
    slot.insertAdjacentHTML('beforeend', '<div class="note30"></div>' + legend('Signed target z', 2.5) + '<p>' + int(r.x.length) + ' plotted · ' + int(r.n) + ' scored</p><div class="x31-actions"></div>');
    const tools = slot.querySelector('.x31-actions');
    const data = {
      ...r,
      group: r.groups,
      labels,
      signed: true
    };
    umapCanvas42(c, data, r.values.map(v => col(v, 2.5)), tools, slot.querySelector('.note30'), [], false, true);
    plotExport(slot, 'HiMOHub_' + r.id + '_' + r.name + '_activity');
    tools.append(slot.nextElementSibling);
  }
  function ranks(root, r, change) {
    const slot = root.querySelector('[data-rank]');
    const list = r.rows.slice().sort((a, b) => b.score - a.score);
    const n = list.length,
      m = Math.max(...list.map(r => Math.abs(r.score))) || 1;
    const [c, g] = plot(slot, 490, 335, 'Ordered score profile');
    const xx = j => 55 + 378 * (j / (n - 1 || 1)),
      yy = s => 152 - s * 126 / m;
    g.strokeStyle = '#8ba8c1';
    g.beginPath();
    g.moveTo(50, 152);
    g.lineTo(453, 152);
    g.stroke();
    window.plotFrame61.canvas(g, 49, 5, 404, 287);
    g.textAlign = 'right';
    g.fillStyle = 'black';
    for (let z of [m, 0, -m]) g.fillText(z.toFixed(2), 44, yy(z) + 4);
    g.textAlign = 'center';
    g.fillText('Rank', 250, 326);
    g.fillText('1', 55, 309);
    g.fillText(n, 433, 309);
    for (let j = 0; j < n; j++) {
      const t = list[j],
        a = t.index === r.term;
      g.fillStyle = a ? '#151d37' : sign(t.score);
      g.beginPath();
      g.arc(xx(j), yy(t.score), a ? 5 : 2.6, 0, 2 * Math.PI);
      g.fill();
    }
    const arr = r.rows.slice(0, 10).sort((x, y) => y.score - x.score);
    arr.forEach((a, k) => {
      const j = list.indexOf(a),
        left = j < n / 2;
      const count = arr.slice(0, k).filter(t => list.indexOf(t) < n / 2 === left).length;
      const y = left ? 20 + count * 14 : 277 - count * 14,
        x = left ? 278 : 222;
      g.strokeStyle = sign(a.score);
      g.lineWidth = .65;
      g.beginPath();
      g.moveTo(xx(j), yy(a.score));
      g.lineTo(x, y - 4);
      g.stroke();
      g.textAlign = left ? 'left' : 'right';
      g.fillStyle = 'black';
      const lab = short(r.view === 'chip' ? a.name.split(' ')[0] : title(a.name), 22);
      g.lineWidth = 4;
      g.strokeStyle = '#fff';
      g.strokeText(lab, x + (left ? 5 : -5), y, 143);
      g.fillText(lab, x + (left ? 5 : -5), y, 143);
    });
    tooltip(root, c, (x, y) => {
      let j = Math.round((x - 55) * (n - 1) / 378);
      if (j < 0 || j >= n) return;
      const t = list[j];
      return {
        t,
        tip: title(t.name) + ' · ' + num(t.score)
      };
    }, ({
      t
    }) => change({
      term: t.index
    }));
  }
  function running(root, r) {
    const slot = root.querySelector('[data-rank]');
    const [c, g] = plot(slot, 490, 330, 'Running enrichment score');
    const d = r.detail,
      n = d.ranked,
      k = d.hits.length;
    const xs = j => 48 + 415 * j / n;
    const values = [[0, 0]];
    d.hits.forEach((j, i) => {
      values.push([j, i / k - (j - i) / (n - k)], [j + 1, (i + 1) / k - (j - i) / (n - k)]);
    });
    values.push([n, 0]);
    const max = Math.max(...values.map(v => Math.abs(v[1]))) || 1;
    const ys = v => 130 - 104 * v / max;
    g.strokeStyle = '#96aec2';
    g.beginPath();
    g.moveTo(46, 247);
    g.lineTo(465, 247);
    g.moveTo(46, 130);
    g.lineTo(465, 130);
    g.stroke();
    window.plotFrame61.canvas(g, 46, 13, 419, 261);
    g.textAlign = 'right';
    for (const t of [max, 0, -max]) g.fillText(t.toFixed(2), 40, ys(t) + 4);
    g.beginPath();
    g.strokeStyle = '#126b75';
    g.lineWidth = 2;
    values.forEach(([j, t]) => g.lineTo(xs(j), ys(t)));
    g.stroke();
    d.hits.forEach(j => {
      g.fillStyle = '#276D9F';
      g.fillRect(xs(j), 253, 1, 20);
    });
    g.strokeStyle = '#E05F48';
    g.lineWidth = 1.2;
    g.beginPath();
    g.moveTo(xs(d.peak), 13);
    g.lineTo(xs(d.peak), 274);
    g.stroke();
    g.textAlign = 'center';
    g.fillStyle = 'black';
    g.fillText('1', 48, 292);
    g.fillText(int(n), 453, 292);
    g.fillText('Gene rank', 245, 317);
  }
  function circle(root, r, change) {
    const slot = root.querySelector('[data-circle]');
    const s = r.groups.findIndex(g => g.index === r.sender),
      t = r.groups.findIndex(g => g.index === r.receiver);
    if (s < 0 || t < 0) return;
    const row = r.matrix[s];
    const ids = [...new Set([s, t, ...row.map((v, i) => i).filter(i => row[i] > 0).sort((a, b) => row[b] - row[a])])].slice(0, 14);
    const max = Math.max(...row) || 1;
    const points = ids.map((id, j) => {
      const rad = 2 * Math.PI * j / ids.length - Math.PI / 2;
      return {
        id,
        x: 245 + 130 * Math.cos(rad),
        y: 170 + 120 * Math.sin(rad),
        a: Math.cos(rad),
        b: Math.sin(rad)
      };
    });
    const nodes = points.map((w, k) => {
      const side = w.a < -.1 ? 'end' : w.a > .1 ? 'start' : 'middle';
      const weight = row[w.id] || 0;
      const label = short(r.groups[w.id].label, 15);
      const px = w.x + w.a * 15,
        py = w.y + w.b * 18 + (w.b < -.9 ? -3 : 5);
      const b = w.id === t ? '#ab3f22' : w.id === s ? '#15395f' : '#276D9F';
      return '<g role="button" tabindex="0" data-rcv="' + r.groups[w.id].index + '"><title>' + esc(r.groups[w.id].label) + ' • ' + int(weight) + ' pairs</title><circle cx="' + w.x + '" cy="' + w.y + '" r="' + (w.id === s ? 10 : 8) + '" fill="' + b + '"/><text x="' + px + '" y="' + py + '" text-anchor="' + side + '">' + esc(label) + '</text></g>';
    });
    const edges = points.map(w => {
      if (!row[w.id]) return '';
      const path = w.id === s ? 'M 239 50 C 205 47 244 92 245 54' : 'M 245 50 Q 245 176 ' + w.x + ' ' + w.y;
      return '<path fill="none" stroke="' + (w.id === t ? '#EA945A' : '#8AB6D6') + '" stroke-opacity=".83" d="' + path + '" stroke-width="' + (1 + 8 * row[w.id] / max) + '"/>';
    });
    slot.innerHTML = '<svg viewBox="0 0 490 330" aria-label="Counts per receiver from selected sender" role="group">' + edges.join('') + nodes.join('') + '</svg><p>' + esc(r.groups[s].label) + ' → ' + esc(r.groups[t].label) + ' · ' + int(row[t]) + ' pairs</p>';
    slot.querySelectorAll('[data-rcv]').forEach(g => {
      g.onclick = () => change({
        receiver: g.dataset.rcv,
        pair: null
      });
      g.onkeydown = ev => {
        if (ev.key === 'Enter' || ev.key === ' ') {
          ev.preventDefault();
          g.onclick();
        }
      };
    });
  }
  const topButton = (k, current, caption) => '<button type="button" class="x31-choice" data-item="' + k + '" aria-pressed="' + (k === current) + '">' + esc(caption) + '</button>';
  const tag = (label, value) => '<span>' + label + ' <b>' + value + '</b></span>';
  const nameOf = (r, j) => r.groups.find(g => g.index === j)?.label || '';
  function charts(root, r, p, change) {
    const signals = r.view === 'signals',
      tf = r.view === 'activity',
      chip = r.view === 'chip';
    const box = root.querySelector('.x31-results');
    const top = signals ? tag('Expressed pairs', int(r.total)) + tag('All measured', int(r.measured)) + tag('All testable', int(r.tested)) + tag('Shared donors', int(r.support)) : tag('Matching terms', int(r.total)) + tag('Rank tests', int(r.tests)) + tag('Selected profiles', int(r.groups.find(z => z.index === r.label)?.n));
    const exports = '<div class="x31-actions">' + link(p, 'table', 'Results TSV') + (signals ? link(p, 'matrix', 'Count matrix TSV') : link(p, 'heat', 'Score matrix TSV')) + link(p, 'genes', signals ? 'Subunits TSV' : 'Targets TSV') + (tf && r.detail ? link(p, 'scores', 'All profiles TSV', {
      factor: r.detail.factor
    }) : '') + '</div>';
    const hd = (v, s = '') => '<h3>' + esc(v) + '</h3>' + s;
    const pane = (k, title) => '<section>' + hd(title) + '<div class="x31-plot" data-' + k + '></div></section>';
    if (!r.total && !signals) {
      box.innerHTML = '<p>No eligible results for these filters. Choose a different group or reference.</p>';
      return;
    }
    if (!r.groups.length) {
      box.innerHTML = '<p>No groups meet the size requirement for this resolution.</p>';
      return;
    }
    let lead = '<div class="x31-bar">' + top + '</div>';
    if (signals) {
      lead += '<div class="x31-panels">' + pane('circle', 'Outgoing pairs · ' + nameOf(r, r.sender)) + pane('matrix', 'Sender × receiver') + '</div>';
      if (r.total) lead += hd('Receiver profiles · ' + nameOf(r, r.sender)) + '<div class="x31-plot" data-heat></div>';
    } else {
      lead += '<div class="x31-panels">' + pane(tf ? 'map' : 'rank', tf ? r.detail.name + ' targets' : chip ? 'ChIP target ranks' : 'Running enrichment score') + pane('heat', tf ? 'Mean activity' : chip ? 'ChIP references' : 'Pathway enrichment') + '</div>';
    }
    if (!r.total) {
      box.innerHTML = lead + '<p>No expressed pairs for these groups and filters. Select another matrix cell.</p>' + link(p, 'matrix', 'Count matrix TSV');
      grid(root, root.querySelector('[data-matrix]'), r, true, change);
      circle(root, r, change);
      return;
    }
    let body = lead + '<div class="x31-head">' + hd(signals ? nameOf(r, r.sender) + ' → ' + nameOf(r, r.receiver) : r.family + ' · ' + nameOf(r, r.label)) + exports + '</div><div data-rows></div>';
    const hit = r.rows.find(t => t.index === (r.term ?? r.pair)),
      d = r.detail;
    if (signals) {
      body += hd(hit.ligand + ' → ' + hit.receptor) + '<p>' + esc([hit.path, hit.family, d.version, hit.evidence].filter(Boolean).join(' · ')) + '</p><div data-targets></div>';
      const data = Object.entries(d.cofactors).map(([t, g]) => esc({
        co_A_receptor: 'Co-activator',
        co_I_receptor: 'Co-inhibitor',
        agonist: 'Agonist',
        antagonist: 'Antagonist'
      }[t] || t) + ' · ' + g.map(esc).join(', '));
      if (data.length) body += '<p>Reference cofactors<br>' + data.join('<br>') + '</p>';
    } else {
      body += '<div class="x31-panels x31-lower">' + (tf ? pane('rank', 'TF rank by mean score') : '<section>' + hd(title(d.name)) + '<div class="x31-bar">' + tag(chip ? 'Rank z' : 'NES', num(hit.score)) + tag('P', pv(hit.p)) + tag('BH q', pv(hit.q)) + '</div>' + (chip ? '<p>' + int(hit.k) + ' ranked targets · ' + int(d.ranked) + ' ranked genes</p>' : '<p>' + int(d.leading.length) + ' leading-edge genes</p><p>' + d.leading.slice(0, 42).map(esc).join(' · ') + (d.leading.length > 42 ? ' …' : '') + '</p>') + (d.url ? '<a href="' + esc(d.url) + '" target="_blank" rel="noopener">' + (chip ? 'PubMed' : 'MSigDB') + ' ↗</a>' : '') + '</section>') + '<section>' + hd(tf ? d.name + ' target genes' : 'Mapped genes') + '<div data-targets></div></section></div>';
    }
    box.innerHTML = body;
    grid(root, root.querySelector('[data-heat]'), r, false, change);
    const gLink = t => '<a href="/study?tab=expression&amp;id=' + r.id + '&amp;gene=' + encodeURIComponent(t) + '">' + esc(t) + '</a>';
    const rows = root.querySelector('[data-rows]'),
      target = root.querySelector('[data-targets]');
    if (signals) {
      grid(root, root.querySelector('[data-matrix]'), r, true, change);
      circle(root, r, change);
      table(rows, ['Ligand → receptor', 'Pathway', 'Ligand mean', 'Receptor mean', 'Score', 'P', 'BH q', 'Donors'], r.rows.map(t => [topButton(t.index, r.pair, t.ligand + ' → ' + t.receptor), esc(t.path), num(t.source), num(t.target), num(t.score), pv(t.p), pv(t.q), t.eligible == null ? '—' : int(t.supported) + ' / ' + int(t.eligible)]), 8);
      table(target, ['Subunit', 'Side', 'Detected', 'Measured', '%', 'Mean', 'Detection P'], d.subunits.map(t => [gLink(t.gene), esc(t.role), int(t.detected), int(t.n), (100 * t.detected / t.n).toFixed(1), num(t.mean), pv(t.p)]));
    } else {
      const extra = tf ? ['Measured targets', 'Mean activity', 'Rank z'] : chip ? ['Ranked targets', 'Rank z'] : ['Genes', 'ES', 'NES'];
      table(rows, [tf ? 'TF' : chip ? 'ChIP reference' : 'Gene set', ...extra, 'P', 'BH q'], r.rows.map(t => [topButton(t.index, r.term, title(t.name)), ...(tf ? [int(t.measured) + ' / ' + int(t.total), num(t.score), num(t.z)] : chip ? [int(t.k), num(t.z)] : [int(t.k), num(t.es), num(t.score)]), pv(t.p), pv(t.q)]), 8);
      table(target, ['Gene', 'Rank', ...(tf ? ['Sign', 'Tier', 'Measured'] : chip ? [] : ['Leading edge'])], d.targets.map(t => [gLink(t.gene), int(t.rank), ...(tf ? [t.sign === 1 ? 'Activation' : 'Repression', esc(t.tier), t.measured ? 'Yes' : 'No'] : chip ? [] : [t.edge ? 'Yes' : 'No'])]), 7);
      if (tf) {
        const slot = root.querySelector('[data-map]');
        get({
          view: 'map',
          id: r.id,
          group: r.group,
          factor: d.factor
        }).then(v => {
          if (slot.isConnected) drawMap(slot, v, r.groups);
        }).catch(e => {
          slot.textContent = e.message;
        });
        ranks(root, r, change);
      } else if (chip) ranks(root, r, change);else running(root, r);
    }
  }
  const methods = {
    activity: 'Each point is a cell or nucleus. We average log-normalized expression across signed DoRothEA A–C targets, then standardize across the project. Maps require at least five jointly measured targets and 80% coverage. Rank z tests whether activating targets rank high and repressed targets rank low in this group relative to all other cells. P and BH q apply to the rank test. A large activity score alone cannot establish regulation.',
    chip: 'Reference experiments come from human ENCODE 2015 and ChEA 2022 ChIP gene lists in Enrichr. Positive rank z indicates higher ranks of bound targets in this group than in the remaining gene background. Two-sided rank-sum P values use a normal approximation. The reference tissue and factor belong to the ChIP experiment. These data do not demonstrate binding in the selected study.',
    sets: 'Signed unweighted GSEA compares each cell group with the remaining cells. The line shows the running enrichment score. Vertical marks indicate gene hits. NES uses the expected absolute score under the asymptotic Kolmogorov distribution. MSigDB Human 2025.1 supplies the signatures. Gene sets require 15–500 ranked genes and at most half the ranked background.',
    signals: 'Edges indicate potential signalling from an expressing sender to a receiving group. Arc width encodes the expressed pair count for the selected sender and up to 13 additional groups. The matrix includes every eligible group. All subunits require at least five measured profiles, 80% coverage and detection in two or more profiles and at least 10%. Score is the geometric mean of the least expressed ligand and receptor subunits. P is the maximum one-sided hypergeometric detection P across the required subunits. BH adjusts over all testable pairs per sender and receiver. The donor column counts linked individuals meeting both expression criteria out of those meeting both coverage criteria. Cofactors are reference annotations. CellChatDB supplies protein pairs and pathways. Signal transmission and physical contact remain untested.'
  };
  window.ex31 = async (root, par) => {
    let serial = 0,
      current = {};
    const id = String(par.get('id') || '137');
    const initial = Object.fromEntries(par.entries());
    delete initial.tab;
    delete initial.all;
    delete initial.gene;
    const run = async (p, replace = true) => {
      const req = ++serial;
      for (const k in p) if (p[k] === null || p[k] === '') delete p[k];
      const change = patch => run({
        ...current,
        ...patch
      });
      root.setAttribute('aria-busy', 'true');
      try {
        const r = await get(p);
        if (req !== serial) return;
        if (r.group === 'local') r.groups = r.groups.map(clusterLabels65.group);
        current = {
          ...p,
          id,
          view: r.view,
          group: r.group,
          family: r.family
        };
        for (const k of ['sender', 'receiver', 'path', 'label', 'pair', 'term']) if (r[k] != null) current[k] = r[k];
        if (replace) history.replaceState({}, '', location.pathname + '?' + new URLSearchParams({
          tab: 'networks',
          ...current
        }));
        root.innerHTML = '<section class="x31">' + nav(r) + filter(r, current) + '<div class="x31-note" hidden></div><div class="x31-results"></div>' + '<details class="x31-method"><summary>Methods and interpretation</summary><p>' + esc(methods[r.view]) + '</p><p>Cell groups are compared within one study. The three annotation levels reuse the same profiles. Group statistics describe cell-level patterns. Clinical associations require donor-level analysis. ' + (r.view !== 'signals' ? 'BH adjusts all eligible tests per reference and selected group before filtering.' : '') + '</p></details></section>';
        root.querySelectorAll('[data-tab]').forEach(b => b.onclick = () => run({
          id,
          view: b.dataset.tab,
          group: r.group
        }));
        root.querySelector('[data-reset]').onclick = () => run({
          id,
          view: r.view
        });
        const f = root.querySelector('form');
        f.onsubmit = ev => {
          ev.preventDefault();
          run({
            id,
            view: r.view,
            ...Object.fromEntries(new FormData(f))
          });
        };
        f.onchange = ev => {
          const k = ev.target.name;
          if (k === 'group') run({
            id,
            view: r.view,
            group: ev.target.value,
            family: r.family,
            strict: current.strict,
            path: current.path
          });else if (k === 'sender') change({
            sender: ev.target.value,
            receiver: null,
            pair: null
          });else if (k === 'path' || k === 'family' || k === 'strict') change({
            [k]: ev.target.value,
            term: null,
            pair: null,
            receiver: null,
            sender: null,
            q: null,
            target: null
          });else if (k === 'label' || k === 'receiver' || k === 'direction') f.requestSubmit();
        };
        charts(root, r, current, change);
        root.querySelectorAll('[data-item]').forEach(b => b.onclick = () => change({
          [r.view === 'signals' ? 'pair' : 'term']: b.dataset.item
        }));
        root.querySelector('[data-rows]')?.addEventListener('click', ev => {
          const b = ev.target.closest('[data-item]');
          if (b && !b.onclick) change({
            [r.view === 'signals' ? 'pair' : 'term']: b.dataset.item
          });
        });
      } catch (err) {
        if (req !== serial) return;
        root.innerHTML = '<section class="x31"><p role="alert">' + esc(err.message) + '</p><button>Reset selection</button></section>';
        root.querySelector('button').onclick = () => run({
          id,
          view: Object.hasOwn(views, p.view) ? p.view : 'activity'
        });
      } finally {
        if (req === serial) root.removeAttribute('aria-busy');
      }
    };
    await run({
      ...initial,
      id,
      view: Object.hasOwn(views, initial.view) ? initial.view : 'activity'
    });
  };
})();
