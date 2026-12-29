'use strict';

// Per-project workspace. The host inserts an empty element after the accession and title.
async function single14(dest, t, r, par = new URLSearchParams()) {
  const id = t.study.id,
    prefix = 'HiMOHub_' + t.project.split('/').pop().replace(/[^a-zA-Z0-9.-]/g, '_');
  const api = (view, params = {}) => get('/api/study14?' + new URLSearchParams({
    view,
    id,
    ...params
  }));
  const at = s => dest.querySelector(s),
    text = x => x == null ? '—' : fmt(x);
  const label = {
    local: 'Project clusters',
    lineage: 'Cell type',
    subtype: 'Subtype',
    tissue: 'Tissue',
    disease: 'Disease',
    arm: 'Study group',
    modality: 'Assay',
    inflammation: 'Inflammation',
    treatment: 'Treatment'
  };
  const views = {
    map: 'UMAP',
    groups: 'Sample groups',
    pairs: 'Matched donors',
    violin: 'Violin plot',
    expression: 'Gene dot plot',
    signature: 'Gene set',
    markers: 'Markers',
    annotation: 'Annotation',
    proportions: 'Composition',
    genes: 'Differential genes',
    enrich: 'Enrichment',
    tf: 'TF scores',
    tf_de: 'TF contrasts',
    trajectory: 'Pseudotime',
    hvg: 'Variable genes',
    programs: 'Programs',
    info: 'Project details'
  };
  const basis = ['local', 'lineage', 'subtype'];
  const display = x => x === 'cell' ? 'Single cell' : x === 'nucleus' ? 'Single nucleus' : x === 'unassigned' ? 'No study arm' : x === 'context_only' ? 'Context only' : x;
  const series = ['#276D9F', '#E05F48', '#60A897', '#726BAE', '#EA945A', '#6488B9', '#86A667', '#c57bb9', '#1996a3', '#875745', '#e75d86', '#4d9472', '#F5BC6E', '#4f56a9', '#ac7963', '#78C4D4', '#A588CF', '#ba5e23', '#3e8052', '#af4753', '#c89709', '#325b87', '#247b8b', '#945a8a', '#727e59'];
  const col = j => info.fields[group][j]?.color || {
    arm: {
      control: '#276D9F',
      case: '#E05F48'
    },
    modality: {
      cell: '#60A897',
      nucleus: '#726BAE'
    }
  }[group]?.[info.fields[group][j]?.label] || fallback(j);
  const fallback = j => j < series.length ? series[j] : 'hsl(' + j * 137.508 % 360 + ' 54% ' + (j % 2 ? 42 : 59) + '%)';
  const gradient = v => {
    const u = Math.max(0, Math.min(v, 1));
    return 'rgb(' + [[231, 100, 58], [239, 156, 51], [246, 212, 139]].map(x => Math.round(u <= .5 ? x[0] + (x[1] - x[0]) * u * 2 : x[1] + (x[2] - x[1]) * (u - .5) * 2)).join(',') + ')';
  };
  dest.classList.add('s14');
  dest.innerHTML = '<article>Loading independent project results…</article>';
  let info;
  try {
    info = await api('info');
  } catch (err) {
    dest.textContent = err.message;
    return;
  }
  if (!info.ready) {
    dest.textContent = 'An independent map is not available for this project.';
    return;
  }
  let view = Object.hasOwn(views, par.get('plot')) ? par.get('plot') : 'map';
  const groups = Object.keys(label).filter(k => info.fields[k]?.length);
  let group = groups.includes(par.get('group')) ? par.get('group') : 'local';
  const programNames = info.programs.slice().sort();
  const wanted = par.get('program') === 'Astrocyte inflammatory response' ? 'CHI3L2-associated response' : par.get('program');
  let program = programNames.includes(wanted) ? wanted : '';
  let gene = program ? '' : par.get('gene') || '';
  let seq = 0;
  dest.innerHTML = `
 <article class="s14body">
 <div class="s14facts">${[[info.n, 'Profiles'], [info.donors || '—', 'Donor codes'], [info.measured, 'Measured genes'], [info.clusters, 'Leiden clusters'], [info.fields.lineage.length, 'Cell types'], [info.fields.subtype.length, 'Subtypes']].map(([n, l]) => '<span><b>' + text(n) + '</b>' + l + '</span>').join('')}</div>
 <div class="s14tabs">${Object.entries(views).map(([key, l]) => '<button type="button" data-plot="' + key + '">' + l + '</button>').join('')}</div>
 <form class="s14form">
 <label>Group by<select name="group"></select></label>
 <label class="s14grow">Genes<input name="gene" autocomplete="off" maxlength="180" placeholder="Up to eight symbols, comma separated"></label>
 <label class="s14grow">Program<select name="program">${options([['', 'Select a program'], ...programNames.map(v => [v, v])])}</select></label>
 <button type="submit" class="s14go">Plot</button>
 <button type="button" data-action="reset">Reset</button>
 </form>
 <div class="s14quick"></div>
 <div class="s14out"></div>
 </article>`;
  const form = at('.s14form'),
    fc = form.elements,
    out = at('.s14out'),
    quick = at('.s14quick');
  const validGroups = () => ['markers', 'programs'].includes(view) ? basis : groups;
  function setControls() {
    if (!validGroups().includes(group)) group = 'local';
    const query = ['map', 'violin', 'expression', 'signature'].includes(view);
    if (view === 'expression' || view === 'signature') program = '';
    if (view === 'signature' && !gene) gene = info.genes.slice(0, 4).join(', ');
    if (!program && !gene && ['violin', 'expression'].includes(view)) gene = info.genes.slice(0, view === 'violin' ? 1 : 4).join(', ');
    for (const b of dest.querySelectorAll('.s14tabs button')) b.setAttribute('aria-pressed', b.dataset.plot === view);
    fc.group.innerHTML = options(validGroups().map(k => [k, label[k] + ' (' + info.fields[k].length + ')']));
    fc.group.value = group;
    fc.gene.value = gene;
    fc.program.value = program;
    fc.gene.parentNode.hidden = !query;
    fc.program.parentNode.hidden = !query || view === 'expression' || view === 'signature';
    at('.s14go').hidden = !query;
    form.hidden = view === 'info' || view === 'hvg';
    quick.innerHTML = query ? 'Try ' + info.genes.slice(0, 6).map(k => '<button type="button" data-gene="' + e(k) + '">' + e(k) + '</button>').join('') : '';
    quick.hidden = !query;
  }
  function remember() {
    if (!location.hash.startsWith('#datasets?')) return;
    const params = new URLSearchParams(location.hash.split('?')[1]);
    if (params.get('id') !== String(t.idx)) return;
    for (const [k, v] of Object.entries({
      group: group === 'local' ? '' : group,
      plot: view === 'map' ? '' : view,
      gene,
      program
    })) v ? params.set(k, v) : params.delete(k);
    history.replaceState(null, '', '#datasets?' + params);
  }
  function head(title, description, rows, file = view) {
    out.innerHTML = '<div class="s14heading"><h3>' + e(title) + '</h3><button class="s14save">Download TSV</button></div><p class="s14note">' + e(description) + '</p>';
    csvButton(at('.s14save'), prefix + '_' + file + '_' + group, typeof rows === 'function' ? rows : () => rows);
  }
  function project() {
    const entries = [['Project accession', info.project], ['Source scale', info.input.includes('counts') ? 'Counts' : 'Log-normalized expression'], ['Linked to donor codes', text(info.linked) + ' of ' + text(info.n) + ' profiles'], ['Project analysis', info.method], ['Highly variable genes', text(info.hvg)], ['Principal components', text(info.pcs)], ['UMAP training profiles', text(info.landmarks)], ['Program coverage', info.programs.length + ' of 85']];
    const rows = Object.entries(info.fields).flatMap(([field, levels]) => levels.map(d => ({
      field,
      label: d.label,
      profiles: d.n
    })));
    head('Project analysis', 'The UMAP coordinates, principal components and Leiden clusters were fitted within this project. Cell types and subtypes use the harmonized atlas annotations. Each project cluster label includes its most frequent cell type. Subtypes with the same biological name retain their distinct atlas cluster identifiers.', rows, 'metadata');
    out.insertAdjacentHTML('beforeend', '<dl class="s14dl">' + entries.map(([k, v]) => '<dt>' + k + '</dt><dd>' + e(v) + '</dd>').join('') + '</dl><p class="s14note">Expression is log1p per 10,000. Profiles without a requested gene measurement are excluded from its mean and shown separately on the map. Program scores average genes measured in every project unit, with at least 80% of each gene set available. Profiles describe cells or nuclei. Donor codes refer to this project only.</p><div class="s14meta">' + groups.map(k => '<details ' + (['arm', 'modality', 'tissue'].includes(k) ? 'open' : '') + '><summary>' + label[k] + ' (' + info.fields[k].length + ')</summary>' + info.fields[k].map(x => '<div><span>' + e(display(x.label)) + '</span><b>' + fmt(x.n) + '</b></div>').join('') + '</details>').join('') + '</div>');
  }
  function chart(d) {
    const score = !!d.gene,
      rows = () => d.x.map((x, i) => ({
        UMAP_1: x,
        UMAP_2: d.y[i],
        group: d.labels[d.group[i]],
        ...(score ? {
          query: d.gene,
          value: d.values[i]
        } : {})
      }));
    head(d.gene || 'Project UMAP', fmt(d.shown) + ' of ' + fmt(d.n) + ' profiles shown. Group counts use all profiles.' + (score ? ' ' + fmt(d.measured) + ' profiles measured. ' + (program ? 'Mean program activity.' : d.gene.includes(',') ? 'Mean across the selected genes.' : 'Log1p per 10,000.') : ' Select a label to isolate a group.'), rows, 'UMAP_preview');
    out.insertAdjacentHTML('beforeend', `
   <div class="s14plot">
   <div class="s14frame">
    <canvas width="1300" height="1040" aria-label="UMAP of this project"></canvas>
    <span class="s14tip" hidden></span>
    <div class="s14zoom"><button data-zoom="1.35" aria-label="Zoom in">+</button><button data-zoom="0.74" aria-label="Zoom out">−</button><button data-zoom="0" aria-label="Reset zoom">Fit</button><button data-png>PNG</button></div>
   </div>
   <div class="s14key">
   <div class="s14scale"></div>
   <div class="s14heading"><b>${label[group]}</b><button data-all>Show all</button></div>
   <input aria-label="Filter groups" placeholder="Find a group">
   <div class="s14levels"></div>
   </div></div>`);
    const canvas = at('canvas'),
      g = canvas.getContext('2d'),
      w = canvas.width,
      h = canvas.height,
      tip = at('.s14tip'),
      legend = at('.s14levels');
    let highlight = -1,
      zoom = 1,
      dx = 0,
      dy = 0,
      drag = null;
    const x0 = Math.min(...d.x),
      x1 = Math.max(...d.x),
      y0 = Math.min(...d.y),
      y1 = Math.max(...d.y);
    const s = Math.min((w - 110) / Math.max(.00001, x1 - x0), (h - 110) / Math.max(.00001, y1 - y0));
    const xs = d.x.map(v => (v - (x0 + x1) / 2) * s),
      ys = d.y.map(v => ((y0 + y1) / 2 - v) * s);
    const values = score ? d.values.filter(x => x !== null) : [],
      max = Math.max(0, ...values),
      min = Math.min(0, ...values);
    const cols = d.group.map((k, i) => score ? d.values[i] == null ? '#bcbcbc' : gradient((d.values[i] - min) / (max - min || 1)) : col(k));
    const order = d.group.map((_, i) => i);
    if (score) {
      order.sort((a, b) => (d.values[a] ?? -1) - (d.values[b] ?? -1));
      at('.s14scale').innerHTML = !d.measured ? '<b>No measurements for this query</b>' : !values.length ? '<b>No measured profiles in this preview</b>' : (max === min ? '<b>All shown values are zero</b>' : '<b>Mean log expression</b><div></div><span>' + fmt(min) + '<span>' + fmt(max) + '</span></span>') + (values.length < d.shown ? '<small>Gray indicates no measurement</small>' : '');
      if (!d.measured) at('.s14scale').insertAdjacentHTML('beforeend', '<p>Check the symbols or choose a variable gene.</p>');
    }
    const px = i => w / 2 + xs[i] * zoom + dx,
      py = i => h / 2 + ys[i] * zoom + dy;
    function paint() {
      g.fillStyle = 'white';
      g.fillRect(0, 0, w, h);
      const radius = Math.min(9, Math.max(2.4, 110 / Math.sqrt(d.shown)) * Math.pow(zoom, .3));
      const point = (i, color) => {
        const x = px(i),
          y = py(i);
        if (x < 0 || x > w || y < 0 || y > h) return;
        g.fillStyle = color;
        g.beginPath();
        g.arc(x, y, radius, 0, Math.PI * 2);
        g.fill();
      };
      if (highlight >= 0) for (const i of order) if (d.group[i] !== highlight) point(i, '#e8ebef');
      for (const i of order) if (highlight < 0 || d.group[i] === highlight) point(i, cols[i]);
      g.lineWidth = 3;
      g.strokeStyle = '#191b38';
      g.beginPath();
      g.moveTo(48, h - 150);
      g.lineTo(48, h - 48);
      g.lineTo(154, h - 48);
      g.stroke();
      g.fillStyle = '#191b38';
      g.font = '24px Arial';
      g.fillText('UMAP 1', 55, h - 16);
      g.save();
      g.translate(33, h - 50);
      g.rotate(-Math.PI / 2);
      g.fillText('UMAP 2', 0, 0);
      g.restore();
    }
    function levels() {
      const filter = at('.s14key input').value.trim().toLowerCase();
      legend.innerHTML = d.labels.map((l, j) => !display(l).toLowerCase().includes(filter) ? '' : '<button title="' + e(l) + '" data-group="' + j + '" aria-pressed="' + (highlight === j) + '">' + (score ? '' : '<i style="background:' + col(j) + '"></i>') + '<span>' + e(display(l)) + '</span><b>' + text(d.counts[j]) + '</b></button>').join('') || '<p>No group found.</p>';
    }
    function focus(j) {
      highlight = j;
      paint();
      for (const b of legend.children) if (b.hasAttribute('data-group')) b.setAttribute('aria-pressed', Number(b.dataset.group) === highlight);
    }
    legend.onclick = ev => {
      const b = ev.target.closest('[data-group]');
      if (b) {
        const j = Number(b.dataset.group);
        focus(highlight === j ? -1 : j);
      }
    };
    at('.s14key input').oninput = levels;
    at('[data-all]').onclick = () => focus(-1);
    for (const b of out.querySelectorAll('[data-zoom]')) b.onclick = () => {
      const z = Number(b.dataset.zoom),
        next = Math.min(12, Math.max(1, zoom * z));
      dx *= next / zoom;
      dy *= next / zoom;
      zoom = next;
      if (zoom === 1) dx = dy = 0;
      paint();
    };
    at('[data-png]').onclick = () => {
      const a = document.createElement('a');
      a.href = canvas.toDataURL('image/png');
      a.download = prefix + '_UMAP_' + group + '.png';
      a.click();
    };
    canvas.onpointerdown = ev => {
      if (zoom === 1) return;
      drag = [ev.clientX, ev.clientY, dx, dy];
      canvas.setPointerCapture(ev.pointerId);
      tip.hidden = true;
    };
    canvas.onpointerup = canvas.onpointercancel = () => {
      drag = null;
    };
    canvas.onpointerleave = () => {
      tip.hidden = true;
    };
    canvas.onpointermove = ev => {
      const unit = w / canvas.clientWidth;
      if (drag) {
        dx = drag[2] + (ev.clientX - drag[0]) * unit;
        dy = drag[3] + (ev.clientY - drag[1]) * unit;
        paint();
        return;
      }
      const x = ev.offsetX * unit,
        y = ev.offsetY * unit;
      let k = -1,
        m = (8 * unit) ** 2;
      for (let j = 0; j < xs.length; j++) {
        if (highlight >= 0 && d.group[j] !== highlight) continue;
        const dist = (px(j) - x) ** 2 + (py(j) - y) ** 2;
        if (dist < m) {
          m = dist;
          k = j;
        }
      }
      tip.hidden = k < 0;
      if (k < 0) return;
      tip.textContent = display(d.labels[d.group[k]]) + (score ? ' · ' + (d.values[k] === null ? 'Unmeasured' : fmt(d.values[k])) : '');
      tip.style.left = Math.max(3, Math.min(canvas.clientWidth - tip.offsetWidth - 4, ev.offsetX + 12)) + 'px';
      tip.style.top = Math.max(0, ev.offsetY - tip.offsetHeight - 10) + 'px';
    };
    levels();
    paint();
  }
  function distributions(d) {
    const lim = d.maximum,
      rows = d.rows;
    head(rows[0].gene, 'Each distribution uses all measured profiles in its group. Width encodes the square root of the count in each bin. The line spans the middle 50% and the white dot marks the median.', rows);
    const violin = (z, j) => {
      if (!z.n) return '<td>Unmeasured</td>';
      const peak = Math.max(...z.hist) || 1;
      const curve = sign => z.hist.flatMap((v, i) => [[i * 10, 23 + sign * 20 * Math.sqrt(v / peak)], [(i + 1) * 10, 23 + sign * 20 * Math.sqrt(v / peak)]]);
      const path = curve(1).concat(curve(-1).reverse()).map(x => x.join(',')).join(' ');
      return '<td><svg viewBox="-4 0 328 46" width="328" height="46" role="img" aria-label="' + e(z.label) + ' median ' + fmt(z.q50) + '"><polygon points="' + path + '" fill="' + col(j) + '" fill-opacity=".77"/><path d="M' + 320 * z.q25 / lim + ' 23 H' + 320 * z.q75 / lim + '" stroke="black" stroke-width="3"/><circle cx="' + 320 * z.q50 / lim + '" cy="23" r="3" fill="white" stroke="black"/></svg></td>';
    };
    out.insertAdjacentHTML('beforeend', '<div class="s14scroll"><table><thead><tr><th>' + label[group] + '</th><th><div class="s14axis"><span>0</span>Mean log expression<span>' + fmt(lim) + '</span></div></th><th>Measured</th><th>Mean</th><th>Median</th><th>Detected (%)</th></tr></thead><tbody>' + rows.map((z, j) => '<tr><td>' + e(display(z.label)) + '</td>' + violin(z, j) + '<td>' + text(z.n) + '</td><td>' + text(z.mean) + '</td><td>' + text(z.q50) + '</td><td>' + text(z.pct) + '</td></tr>').join('') + '</tbody></table></div>');
  }
  function dots(d) {
    const rows = d.rows,
      keys = [...new Set(rows.map(v => v.gene))];
    const peak = Math.max(...rows.map(x => x.mean || 0)),
      by = new Map();
    for (const row of rows) {
      if (!by.has(row.label)) by.set(row.label, []);
      by.get(row.label).push(row);
    }
    head('Expression by group', 'Dot area encodes the percentage of measured profiles with expression above zero. Blue intensity shows mean log expression from 0 to ' + fmt(peak) + '. A dash indicates no measurement.', rows);
    const dot = x => '<td title="' + e(x.gene) + ' · ' + e(x.label) + ' · ' + fmt(x.n) + ' measured · ' + text(x.pct) + '% detected · mean ' + text(x.mean) + '">' + (!x.n ? '—' : '<i style="width:' + Math.sqrt(x.pct / 100) * 27 + 'px;background:' + gradient(x.mean / (peak || 1)) + '"></i>') + '</td>';
    out.insertAdjacentHTML('beforeend', '<div class="s14scroll"><table class="s14dots"><thead><tr><th>' + label[group] + '</th>' + keys.map(k => '<th>' + e(k) + '</th>').join('') + '</tr></thead><tbody>' + [...by].map(([k, vals]) => '<tr><td>' + e(display(k)) + '</td>' + vals.map(dot).join('') + '</tr>').join('') + '</tbody></table></div>');
  }
  function matrix(d) {
    if (view === 'markers' && !d.rows.length) {
      out.innerHTML = '<h3>Marker genes</h3><p>No group meets the marker criteria. At least five measured profiles are needed in the group and in its comparison set. Review the gene distributions under Violin plot.</p>';
      return;
    }
    const meta = {
      markers: ['Marker genes', 'Up to 25 markers per group, ranked by expression difference weighted by prevalence and variance. Δ is the group mean minus the mean in the other profiles. Select a gene to plot it.', {
        label: label[group],
        gene: 'Gene',
        delta: 'Δ',
        mean: 'Group mean',
        other: 'Other mean',
        pct: 'Detected (%)',
        n: 'Measured'
      }],
      hvg: ['Highly variable genes', 'Ranked within the project after adjustment for mean expression. Select any gene to view its distribution on the UMAP.', {
        gene: 'Gene',
        score: 'Variability score',
        mean: 'Mean',
        pct: 'Detected (%)',
        n: 'Measured'
      }],
      programs: ['Program activity', d.available + ' of ' + d.total + ' programs have at least 80% gene coverage across all project units. Select a program to map it.', {
        name: 'Program',
        label: label[group],
        mean: 'Mean',
        n: 'Profiles',
        genes: 'Genes measured',
        total: 'Set size',
        representatives: 'Representative genes'
      }]
    };
    const [title, note, cols] = meta[view];
    let page = 0,
      order = '',
      desc = false,
      rows = [];
    head(title, note, () => rows);
    out.insertAdjacentHTML('beforeend', '<div class="s14filters"><input type="search" placeholder="Search these results" aria-label="Search these results">' + (view !== 'hvg' ? '<select aria-label="Filter by group">' + options([['', 'All groups'], ...info.fields[group].map(f => [f.label, f.label])]) + '</select>' : '') + '<span></span><button data-prev>Previous</button><button data-next>Next</button></div><div class="s14scroll"><table><thead></thead><tbody></tbody></table></div>');
    const search = at('.s14filters input'),
      level = at('.s14filters select');
    function show() {
      const v = search.value.trim().toLowerCase(),
        k = level?.value;
      rows = d.rows.filter(z => (!k || z.label === k) && (!v || Object.values(z).join(' ').toLowerCase().includes(v)));
      if (order) rows.sort((a, b) => (typeof a[order] === 'number' ? a[order] - b[order] : String(a[order]).localeCompare(String(b[order]))) * (desc ? -1 : 1));
      at('.s14filters span').textContent = fmt(rows.length) + ' rows' + (rows.length ? ' · Page ' + (page + 1) + ' / ' + Math.ceil(rows.length / 25) : '');
      at('[data-prev]').disabled = !page;
      at('[data-next]').disabled = (page + 1) * 25 >= rows.length;
      at('thead').innerHTML = '<tr>' + Object.entries(cols).map(([f, l]) => '<th><button data-sort="' + f + '">' + l + (f === order ? desc ? ' ↓' : ' ↑' : '') + '</button></th>').join('') + '</tr>';
      at('tbody').innerHTML = rows.slice(page * 25, (page + 1) * 25).map(z => '<tr>' + Object.keys(cols).map(f => '<td>' + (['gene', 'name'].includes(f) ? '<button class="s14open" data-' + f + '="' + e(z[f]) + '">' + e(z[f]) + '</button>' : e(text(z[f]))) + '</td>').join('') + '</tr>').join('') || '<tr><td colspan="' + Object.keys(cols).length + '">No results for this selection.</td></tr>';
      at('.s14save').disabled = !rows.length;
    }
    search.oninput = () => {
      page = 0;
      show();
    };
    if (level) level.onchange = search.oninput;
    at('[data-prev]').onclick = () => {
      page--;
      show();
    };
    at('[data-next]').onclick = () => {
      page++;
      show();
    };
    at('thead').onclick = ev => {
      const k = ev.target.dataset.sort;
      if (k) {
        desc = order === k ? !desc : typeof d.rows[0]?.[k] === 'number';
        order = k;
        page = 0;
        show();
      }
    };
    show();
  }
  async function draw() {
    const serial = ++seq;
    setControls();
    remember();
    if (view === 'groups' || view === 'pairs') {
      form.hidden = quick.hidden = true;
      const target = el('section', '', 'extra17 extra15');
      out.replaceChildren(target);
      return donors17(target, id, view, par);
    }
    if (view === 'signature') {
      const plot = el('section');
      out.replaceChildren(plot);
      return signature16(plot, id, group, gene);
    }
    if (view === 'enrich') {
      form.hidden = quick.hidden = true;
      const spot = el('section', '', 'extra15');
      out.replaceChildren(spot);
      return enrich16(spot, id, par);
    }
    if (['annotation', 'proportions', 'genes', 'tf', 'tf_de', 'trajectory'].includes(view)) {
      form.hidden = quick.hidden = true;
      const dest15 = el('section', '', 'extra15');
      out.replaceChildren(dest15);
      try {
        await study15(dest15, id, view, par);
      } catch (err) {
        dest15.textContent = err.message;
      }
      return;
    }
    out.textContent = 'Loading ' + views[view].toLowerCase() + '…';
    if (view === 'info') {
      project();
      return;
    }
    const args = {
      group
    };
    if (['map', 'violin', 'expression'].includes(view)) {
      if (gene) args.gene = gene;
      if (program) args.program = program;
    }
    try {
      const d = await api(view, args);
      if (serial !== seq) return;
      if (!d.ready) {
        out.textContent = 'Analysis pending.';
        return;
      }
      if (view === 'map') chart(d);else if (view === 'violin') distributions(d);else if (view === 'expression') dots(d);else matrix(d);
    } catch (err) {
      if (serial === seq) out.textContent = err.message;
    }
  }
  dest.addEventListener('click', ev => {
    const b = ev.target.closest('button');
    if (!b) return;
    const z = b.dataset;
    if (z.plot) {
      view = z.plot;
      if (view === 'signature' && gene.split(/[,\s]+/).length < 2) gene = '';
    } else if (view === 'signature' && z.gene) {
      gene = Array.from(new Set([...gene.split(/[,\s]+/), z.gene])).slice(-8).join(', ');
    } else if (z.name || z.gene) {
      gene = z.gene || '';
      program = z.name || '';
      if (!['map', 'expression', 'violin'].includes(view)) view = 'map';
    } else if (z.action === 'reset') {
      view = 'map';
      program = gene = '';
      group = 'local';
    } else return;
    draw();
  });
  fc.gene.oninput = () => {
    if (fc.gene.value.trim()) fc.program.value = '';
  };
  fc.group.onchange = () => {
    group = fc.group.value;
    draw();
  };
  fc.program.onchange = () => {
    program = fc.program.value;
    gene = '';
    draw();
  };
  form.onsubmit = ev => {
    ev.preventDefault();
    program = fc.program.value;
    gene = program ? '' : fc.gene.value.trim().toUpperCase();
    draw();
  };
  await draw();
}
