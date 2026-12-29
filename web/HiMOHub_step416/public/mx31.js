'use strict';

window.mx31 = (() => {
  const read = (view, p = {}) => get(ur('/api/mx31', {
      view,
      ...p
    })),
    link = (p, view, t) => b30(ur('/api/mx31/download', {
      ...p,
      view
    }), t),
    btn = (v, t) => '<button type="button" data-pick="' + v + '">' + e(t) + '</button>',
    typeLabel = {
      lineage: 'Cell type',
      subtype: 'Subtype',
      local: 'Study cluster'
    };
  function dots(root, x, y, labels, xname, yname, file, groups = []) {
    const pts = [];
    for (let i = 0; i < y.length; i++) if (Number.isFinite(x[i]) && Number.isFinite(y[i])) pts.push([x[i], y[i], labels[i], groups[i]]);
    if (!pts.length) {
      root.innerHTML = '<p>No complete measurements.</p>';
      return;
    }
    function scale(j, start, width) {
      let lo = Infinity,
        hi = -Infinity;
      for (let p of pts) {
        lo = Math.min(lo, p[j]);
        hi = Math.max(hi, p[j]);
      }
      let pad = (hi - lo) * .04 || .5;
      lo -= pad;
      hi += pad;
      return [x => start + width * (x - lo) / (hi - lo), Array.from({
        length: 5
      }, (_, k) => lo + (hi - lo) * k / 4)];
    }
    let [X, xt] = scale(0, 102, 466),
      [Y, yt] = scale(1, 291, -264),
      svg = '';
    for (let x of xt) svg += line30(X(x), 27, X(x), 291, '#e4ecf4') + tx30(X(x), 312, disp(+x.toPrecision(4)), 'middle');
    for (let y of yt) svg += line30(102, Y(y), 568, Y(y), '#e4ecf4') + tx30(94, Y(y) + 4, disp(+y.toPrecision(4)), 'end');
    svg += tx30(330, 341, tip30(xname, 65), 'middle') + tx30(16, 159, tip30(yname, 34), 'middle', 'transform="rotate(-90 16 159)"');
    const names = [...new Set(groups.filter(Boolean))],
      colors = HimoPalette.forLabels(names);
    const color = g => g ? colors[names.indexOf(g)] : groups.length ? '#b1c0d2' : '#60A897';
    for (let [x, y, k, groupName] of pts) svg += '<circle cx="' + X(x) + '" cy="' + Y(y) + '" r="' + (pts.length > 600 ? 2.6 : 4) + '" fill="' + color(groupName) + '" opacity=".8"><title>' + e(k + (groupName ? ' · ' + groupName : '') + ' · ' + disp(x) + ' / ' + disp(y)) + '</title></circle>';
    plot30(root, svg30(610, 350, svg + window.plotFrame61.svg(102, 27, 466, 264)), file);
    if (names.length) root.insertAdjacentHTML('afterbegin', '<div class="pcaKey44">' + names.map(t => '<span><i style="background:' + color(t) + '"></i>' + e(t) + '</span>').join('') + '</div>');
  }
  function drawMap(node, z, g, pct) {
    if (!g.n) {
      node.textContent = g.gene + ' · Not measured in this study';
      return;
    }
    const side = z.meta.side,
      s = 2.5,
      mean = g.count.map((v, i) => v ? (pct ? 100 * g.hits[i] : g.sum[i]) / v : null),
      max = pct ? 100 : Math.max(...mean) || 0;
    let a = tx30(16, 22, g.gene, 'start', 'font-size="18" font-weight="bold"') + tx30(414, 22, fmt(g.detected) + ' / ' + fmt(g.n) + ' detected', 'end');
    for (let [i, k] of z.coords.entries()) if (g.count[i]) {
      a += rect30(16 + k % side * s, 36 + Math.floor(k / side) * s, s + .15, s + .15, shade30(mean[i], max), fmt(g.count[i]) + ' measured · ' + fmt(g.hits[i]) + ' detected · ' + disp(mean[i]) + (pct ? '%' : ''));
    }
    a += tx30(16, 467, pct ? 'Detection (%)' : 'Mean log expression');
    for (let i = 0; i < 100; i++) a += rect30(215 + i * 1.6, 454, 1.7, 13, shade30(i, 99));
    a += tx30(208, 466, '0', 'end') + tx30(380, 466, disp(+max.toPrecision(3)));
    plot30(node, svg30(442, 484, a), z.meta.id + '_' + g.gene + (pct ? '_detection' : '_expression'));
  }
  async function atlas(root, id, f) {
    let group = par.get('group');
    if (!typeLabel[group] || !Array.isArray(f.fields[group])) group = 'lineage';
    const {
        meta,
        rows
      } = await read('leaders', {
        id,
        group
      }),
      fallback = rows.filter(t => t.length).slice(0, 3).map(t => t[0].gene),
      gene = par.get('gene') || [...new Set(fallback)].join(',');
    root.innerHTML = '<h2>Marker atlas</h2><form class="bar30" id="mxForm"><label>Genes ' + sym30('gene', gene, 'Gene symbols, comma separated') + '</label>' + sel('group', 'Annotation', options(Object.entries(typeLabel))) + sel('metric', 'Colour', opts([['mean', 'Mean log expression'], ['pct', 'Detection (%)']])) + '<button class="primary">Update</button></form><div id="mxMsg"></div><div class="mxTiles" id="mxMaps"></div><div id="mxDot"></div><h2>Markers by population</h2><p>Positive Wilcoxon Z, adjusted P &lt; 0.05 and detection in at least 10% of measured profiles in the group. Select a gene to map it or open the full comparison.</p><div id="mxLeaders"></div>';
    const form = $('#mxForm'),
      pop = f.fields[group],
      data = rows.map((a, j) => ({
        index: j,
        label: pop[j].label,
        n: pop[j].n,
        genes: a.map(v => v.gene).join(' ')
      }));
    form.elements.group.value = group;
    form.onsubmit = ev => {
      ev.preventDefault();
      location.href = studyURL(id, {
        tab: 'markerplots',
        group: form.elements.group.value,
        gene: form.elements.gene.value,
        metric: form.elements.metric.value
      });
    };
    pages30($('#mxLeaders'), data, {
      label: typeLabel[group],
      n: 'Profiles',
      genes: 'Top markers',
      index: 'Results'
    }, {
      genes: r => rows[r.index].map(v => '<a class="mxGene" title="' + e('Z ' + disp(v.z) + ' · −log10(q) ' + disp(v.logq) + ' · ' + disp(v.pct) + '% detected') + '" href="' + e(studyURL(id, {
        tab: 'markerplots',
        gene: v.gene,
        group
      })) + '">' + e(v.gene) + '</a>').join(' ') || 'No eligible marker',
      index: r => a30(studyURL(id, {
        tab: 'markers',
        index: r.index,
        group
      }), 'Full ranking')
    }, 'markers_' + id + '_' + group, 15);
    if (!gene) {
      $('#mxMsg').textContent = 'Enter a measured gene.';
      return;
    }
    try {
      const p = {
          id,
          gene
        },
        z = await read('map', p);
      $('#mxMsg').innerHTML = '<div class="row30">' + fmt(meta.profiles) + ' profiles · ' + fmt(meta.genes) + ' measured genes · 160 × 160 UMAP grid ' + link(p, 'map', 'Bin values TSV') + b30(studyURL(id, {
        tab: 'map',
        gene: z.genes[0].gene,
        group
      }), 'Cell view') + z.genes.filter(t => t.n).map(t => b30(dlsc(id, 'cells', {
        gene: t.gene
      }), t.gene + ' cells TSV')).join('') + '</div>';
      function draw() {
        let out = $('#mxMaps');
        out.replaceChildren();
        for (let g of z.genes) {
          let t = el('div');
          out.append(t);
          drawMap(t, z, g, form.elements.metric.value === 'pct');
        }
      }
      form.elements.metric.value = par.get('metric') === 'pct' ? 'pct' : 'mean';
      form.elements.metric.onchange = draw;
      draw();
      if (group !== 'local' && z.genes.some(x => x.n)) {
        const d = await api('expression', {
          ids: id,
          level: group,
          gene: z.genes.filter(g => g.n).map(g => g.gene).join(','),
          limit: 4000
        });
        const a = d.rows.filter(x => +x.id === id).map(r => ({
          ...r,
          row: r.population,
          col: r.gene
        }));
        if (a.length) matrix30($('#mxDot'), a, 'dot', 'mean', 'markers_' + id);
      }
    } catch (x) {
      err30($('#mxMsg'), x);
    }
  }
  async function study(root, t) {
    const idx = t.idx,
      doc = await read('info', {
        idx,
        key: par.get('matrix')
      }),
      d = doc.info,
      p = {
        idx,
        key: d.key
      };
    const mixed47 = d.key === '1842_s6876903bc',
      pool47 = d.key === '1803_main',
      split47 = mixed47 || pool47;
    if (split47) {
      d.pc = [];
      d.notes = mixed47 ? 'GenomeStudio β values (1–35) and BMIQ transformed values (36–100) are analysed separately.' : 'Feature profiles show fragment areas. Group comparisons use log₂(light/heavy) within each pool.';
    }
    const statsOnly = ['statistics', 'group summaries', 'ratios'].includes(d.unit);
    const canCompare = d.assay !== 'sc/snRNA' && ['samples', 'assay columns', 'GSM columns', 'libraries', 'runs', 'sample columns'].includes(d.unit) && d.n >= 6;
    const cols = d.labels.map((label, j) => ({
      n: j + 1,
      label,
      measured: d.qc[j][0],
      nonzero: d.qc[j][1],
      median: d.qc[j][2],
      mean: d.qc[j][3],
      pc1: d.pc[j]?.[0],
      pc2: d.pc[j]?.[1]
    }));
    const assigned = canCompare && d.assay !== 'sc/snRNA' ? await get(ur('/api/matrix44', {
      ...p,
      view: 'groups'
    })) : null;
    const catCols = columnLabels44(assigned, cols),
      catKeys = Object.keys(catCols);
    root.innerHTML = '<div class="bar30"><h2>Study matrices</h2>' + sel('mxSource', 'Data', options(doc.matrices.map(r => [r.key, r.title + ' · ' + fmt(r.m) + ' × ' + fmt(r.n)]))) + '<div class="end30"></div>' + link(p, 'matrix', 'Matrix TSV') + link(p, 'summary', 'Feature TSV') + link(p, 'qc', 'Column TSV') + '</div><p><strong>' + e(d.scale) + '</strong> · ' + fmt(d.m) + ' rows × ' + fmt(d.n) + ' ' + e(d.unit) + '</p>' + (d.notes ? '<p>' + e(d.notes) + '</p>' : '') + '<div class="tabs30" id="mxModes"></div><div id="mxOut"></div>';
    const source = root.querySelector('[name=mxSource]');
    source.value = d.key;
    source.onchange = () => location.href = ur('/assay', {
      idx,
      matrix: source.value
    });
    const out = $('#mxOut'),
      modes = [['feature', 'Feature profiles'], ['qc', 'Sample QC'], ...(d.pc?.length ? [['pc', 'Principal components']] : []), ...(canCompare ? [['contrast', 'Compare groups']] : [])];
    let x = null,
      y = null,
      query = par.get('q') || '',
      seq = 0,
      offset = 0,
      chosen = new Set(),
      draw = 0;
    function choose(r) {
      return '<button data-row="' + r.row + '" type="button">' + e(r.feature) + '</button>';
    }
    function renderRows(rows) {
      return table30(statsOnly ? {
        i: 'Row',
        feature: 'Feature',
        measured: 'Observed'
      } : {
        i: 'Row',
        feature: 'Feature',
        measured: 'Observed',
        nonzero: 'Non-zero',
        mean: 'Mean',
        median: 'Median',
        sd: 'SD',
        q1: 'Q1',
        q3: 'Q3',
        ...(split47 ? {} : {
          pair: 'Compare'
        }),
        ...(canCompare ? {
          add: 'Test'
        } : {})
      }, rows, {
        i: r => r.row + 1,
        feature: choose,
        pair: r => btn(r.row, 'Y'),
        add: r => '<input type="checkbox" aria-label="Include row ' + (r.row + 1) + '" data-check="' + r.row + '" ' + (chosen.has(r.row + 1) ? 'checked' : '') + '>'
      });
    }
    async function profile() {
      if (x == null) return;
      const o = $('#mxProfile'),
        run = ++draw;
      try {
        let z = await read('trace', {
          ...p,
          x,
          y
        });
        if (run !== draw) return;
        const pair = z.features.length > 1,
          coords = z.values;
        o.innerHTML = '<div class="bar30"><h3>' + z.features.map(e).join(' × ') + '</h3>' + b30(ur('/assay', {
          idx,
          matrix: d.key,
          x,
          y,
          q: query
        }), 'Link') + (pair ? '<button id="mxClear">Clear Y</button>' : '') + '</div>' + (pair ? '<p>' + fmt(z.pair.shared) + ' shared columns · Pearson r = ' + disp(z.pair.r) + ' · Spearman ρ = ' + disp(z.pair.rho) + '</p>' : '') + '<div class="mxSplit"><div id="mxProfilePlot"></div><div id="mxProfileTable"></div></div>';
        dots($('#mxProfilePlot'), pair ? coords[0] : cols.map(v => v.n), coords[pair ? 1 : 0], d.labels, pair ? z.features[0] : 'Column index', pair ? z.features[1] : d.scale, d.key + '_signal');
        pages30($('#mxProfileTable'), cols.map((c, i) => ({
          n: c.n,
          column: c.label,
          x: coords[0][i],
          ...(pair ? {
            y: coords[1][i]
          } : {})
        })), {
          n: 'No.',
          column: 'Column',
          x: tip30(z.features[0], 23),
          ...(pair ? {
            y: tip30(z.features[1], 23)
          } : {})
        }, {}, d.key + '_rows_' + z.rows.map(x => x + 1).join('_'), 6);
        if (pair) $('#mxClear').onclick = () => {
          y = null;
          profile();
        };
      } catch (err) {
        err30(o, err);
      }
    }
    async function listing() {
      let r = $('#mxRows'),
        ticket = ++seq;
      try {
        const a = await read('rows', {
          ...p,
          q: query,
          offset
        });
        if (ticket !== seq) return;
        r.innerHTML = '<div class="bar30"><b>' + fmt(a.count) + ' matches</b>' + pager30(a.count, offset / 50, 50) + '</div>' + renderRows(a.rows);
        for (let b of all('[data-page]', r)) b.onclick = () => {
          offset = +b.dataset.page * 50;
          listing();
        };
        for (let b of all('[data-row]', r)) b.onclick = () => {
          x = +b.dataset.row;
          y = null;
          profile();
          $('#mxProfile').scrollIntoView({
            block: 'center'
          });
        };
        for (let b of all('[data-pick]', r)) b.onclick = () => {
          y = +b.dataset.pick;
          profile();
          $('#mxProfile').scrollIntoView({
            block: 'center'
          });
        };
        for (let b of all('[data-check]', r)) b.onchange = () => {
          let j = +b.dataset.check + 1;
          b.checked ? chosen.add(j) : chosen.delete(j);
          text30('#mxChosen', chosen.size ? 'Compare ' + chosen.size + ' rows' : 'Choose test rows');
        };
        if (x == null && a.rows.length) {
          x = a.rows[0].row;
          await profile();
        }
      } catch (err) {
        err30(r, err);
      }
    }
    function show(mode) {
      ++seq;
      ++draw;
      out.replaceChildren();
      for (let b of all('#mxModes a')) b.classList.toggle('on', b.dataset.mode === mode);
      if (mode === 'pc') {
        out.innerHTML = '<p>Column profiles from ' + fmt(d.pc_features) + ' variable features. Points represent the deposited columns.</p><div class="mxSplit"><div><div id="mxPC"></div></div><div id="mxLoads"></div></div>';
        if (catKeys.length) $('#mxPC').insertAdjacentHTML('beforebegin', '<div class="bar30">' + sel('pcgroup44', 'Colour by', opts(Object.entries(catCols))) + '</div>');
        const drawPC = () => {
          const color = $('[name=pcgroup44]')?.value;
          dots($('#mxPC'), cols.map(c => c.pc1), cols.map(c => c.pc2), d.labels, ...d.variance.slice(0, 2).map((v, i) => 'PC' + (i + 1) + ' (' + disp(+(v * 100).toFixed(2)) + '%)'), d.key + '_pca', color ? cols.map(c => c[color]) : []);
        };
        drawPC();
        if (catKeys.length) $('[name=pcgroup44]').onchange = drawPC;
        pages30($('#mxLoads'), d.loadings || [], {
          feature: 'Top loadings',
          pc1: 'PC1',
          pc2: 'PC2'
        }, {
          feature: r => a30(ur('/assay', {
            idx,
            matrix: d.key,
            x: r.row
          }), r.feature)
        }, d.key + '_loadings', 8);
        return;
      }
      if (mode === 'qc') {
        pages30(out, cols, {
          n: 'Column',
          label: 'Source label',
          ...catCols,
          measured: 'Observed',
          nonzero: 'Non-zero',
          median: 'Median',
          mean: 'Mean',
          ...(d.pc?.length ? {
            pc1: 'PC1',
            pc2: 'PC2'
          } : {})
        }, {}, d.key + '_columns');
        return;
      }
      if (mode === 'contrast') {
        if (d.assay !== 'sc/snRNA') {
          window.matrix44(out, p, cols, chosen);
          return;
        }
        out.innerHTML = '<p>Use independent biological samples only. Enter one-based column numbers for two disjoint groups of at least three each. Use comma-separated row numbers or tick features in Feature profiles. Welch’s test uses the displayed scale. The 95% CI refers to A minus B. BH correction covers the selected testable rows.</p>' + '<form class="bar30" id="mxContrast"><label>Group A<input name="a" required placeholder="Column numbers"></label><label>Group B<input name="b" required placeholder="Column numbers"></label><label>Feature rows (up to 250)<input name="rows" required value="' + [...chosen].join(',') + '"></label><button class="primary">Compare</button></form><div id="mxRes"></div><h3>Column key</h3><div id="mxKey"></div>';
        pages30($('#mxKey'), cols, {
          n: 'Column',
          label: 'Label',
          measured: 'Observed'
        }, {}, d.key + '_columns', 10);
        $('#mxContrast').onsubmit = async ev => {
          ev.preventDefault();
          let box = $('#mxRes');
          try {
            let a = Object.fromEntries(new FormData(ev.currentTarget));
            let z = await read('contrast', {
              ...p,
              ...a
            });
            pages30(box, z.rows, {
              row: 'Row',
              feature: 'Feature',
              na: 'n A',
              nb: 'n B',
              a: 'A',
              b: 'B',
              difference: 'A − B',
              lo: 'Lower',
              hi: 'Upper',
              p: 'P',
              q: 'BH q'
            }, {}, d.key + '_contrast');
            box.insertAdjacentHTML('afterbegin', '<p>' + z.rows.length + ' testable rows. Each needs three observed values per group and non-zero standard error.</p>');
          } catch (err) {
            err30(box, err);
          }
        };
        return;
      }
      out.innerHTML = '<form id="mxSearch" class="bar30"><label>Feature name or ID<input type="search" name="q" value="' + e(query) + '"></label><button class="primary">Search</button>' + '' + (canCompare ? '<button id="mxChosen" type="button">' + (chosen.size ? 'Compare ' + chosen.size + ' rows' : 'Choose test rows') + '</button>' : '') + '</form><div id="mxProfile"></div><div id="mxRows"></div>';
      if (canCompare) $('#mxChosen').onclick = () => chosen.size ? show('contrast') : $('#mxRows').scrollIntoView({
        block: 'start'
      });
      $('#mxSearch').onsubmit = ev => {
        ev.preventDefault();
        query = ev.currentTarget.q.value;
        offset = 0;
        x = y = null;
        $('#mxProfile').replaceChildren();
        ++draw;
        listing();
      };
      if (x != null) profile();
      listing();
    }
    if (par.has('x')) {
      x = Number(par.get('x'));
      y = !split47 && par.has('y') ? Number(par.get('y')) : null;
    }
    $('#mxModes').innerHTML = modes.map(([k, v]) => '<a data-mode="' + k + '" href="' + e(ur('/assay', {
      idx,
      matrix: d.key,
      mode: k
    })) + '">' + e(v) + '</a>').join('');
    for (let b of all('#mxModes a')) b.onclick = ev => {
      ev.preventDefault();
      history.replaceState(null, '', b.href);
      show(b.dataset.mode);
    };
    show(modes.find(([k]) => k === par.get('mode'))?.[0] || 'feature');
  }
  async function finder400() {
    start30('Within-donor microarrays', window.himo46.menu('analysis') + '<div class="bar30">' + b30('/analysis', 'All analyses') + '</div>', '<div id="finder400" style="overflow-wrap:anywhere"></div>');
    const root = $('#finder400');
    const add = (p, tag, t, css) => {
      const n = document.createElement(tag);
      if (t != null) n.textContent = t;
      if (css) n.style.cssText = css;
      p.append(n);
      return n;
    };
    const link = (p, t, url) => {
      const l = add(p, 'a', t);
      l.href = url;
      return l;
    };
    const jump = g => {
      const u = new URLSearchParams(location.search),
        q = new URLSearchParams({
          tool: 'paired',
          gene: g
        });
      for (const k of ['kind', 'filter']) if (u.get(k)) q.set(k, u.get(k));
      return '/analysis?' + q;
    };
    const line = 'display:flex;flex-wrap:wrap;gap:.55rem 1rem;align-items:center;margin:.75rem 0';
    const f = add(root, 'form', null, line);
    f.action = '/analysis';
    f.method = 'get';
    const hidden = add(f, 'input');
    hidden.type = 'hidden';
    hidden.name = 'tool';
    hidden.value = 'paired';
    const label = add(f, 'label', 'Gene ', 'font-weight:700');
    const input = add(label, 'input', null, 'width:min(50vw,16em)');
    input.name = 'gene';
    input.maxLength = 64;
    input.required = true;
    input.autocomplete = 'off';
    const submit = add(f, 'button', 'Find');
    submit.className = 'primary';
    for (const g of ['ISG15', 'S100A8', 'GPR84', 'FOXP3']) link(f, g, jump(g));
    let pending;
    const stage = add(root, 'div');
    f.onsubmit = ev => {
      ev.preventDefault();
      history.pushState(null, '', jump(input.value.trim()));
      search();
    };
    root.addEventListener('click', ev => {
      const a = ev.target.closest('a');
      if (!a || ev.ctrlKey || ev.metaKey || ev.altKey || ev.shiftKey || ev.button || !a.getAttribute('href').startsWith('/analysis?tool=paired&gene=')) return;
      ev.preventDefault();
      history.pushState(null, '', a.href);
      search();
    });
    window.addEventListener('popstate', () => {
      if (root.isConnected) search();
    });
    return search();
    async function search() {
      const par = new URLSearchParams(location.search);
      const gene = par.has('gene') ? par.get('gene').trim() : 'ISG15';
      input.value = gene;
      pending?.abort();
      const req = pending = new AbortController();
      stage.replaceChildren();
      const info = add(stage, 'div', 'Loading paired comparisons…');
      info.setAttribute('role', 'status');
      if (!gene || gene.length > 64) {
        info.textContent = 'Enter one gene symbol.';
        return;
      }
      const url = type => '/api/finder400/results.' + type + '?' + new URLSearchParams({
        gene
      });
      let d;
      try {
        const r = await fetch(url('json'), {
          signal: req.signal
        });
        if (!r.ok) {
          info.textContent = r.status === 404 ? 'No gene-level results for this symbol in the 10 paired studies.' : r.status === 400 ? 'Enter one gene symbol.' : 'Could not load comparisons. Select Find to retry.';
          return;
        }
        d = await r.json();
      } catch {
        info.textContent = 'Could not load comparisons. Select Find to retry.';
        return;
      }
      if (req.signal.aborted) return;
      if (d.choices) {
        info.textContent = d.choices.length ? 'Choose a gene for “' + d.alias + '”' : 'No matching gene in the 10 paired studies.';
        const opts = add(stage, 'div', null, line);
        for (const g of d.choices) link(opts, g, jump(g));
        return;
      }
      info.textContent = '';
      info.style.cssText = line;
      add(info, 'strong', d.gene + ' · ' + d.assayed + ' of ' + d.studies.length + ' studies · ' + d.contrasts + ' contrasts', 'font-size:1.13rem');
      link(info, 'All contrasts TSV', url('tsv'));
      const series416 = new Set(["m1039_2156f5bc86cb/ifnk_w12_vs_w0", "m1039_2156f5bc86cb/ifnk_w24_vs_w0", "m1039_2156f5bc86cb/ifnk_w36_vs_w0", "m1039_2156f5bc86cb/pbo_w12_vs_w0", "m1039_2156f5bc86cb/pbo_w24_vs_w0", "m1039_2156f5bc86cb/pbo_w36_vs_w0", "m1445_b341fddec8b9/canakinumab_d3_vs_d1", "m1445_b341fddec8b9/placebo_d3_vs_d1", "m837_fd081e78d384/pbo_iw8_vs_iw0", "m837_fd081e78d384/pbo_pbo_mw44_vs_iw0", "m837_fd081e78d384/pbo_pbo_mw44_vs_iw8", "m837_fd081e78d384/pbo_ust12w_mw44_vs_iw0", "m837_fd081e78d384/pbo_ust12w_mw44_vs_iw8", "m837_fd081e78d384/ust_iw8_vs_iw0", "m837_fd081e78d384/ust_pbo_mw44_vs_iw0", "m837_fd081e78d384/ust_pbo_mw44_vs_iw8", "m837_fd081e78d384/ust_ust12w_mw44_vs_iw0", "m837_fd081e78d384/ust_ust12w_mw44_vs_iw8", "m837_fd081e78d384/ust_ust8w_mw44_vs_iw0", "m837_fd081e78d384/ust_ust8w_mw44_vs_iw8"]),
        chosen416 = [];
      const save416 = add(info, 'button', 'Filtered TSV');
      save416.type = 'button';
      save416.onclick = () => {
        if (!chosen416.length || req.signal.aborted) return;
        const fields = 'gene project scope platform key idx code first_label second_label population kind n paired effect lo hi p q tested method scale original source_url url visits_url baseline_url'.split(' ');
        const val = v => typeof v === 'string' ? (/^[=+@-]/.test(v) ? "'" : '') + v.replace(/[\r\n\t]/g, ' ') : String(v ?? '');
        const rows = chosen416.map(item => fields.map(k => val(item[k])).join('\t'));
        const u = URL.createObjectURL(new Blob([[fields.join('\t'), ...rows, ''].join('\n')], {
          type: 'text/tab-separated-values;charset=utf-8'
        }));
        const a = link(info, '', u);
        a.download = d.gene + '-paired-' + rows.length + '.tsv';
        a.click();
        a.remove();
        setTimeout(() => URL.revokeObjectURL(u), 20000);
      };
      add(stage, 'div', 'First minus second in each study’s units. BH q is adjusted across genes within each contrast. Comparisons can share donors.');
      const controls = add(stage, 'div', null, line);
      const selector = add(controls, 'select', null, 'max-width:100%');
      selector.setAttribute('aria-label', 'Comparison type');
      const types = {
        all: 'All comparisons',
        visit: 'Follow-up',
        day: 'Days',
        biopsy: 'Biopsies',
        skin: 'Skin lesions',
        cell_type: 'Cell populations'
      };
      for (const [k, t] of Object.entries(types)) add(selector, 'option', t).value = k;
      selector.value = Object.hasOwn(types, par.get('kind')) ? par.get('kind') : 'all';
      const term = add(controls, 'input', null, 'max-width:100%;width:min(24em,100%)');
      term.type = 'search';
      term.placeholder = 'Study, disease, treatment or cell type';
      term.setAttribute('aria-label', 'Filter contrasts');
      term.value = (par.get('filter') || '').slice(0, 80);
      term.maxLength = 80;
      const clear = add(controls, 'button', 'Clear filters'),
        count = add(controls, 'strong');
      count.setAttribute('role', 'status');
      const result = add(stage, 'div');
      const fmt = v => Number(v.toPrecision(4)).toString().replace(/^-/, '−');
      const change = v => (v > 0 ? '+' : '') + fmt(v);
      const update = () => {
        const terms = term.value.trim().toLowerCase().split(/\s+/),
          kind = selector.value;
        const u = new URL('/analysis?' + new URLSearchParams({
          tool: 'paired',
          gene: d.gene
        }), location.origin);
        if (kind !== 'all') u.searchParams.set('kind', kind);
        if (term.value) u.searchParams.set('filter', term.value);
        if (location.search !== u.search) history.replaceState(history.state, '', u.pathname + u.search);
        result.replaceChildren();
        let n = 0;
        chosen416.length = 0;
        for (const m of d.studies) {
          const plans = m.plans.filter(t => (kind === 'all' || kind === t.kind) && terms.every(k => [m.project, m.scope, m.platform, t.population, t.first_label, t.second_label, t.code, t.method].join(' ').toLowerCase().includes(k)));
          if (!plans.length) continue;
          n += plans.length;
          const block = add(result, 'section', null, 'border-top:2px solid #205880;margin:1.2rem 0');
          block.dataset.study400 = m.idx;
          const h = add(block, 'div', null, line);
          add(h, 'strong', m.scope, 'font-size:1.15rem');
          link(h, m.project, m.source_url);
          add(h, 'span', m.platform + ' · ' + plans[0].scale);
          for (const t of plans) {
            const row = add(block, 'div', null, 'display:grid;grid-template-columns:repeat(auto-fit,minmax(min(100%,19em),1fr));gap:.3em 1em;align-items:center;padding:.7em .25em;border-top:1px solid #c3d6e7');
            row.dataset.code400 = t.code;
            const l = add(row, 'div');
            link(l, t.first_label + ' − ' + t.second_label, t.url).style.fontWeight = '700';
            add(l, 'div', t.population + ' · ' + t.n + ' pairs');
            const rec416 = {
              ...m,
              ...t,
              gene: d.gene
            };
            chosen416.push(rec416);
            if (series416.has(m.key + '/' + t.code)) {
              const links = add(l, 'div', null, 'display:flex;gap:1rem;flex-wrap:wrap;padding:.2rem 0');
              for (const [key, title] of [['visits', 'Visit series'], ['baseline', 'Baseline']]) {
                const url = t.url + '&open=' + key;
                rec416[key + '_url'] = url;
                link(links, title, url).dataset.open416 = key;
              }
            }
            const mid = add(row, 'div');
            add(mid, 'strong', 'Δ ' + change(t.effect), 'color:' + (t.effect > 0 ? '#a73727' : t.effect < 0 ? '#155a91' : 'inherit'));
            add(mid, 'span', '   95% CI [' + fmt(t.lo) + ', ' + fmt(t.hi) + ']');
            add(mid, 'div', t.method);
            const right = add(row, 'div');
            add(right, 'span', 'P ' + fmt(t.p) + '   ·   ');
            add(right, t.q < .05 ? 'strong' : 'span', 'BH q ' + fmt(t.q));
            add(right, 'div', t.tested.toLocaleString('en') + ' genes tested');
          }
        }
        count.textContent = n + ' of ' + d.contrasts + ' contrasts';
        save416.hidden = n === 0 || n === d.contrasts;
        if (!n) add(result, 'p', 'No matches. Clear filters to see all contrasts.');
        const absent = d.studies.filter(m => !m.plans.length);
        if (absent.length) add(result, 'p', 'No gene-level result for ' + d.gene + ' in ' + absent.map(m => m.project).join(', ') + '.');
      };
      term.oninput = selector.onchange = update;
      clear.onclick = () => {
        term.value = '';
        selector.value = 'all';
        update();
      };
      update();
    }
  }
  async function catalog() {
    if (par.get('tool') === 'paired') return finder400();
    if (par.get('tool') === 'models') {
      await load30('models243');
      return window.models243();
    }
    start30('Study analyses', window.himo46.menu('analysis') + '<div class="bar30">' + b30('/analysis?tool=tissue', 'Compare expression by tissue', 'tissueLink81') + b30('/program-compare', 'Compare programs by disease and tissue') + b30('/analysis?tool=overlap', 'Compare study sources', 'overlapLink141') + b30('/analysis?tool=models', 'Find RNA references', 'references243') + b30('/analysis?tool=paired', 'Within-donor microarrays', 'paired400') + b30('/documentation#examples406', 'Research examples', 'cases406') + '</div>', '<div class="files68"><strong>Reference files</strong>' + a30('/v31/HiMOHub31.xlsx', 'Inventory XLSX') + a30('/v31/methods.tsv', 'Methods') + a30('/v31/matrices.tsv', 'Matrix catalogue') + a30('/v31/coverage.tsv', 'Study index') + '</div><div class="mxBrowse"><nav id="mxIndex"></nav><section><div id="mxIntro"></div><div id="mxProjects"></div></section></div>');
    const tag103 = document.querySelector('meta[name="coverage103"]')?.content;
    const version103 = /^[0-9a-f]{24}$/.test(tag103 || '') ? {
      v69: tag103
    } : {};
    const c = await read('coverage', version103),
      assays = [...new Set(cat.rows.map(x => x.assay))];
    const list = cat.rows.map(t => {
      let id = t.sc,
        sp = products31[t.idx]?.sp ? c.sp[t.project] : null,
        bk = c.bk[t.idx],
        mx = c.mx[t.idx] || [],
        s = c.status[t.idx] || {};
      let info = [];
      if (id != null) info.push(fmt(cat.studies[id].n) + ' profiles', c.sc[id].label);
      if (sp) info.push(fmt(sp.n) + ' spatial ' + (t.assay === 'Spatial protein' ? 'RNA (linked)' : 'maps'));
      if (bk) info.push(bk.label);
      if (mx.length) info.push(mx.length + ' feature ' + (mx.length === 1 ? 'table' : 'tables'));
      if (t.tables.length) info.push(t.tables.length + ' result ' + (t.tables.length === 1 ? 'set' : 'sets'));
      return {
        idx: t.idx,
        registration: 'HI' + String(t.idx + 1).padStart(5, '0'),
        project: t.project,
        assay: t.assay,
        disease: dnames(t),
        tissues: (cat.studies[id]?.tissue || []).join(', '),
        status: s.status || '',
        data: info.join(' · ') || s.status || 'Source only',
        note: s.note || '',
        title: t.title,
        keys: mx.map(x => x.title).join(' ')
      };
    });
    let active = par.get('assay');
    if (!assays.includes(active)) active = 'All assays';
    const nav = ['All assays', ...assays];
    const routing = r => {
      let t = (cat.byId || cat.rows)[r.idx],
        id = t.sc,
        o = products31[r.idx] || {},
        ls = [];
      if (c.status[t.idx]?.status === 'Mirror') ls.push(a30(c.status[t.idx].url, 'Mapped source'));
      if (id != null && (cat.studies[id].contrasts || cat.studies[id].clinical42.multiple)) ls.push(a30(studyURL(id, {
        tab: 'genes'
      }), 'Compare groups'));
      if (id != null) ls.push(a30(studyURL(id), 'UMAP'), a30(studyURL(id, {
        tab: 'markerplots'
      }), 'Marker atlas'), a30(studyURL(id, {
        tab: 'networks'
      }), 'Regulators & signals'));
      if (t.contrast44) ls.push(a30(openContrast44(t), 'Compare groups'));
      if (o.sp) ls.push(a30(ur('/spatial', {
        project: t.project
      }), 'Spatial maps'));
      if (o.bk || o.mx || t.tables.length) ls.push(a30(ur('/assay', {
        idx: t.idx
      }), 'Study analysis'));
      if (!ls.length) ls.push(a30(projectURL(t), 'Study details'));
      return '<div class="mxActions">' + ls.join('') + '</div>';
    };
    const types = unq(list.map(t => t.status)).filter(Boolean);
    const searchable = list.map(r => {
      const record = cat.byId[r.idx];
      return {
        record,
        r,
        text: fold68([r.project, shortid(r.project), r.registration, r.assay, r.disease, r.data, r.tissues, r.title, r.keys, r.note, r.status, ...record.pmid, ...record.platform].join(' '))
      };
    });
    $('#mxIntro').innerHTML = '<div id="studySearch68" class="bar30"><label class="grow30">Search studies<input id="analysisQ68" type="search" placeholder="Accession, disease, tissue or assay"></label>' + sel('scope', 'Result type', opts(types, 'All results')) + b30(ur('/analysis', {
      assay: active === 'All assays' ? '' : active
    }), 'Reset') + '</div>';
    const scopePicker = $('#mxIntro select'),
      term = $('#analysisQ68'),
      results = $('#mxProjects');
    term.value = par.get('q') || '';
    if (types.includes(par.get('scope'))) scopePicker.value = par.get('scope');
    function show68() {
      const scope = scopePicker.value,
        q = term.value.trim(),
        matches = search68(q);
      const next = ur('/analysis', {
        assay: active === 'All assays' ? '' : active,
        scope,
        q
      });
      if (next !== location.pathname + location.search) history.replaceState(null, '', next);
      const found = searchable.filter(t => matches(t.record.codes, t.text)).map(t => t.r);
      $('#mxIndex').innerHTML = nav.map((x, j) => {
        const rows = j ? found.filter(t => t.assay === x) : found;
        const href = ur('/analysis', {
          assay: j ? x : '',
          scope,
          q
        });
        return '<a href="' + e(href) + '" ' + (x === active ? 'class="on" aria-current="page"' : '') + '>' + e(x) + '<b>' + fmt(scope ? rows.filter(t => t.status === scope).length : rows.length) + '</b></a>';
      }).join('');
      const set = found.filter(t => (active === 'All assays' || active === t.assay) && (!scope || scope === t.status));
      pages30($('#mxProjects'), set, {
        project: 'Project',
        ...(active === 'All assays' ? {
          assay: 'Assay'
        } : {}),
        disease: 'Disease',
        data: 'Available results',
        idx: 'Open'
      }, {
        project: r => '<a title="' + e(r.title) + '" href="' + e(projectURL((cat.byId || cat.rows)[r.idx])) + '">' + e(shortid(r.project)) + '</a>',
        data: r => (r.note && r.status !== r.data ? '<b>' + e(r.status) + '</b><br>' : '') + e(r.data) + (r.note ? '<details><summary>Scope</summary>' + e(r.note) + '</details>' : ''),
        idx: routing
      }, 'HiMOHub_analysis', 15);
      const top = results.querySelector('.bar30');
      if (top) {
        top.querySelector('input').remove();
        const summary = top.querySelector('span');
        const unique = new Set(set.map(x => x.project)).size;
        const count = fmt(set.length) + (set.length === 1 ? ' record' : ' records') + ' · ' + fmt(unique) + (unique === 1 ? ' project' : ' projects');
        summary.hidden = true;
        const display = document.createElement('strong');
        display.setAttribute('aria-live', 'polite');
        display.textContent = count;
        top.prepend(display);
      }
    }
    scopePicker.onchange = term.oncompositionend = show68;
    term.oninput = ev => {
      if (!ev.isComposing) show68();
    };
    show68();
  }
  return {
    catalog,
    study,
    atlas
  };
})();
