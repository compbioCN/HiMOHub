(() => {
  'use strict';

  const names = {};
  const sum = (rows, field) => rows.reduce((n, r) => n + r[field], 0);
  const label = k => names[k] || k;
  const url = (path, args) => {
    const params = new URLSearchParams();
    for (const [key, value] of Object.entries(args)) if (value) params.set(key, value);
    return '#' + path + '?' + e(params.toString());
  };
  const link = (href, text, title) => '<a href="' + href + '" title="' + e(title) + '">' + e(text) + '</a>';
  const map = r => url('atlas', {
    lineage: r.lineage,
    clusters: r.cluster
  });
  const dot = color => '<i class="dot58" style="background:' + (/^#[0-9a-f]{6}$/i.test(color) ? color : '#1d507d') + '"></i>';
  const typeLink = r => dot(r.color) + link(map(r), r.type, 'Open cell type on UMAP');
  const clusterLink = r => dot(r.subcolor) + link(map(r), r.name, 'Source clusters ' + r.cluster.split('|').join(', '));
  const markerLink = r => link(url('atlas', {
    tab: 'markers',
    lineage: r.lineage,
    cluster: r.cluster
  }), fmt(r.marker_count), 'Browse marker genes');
  const pct = (x, n) => n ? x * 100 / n : null;
  const bar = (r, key) => {
    const v = r[key];
    if (v === null) return '—';
    return '<span class="bar58"><i><b style="width:' + v + '%"></b></i>' + Number(v.toFixed(3)) + '%</span>';
  };
  let metadata;
  async function readAtlas() {
    const rows = (await data('atlas&grouped=1')).map(r => ({
      ...r,
      n: +r.n,
      cell: +r.cell,
      nucleus: +r.nucleus,
      projects: +r.projects,
      type: r.type,
      genes: [...new Set(r.markers.split('|').map(g => g.trim()).filter(Boolean))]
    }));
    const groups = new Map();
    for (const r of rows) {
      names[r.lineage] = r.type;
      r.marker_count = r.genes.length;
      if (!groups.has(r.lineage)) groups.set(r.lineage, []);
      groups.get(r.lineage).push(r);
    }
    const types = Array.from(groups, ([lineage, items]) => ({
      lineage,
      type: label(lineage),
      color: items[0].color,
      clusters: items.length,
      n: sum(items, 'n'),
      cell: sum(items, 'cell'),
      nucleus: sum(items, 'nucleus'),
      marker_count: new Set(items.flatMap(r => r.genes)).size
    })).sort((a, b) => b.n - a.n);
    return {
      rows,
      types,
      groups
    };
  }
  function markerRows(rows) {
    const genes = new Map();
    for (const r of rows) for (const gene of r.genes) {
      if (!genes.has(gene)) genes.set(gene, []);
      genes.get(gene).push(r);
    }
    return Array.from(genes, ([gene, items]) => ({
      gene,
      cluster_count: items.length,
      clusters: items.map(r => r.name).join('|'),
      source_clusters: items.map(r => r.cluster).join('|'),
      types: [...new Set(items.map(r => r.type))].join(' · '),
      items
    })).sort((a, b) => b.cluster_count - a.cluster_count || a.gene.localeCompare(b.gene, 'en'));
  }
  window.atlasOverview58 = async function (tab, par, token) {
    const root = document.getElementById('view');
    const host = el('section', '', 'overview58 extra15');
    host.dataset.tab = tab;
    host.textContent = 'Loading atlas…';
    root.append(host);
    let meta;
    try {
      meta = await (metadata ??= readAtlas());
    } catch (error) {
      metadata = null;
      if (token === epoch) host.textContent = 'Atlas data unavailable. Reload the page to try again.';
      return;
    }
    if (token !== epoch || !host.isConnected) return;
    const {
      types,
      rows,
      groups
    } = meta;
    const typeOptions = types.map(t => [t.lineage, t.type]).sort((a, b) => a[1].localeCompare(b[1], 'en'));
    const isMarker = tab === 'markers',
      isType = tab === 'types',
      isMix = tab === 'composition';
    const placeholder = isMarker ? 'Find a gene symbol' : isType ? 'Find a cell type' : 'Find a cell type or subtype';
    const allTypes = 'All cell types';
    host.innerHTML = '<div class="filters58">' + (isType ? '' : '<select aria-label="Cell type" name="lineage">' + options([['', allTypes], ...typeOptions]) + '</select>') + (isMarker ? '<select aria-label="Subtype" name="cluster"></select>' : '') + '<input type="search" name="q" aria-label="' + placeholder + '" placeholder="' + placeholder + '" maxlength="100">' + '<button type="button">Reset</button></div><div class="note58"></div><div class="results58"></div>';
    const pick = host.querySelector('[name=lineage]'),
      cluster = host.querySelector('[name=cluster]'),
      search = host.querySelector('input');
    const note = host.querySelector('.note58'),
      out = host.querySelector('.results58');
    const selected = () => pick?.value ? groups.get(pick.value) : rows;
    function syncCluster() {
      if (cluster) cluster.innerHTML = options([['', 'All subtypes'], ...selected().map(r => [r.cluster, r.name])]);
    }
    if (pick && groups.has(par.get('lineage'))) pick.value = par.get('lineage');
    syncCluster();
    if (cluster) cluster.value = selected().find(r => r.cluster === par.get('cluster') || r.cluster.split('|').includes(par.get('cluster')))?.cluster || '';
    search.value = (par.get('q') || '').slice(0, 100);
    function draw(update = true) {
      const q = search.value.trim().toLowerCase();
      if (update) history.replaceState(null, '', '#atlas?' + new URLSearchParams({
        tab,
        ...(pick?.value ? {
          lineage: pick.value
        } : {}),
        ...(cluster?.value ? {
          cluster: cluster.value
        } : {}),
        ...(q ? {
          q: search.value.trim()
        } : {})
      }));
      const within = !!pick?.value,
        current = selected();
      let list,
        fields,
        formats,
        extra = [];
      if (isType) {
        list = types;
        fields = {
          type: 'Cell type',
          clusters: 'Subtypes',
          n: 'Profiles',
          cell: 'Single cells',
          nucleus: 'Single nuclei',
          marker_count: 'Source markers'
        };
        formats = {
          type: typeLink,
          clusters: r => link(url('atlas', {
            tab: 'subtypes',
            lineage: r.lineage
          }), r.clusters, 'Browse subtypes'),
          marker_count: markerLink
        };
        extra = ['lineage'];
        note.textContent = fmt(types.length) + ' cell types · ' + fmt(rows.length) + ' subtypes · ' + fmt(sum(types, 'n')) + ' profiles';
      } else if (isMarker) {
        list = markerRows(cluster.value ? current.filter(r => r.cluster === cluster.value) : current);
        fields = {
          gene: 'Gene',
          cluster_count: 'Subtypes',
          types: 'Cell types',
          clusters: 'Subtype names'
        };
        formats = {
          gene: r => link(url('expression', {
            level: 'cluster',
            gene: r.gene,
            lineage: pick.value
          }), r.gene, 'View gene expression by cluster'),
          clusters: r => r.items.map(s => link(map(s), s.name, 'Open ' + s.name + ' on UMAP')).join(' · ')
        };
        extra = ['source_clusters'];
        note.textContent = 'Annotation markers from the source clusters of each subtype.';
      } else if (isMix) {
        const base = within ? current : types;
        const n = sum(base, 'n'),
          cell = sum(base, 'cell'),
          nucleus = sum(base, 'nucleus');
        list = base.map(r => ({
          ...r,
          profiles_pct: pct(r.n, n),
          cells_pct: pct(r.cell, cell),
          nuclei_pct: pct(r.nucleus, nucleus)
        })).sort((a, b) => b.n - a.n);
        fields = {
          ...(within ? {
            name: 'Subtype'
          } : {
            type: 'Cell type'
          }),
          profiles_pct: 'All profiles',
          cells_pct: 'Single cells',
          nuclei_pct: 'Single nuclei'
        };
        formats = {
          type: typeLink,
          name: clusterLink,
          profiles_pct: r => bar(r, 'profiles_pct'),
          cells_pct: r => bar(r, 'cells_pct'),
          nuclei_pct: r => bar(r, 'nuclei_pct')
        };
        extra = ['cluster', 'lineage', 'n', 'cell', 'nucleus'];
        note.textContent = 'Share within ' + (within ? label(pick.value) : 'the atlas') + ' · ' + fmt(n) + ' profiles · ' + fmt(cell) + ' cells · ' + fmt(nucleus) + ' nuclei';
      } else {
        list = current;
        fields = {
          name: 'Subtype',
          n: 'Profiles',
          cell: 'Single cells',
          nucleus: 'Single nuclei',
          projects: 'Projects',
          marker_count: 'Source markers'
        };
        formats = {
          name: clusterLink,
          marker_count: markerLink,
          projects: r => link(url('atlas', {
            lineage: r.lineage,
            clusters: r.cluster,
            projects: '1'
          }), fmt(r.projects), 'Explore projects with this subtype')
        };
        extra = ['cluster', 'lineage', 'type', 'markers'];
        note.textContent = fmt(current.length) + ' subtypes · ' + fmt(sum(current, 'n')) + ' profiles';
      }
      if (q) list = list.filter(r => isMarker ? r.gene.toLowerCase().includes(q) : [r.name, r.type, r.cluster, r.lineage].filter(Boolean).join(' ').toLowerCase().includes(q));
      table15(out, fields, list, 'atlas_' + tab + (within ? '_' + pick.value : '') + (cluster?.value ? '_' + cluster.value : ''), formats, extra);
      out.querySelector('.export15').disabled = !list.length;
      out.querySelector('.tools15 span').setAttribute('role', 'status');
    }
    if (pick) pick.onchange = () => {
      syncCluster();
      draw();
    };
    if (cluster) cluster.onchange = () => draw();
    search.oninput = () => draw();
    host.querySelector('.filters58 button').onclick = () => {
      if (pick) pick.value = '';
      syncCluster();
      search.value = '';
      draw();
    };
    draw(false);
  };
})();
