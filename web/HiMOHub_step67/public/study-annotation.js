(() => {
  'use strict';

  // Redrawing a UMAP replaces the download row. Keep the open panel and its selection.
  const panels = new WeakMap();
  function groupRows(data, id) {
    const clusters = new Map();
    let total = 0;
    for (const [label, type, code, n] of data.rows) {
      if (!Number.isSafeInteger(n) || n < 1) throw Error('Invalid count');
      if (!clusters.has(label)) clusters.set(label, {
        n: 0,
        types: new Map()
      });
      const cluster = clusters.get(label);
      if (!cluster.types.has(type)) cluster.types.set(type, {
        type,
        n: 0,
        subtypes: []
      });
      const group = cluster.types.get(type);
      group.subtypes.push([code, n]);
      group.n += n;
      cluster.n += n;
      total += n;
    }
    if (data.id !== Number(id) || !total || total !== data.n) throw Error('Incomplete counts');
    return clusters;
  }
  function download(data, clusters) {
    const clean = v => String(v).replace(/[\t\r\n]/g, ' ').replace(/^[=+@-]/, "'$&");
    const lines = ['project_id\tproject_type\tatlas_cell_type\tatlas_subtype\tprofiles\tgroup_profiles\tsubtype_percent_of_group'];
    for (const [label, type, code, n] of data.rows) {
      const total = clusters.get(label).n;
      lines.push([data.id, label, type, code, n, total, (100 * n / total).toFixed(6)].map(clean).join('\t'));
    }
    dl('HiMOHub_' + data.id + '_cluster_composition.tsv', lines.join('\n') + '\n');
  }
  function pct(a, n) {
    if (!n) return '—';
    const value = (100 * a / n).toFixed(1);
    if (a < n && value === '100.0') return '&gt;99.9%';
    if (a > 0 && value === '0.0') return '&lt;0.1%';
    return value + '%';
  }
  const genes = val => val ? e(val.split('|').join(', ')) : '—';
  function projectFiles(d) {
    const id = d.id,
      file = (key, title) => `<a href="/v60/${key}/${id}.tsv">${title}</a>`;
    return `<div class="qcFiles60"><b>Download</b>${file('clusters', 'Annotations')}
      <a href="/v60/cells/${id}.tsv.gz">Cell annotation key</a>
      ${d.clusters.some(x => x.support_stats.length) ? file('markers', 'Marker statistics') : ''}
      ${d.clusters.some(x => x.labels.length) ? file('source', 'Original labels') : ''}
      <a href="/documentation#expression">Methods</a></div>`;
  }
  function clusterDetails(r, compact = false) {
    const index = Number(r.code.slice(1)) - 1;
    const link = (tab, name, extra = {}) => a30(studyURL(r.id, {
      tab,
      group: 'local',
      ...extra
    }), name);
    const markerStats = r.support_stats.map(([g, a, b, d]) => `<tr><th scope="row">${e(g)}</th><td>${a.toFixed(1)}%</td><td>${b.toFixed(1)}%</td><td>${d.toFixed(3)}</td></tr>`).join('');
    const source = r.labels.map(([l, n]) => e(l) + ' (' + fmt(n) + ')').join(' · ');
    return `<section class="qcDetail60">
      <div class="qcHead60"><h3>${e(r.atlas)}</h3>
        <div>${compact ? link('clusters', 'Project annotations', {
      cluster: r.code
    }) : link('map', 'UMAP', {
      cluster: r.code
    })}
        ${link('markers', 'Markers', {
      index
    })} ${r.top_markers ? link('expression', 'Expression', {
      gene: r.top_markers.split('|').slice(0, 4).join(',')
    }) : ''}
        ${link('pair', 'Correlation', {
      index: index + 1,
      ...(r.top_markers.includes('|') ? {
        gene: r.top_markers.split('|').slice(0, 2).join(',')
      } : {})
    })}
        ${r.has_rank ? link('gsea', 'GSEA', {
      label: index
    }) + ' ' + link('tf', 'TFs', {
      label: index
    }) : ''}
        ${r.has_cci ? link('cci', 'Communication', {
      sender: index
    }) : ''}</div>
      </div>
      <div class="qcEvidence60">
        <div><h4>Atlas cell type</h4>${e(r.atlas)} · ${fmt(r.atlas_n)} of ${fmt(r.n)} (${pct(r.atlas_n, r.n)})</div>
        <div><h4>Top markers</h4>${genes(r.top_markers)}</div>
        ${source ? `<div><h4>Original study labels</h4>${source}</div>` : ''}
      </div>
      <details><summary>Group metrics${markerStats ? ' and marker detection' : ''}</summary>
        <div class="qcAnchor60">
          <span>Median detected genes <b>${r.median_genes == null ? '—' : fmt(r.median_genes)}</b></span>
          <span>Median mitochondrial fraction <b>${r.median_mt_pct == null ? '—' : r.median_mt_pct.toFixed(2) + '%'}</b></span>
          <span>Leiden landmarks <b>${fmt(r.fit_n)}</b></span><span>Neighbour assignments <b>${fmt(r.extended_n)}</b></span>
        </div>
        ${markerStats ? `<div class="qcScroll60"><table><thead><tr><th>Marker</th><th>Detected in group</th><th>Detected in rest</th><th>Mean difference</th></tr></thead><tbody>${markerStats}</tbody></table></div>` : ''}
      </details>
    </section>`;
  }
  window.clusterAnnotations63 = async function (root, id) {
    const data = await get('/api/cluster-composition?id=' + id);
    const clusters = groupRows(data, id),
      rows = data.clusters;
    const types = [...new Set(rows.map(r => r.atlas))].sort();
    root.innerHTML = `<section class="qc60">
      <div class="qcHead60"><h2>Project cell types</h2>${projectFiles(data)}</div>
      <div class="qcFilter60">
        <select aria-label="Project cell type"><option value="">All cell types</option>${types.map(t => `<option>${e(t)}</option>`).join('')}</select>
        <input type="search" aria-label="Search cell types" placeholder="Gene or cell type">
        <span role="status"></span>
      </div>
      <div class="qcScroll60 qcOverview60"><table><thead><tr><th>Project cell type</th><th>Profiles</th><th>Atlas agreement</th><th>Top markers</th></tr></thead><tbody></tbody></table></div>
      <div class="qcSelected60"></div></section>`;
    const table = root.querySelector('.qcOverview60 tbody'),
      find = root.querySelector('input[type=search]'),
      area = root.querySelector('.qcSelected60');
    const filter = root.querySelector('.qcFilter60 select'),
      count = root.querySelector('.qcFilter60 [role=status]');
    let current = par.get('cluster');
    current = rows.find(r => r.keys.includes(current))?.code || current;
    function select(code) {
      const r = rows.find(x => x.code === code);
      for (const el of table.rows) el.setAttribute('aria-selected', String(!!r && el.dataset.code === code));
      if (!r) {
        area.innerHTML = '';
        return;
      }
      current = code;
      const groups = Array.from(clusters.get(r.label).types.values()).sort((a, b) => b.n - a.n);
      area.innerHTML = `${clusterDetails(r)}<details><summary>Cell types and subtypes</summary>
      <div class="qcScroll60"><table><thead><tr><th>Atlas cell type</th><th>Profiles</th><th>Share</th><th>Subtypes</th></tr></thead><tbody>
      ${groups.map(v => `<tr><th>${e(v.type)}</th><td>${fmt(v.n)}</td><td>${pct(v.n, r.n)}</td><td>${v.subtypes.map(([l, n]) => e(l) + ' (' + fmt(n) + ')').join(' · ')}</td></tr>`).join('')}
      </tbody></table></div></details>`;
      history.replaceState(null, '', studyURL(id, {
        tab: 'clusters',
        group: 'local',
        cluster: code
      }));
    }
    function show() {
      const term = find.value.trim().toLowerCase();
      const visible = rows.filter(r => {
        if (filter.value && r.atlas !== filter.value) return false;
        if (/^[lp]\d+$/.test(term)) return r.code.toLowerCase() === term || r.keys.includes(term.toUpperCase());
        return [r.label, r.top_markers, ...r.labels.map(l => l[0]), ...r.support_stats.map(l => l[0])].join(' ').toLowerCase().includes(term);
      });
      count.textContent = visible.length + ' of ' + rows.length + ' cell types';
      table.innerHTML = visible.map(r => `<tr data-code="${e(r.code)}"><th scope="row"><button type="button">${e(r.atlas)}</button></th>
        <td>${fmt(r.n)}</td><td>${pct(r.atlas_n, r.n)}</td><td>${genes(r.top_markers.split('|').slice(0, 4).join('|'))}</td></tr>`).join('') || '<tr><td colspan="4">No matching cell types</td></tr>';
      select(visible.find(v => v.code === current)?.code || visible[0]?.code);
      const active = table.querySelector('tr[aria-selected=true]');
      if (active) {
        const header = table.parentElement.tHead;
        const height = getComputedStyle(header).position === 'absolute' ? 0 : header.offsetHeight;
        table.parentElement.parentElement.scrollTop = Math.max(0, active.offsetTop - height);
      }
    }
    table.onclick = ev => {
      const row = ev.target.closest('tr[data-code]');
      if (row) select(row.dataset.code);
    };
    find.oninput = filter.onchange = show;
    show();
  };
  function render(body, data, clusters, grid) {
    body.innerHTML = `
      ${projectFiles(data)}
      <div class="cc58-controls">
        <label>Project cell type<select></select></label>
        <span role="status"></span>
        <button type="button">Download all project types (TSV)</button>
      </div>
      <div class="qcBody60"></div><div class="cc58-results">
        <table>
          <thead><tr><th scope="col">Atlas cell type</th><th scope="col">Profiles</th>
            <th scope="col">% of group</th><th scope="col">Atlas subtypes (profiles)</th></tr></thead>
          <tbody></tbody>
        </table>
      </div>`;
    const select = body.querySelector('select');
    for (const label of clusters.keys()) select.add(new Option(clusterLabels65.caption(label), label));
    if (clusters.has(grid.dataset.pickedCluster)) select.value = grid.dataset.pickedCluster;
    body.querySelector('button').onclick = () => download(data, clusters);
    function show() {
      const cluster = clusters.get(select.value);
      const groups = [...cluster.types.values()].sort((a, b) => b.n - a.n);
      body.querySelector('[role=status]').textContent = fmt(cluster.n) + ' of ' + fmt(data.n) + ' profiles · ' + groups.length + (groups.length === 1 ? ' cell type' : ' cell types');
      body.querySelector('.cc58-results table').setAttribute('aria-label', 'Composition of ' + clusterLabels65.caption(select.value));
      body.querySelector('.cc58-results tbody').innerHTML = groups.map(group => {
        const pct = 100 * group.n / cluster.n;
        const share = pct < .01 ? '&lt;0.01%' : pct > 99.99 && pct < 100 ? '&gt;99.99%' : fmt(+pct.toFixed(2)) + '%';
        const subtypes = group.subtypes.map(([code, n]) => '<span>' + e(code) + ' (' + fmt(n) + ')</span>').join(' ');
        return `<tr><th scope="row">${e(group.type)}</th><td>${fmt(group.n)}</td>
          <td><div class="cc58-share"><i aria-hidden="true" style="--share:${pct}%"></i>${share}</div></td>
          <td><div class="cc58-subtypes">${subtypes}</div></td></tr>`;
      }).join('');
      body.querySelector('.cc58-results').scrollTop = 0;
      body.querySelector('.qcBody60').innerHTML = clusterDetails(data.clusters.find(r => r.label === select.value), true);
    }
    select.onchange = show;
    show();
  }
  window.clusterComposition58 = function (grid, id, group, local) {
    const previous = panels.get(grid);
    if (previous && previous.id === id) {
      grid.append(previous.panel);
      return;
    }
    if (previous) previous.panel.remove();
    const panel = document.createElement('details');
    panel.className = 'cluster-composition58';
    panel.innerHTML = '<summary>Project type composition</summary><div></div>';
    const chosen = group === 'local' && local.findIndex(l => l.code === par.get('cluster') || l.keys.includes(par.get('cluster')));
    if (Number.isInteger(chosen) && chosen >= 0) {
      grid.dataset.pickedCluster = local[chosen].label;
      const legend = document.querySelector('#plot .mapkey button[data-i="' + chosen + '"]');
      if (legend) {
        legend.click();
        const list = legend.closest('.mapkey');
        list.scrollTop += legend.getBoundingClientRect().top - list.getBoundingClientRect().top - list.clientHeight / 2;
      }
      panel.open = true;
    }
    const body = panel.lastElementChild;
    let pending = false;
    async function load() {
      if (!panel.open || pending) return;
      pending = true;
      body.innerHTML = '<p role="status">Loading group counts…</p>';
      try {
        const data = await get('/api/cluster-composition?id=' + encodeURIComponent(id));
        render(body, data, groupRows(data, id), grid);
        panel.removeEventListener('toggle', load);
      } catch {
        body.innerHTML = '<p role="alert">Could not load group counts. <button type="button">Retry</button></p>';
        body.querySelector('button').onclick = load;
      } finally {
        pending = false;
      }
    }
    panel.addEventListener('toggle', load);
    panels.set(grid, {
      id,
      panel
    });
    grid.append(panel);
    if (panel.open) load();
  };
})();
