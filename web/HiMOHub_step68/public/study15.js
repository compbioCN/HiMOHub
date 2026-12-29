'use strict';

const v15 = x => x == null ? '—' : typeof x === 'number' ? Math.abs(x) < .001 && x !== 0 ? x.toExponential(2) : x.toLocaleString('en-US', {
  maximumFractionDigits: 3
}) : e(x);
function table15(dest, columns, rows, file, opts = {}, exportKeys = []) {
  let pg = 0,
    sort = '',
    dir = -1;
  dest.innerHTML = '<div class="tools15"><span></span><button class="p15">Previous</button><button class="n15">Next</button><button class="export15">Download TSV ↓</button></div><div class="scroll15"><table><thead></thead><tbody></tbody></table></div>';
  const get = s => dest.querySelector(s),
    size = 20;
  get('thead').innerHTML = '<tr>' + Object.entries(columns).map(([k, n]) => '<th><button data-col="' + e(k) + '">' + e(n) + '</button></th>').join('') + '</tr>';
  for (const b of dest.querySelectorAll('th button')) b.onclick = () => {
    const k = b.dataset.col;
    dir = k === sort ? -dir : ['p', 'q', 'q_all', 'label'].includes(k) ? 1 : -1;
    sort = k;
    rows = rows.slice().sort((a, b) => dir * (typeof a[k] === 'number' ? a[k] - b[k] : String(a[k] ?? '').localeCompare(b[k] ?? '')));
    show(0);
  };
  function show(p) {
    pg = p;
    get('.tools15 span').textContent = rows.length ? fmt(pg * size + 1) + '–' + fmt(Math.min(rows.length, (pg + 1) * size)) + ' of ' + fmt(rows.length) : 'No matching results';
    get('.p15').disabled = !pg;
    get('.n15').disabled = (pg + 1) * size >= rows.length;
    get('tbody').innerHTML = rows.slice(pg * size, pg * size + size).map(r => '<tr>' + Object.keys(columns).map(k => '<td class="' + (['effect', 'score', 'delta'].includes(k) ? r[k] < 0 ? 'cold15' : 'hot15' : '') + '">' + (opts[k] ? opts[k](r) : v15(clusterLabels65.table(k, r[k]))) + '</td>').join('') + '</tr>').join('');
  }
  get('.p15').onclick = () => show(pg - 1);
  get('.n15').onclick = () => show(pg + 1);
  const b = get('.export15');
  b.onclick = () => {
    const keys = [...Object.keys(columns), ...exportKeys],
      clean = x => String(x ?? '').replace(/[\r\n\t]/g, ' ').replace(/^([=+@]|-(?![0-9]))/, "'$&"),
      csv = [keys.join('\t'), ...rows.map(r => keys.map(k => clean(r[k])).join('\t'))].join('\n');
    const l = document.createElement('a');
    l.href = URL.createObjectURL(new Blob([csv], {
      type: 'text/tab-separated-values'
    }));
    l.download = 'HiMOHub_' + file + '.tsv';
    l.click();
    setTimeout(() => URL.revokeObjectURL(l.href), 3000);
  };
  show(0);
}
function forest15(rows, label, x = 'effect') {
  if (!rows.length) return '';
  const list = rows.slice(0, 12),
    mag = Math.max(.01, ...list.flatMap(t => [Math.abs(t[x]), Math.abs(t.lo || 0), Math.abs(t.hi || 0)])),
    loc = z => 50 + 47 * z / mag;
  return '<div class="forest15">' + list.map(a => '<div title="' + e(a[label]) + '"><span>' + e(a[label]) + '</span><i><b style="left:' + loc(Math.min(a.lo ?? 0, a[x])) + '%;width:' + Math.max(.25, loc(Math.max(a.hi ?? 0, a[x])) - loc(Math.min(a.lo ?? 0, a[x]))) + '%;background:' + (a[x] > 0 ? '#E05F48' : '#276D9F') + '"></b><em style="left:' + loc(a[x]) + '%;background:' + (a[x] > 0 ? '#E05F48' : '#276D9F') + '"></em></i><strong>' + v15(a[x]) + '</strong>' + (a.q == null ? '' : '<small>q ' + v15(a.q) + '</small>') + '</div>').join('') + '</div>';
}
async function study15(dest, id, view, par) {
  const api = (p, v, args = {}) => get('/api/' + p + '15?' + new URLSearchParams({
    view: v,
    id,
    ...args
  }));
  const cells = (v, a) => api('state', v, a),
    don = (v, a) => api('donor', v, a),
    clinical = ['genes', 'proportions'].includes(view),
    name = 'project_' + id + '_' + view;
  dest.innerHTML = '<div class="choices15"></div><div class="note15"></div><section class="viz15"></section><div class="grid15"></div>';
  const node = k => dest.querySelector('.' + k + '15'),
    grid = node('grid'),
    bar = node('choices'),
    viz = node('viz'),
    note = node('note');
  const fail = t => {
    note.textContent = t;
    grid.replaceChildren();
    viz.replaceChildren();
  };
  function pick(title, pairs) {
    const lab = el('label', e(title) + '<select>' + options(pairs) + '</select>');
    bar.append(lab);
    return lab.querySelector('select');
  }
  function input(title, tip) {
    const lab = el('label', e(title) + '<input placeholder="' + e(tip) + '" maxlength="60">');
    bar.append(lab);
    return lab.querySelector('input');
  }
  let seq = 0;
  const go = f => () => {
    const t = ++seq;
    Promise.resolve(f(() => t === seq)).catch(x => {
      if (t === seq) fail(x.message);
    });
  };
  const info = clinical ? await don('info') : await cells('info');
  if (clinical) {
    const list = info.contrasts.filter(v => view === 'genes' ? v.models.length : v.prop_n);
    if (!list.length) {
      fail(info.reason || 'No eligible donor comparison for this analysis.');
      return;
    }
    const cmp = pick('Donor comparison', list.map((v, i) => [i, v.title + (v.paired ? ' · paired' : '') + ' · ' + (v.tier === 'Step 9' ? 'Primary' : v.tier)]));
    const group = pick(view === 'genes' ? 'Population' : 'Level', []),
      find = view === 'genes' ? input('Gene symbol', 'e.g. STAT1') : null;
    const link = el('a', 'Full result ↓', 'raw15');
    bar.append(link);
    const update = go(async live => {
      let c = list[cmp.value],
        g = group.value;
      if (!g) return;
      const params = view === 'genes' ? {
        model: g
      } : {
        contrast: c.key
      };
      link.href = '/api/donor15.tsv?' + new URLSearchParams({
        id,
        view,
        ...params
      });
      const m = view === 'genes' ? c.models.find(h => h.key === g) : c;
      let result = await don(view, {
        ...params,
        q: find?.value.trim() || '',
        limit: 500
      });
      if (!live()) return;
      const cols = view === 'genes' ? {
        gene: 'Gene',
        mean: 'Average expression',
        effect: 'log₂ FC'
      } : {
        label: 'Population',
        cluster: 'Cluster',
        denominator: 'Denominator',
        n_case: 'N₁',
        n_ref: 'N₂',
        case_mean: c.case + ' (%)',
        ref_mean: c.ref + ' (%)',
        effect: 'Δ (pp)'
      };
      const rows = result.rows.filter(v => find || g === 'both' || g === v.level);
      note.textContent = (c.paired ? 'Paired · ' : '') + c.case + ' (' + m.n_case + ') − ' + c.ref + ' (' + m.n_ref + ') · ' + (m.small ? 'Exploratory, small groups. ' : c.tier === 'Exploratory' ? 'Exploratory comparison. ' : '') + (find ? 'Donor pseudobulk. Model terms · ' + m.adjustment + '. Showing up to 500 of ' + fmt(result.total) + ' matching genes.' : 'Percentage-point differences. Classes use all named cells. Subtypes use their parent class. Donor counts vary by population.');
      viz.innerHTML = '<h3>Leading effects and 95% confidence intervals</h3>' + forest15(rows, find ? 'gene' : 'label');
      table15(grid, {
        ...cols,
        lo: 'CI low',
        hi: 'CI high',
        p: 'P',
        q: 'BH q'
      }, rows, name, {
        gene: r => a30(studyURL(id, {
          tab: 'map',
          gene: r.gene
        }), r.gene)
      });
      viz.dataset.model = g;
      if (find && !find.value.trim()) window.saved63.donor(viz, id, g, find).catch(x => console.warn(x));
    });
    function setup() {
      const c = list[cmp.value];
      group.innerHTML = options(find ? c.models.map(m => [m.key, m.label + ' (' + m.n_case + ' / ' + m.n_ref + ')']) : [['both', 'All populations'], ['class', 'Cell classes'], ['subtype', 'Subtypes']]);
      if (find && mk && c.models.some(m => m.key === mk)) group.value = mk;
      update();
    }
    const mk = par.get('model');
    const selected = list.findIndex(x => x.key === par.get('contrast'));
    if (selected >= 0) cmp.value = String(selected);
    if (find) find.value = par.get('gene') || '';
    if (find && mk) {
      const i = list.findIndex(c => c.models.some(m => m.key === mk));
      if (i >= 0) cmp.value = '' + i;
      find.value = par.get('gene') || '';
    }
    cmp.onchange = setup;
    group.onchange = update;
    if (find) {
      let tm;
      find.oninput = () => {
        clearTimeout(tm);
        tm = setTimeout(update, 250);
      };
    }
    setup();
    return;
  }
  if (view === 'annotation') {
    const s = pick('Grouping', [['local', 'Project cell types'], ['lineage', 'Cell classes'], ['subtype', 'Named subtypes']]);
    const update = go(async live => {
      const d = await cells('annotation', {
        group: s.value
      });
      if (!live()) return;
      const rows = d.rows.map(r => ({
        ...r,
        share: r.lineage_purity * 100,
        frac: r.subtype_purity * 100,
        top3: r.subtypes?.map(z => z.label + ' ' + v15(z.fraction * 100) + '%').join(' · ')
      }));
      note.textContent = 'Markers are ranked within this project.';
      table15(grid, s.value === 'local' ? {
        label: 'Project cell type',
        n: 'Profiles',
        lineage: 'Leading class',
        share: 'Share (%)',
        subtype: 'Leading subtype',
        frac: 'Share (%)',
        markers: 'Group markers',
        top3: 'Top three subtypes'
      } : {
        label: 'Cell identity',
        n: 'Profiles',
        markers: 'Markers',
        comparison: 'Reference'
      }, rows, name);
    });
    s.onchange = update;
    update();
    return;
  }
  if (view === 'tf' || view === 'tf_de') {
    const de = view === 'tf_de',
      menu = info.tf_de?.menu || [];
    if (de && !menu.length || !de && !info.tf.available) {
      fail(de ? 'No donor-level TF model is available for this study. See TF scores for descriptive comparisons.' : 'This project does not have sufficiently large comparison groups.');
      return;
    }
    const cmp = de ? pick('Donor comparison', menu.map((v, i) => [i, v.tissue + ' · ' + v.case + ' vs ' + v.ref])) : null;
    const g = pick(de ? 'Cell population' : 'Group by', de ? [] : [['lineage', 'Cell class'], ['subtype', 'Subtype'], ['local', 'Project cell types']]),
      q = input('TF or group', 'e.g. STAT1');
    const update = go(async live => {
      let args = de ? {
        cid: menu[cmp.value].cid,
        cluster: g.value
      } : {
        group: g.value
      };
      const d = await cells(view, {
        ...args,
        limit: 50000
      });
      if (!live()) return;
      const rows = d.rows.filter(v => (v.tf + ' ' + v.label).toUpperCase().includes(q.value.trim().toUpperCase()));
      const sorted = rows.map(v => ({
        ...v,
        full: v.tf + ' · ' + clusterLabels65.caption(v.label)
      })).sort((a, b) => de ? a.q - b.q : Math.abs(b.score) - Math.abs(a.score));
      note.textContent = de ? 'Donor-level case minus reference TF activity. BH q is adjusted within this model.' : 'Signed DoRothEA A/B regulons. The score is a target-set t statistic relative to other cells in the study. It describes regulatory activity without a donor-level test.';
      viz.innerHTML = '<h3>' + (de ? 'Estimated activity differences and 95% confidence intervals' : 'Strongest relative scores') + '</h3>' + forest15(sorted, 'full', de ? 'effect' : 'score');
      table15(grid, de ? {
        tf: 'Factor',
        targets: 'Targets',
        n_case: 'Group 1',
        n_ref: 'Group 2',
        effect: 'Δ activity',
        lo: 'CI low',
        hi: 'CI high',
        p: 'P',
        q: 'BH q',
        q_all: 'Global q'
      } : {
        tf: 'Factor',
        label: 'Group',
        n: 'Profiles',
        score: 'Score',
        targets: 'Used targets',
        total: 'Network',
        genes: 'Regulon'
      }, sorted, name, {
        genes: r => '<details><summary>View genes</summary>' + e(r.genes) + '</details>'
      });
    });
    function fill() {
      if (de) g.innerHTML = options(menu[cmp.value].clusters.map(v => [v.cluster, v.label]));
      update();
    }
    if (de) cmp.onchange = fill;
    g.onchange = update;
    let tm;
    q.oninput = () => {
      clearTimeout(tm);
      tm = setTimeout(update, 230);
    };
    fill();
    return;
  }
  if (view === 'trajectory') {
    if (!info.paths.length) {
      fail('No trajectory passed the endpoint and connectivity checks. ' + info.reasons.map(x => x.reason + ' (' + x.count + ')').join(' · '));
      return;
    }
    const path = pick('State axis', info.paths.map(p => [p.key, p.name + ' · ' + p.tissue + ' · ' + p.modality + ' · n = ' + fmt(p.n)])),
      gene = input('Gene', 'e.g. CD14');
    let submit = el('button', 'Show expression');
    bar.append(submit);
    const update = go(async live => {
      const d = await cells('trajectory', {
        key: path.value,
        gene: gene.value.trim().toUpperCase()
      });
      if (!live()) return;
      note.textContent = clusterLabels65.caption(d.root) + ' → ' + clusterLabels65.caption(d.end) + ' · ' + fmt(d.n) + ' profiles · relative PCA graph distance · no time or fate inference';
      viz.innerHTML = '<div class="traj15"><div><h3>Relative pseudotime</h3><canvas width="950" height="620"></canvas><div class="time15"><span>0</span><i></i><span>1</span></div></div><div><h3>Expression along the axis</h3><div class="curve15"></div><p>' + e('Start · ' + d.start_genes.join(', ')) + '<br>' + e('End · ' + d.end_genes.join(', ')) + '</p></div></div>';
      const ctx = viz.querySelector('canvas').getContext('2d'),
        norm = a => {
          const l = Math.min(...a),
            h = Math.max(...a);
          return x => (x - l) / Math.max(1e-9, h - l);
        },
        nx = norm(d.x),
        ny = norm(d.y);
      d.x.forEach((x, i) => {
        const t = d.time[i];
        ctx.fillStyle = HimoPalette.gradient(t);
        ctx.globalAlpha = .71;
        ctx.beginPath();
        ctx.arc(24 + 900 * nx(x), 595 - 565 * ny(d.y[i]), 3, 0, 7);
        ctx.fill();
      });
      if (d.colors && Array.isArray(d.label) && d.label.length === d.x.length) {
        const panel = viz.querySelector('.traj15>div'),
          heading = panel.querySelector('h3'),
          scale = panel.querySelector('.time15');
        const toggle = el('button', 'Show cell groups'),
          legend = el('div');
        toggle.type = 'button';
        const counts = new Map();
        d.label.forEach(s => counts.set(s, (counts.get(s) || 0) + 1));
        legend.innerHTML = [...counts.entries()].sort((a, b) => b[1] - a[1]).map(([s, n]) => '<div><span style="display:inline-block;width:10px;height:10px;border-radius:50%;margin-right:6px;background:' + e(d.colors[s]) + '"></span>' + e(s) + ' (' + fmt(n) + ')</div>').join('');
        legend.hidden = true;
        toggle.onclick = () => {
          const grouped = legend.hidden;
          legend.hidden = !grouped;
          scale.style.display = grouped ? 'none' : '';
          heading.textContent = grouped ? 'Cell groups · ' + fmt(d.label.length) + ' shown' : 'Relative pseudotime';
          toggle.textContent = grouped ? 'Show pseudotime' : 'Show cell groups';
          ctx.clearRect(0, 0, 950, 620);
          d.x.forEach((x, i) => {
            ctx.fillStyle = grouped ? d.colors[d.label[i]] : HimoPalette.gradient(d.time[i]);
            ctx.globalAlpha = .71;
            ctx.beginPath();
            ctx.arc(24 + 900 * nx(x), 595 - 565 * ny(d.y[i]), 3, 0, 7);
            ctx.fill();
          });
        };
        panel.append(toggle, legend);
      }
      const sets = [['start_score', 'Start', '#726BAE'], ['end_score', 'End', '#EA945A']];
      if (d.bins.some(z => z.mean != null)) sets.push(['mean', gene.value.toUpperCase(), '#60A897']);
      const high = Math.max(.01, ...d.bins.flatMap(r => sets.map(([k]) => r[k] || 0)));
      viz.querySelector('.curve15').innerHTML = '<svg viewBox="0 0 470 307" width="100%">' + [0, .25, .5, .75, 1].map(x => '<path d="M52 ' + (240 - 199 * x) + 'h390" stroke="#dee6ef"/><text x="43" text-anchor="end" y="' + (245 - 199 * x) + '">' + (high * x).toFixed(2) + '</text><text x="' + (52 + 390 * x) + '" y="265" text-anchor="middle">' + x + '</text>').join('') + window.plotFrame61.svg(52, 37, 390, 203) + sets.map(([k, title, color], j) => '<text x="' + (55 + j * 129) + '" y="22" fill="' + color + '" font-weight="bold">' + e(title) + '</text><polyline fill="none" stroke="' + color + '" stroke-width="3" points="' + d.bins.filter(z => z[k] != null).map(z => 52 + 390 * z.time + ',' + (240 - 199 * z[k] / high)).join(' ') + '"/>').join('') + '<text x="248" y="296" text-anchor="middle">Relative pseudotime</text></svg>';
      table15(grid, {
        bin: 'Bin',
        n: 'Profiles',
        time: 'Pseudotime',
        start_score: 'Start score',
        end_score: 'End score',
        ...(sets.length === 3 ? {
          mean: gene.value.toUpperCase(),
          measured: 'Measured'
        } : {})
      }, d.bins, name);
    });
    submit.onclick = path.onchange = update;
    gene.onkeydown = z => {
      if (z.key === 'Enter') update();
    };
    update();
  }
}
