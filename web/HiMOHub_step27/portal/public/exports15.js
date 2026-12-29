'use strict';

const api15 = (view, p = {}) => get('/api/analysis15?' + new URLSearchParams({
  view,
  ...p
}));
let index15;
const load15 = () => index15 ??= api15('census');
function welcome15(body, wrapper) {
  const q = $('#quick'),
    s = el('select', options([['all', 'All records'], ['gene', 'Gene across assays'], ['expression', 'Cell expression'], ['study', 'Studies'], ['program', 'Programs']]));
  s.setAttribute('aria-label', 'Search category');
  q.prepend(s);
  q.addEventListener('submit', ev => {
    if (s.value === 'all') return;
    ev.preventDefault();
    ev.stopImmediatePropagation();
    const val = $('#term').value.trim();
    if (val) location.hash = {
      gene: 'evidence?gene=',
      expression: 'expression?gene=',
      study: 'datasets?q=',
      program: 'landscape?q='
    }[s.value] + enc(val);
  }, true);
  body.querySelector('p').textContent = '23,031,807 cells and nuclei from 260 projects across 60 inflammatory conditions';
  const area = el('section', '<div class="illustr15"></div><div><h2>Within a study</h2><a href="#datasets?id=19&plot=pairs">Matched donors</a><a href="#datasets?id=19&plot=groups">Cell types by sample group</a><a href="#datasets?id=19&plot=proportions">Cell composition</a><a href="#datasets?id=19&plot=enrich">Enrichment</a><a href="#datasets?id=19&plot=signature&group=lineage&gene=STAT1,IFIT1,ISG15,CXCL10">Gene set expression</a></div><div><h2>Across studies</h2><a href="#analysis">Analysis coverage</a><a href="#assays?program=Interferon+response">Program enrichment</a><a href="#assays?key=b1">Compare gene lists</a><a href="#evidence?gene=STAT1">STAT1 in multiple assays</a><a href="#landscape">85 programs by cell type</a></div><div><h2>Research results</h2><a href="#datasets?id=19&plot=tf_de">Donor TF activity</a><a href="#tables?fig=S34">Blood and tissue</a><a href="#tables?fig=S35">Spatial niches</a><a href="#tables?fig=S36">Blood interferon axis</a><a href="#tables?fig=S37">Program coupling</a><a href="#tables?fig=S38">Treatment and tissue</a><a href="#tables?fig=S39">CSF and blood</a><a href="#tables?fig=S40">Independent cohorts</a><a href="#tables?fig=S41">Follow-up and outcomes</a><a href="#download">Download data</a></div>', 'j15');
  wrapper.before(home18(), area);
  const fig = area.querySelector('.illustr15');
  fig.innerHTML = '<a href="#analysis" class="loaded15"><b>260</b> project maps</a><div class="bars15"></div>';
  load15().then(d => {
    fig.querySelector('.bars15').innerHTML = [['tf', 'TF scores'], ['paths', 'Trajectories'], ['genes', 'Donor DE']].map(([k, l]) => {
      let n = d.rows.filter(t => t[k]).length;
      return '<a href="#analysis?show=' + k + '"><span>' + l + '</span><i><b style="width:' + 100 * n / d.rows.length + '%"></b></i><strong>' + n + '</strong></a>';
    }).join('');
  });
}
async function extras15(t, b) {
  const d = await api15('extra', {
    idx: t.idx
  });
  if (!d.rows.length) return;
  const a = b.parentElement;
  if (!a) return;
  const z = a.querySelector('p:nth-of-type(2)');
  if (z && b.id === 'additional') z.remove();
  const m = el('section', '', 'extra15');
  b.before(m);
  explore16(t, m, d.rows);
  const fields = Array.from(new Set(d.rows.flatMap(o => Object.keys(o)))).filter(f => !['idx', 'key', 'assay', 'project'].includes(f));
  const raw = d.rows.some(r => r.file_id);
  const cols = Object.fromEntries(fields.filter(k => k !== 'file_id').map(k => [k, k === 'features' ? 'Feature rows' : k.replaceAll('_', ' ')]));
  for (const r of d.rows) if (r.file_id) r.download = '/feature15/' + r.key + '.npz';
  table15(m, {
    ...(raw ? {
      download: 'Features'
    } : {}),
    ...cols
  }, d.rows, 'project_' + t.idx, {
    download: r => r.download ? '<a href="' + e(r.download) + '">NPZ ↓</a>' : ''
  });
  if (raw) m.append(el('p', 'Each NumPy archive contains the feature labels, number of values, mean, range and population standard deviation.'));
}
async function assay15(target, z) {
  target.replaceChildren();
  target.dataset.key = z.key;
  const d = await api15('table', {
    key: z.key
  });
  if (target.dataset.key !== z.key) return;
  const nums = ['min', '5%', '25%', 'median', '75%', '95%', 'max'];
  target.innerHTML = '<div class="mini15"><b>' + e(d.field.replaceAll('_', ' ')) + '</b>' + nums.map((k, j) => '<span>' + k + ' <strong>' + v15(d.quantiles[j]) + '</strong></span>').join('') + '</div>';
  const sections = [];
  if (d.profile.length) sections.push(['Program ranks', d.profile, {
    name: 'Program',
    rank: 'Mean percentile',
    overlap: 'Mapped',
    size: 'Members',
    genes: 'Measured genes'
  }, 'Within this table, features are collapsed by median for each gene. Percentiles describe the ' + d.field + ' ranking. At least five genes and half of a program must be present. These descriptive ranks are not enrichment P values.']);
  if (d.groups.length) sections.push(['By region or group', d.groups, {
    domain: 'Level',
    name: 'Group',
    n: 'Features',
    median: 'Median',
    ...(d.up != null ? {
      higher: 'Higher (q < 0.05)',
      lower: 'Lower (q < 0.05)'
    } : {})
  }, 'Descriptive summary by source category.']);
  for (const [k, label] of [['positive', 'Higher'], ['negative', 'Lower'], ['top', 'Highest values']]) if (d[k]?.length) sections.push([label, d[k], {
    feature: 'Feature',
    gene: 'Gene',
    value: d.field,
    ...(k !== 'top' ? {
      q: 'BH q'
    } : {})
  }, k === 'top' ? 'Highest values in this table.' : 'Up to 20 features with the lowest adjusted P values in this direction.']);
  for (let [name, rows, cols, note] of sections) {
    let det = el('details', '<summary>' + e(name) + ' (' + fmt(rows.length) + ')</summary><p>' + e(note) + '</p><section></section>', 'extra15');
    target.append(det);
    det.ontoggle = () => {
      if (!det.open || det.dataset.drawn) return;
      det.dataset.drawn = '1';
      table15(det.querySelector('section'), cols, rows, 'table_' + z.key, {
        genes: r => e(r.genes.join(', ')),
        name: r => r.rank ? '<a href="#landscape?q=' + enc(r.name) + '">' + e(r.name) + '</a>' : e(r.name)
      });
    };
  }
}
async function overview15(id, par, epoch15) {
  const ev = id === 'evidence',
    d = await load15();
  if (epoch15 !== epoch) return;
  const study = ev ? [] : d.rows,
    feed = [['groups', 'Sample groups'], ['pairs', 'Matched donors'], ['genes', 'Donor DE'], ['proportions', 'Composition'], ['tf', 'TF scores'], ['tf_de', 'TF contrasts'], ['paths', 'Pseudotime']];
  use(main, '<article class="extra15 full15"><div class="line15"></div><form class="choices15"><label>' + (ev ? 'Gene symbol' : 'Project or disease') + '<input id="find15" type="search" maxlength="60" placeholder="' + (ev ? 'STAT1' : 'Accession or condition') + '"></label><label>' + (ev ? 'Assay' : 'Analysis') + '<select id="group15"></select></label><button>' + (ev ? 'Search' : 'Filter') + '</button><a href="/latest/Study_directory_17.xlsx">Study directory ↓</a></form><p class="explain15"></p><div id="results15"></div></article>');
  const f = $('#find15'),
    s = $('#group15'),
    result = $('#results15'),
    a = $('.line15'),
    form = $('.choices15'),
    msg = $('.explain15');
  if (ev) {
    const ge = el('section', '', 'geneHit15');
    a.after(ge);
    f.value = par.get('gene') || 'STAT1';
    let hits = [],
      gen = '',
      seq = 0;
    const draw = () => {
      let pick = hits.filter(z => !s.value || z.assay === s.value);
      msg.textContent = 'Each value is the median of mapped features for this gene in one result table. Follow the accession for individual estimates and statistics. Minimum variant P values are reported on the −log₁₀ scale. Mapped CpGs use the GPL13534 reference. Separate assays can have different units.';
      table15(result, {
        project: 'Study',
        assay: 'Assay',
        site: 'Site',
        name: 'Analysis',
        column: 'Measure',
        value: 'Value',
        n: 'Mapped features'
      }, pick, gen + '_assays', {
        project: t => '<a href="#assays?key=' + enc(t.key) + '&feature=' + enc(t.assay === 'DNA methylation' ? '' : gen) + '">' + e(t.project) + '</a>'
      });
    };
    const run = async () => {
      let num = ++seq;
      try {
        const resp = await api15('gene', {
          q: f.value
        });
        if (num !== seq) return;
        gen = resp.gene;
        hits = resp.rows;
        const block = el('details', '', 'extra15');
        ge.replaceChildren(block);
        donorSearch15(block, gen).catch(x => block.textContent = x.message);
        history.replaceState(null, '', '#evidence?gene=' + enc(gen));
        const types = [...new Set(hits.map(t => t.assay))].sort();
        s.innerHTML = options([['', 'All ' + types.length + ' assay labels'], ...types.map(k => [k, k])]);
        a.innerHTML = '<b>' + e(gen) + '</b> &nbsp; ' + fmt(new Set(hits.map(v => v.project)).size) + ' projects · ' + fmt(hits.length) + ' result tables <a href="#expression?gene=' + enc(gen) + '">View cell expression →</a>';
        draw();
      } catch (x) {
        msg.textContent = x.message;
      }
    };
    form.onsubmit = z => {
      z.preventDefault();
      run();
    };
    s.onchange = draw;
    await run();
    return;
  }
  const reg = await get('/api/registry');
  if (epoch15 !== epoch) return;
  const dx = Object.fromEntries(reg.codes.map(t => [t.disease_id, t.label]));
  const names = Object.fromEntries(reg.rows.map(t => [t.idx, t.codes.map(c => dx[c]).join(', ')]));
  const pop = [['', 'All cell projects'], ...feed, ['extra', 'Feature and region search']];
  s.innerHTML = options(pop);
  s.value = par.get('show') || '';
  a.innerHTML = feed.concat([['extra', 'Feature & region data']]).map(([k, l]) => '<button type="button" value="' + k + '"><strong>' + (k === 'extra' ? d.extra.length : study.filter(z => z[k]).length) + '</strong>' + l + '</button>').join('');
  function draw() {
    let q = f.value.trim().toLowerCase(),
      v = s.value,
      extra = v === 'extra';
    const data = (extra ? d.extra : study).map(t => ({
      ...t,
      condition: names[t.idx]
    })).filter(t => (extra || !v || t[v]) && (t.project + ' ' + t.condition + ' ' + (t.assay || '')).toLowerCase().includes(q));
    msg.textContent = extra ? 'These processed files have quantitative summaries. Table counts are separate from the differential analysis catalogue.' : 'Numbers in the columns are available models, tests or paths. Cells and nuclei retain the atlas annotation. A dash means no qualified result. Click a number to open the analysis.';
    const link = (t, plot, label) => '<a href="#datasets?id=' + t.idx + '&plot=' + plot + '">' + e(label) + '</a>';
    table15(result, extra ? {
      project: 'Accession',
      condition: 'Condition',
      assay: 'Assay',
      n: 'Files',
      type: 'Summary'
    } : {
      project: 'Accession',
      condition: 'Condition',
      profiles: 'Profiles',
      donors: 'Donor codes',
      groups: 'Groups',
      pairs: 'Matched contrasts',
      genes: 'DE models',
      proportions: 'Proportion tests',
      tf: 'TF scores',
      tf_de: 'TF tests',
      paths: 'Paths'
    }, data, 'study_results', {
      project: r => link(r, 'map', r.project.length > 25 ? r.project.slice(0, 22) + '…' : r.project),
      ...Object.fromEntries(feed.map(([k]) => [k, r => r[k] ? link(r, k === 'paths' ? 'trajectory' : k, fmt(r[k])) : '—']))
    });
    a.querySelectorAll('button').forEach(b => b.classList.toggle('on', b.value === v));
  }
  form.onsubmit = z => {
    z.preventDefault();
    draw();
  };
  s.onchange = f.oninput = draw;
  a.onclick = z => {
    let t = z.target.closest('button');
    if (t) {
      s.value = s.value === t.value ? '' : t.value;
      draw();
    }
  };
  draw();
}
async function donorSearch15(block, gen) {
  block.innerHTML = '<summary>Donor pseudobulk estimates</summary><section></section>';
  const node = block.querySelector('section'),
    z = await api15('effects', {
      q: gen
    });
  if (!block.isConnected) return;
  const rows = z.rows;
  block.firstChild.textContent = 'Donor pseudobulk  ·  ' + fmt(rows.length) + ' models in ' + new Set(rows.map(r => r.project)).size + ' projects';
  if (!rows.length) {
    node.textContent = 'No eligible model contains this symbol.';
    return;
  }
  node.innerHTML = '<div class="choices15"><label>Cell population<select></select></label><label>Project, tissue or comparison<input type="search" placeholder="Filter estimates"></label></div><p>Case minus reference. Click a population for the fitted model. BH q is adjusted across genes within a model. Multiple populations can share donors. Select a cell population to compare effects in a forest plot.</p><div class="effects15"></div><section class="d15"></section>';
  const select = node.querySelector('select'),
    txt = node.querySelector('input'),
    list = node.querySelector('.d15');
  const groups = new Map(rows.map(r => [r.cluster, r.label + ' · ' + r.cluster]));
  select.innerHTML = options([['', 'All populations'], ...Array.from(groups).sort((a, b) => a[1].localeCompare(b[1]))]);
  function draw() {
    const q = txt.value.trim().toLowerCase(),
      sub = rows.filter(r => (!select.value || r.cluster === select.value) && (r.title + ' ' + r.project).toLowerCase().includes(q));
    populationForest15(node.querySelector('.effects15'), select.value ? sub.map(r => ({
      ...r,
      gene: gen
    })) : []);
    table15(list, {
      project: 'Project',
      title: 'Comparison',
      label: 'Population',
      tier: 'Set',
      n_case: 'Cases',
      n_ref: 'Ref.',
      effect: 'log₂ FC',
      lo: 'CI low',
      hi: 'CI high',
      p: 'P',
      q: 'BH q'
    }, sub, gen + '_pseudobulk', {
      label: r => '<a href="#datasets?id=' + r.idx + '&plot=genes&model=' + enc(r.key) + '&gene=' + enc(gen) + '">' + e(r.label) + ' (' + e(r.cluster) + ')</a>',
      project: r => '<a title="' + e(r.project) + '" href="#datasets?id=' + r.idx + '">' + e(r.project.slice(0, 21)) + '</a>'
    });
  }
  select.onchange = txt.oninput = draw;
  draw();
}
function populationForest15(div, rows) {
  div.replaceChildren();
  if (!rows.length) return;
  // Order by source labels, never by significance. Keep the entire selection.
  const r = rows.slice().sort((a, b) => a.case.localeCompare(b.case) || a.tissue.localeCompare(b.tissue) || a.idx - b.idx);
  const box = el('section', '', 'compare15');
  const max = Math.max(.1, ...r.flatMap(z => [Math.abs(z.lo), Math.abs(z.hi)])),
    val = x => 50 + 48 * x / max;
  box.innerHTML = '<div><b>Study and contrast</b><span>−' + v15(max) + ' &nbsp; / &nbsp; 0 &nbsp; / &nbsp; +' + v15(max) + '</span><b>log₂ FC (95% CI)</b><b>BH q</b></div>' + r.map(z => '<div><a href="#datasets?id=' + z.idx + '&plot=genes&model=' + enc(z.key) + '&gene=' + enc(z.gene) + '">' + e(z.title) + ' · ' + e(z.project.slice(0, 18)) + '</a><span><i style="color:' + (z.effect > 0 ? '#b24b38' : '#2568a6') + ';left:' + val(z.lo) + '%;width:' + (val(z.hi) - val(z.lo)) + '%"></i><b style="background:' + (z.effect > 0 ? '#b24b38' : '#2568a6') + ';left:' + val(z.effect) + '%"></b></span><strong>' + v15(z.effect) + ' (' + v15(z.lo) + ', ' + v15(z.hi) + ')</strong><strong>' + v15(z.q) + '</strong></div>').join('');
  div.append(box);
}
