'use strict';

const $ = id => document.getElementById(id);
const api = '/api/validation28';
const topics = {
  modules28: ['Cell coordination', 'Do different cell types share an inflammatory response?', 'In 13 studies held out from program fitting, matched donors showed stronger coordination within the interferon and immediate early responses than across them. Fifteen programs replicated on average. None passed the joint test for all three cell pairs.', ['Module28_screen', 'Module28_atlas', 'Module28_subtypes', 'Module28_index']],
  clinical28: ['Clinical validation', 'Can blood RNA identify microscopic inflammation?', 'Among 131 people in endoscopic remission with both measurements, tissue S100A8/A9 distinguished microscopic activity better than blood RNA (AUROC 0.813 versus 0.532). In 114 with multiple graded biopsies, using the higher of two sampled scores raised the expected AUROC from 0.690 to 0.786.', ['Clinical28_auc', 'Clinical28_budget', 'Clinical28_sampling', 'Clinical28_matched', 'Clinical28_gain', 'Clinical28_regional']],
  endotypes28: ['Inflammatory states', 'Are inflammatory responses discrete or continuous?', 'Across 16 studies with donor information from ten diseases, five continuous axes explained more held-out variation than assigning observations to two through six groups. Explore individual programs, test cohorts and clinical associations.', ['Gradient28_comparison', 'Gradient28_tree', 'Gradient28_cohorts', 'Gradient28_clinical']],
  core28: ['Tissue and treatment', 'What does a change in S100A8/A9 track?', 'Compare tissue-specific associations with epithelial stress and myeloid programs, inspect individual treatment studies, and trace related measurements in blood, protein and spatial data. Read the cohort-specific intervals alongside the pooled results.', ['Transfer28_coupling', 'Transfer28_RNA', 'Transfer28_roster', 'Transfer28_spatial']]
};
const labels = {
  Module28_atlas: 'All 85 programs',
  Clinical28_budget: 'One or two biopsies',
  Clinical28_sampling: 'Biopsy sampling',
  Module28_screen: 'Replication screen',
  Module28_subtypes: 'Subtype pairs',
  Module28_index: 'Study directory',
  Module28_study: 'Source estimates',
  Module28_compare: 'IFN and early responses',
  Module28_arms: 'Program genes',
  Clinical28_auc: 'Discrimination',
  Clinical28_gain: 'Added value',
  Clinical28_regional: 'Regional slopes',
  Clinical28_matched: 'Paired tissue and blood',
  Gradient28_comparison: 'Model comparison',
  Gradient28_tree: 'Program hierarchy',
  Gradient28_cohorts: 'Cohorts',
  Gradient28_clinical: 'Clinical associations',
  Transfer28_coupling: 'Treatment trajectories',
  Transfer28_RNA: 'Treatment contrasts',
  Transfer28_roster: 'Study directory',
  Transfer28_spatial: 'Spatial comparisons'
};
const files = new Map([['Results_28.xlsx', 'Results workbook'], ['MSCCR_replay.zip', 'Reproduce AUROCs']]);
const preferred = {
  Module28_atlas: 'program representatives tissue_q cell_min_q test_q coordination branch genes',
  Clinical28_budget: 'scope group people active one two blood comparator difference lo hi q',
  Clinical28_sampling: 'scope group people one peak blood score comparator difference lo hi q',
  Module28_screen: 'program partition n sources mean_r lower upper p q',
  Module28_subtypes: 'T MonoMac_id first second fold mean_r donor_records sources q',
  Module28_study: 'program fold source tissue partner n mean_r',
  Module28_index: 'source fold tissue partner n cases controls title url',
  Clinical28_auc: 'scope model people active auc lo hi family version',
  Clinical28_gain: 'scope model comparator people gain lo hi q family version',
  Clinical28_matched: 'scope diagnosis people tissue blood gain lo hi q test',
  Gradient28_comparison: 'split model sources n diseases r2 gain lo hi q',
  Transfer28_coupling: 'study tissue subset panel people rho_epi rho_mye difference lo hi q_boot'
};
const pretty = {
  T: 'T cells',
  MonoMac: 'Myeloid cells',
  T_MonoMac: 'T / myeloid',
  T_partner: 'T / third',
  MonoMac_partner: 'Myeloid / third',
  mean_r: 'Mean r',
  auc: 'AUROC',
  r2: 'R²',
  p: 'P',
  p_boot: 'Bootstrap P',
  q_boot: 'Bootstrap q',
  lo: 'Lower',
  hi: 'Upper',
  rho: 'ρ',
  rho_epi: 'Epithelial ρ',
  rho_mye: 'Myeloid ρ',
  lower: 'Lower',
  upper: 'Upper'
};
const urls = new URLSearchParams(location.search);
const label = k => labels[k] || k.slice(k.indexOf('_') + 1).replaceAll('_', ' ').replace(/^./, x => x.toUpperCase());
const el = (tag, s) => {
  let t = document.createElement(tag);
  if (s != null) t.textContent = s;
  return t;
};
function link(txt, url) {
  let a = el('a', txt);
  a.href = url;
  return a;
}
function opts(target, items, sel) {
  $(target).replaceChildren(...items.map(([s, v]) => new Option(s, v)));
  if (items.some(i => i[1] === sel)) $(target).value = sel;
}
function warn(e) {
  $('error').textContent = e.message;
}
async function get(name) {
  const r = await fetch(name);
  if (!r.ok) throw Error('The selected resource is unavailable. Select another table or reload the page.');
  return r.json();
}
function params(values) {
  return new URLSearchParams(Object.entries(values).filter(([, v]) => v)).toString();
}
function fmt(s) {
  if (!/^-?[\d.]+(e[+-]?\d+)?$/i.test(s) || !Number.isFinite(+s) || String(s).length < 8) return s;
  return String(Number(Number(s).toPrecision(5)));
}
let meta,
  sel,
  area,
  page = 1,
  total = 1,
  seq = 0,
  seqR = 0,
  timer,
  field = '',
  value = '';
function address() {
  const qs = params({
    table: sel,
    q: $('search').value,
    field,
    value,
    page: page > 1 ? page : '',
    program: $('program').value,
    omit: $('omit').value
  });
  history.replaceState({}, '', location.pathname + '?' + qs + location.hash);
}
function topic(k, table, init = false) {
  area = k;
  const [, title, story, keys] = topics[k];
  $('headline').textContent = title;
  $('story').textContent = story;
  document.querySelectorAll('#areas button').forEach(b => b.setAttribute('aria-pressed', String(b.id === k)));
  $('shortcuts').replaceChildren(...keys.filter(k => meta.tables[k]).map(k => {
    const b = el('button', label(k));
    b.onclick = () => select(k);
    return b;
  }));
  const tbl = Object.keys(meta.tables).filter(n => meta.tables[n].area === k).sort((a, b) => label(a).localeCompare(label(b)));
  opts('table', tbl.map(n => [label(n) + ' (' + meta.tables[n].count.toLocaleString() + ')', n]));
  select(table || keys[0], init);
}
function select(k, init = false, clear = false) {
  sel = k;
  $('table').value = k;
  field = init ? urls.get('field') || '' : '';
  value = init ? urls.get('value') || '' : '';
  $('search').value = init ? urls.get('q') || '' : '';
  if (k === 'Module28_screen' && !clear && (!init || !urls.has('table'))) {
    field = 'partition';
    value = 'Validation';
  }
  page = init ? Math.max(1, parseInt(urls.get('page') || 1) || 1) : 1;
  $('heads').replaceChildren();
  $('rows').replaceChildren();
  load();
}
async function load() {
  const request = ++seq;
  clearTimeout(timer);
  $('error').textContent = '';
  const qs = params({
    name: sel,
    q: $('search').value,
    field,
    value
  });
  $('download').href = api + '/table.tsv?' + qs;
  $('count').textContent = 'Loading…';
  try {
    const data = await get(api + '/table?' + qs + '&page=' + page);
    if (request !== seq) return;
    const keys = Object.keys(data.options);
    if (!keys.includes(field)) field = '';
    opts('field', [['All columns', ''], ...keys.map(s => [s.replaceAll('_', ' '), s])], field);
    const vs = data.options[field] || [];
    if (!vs.includes(value)) value = '';
    opts('value', [['All values', ''], ...vs.map(s => [s, s])], value);
    $('fWrap').hidden = !keys.length;
    $('vWrap').hidden = !keys.length;
    $('value').disabled = !field;
    const ordered = (preferred[sel] || '').split(' ').filter(x => data.fields.includes(x));
    const columns = [...ordered, ...data.fields.filter(x => !ordered.includes(x))];
    const h = el('tr');
    columns.forEach(k => h.append(el('th', pretty[k] || k.replaceAll('_', ' '))));
    $('heads').replaceChildren(h);
    $('rows').replaceChildren(...data.rows.map(r => {
      const tr = el('tr');
      columns.forEach(k => {
        const td = el('td', fmt(r[k]));
        td.title = r[k];
        if (k === 'program' && area === 'modules28' && meta.programs.includes(r[k])) {
          const jump = el('button', r[k]);
          jump.className = 'jump';
          jump.title = 'Recalculate this program';
          jump.onclick = () => {
            $('program').value = r[k];
            calc('');
            $('recalc').scrollIntoView();
          };
          td.replaceChildren(jump);
        }
        if (k === 'url' && /^https:\/\//.test(r[k])) {
          const dest = link('Original study ↗', r[k]);
          dest.target = '_blank';
          dest.rel = 'noopener noreferrer';
          td.replaceChildren(dest);
        }
        if (td.textContent.length > 47) td.className = 'long';
        tr.append(td);
      });
      return tr;
    }));
    $('grid').scrollTo(0, 0);
    page = data.page;
    total = data.pages;
    $('count').textContent = data.matches.toLocaleString() + (data.matches === 1 ? ' row  ·  Page ' : ' rows  ·  Page ') + page + ' of ' + total;
    $('prev').disabled = page < 2;
    $('next').disabled = page >= total;
    address();
  } catch (e) {
    warn(e);
  }
}
async function calc(omit) {
  const current = ++seqR;
  const qs = params({
    program: $('program').value,
    omit
  });
  try {
    const d = await get(api + '/recalculate?' + qs);
    if (current !== seqR) return;
    opts('omit', [['Keep all studies', ''], ...d.choices.map(s => [s, s])], omit);
    const fixed = x => x.toFixed(3);
    const items = [['Sources', d.sources], ['Donor records', d.records], ['Mean r', fixed(d.mean)], ['95% CI', fixed(d.low) + ' to ' + fixed(d.high)]];
    if (d.ok) items.push(['Two-sided P', d.p.toPrecision(3)], ['BH q', d.q.toPrecision(3)]);else items.push(['Descriptive result', 'Fewer than four sources']);
    $('estimate').replaceChildren(...items.map(([k, s]) => {
      const x = el('div', k);
      x.append(el('b', s));
      return x;
    }));
    $('export').href = api + '/recalculate.tsv?' + qs;
    const h = el('div');
    h.className = 'line';
    const a = el('div');
    a.className = 'axis';
    ['−1', '0', '1'].forEach(x => a.append(el('b', x)));
    h.append(el('b', 'Study'), el('b', 'Site · partner'), a, el('b', 'Mean r'), el('b', 'n'));
    $('plot').replaceChildren(h, ...d.points.sort((a, b) => b.mean_r - a.mean_r).map(j => {
      const x = el('div');
      x.className = 'line';
      const track = el('div'),
        r = +j.mean_r;
      track.className = 'track' + (r < 0 ? ' neg' : '');
      const bar = el('i');
      bar.style.left = Math.min(50, 50 + 50 * r) + '%';
      bar.style.width = Math.abs(50 * r) + '%';
      track.append(bar);
      x.title = j.project + ' · ' + j.tissue + ' · ' + j.partner;
      const source = link(j.source, '/validation28?table=Module28_index&q=' + encodeURIComponent(j.source));
      x.append(source, el('span', j.tissue + ' · ' + j.partner), track, el('span', fixed(r)), el('span', j.n));
      return x;
    }));
    address();
  } catch (e) {
    warn(e);
  }
}
async function init() {
  meta = await get(api);
  for (const [k, t] of Object.entries(topics)) {
    const b = el('button', t[0]);
    b.id = k;
    b.onclick = () => topic(k);
    $('areas').append(b);
  }
  const from = urls.get('table');
  const first = Object.hasOwn(meta.tables, from) ? from : 'Module28_screen';
  topic(meta.tables[first].area, first, true);
  $('table').onchange = () => select($('table').value);
  $('clear').onclick = () => select(sel, false, true);
  $('search').oninput = () => {
    clearTimeout(timer);
    page = 1;
    timer = setTimeout(load, 220);
  };
  $('field').onchange = () => {
    field = $('field').value;
    value = '';
    page = 1;
    load();
  };
  $('value').onchange = () => {
    value = $('value').value;
    page = 1;
    load();
  };
  $('next').onclick = () => {
    if (page < total) {
      page++;
      load();
    }
  };
  $('prev').onclick = () => {
    if (page > 1) {
      page--;
      load();
    }
  };
  opts('program', meta.programs.map(s => [s, s]), urls.get('program') || 'IFN response');
  $('program').onchange = () => calc('');
  $('omit').onchange = () => calc($('omit').value);
  const available = (meta.files || []).filter(f => files.has(f));
  $('files').hidden = !available.length;
  for (const f of available) $('downloads').append(link(files.get(f), '/latest/' + f));
  await calc(urls.get('omit') || '');
  openSection();
}
window.addEventListener('hashchange', openSection);
function openSection() {
  if (/^#fig(?:ure)?s?(?:$|[?/:])/i.test(location.hash)) {
    history.replaceState({}, '', location.pathname + location.search + '#evidence');
    $('evidence').scrollIntoView();
  } else if (location.hash === '#recalc') $('recalc').scrollIntoView();
}
init().catch(warn);
