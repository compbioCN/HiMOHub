'use strict';

const api17 = (view, params = {}) => get('/api/results17?' + new URLSearchParams({
  view,
  ...params
}));
const stratum17 = g => [g.tissue, g.disease, g.reference.replaceAll('_', ' '), g.modality === 'cell' ? 'scRNA' : 'snRNA', g.inflammation, g.treatment].filter(k => k && !['Not reported', 'None', 'unassigned'].includes(k)).join(' · ');
async function donors17(host, id, view, par) {
  host.innerHTML = '<div class="choices15"></div><p class="meta17"></p><div class="chart17"></div><section class="results17"></section>';
  const pick = k => host.querySelector('.' + k),
    bar = pick('choices15'),
    note = pick('meta17'),
    chart = pick('chart17'),
    tab = pick('results17');
  const add = (name, label, code) => {
    const a = el('label', e(label) + code);
    bar.append(a);
    a.lastElementChild.setAttribute('name', name);
    return a.lastElementChild;
  };
  const list = (n, l, items) => add(n, l, '<select>' + options(items) + '</select>');
  const msg = e => {
    note.textContent = e.message || e;
    chart.replaceChildren();
    tab.replaceChildren();
  };
  let d;
  try {
    d = await api17('groups', {
      id
    });
  } catch (e) {
    msg(e);
    return;
  }
  const group = g => stratum17(d.groups[g]);
  let seq = 0;
  if (view === 'pairs') {
    if (!d.contrasts.length) {
      msg('This study has no comparison with five shared donor codes and enough profiles in each group. Open Sample groups for descriptive results.');
      return;
    }
    const cmp = list('comparison', 'Group A versus group B', d.contrasts.map((a, i) => [i, group(a.a) + '  /  ' + group(a.b)]));
    const level = list('level', 'Measurement', [['lineage', 'Cell fraction'], ['subtype', 'Subtype fraction'], ['program', 'Program activity']]);
    const filter = add('filter', 'Filter', '<input type="search" placeholder="Population or program">');
    let z;
    const show = () => {
      if (!z) return;
      const type = level.value,
        prop = type !== 'program';
      const rows = z.rows.filter(v => v.level === type && (v.population + ' ' + v.measure + ' ' + v.parent).toLowerCase().includes(filter.value.toLowerCase().trim()));
      note.textContent = 'A · ' + group(z.a) + '     |     B · ' + group(z.b) + '     |     ' + z.donors + ' donor codes in common';
      const measure = prop ? 'percentage points' : 'mean log expression';
      chart.innerHTML = rows.length ? '<h3>Paired difference in ' + measure + ' (A − B)</h3>' + forest15(rows.map(r => ({
        ...r,
        display: prop ? r.population : r.population + ' · ' + r.measure
      })), 'display', 'delta') : '';
      table15(tab, {
        population: 'Population',
        ...(type === 'subtype' ? {
          parent: 'Parent'
        } : {}),
        ...(prop ? {} : {
          measure: 'Program'
        }),
        pairs: 'Pairs',
        a: 'Mean A',
        b: 'Mean B',
        delta: 'A − B',
        lo: 'CI low',
        hi: 'CI high',
        p: 'P',
        q: 'BH q',
        q_global: 'Global q'
      }, rows.map(r => ({
        ...r,
        groupA: group(z.a),
        groupB: group(z.b)
      })), 'paired_' + id + '_' + z.a + '_' + z.b + '_' + type, {}, ['groupA', 'groupB']);
    };
    async function update() {
      let k = ++seq;
      try {
        let u = await api17('pairs', {
          id,
          comparison: cmp.value
        });
        if (k !== seq) return;
        z = u;
        filter.value = '';
        if (!z.rows.some(v => v.level === level.value)) level.value = z.rows[0].level;
        show();
      } catch (e) {
        msg(e);
      }
    }
    cmp.onchange = update;
    level.onchange = filter.oninput = show;
    const live = el('details', '', 'recalc17 extra15');
    live.innerHTML = '<summary>Test genes or a program in matched donors</summary><form class="choices15"><label>Population level<select name="unit">' + options([['lineage', 'Cell type'], ['subtype', 'Subtype']]) + '</select></label><label>Score<select name="score">' + options([['', 'Selected genes'], ...d.programs.map(t => [t, t])]) + '</select></label><label>Genes<input name="genes" maxlength="175" placeholder="1 to 8 symbols" value="STAT1, IFIT1"></label><button class="btn">Calculate</button></form><p></p><section></section>';
    host.insertBefore(live, chart);
    const form = live.querySelector('form'),
      f = form.elements,
      stat = live.querySelector('p'),
      listOut = live.querySelector('section');
    let run = 0;
    const reset = () => {
      run++;
      stat.textContent = 'Each donor contributes the mean log expression in each population. At least five pairs and 20 profiles per side are required. BH q covers all populations tested in this query.';
      listOut.replaceChildren();
      f.genes.parentElement.hidden = !!f.score.value;
    };
    reset();
    cmp.addEventListener('change', reset);
    form.oninput = reset;
    form.onchange = reset;
    form.onsubmit = async ev => {
      ev.preventDefault();
      reset();
      const k = ++run;
      try {
        stat.textContent = 'Calculating paired effects…';
        const res = await api17('recalculate', {
          id,
          comparison: cmp.value,
          level: f.unit.value,
          ...(f.score.value ? {
            program: f.score.value
          } : {
            gene: f.genes.value
          })
        });
        if (k !== run) return;
        stat.textContent = 'Measured genes · ' + res.genes.join(', ') + (res.rows.length ? ' · Two-sided paired t test with BH correction across populations in this query. 95% intervals for A − B.' : ' · No variable comparison with at least five eligible pairs and 20 measured cells or nuclei per side.');
        if (res.rows.length) table15(listOut, {
          population: 'Population',
          parent: 'Parent',
          measure: 'Measure',
          pairs: 'Pairs',
          a: 'Mean A',
          b: 'Mean B',
          delta: 'A − B',
          lo: 'CI low',
          hi: 'CI high',
          p: 'P',
          q: 'Query q'
        }, res.rows.map(r => ({
          ...r,
          groupA: group(res.a),
          groupB: group(res.b)
        })), 'matched_expression_' + id + '_' + res.a + '_' + res.b, {}, ['groupA', 'groupB']);
      } catch (e) {
        if (k === run) stat.textContent = e.message;
      }
    };
    host.append(el('details', '<summary>Pairing and statistics</summary><p>Donors are linked within one study and one technology. A shared donor code does not guarantee matched visits or anatomical sites. Repeated observations within a stratum are pooled. Fractions require 30 profiles in each denominator, and program means require 20 cells of that class on each side. We report two-sided paired t tests and 95% intervals for at least five pairs with variable differences. BH q covers all tests in this comparison. Global q covers all study pairs. The plot shows up to 12 rows ranked by P.</p>'));
    await update();
    return;
  }
  const g = list('stratum', 'Sample group', d.groups.map(a => [a.group, stratum17(a) + ' (' + fmt(a.profiles) + ')']));
  const level = list('level', 'Population', [['lineage', 'Cell type'], ['subtype', 'Subtype']]);
  const mode = list('score', 'Measurement', [['', 'Composition'], ['genes', 'Selected genes'], ...d.programs.map(t => [t, t])]);
  const min = list('minimum', 'Min. profiles', [5, 10, 20, 30, 50, 100].map(a => [a, a]));
  min.value = '30';
  const gene = add('genes', 'Genes', '<input type="text" maxlength="175" placeholder="1 to 8 symbols">');
  gene.value = par.get('gene') || 'STAT1, IFIT1';
  const submit = el('button', 'Calculate', 'btn');
  bar.append(submit);
  const search = add('filter', 'Filter', '<input type="search" placeholder="Cell type">');
  let result;
  function draw() {
    if (!result) return;
    const item = d.groups[Number(g.value)],
      p = mode.value === '',
      rows = result.rows.filter(v => v.stratum === item.group && (v.population + ' ' + v.parent).toLowerCase().includes(search.value.trim().toLowerCase()));
    note.textContent = fmt(item.profiles) + ' profiles · ' + fmt(item.linked) + ' linked to ' + fmt(item.donors) + ' donor codes';
    const best = rows.filter(r => r.median != null).sort((a, b) => b.median - a.median).slice(0, 14);
    const max = Math.max(.00001, ...best.map(r => r.p75));
    chart.innerHTML = best.length ? '<h3>' + e(result.title) + ' · donor median and interquartile range</h3><div class="range17">' + best.map(r => '<div><span>' + e(r.population) + '</span><i><b style="left:' + r.p25 * 100 / max + '%;width:' + (r.p75 - r.p25) * 100 / max + '%"></b><em style="left:' + r.median * 100 / max + '%"></em></i><strong>' + v15(r.median) + '</strong><span>n = ' + r.eligible + '</span></div>').join('') + '</div>' : rows.length ? '<p>Only pooled values are available for this selection. Donor summaries require three eligible donor codes.</p>' : '<p>No measured profiles match the selection.</p>';
    table15(tab, {
      group: 'Group',
      population: 'Population',
      parent: 'Parent',
      measure: 'Measure',
      denominator: p ? 'Denominator' : 'Profiles',
      pooled: 'Pooled',
      eligible: 'Donors',
      median: 'Median',
      p25: 'P25',
      p75: 'P75'
    }, rows.map(r => ({
      ...r,
      group: stratum17(item),
      measure: result.title
    })), 'donors_' + id + '_' + g.value + '_' + level.value);
  }
  async function calc() {
    const isGene = mode.value === 'genes';
    gene.parentNode.hidden = submit.hidden = !isGene;
    const k = ++seq;
    result = null;
    if (isGene && !gene.value.trim()) {
      msg('Enter one to eight symbols.');
      return;
    }
    msg('Reading this study…');
    try {
      const next = await api17('strata', {
        id,
        level: level.value,
        minimum: min.value,
        ...(isGene ? {
          gene: gene.value
        } : {
          program: mode.value
        })
      });
      if (k !== seq) return;
      result = next;
      draw();
    } catch (e) {
      if (k === seq) msg(e);
    }
  }
  g.onchange = search.oninput = draw;
  level.onchange = mode.onchange = min.onchange = submit.onclick = calc;
  gene.onkeydown = ev => {
    if (ev.key === 'Enter') calc();
  };
  host.append(el('details', '<summary>Units and denominators</summary><p>Pooled values include all eligible profiles. Each donor contributes one value to the median. The minimum applies to the denominator in each donor. Cell fractions use all named profiles. Subtype fractions use the parent cell type. Expression is averaged over cells with every selected gene measured. Atlas programs require at least 80% of genes in every study unit. The plot shows up to 14 populations. Tissue and inflammation annotations follow the study grouping, including site labels assigned to matched blood.</p>'));
  await calc();
}
function molecular17(dest, z) {
  let box = dest.querySelector('.mol17');
  if (!box) {
    box = el('details', '', 'mol17 extra15');
    dest.querySelector('.a14bar').after(box);
  }
  box.innerHTML = '<summary>Feature list and enrichment</summary><form class="choices15"><label>Exact labels<input type="text" maxlength="700" placeholder="Comma-separated identifiers"></label><button class="btn">Compare</button></form><p></p><section class="list17"></section><section class="path17"></section>';
  const form = box.querySelector('form'),
    input = form.querySelector('input'),
    note = box.querySelector('p'),
    content = box.querySelector('.path17'),
    results = box.querySelector('.list17');
  form.onsubmit = async ev => {
    ev.preventDefault();
    results.replaceChildren();
    try {
      const d = await api17('compare', {
        key: z.key,
        q: input.value
      });
      note.textContent = 'Fields · ' + d.labels.join(', ') + (d.missing.length ? '    |    Not found · ' + d.missing.join(', ') : '');
      if (d.rows.length) table15(results, Object.fromEntries(Object.keys(d.rows[0]).map(s => [s, s.replaceAll('_', ' ')])), d.rows, 'selection_' + z.key);
    } catch (e) {
      note.textContent = e.message;
    }
  };
  let loaded = false;
  async function ask() {
    if (loaded || !box.open) return;
    loaded = true;
    try {
      const d = await api17('ora', {
        key: z.key
      });
      if (!d.rows.length) {
        content.textContent = 'This table has no eligible directional gene set test.';
        return;
      }
      content.innerHTML = '<h3>Program enrichment</h3><p>One-sided hypergeometric tests by direction. Only unique, mapped genes with finite effects and adjusted P values enter the background. BH adjustment spans both directions and all eligible programs in this result table.</p><section></section>';
      table15(content.querySelector('section'), {
        program: 'Program',
        direction: 'Direction',
        overlap: 'Observed',
        expected: 'Expected',
        measured: 'Program genes',
        hits: 'DE genes',
        tested: 'Background',
        p: 'P',
        q: 'BH q',
        genes: 'Shared genes'
      }, d.rows, 'enrichment_' + z.key);
    } catch (e) {
      content.textContent = e.message;
    }
  }
  box.ontoggle = ask;
  ask();
}
async function cross17(par, token) {
  const [names, reg] = await Promise.all([api17('catalog'), get('/api/registry')]);
  if (token !== epoch) return;
  const dx = Object.fromEntries(reg.codes.map(d => [d.disease_id, d.label]));
  use(main, '<article class="extra15 full15 cross17"><div class="bar"><a href="#assays">All molecular studies</a><a href="#analysis?show=pairs">Matched donors</a><a href="#landscape">Atlas programs</a></div><h2>Program enrichment by study</h2><div class="choices15"><label>Program<select name="program">' + options(names.map(v => [v, v])) + '</select></label><label>Assay<select name="assay"></select></label><label>Direction<select name="direction">' + options([['', 'Both'], ['Up', 'Up'], ['Down', 'Down']]) + '</select></label><label>Filter<input name="filter" type="search" placeholder="Accession, tissue or gene"></label></div><p id="match17"></p><section id="cross17"></section><details><summary>Gene sets and statistical tests</summary><p>Each test compares one atlas program with the genes increased or decreased in a study contrast. The background contains only uniquely mapped genes with finite effects and adjusted P values. At least five program genes must be measured. A one-sided hypergeometric test uses genes passing q &lt; 0.05 in the study. Table q covers both directions and all programs in the result table. Global q covers all 139,308 tests. Rows may share participants. Open the accession for original estimates and units.</p></details></article>');
  const field = k => main.querySelector('[name="' + k + '"]'),
    prog = field('program'),
    kind = field('assay'),
    dir = field('direction'),
    search = field('filter');
  prog.value = names.includes(par.get('program')) ? par.get('program') : 'Interferon response';
  search.value = par.get('q') || '';
  dir.value = par.get('direction') || '';
  let rows = [],
    seq = 0;
  function show() {
    if (token !== epoch) return;
    const q = search.value.trim().toLowerCase(),
      v = rows.filter(r => (!kind.value || r.assay === kind.value) && (!dir.value || r.direction === dir.value) && (!q || [r.project, r.site, r.diagnosis, r.name, r.genes].join(' ').toLowerCase().includes(q)));
    $('#match17').textContent = fmt(new Set(v.map(r => r.project)).size) + ' projects · ' + fmt(new Set(v.map(r => r.key)).size) + ' result tables · ' + fmt(v.length) + ' tests';
    table15($('#cross17'), {
      project: 'Study',
      diagnosis: 'Disease',
      assay: 'Assay',
      site: 'Site',
      name: 'Contrast',
      direction: 'Direction',
      overlap: 'Observed',
      expected: 'Expected',
      measured: 'Program genes',
      p: 'P',
      q: 'Table q',
      global_q: 'Global q',
      genes: 'Shared genes'
    }, v, 'program_' + prog.value.replace(/[^a-zA-Z0-9]+/g, '_'), {
      project: r => '<a href="#assays?key=' + enc(r.key) + '">' + e(r.project) + '</a>',
      genes: r => r.genes ? '<details><summary>' + e(r.genes.split(', ').slice(0, 2).join(', ')) + (r.overlap > 2 ? ' …' : '') + '</summary>' + e(r.genes) + '</details>' : '—'
    }, ['hits', 'tested', 'program', 'key']);
    const args = new URLSearchParams({
      program: prog.value
    });
    if (q) args.set('q', search.value);
    if (dir.value) args.set('direction', dir.value);
    if (kind.value) args.set('assay', kind.value);
    history.replaceState(null, '', '#assays?' + args);
  }
  async function refresh(initial) {
    const ticket = ++seq,
      prev = initial ? par.get('assay') : kind.value;
    rows = [];
    $('#cross17').replaceChildren();
    $('#match17').textContent = 'Loading…';
    const out = await api17('program', {
      program: prog.value
    });
    if (token !== epoch || ticket !== seq) return;
    rows = out.map(r => ({
      ...r,
      diagnosis: dx[r.disease] || r.disease || ''
    }));
    const labs = [...new Set(rows.map(r => r.assay))].sort();
    kind.innerHTML = options([['', 'All assays'], ...labs.map(n => [n, n])]);
    if (labs.includes(prev)) kind.value = prev;
    show();
  }
  prog.onchange = () => refresh(false);
  search.oninput = kind.onchange = dir.onchange = show;
  await refresh(true);
}
