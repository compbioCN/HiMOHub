'use strict';

async function within30(root, params, gs) {
  const filter = {
      ...params
    },
    lin = filter.lineage || '';
  if (gs.length > 2) throw Error('Choose a single gene or a pair for within-study correlations.');
  if (gs.length === 2 && gs[0] === gs[1]) throw Error('Choose two different genes.');
  for (const key of ['dx', 'lineage', 'has', 'tech', 'ids', 'study']) {
    if (par.getAll(key).length > 1 || key !== 'study' && par.get(key) && !filter[key]) throw Error('Unavailable or conflicting filter. Select the gene and filters again.');
  }
  const picked = (filter.ids || '').split(',').filter(Boolean).map(Number);
  if (filter.ids && filter.ids.split(',').some(v => !/^([1-9][0-9]*|0)$/.test(v) || !cat.studies[Number(v)])) throw Error('Unknown project in the requested list.');
  const studies = cat.studies.filter(t => (!picked.length || picked.includes(t.id)) && (!filter.dx || srow(t.id).codes.includes(filter.dx)) && (!filter.has || t.lineage.includes(filter.has)) && (!lin || t.lineage.includes(lin)) && (!filter.tech || t.modality.includes(filter.tech)));
  if (!studies.length) {
    root.textContent = 'No matching studies.';
    return;
  }
  const one = gs.length === 1;
  if (one && par.get('group181')) throw Error('Enter two genes to select a study group.');
  if (one && par.get('tissue177')) throw Error('Enter two genes for tissue-specific correlation.');
  root.innerHTML = '<h2>' + e(gs.join(' and ')) + ' · ' + e(lin || 'All profiles') + '</h2><details class="method68"><summary>Pearson correlation</summary>Both genes must be measured in the same cells. Each gene must be detected in at least five cells among at least 20 paired profiles. ' + (one ? 'Results show up to 500 genes per study by absolute correlation. ' : '') + '</details><form class="bar30" id="ws">' + sel('set', 'Study', opts([...studies.map(t => [t.id, shortid(srow(t.id).project) + ' · ' + fmt(t.n)]), ['all', 'All ' + studies.length + ' matching studies']])) + '<button class="primary">Calculate</button><button type="button" id="wstop" disabled>Stop</button><span id="wi"></span></form><div id="heatlinks" class="bar30"></div><div id="wchart"></div><div id="wrows"></div>';
  const f = $('#ws'),
    w = $('#wrows'),
    chart = $('#wchart'),
    btn = $('#wstop'),
    nav = $('#heatlinks');
  const pre = par.get('study');
  if (studies.some(t => String(t.id) === pre)) f.elements.set.value = pre;
  let active = 0;
  function display(rows, ids) {
    function url(i, g) {
      return studyURL(i, {
        tab: 'pair',
        gene: gs[0] + ',' + g,
        index: lin ? cat.studies[i].lineage.indexOf(lin) + 1 : 0,
        group: 'lineage'
      });
    }
    if (!rows.length) {
      w.textContent = 'No gene pair met the measurement and variability criteria.';
      return;
    }
    const groups = new Map();
    for (let t of rows) {
      if (!groups.has(t.gene)) groups.set(t.gene, new Map());
      groups.get(t.gene).set(t.id, t);
    }
    const top = [...groups].map(([g, m]) => [g, m.size, [...m.values()].reduce((v, x) => v + Math.abs(x.r), 0) / m.size]).sort((a, b) => b[1] - a[1] || b[2] - a[2]).slice(0, 24).map(x => x[0]);
    function heat(page) {
      const cols = ids.slice(page * 16, page * 16 + 16),
        left = 150,
        topY = 165,
        h = topY + top.length * 23 + 10,
        w = Math.min(110, 860 / cols.length);
      function scale(r) {
        const from = [249, 249, 248],
          to = r > 0 ? [224, 95, 72] : [39, 109, 159];
        return 'rgb(' + from.map((v, i) => Math.round(v + (to[i] - v) * Math.abs(r))).join(',') + ')';
      }
      let s = tx30(5, 26, 'Pearson r');
      for (let i = 0; i <= 99; i++) s += rect30(5 + i, 36, 1.3, 10, scale(i / 49.5 - 1));
      s += tx30(5, 65, '−1') + tx30(55, 65, '0', 'middle') + tx30(104, 65, '1', 'end');
      cols.forEach((i, j) => s += tx30(0, 0, tip30(shortid(srow(i).project), 24), 'start', 'transform="translate(' + (left + (j + .5) * w) + ',' + (topY - 5) + ') rotate(-54)"'));
      top.forEach((g, k) => {
        const y = topY + k * 23;
        s += tx30(left - 9, y + 16, tip30(g, 18), 'end');
        cols.forEach((i, j) => {
          let t = groups.get(g).get(i);
          if (t) s += '<a href="' + e(url(i, g)) + '">' + rect30(left + j * w, y, w - 1, 22, scale(t.r), srow(i).project + ' · ' + g + ' · r = ' + t.r + ' · n = ' + t.measured) + '</a>';else s += tx30(left + (j + .5) * w, y + 15, '·', 'middle');
        });
      });
      if (cols.length && top.length) s += window.plotFrame61.svg(left, topY, w * cols.length - 1, 23 * top.length - 1);
      plot30(chart, svg30(left + w * cols.length + 132, h, s), 'Within_study_' + gs[0]);
      nav.innerHTML = pager30(ids.length, page, 16) + (one ? 'Most frequently ranked genes · dots indicate pairs outside the returned rankings.' : '');
      for (const x of all('[data-page]', nav)) x.onclick = () => heat(+x.dataset.page);
    }
    heat(0);
    if (!one) return;
    pages30(w, rows, {
      project: 'Project',
      gene: 'Partner',
      r: 'Pearson r',
      measured: 'Measured',
      both: 'Both positive'
    }, {
      project: x => studyLink(x.id),
      gene: x => a30(url(x.id, x.gene), x.gene)
    }, 'Partners_' + gs[0], 25);
  }
  if (!one) return await compare172(root, filter, gs, studies);
  async function run() {
    const serial = ++active,
      scope = f.elements.set.value,
      requested = scope === 'all' ? studies : studies.filter(t => t.id === +scope);
    btn.disabled = false;
    let rows = [],
      ids = [],
      completed = 0,
      stop = false;
    btn.onclick = () => {
      stop = true;
      btn.disabled = true;
    };
    for (const e of [nav, w, chart]) e.replaceChildren();
    for (let t of requested) {
      if (stop) break;
      text30('#wi', 'Reading ' + (completed + 1) + ' of ' + requested.length + ' · ' + shortid(srow(t.id).project));
      const z = await api('partners', {
        id: t.id,
        gene: gs.join(','),
        lineage: lin
      });
      if (serial !== active) return;
      completed++;
      if (z.rows.length) {
        ids.push(t.id);
        rows.push(...z.rows.map(row => ({
          ...row,
          id: t.id,
          project: srow(t.id).project
        })));
      }
    }
    btn.disabled = true;
    text30('#wi', ids.length + ' studies with results · ' + completed + ' of ' + requested.length + ' checked');
    display(rows, ids);
  }
  f.onsubmit = ev => {
    ev.preventDefault();
    run().catch(x => err30(w, x));
  };
  await run();
}

// One coefficient per project, using only jointly measured profiles.
const caseIndex181 = {
  "01.01": [11, 36, 60, 122, 251, 254],
  "01.02": [17, 30, 31, 32, 54, 170, 206],
  "01.03": [],
  "01.04": [15, 59],
  "01.05": [113, 209, 227, 250],
  "01.06": [],
  "01.07": [4],
  "01.08": [],
  "01.09": [],
  "01.10": [192],
  "01.11": [],
  "01.12": [],
  "02.01": [10, 12, 18, 19, 20, 21, 22, 23, 24, 28, 44, 51, 68, 73, 81, 104, 125, 131, 136, 138, 144, 236, 241],
  "02.02": [0, 12, 44, 52, 68, 125, 204],
  "02.03": [],
  "02.04": [148],
  "02.05": [7, 8],
  "02.06": [29, 76],
  "02.07": [],
  "02.08": [],
  "02.09": [44],
  "03.01": [97, 139],
  "03.02": [1, 2, 3, 45, 80, 132, 182],
  "03.03": [70],
  "03.04": [38],
  "03.05": [41, 190],
  "03.06": [161, 176, 181, 200],
  "04.01": [16, 25, 39, 50, 55, 69, 183, 238, 255],
  "04.02": [69, 258],
  "04.03": [14],
  "04.04": [114],
  "04.05": [],
  "05.01": [26, 35, 178],
  "05.02": [9],
  "05.03": [],
  "05.04": [],
  "06.01": [27, 48, 118, 160, 171, 189, 248, 257],
  "06.02": [13, 105, 164, 172, 173, 247, 257],
  "06.03": [],
  "06.04": [],
  "06.05": [],
  "06.06": [119, 160, 189],
  "07.01": [115, 220],
  "07.02": [],
  "07.03": [],
  "07.04": [],
  "07.05": [142, 207],
  "07.06": [],
  "08.01": [6, 107, 188, 203, 249, 256],
  "08.02": [],
  "08.03": [252],
  "08.04": [],
  "08.05": [],
  "08.06": [],
  "08.07": [212],
  "08.08": [],
  "08.09": [37],
  "08.10": [],
  "09.01": [5, 96, 106, 253],
  "09.02": []
};
const siteIndex177 = {
  "Skin": [13, 27, 48, 72, 74, 75, 95, 103, 108, 119, 121, 134, 141, 147, 160, 162, 164, 167, 170, 171, 172, 173, 174, 179, 187, 189, 191, 198, 208, 221, 227, 231, 235, 245, 247, 248, 250, 257],
  "Blood": [4, 5, 10, 11, 16, 17, 30, 31, 32, 36, 60, 63, 65, 71, 77, 78, 81, 83, 85, 87, 102, 106, 110, 114, 116, 118, 122, 125, 130, 132, 133, 139, 143, 150, 169, 179, 192, 224, 237, 242, 253, 259],
  "PBMC": [50, 54, 56, 59, 66, 70, 86, 90, 96, 98, 99, 123, 145, 148, 155, 168, 206, 223, 225, 228, 234, 256, 258],
  "Colon": [0, 12, 22, 23, 24, 44, 51, 52, 53, 68, 81, 104, 144, 204, 236, 241, 243, 246],
  "Rectum": [0, 10, 12, 44, 68, 131, 163, 195, 236],
  "Ileum": [10, 18, 19, 20, 21, 28, 44, 51, 68, 105, 128, 130, 136, 138, 232],
  "Gut": [0, 10, 12, 18, 19, 20, 21, 22, 23, 24, 28, 44, 51, 52, 53, 68, 81, 92, 104, 105, 124, 128, 130, 131, 136, 138, 144, 163, 195, 204, 214, 222, 226, 232, 236, 241, 243, 246],
  "Lung": [1, 33, 34, 38, 40, 41, 42, 45, 47, 58, 67, 80, 111, 113, 130, 140, 159, 182, 201, 202, 230, 233, 240],
  "Airway": [2, 41, 80, 240],
  "Gingiva": [6, 112, 135, 137, 153, 188, 203, 252],
  "Periodontium": [107, 249],
  "Oral mucosa": [83, 203, 212],
  "Synovium": [63, 71, 82, 85, 87, 94],
  "Synovial fluid": [78, 87, 193, 254],
  "Brain": [3, 14, 25, 26, 39, 43, 55, 117, 215, 255],
  "Kidney": [62, 79, 115, 157, 220],
  "Liver": [7, 8, 29, 76, 88, 239, 244]
};
async function compare172(root, filter, gs, studies) {
  const [x, y] = gs,
    cell = filter.lineage || 'All profiles',
    f = $('#ws'),
    choice = f.elements.set,
    msg = $('#wi');
  const stop = $('#wstop'),
    start = f.querySelector('.primary'),
    nav = $('#heatlinks'),
    chart = $('#wchart'),
    w = $('#wrows');
  const initial = par.get('study'),
    gf = $('#gf'),
    values = () => new URLSearchParams(new FormData(gf)).toString(),
    before = values();
  const tissue = par.get('tissue177') || '';
  const matches = id => !tissue || siteIndex177[tissue].includes(id);
  const unfiltered = studies;
  if (tissue && !Object.hasOwn(siteIndex177, tissue) || par.getAll('tissue177').length > 1) throw Error('Choose a tissue from the list.');
  const available = Object.entries(siteIndex177).map(([label, ids]) => [label, unfiltered.filter(t => ids.includes(t.id)).length]).filter(v => v[1]);
  const select177 = el('label', 'Tissue<select id="sites177">' + opts(available.map(([k, n]) => [k, k + ' (' + n + ')']), 'All tissues') + '</select>');
  const tissueChoice = select177.querySelector('select');
  if (tissue && !available.some(([k]) => k === tissue)) tissueChoice.add(new Option(tissue + ' (0)', tissue));
  tissueChoice.value = tissue;
  choice.closest("label").after(select177);
  tissueChoice.onchange = () => location.assign(url30({
    tissue177: tissueChoice.value,
    study: 'all'
  }));
  const group181 = par.get('group181') || '';
  const cohort181 = ['case', 'healthy', 'matched'].includes(group181);
  const levels192 = ['1', '10', '20', '50', '100'];
  if (par.has('donor188') && (!cohort181 || par.getAll('donor188').length !== 1 || !levels192.includes(par.get('donor188')))) throw Error('Choose one clinical group and a minimum of 1, 10, 20, 50 or 100 profiles per donor.');
  const paired184 = group181 === 'matched';
  if (par.getAll('group181').length > 1 || group181 && (!filter.dx || !cohort181)) throw Error('Choose one disease and a study group.');
  const disease181 = filter.dx && dx[filter.dx]?.label;
  const groupName181 = paired184 ? disease181 + ' cases & healthy controls' : group181 === 'healthy' ? 'Healthy controls · ' + disease181 + ' studies' : cohort181 ? disease181 + ' cases' : 'All study groups';
  if (filter.dx) {
    const arm = el('label', 'Study group<select id="arm181"></select>');
    const picker = arm.querySelector('select');
    const count = unfiltered.filter(t => matches(t.id) && caseIndex181[filter.dx]?.includes(t.id)).length;
    picker.add(new Option('All study groups', ''));
    picker.add(new Option(disease181 + ' cases (' + count + ' projects)', 'case'));
    picker.add(new Option('Healthy controls', 'healthy'));
    picker.add(new Option('Cases vs healthy · same projects', 'matched'));
    picker.value = group181;
    select177.after(arm);
    picker.onchange = () => location.assign(url30({
      group181: picker.value,
      donor188: picker.value ? par.get('donor188') : '',
      study: choice.value || 'all'
    }));
  }
  studies = unfiltered.filter(t => matches(t.id));
  choice.innerHTML = opts([...studies.map(t => [t.id, shortid(srow(t.id).project)]), ['all', 'All ' + studies.length + ' matching studies']]);
  if (!studies.length) {
    msg.textContent = 'No projects have this tissue for the selected filters.';
    choice.disabled = stop.disabled = start.disabled = true;
    f.onsubmit = ev => ev.preventDefault();
    return;
  }
  const warning207 = el('div');
  chart.after(warning207);
  const note177 = el('p');
  note177.id = 'paired177';
  note177.setAttribute('role', 'status');
  chart.before(note177);
  const meta = [tissue, filter.dx && dx[filter.dx]?.label, filter.tech, filter.has && 'Contains ' + filter.has].filter(Boolean).join(' · ');
  if (meta) root.querySelector('h2').append(document.createTextNode(' · ' + meta));
  root.querySelector('details').append(document.createTextNode(paired184 ? ' Totals include only projects with both genes measured in both groups after filtering. Cases have a verified diagnosis. Controls are explicitly labeled healthy. Counts refer to profiles. Groups are matched by project, not paired by donor.' : group181 === 'healthy' ? ' Healthy controls are explicitly labeled in projects with verified cases of the selected disease. Cases and controls may cover different sites.' : cohort181 ? ' Includes only profiles with a single verified case diagnosis. Counts reflect jointly measured profiles, including zeros. Project links show all study groups.' : ' Correlations include jointly measured zeros and pool study groups. Disease tags select whole projects.'));
  choice.setAttribute('aria-label', 'Study');
  f.style.alignItems = 'end';
  msg.setAttribute('role', 'status');
  const across = url30({
    view: 'corr',
    study: '',
    tissue177: '',
    group181: '',
    donor188: ''
  });
  const actions = el('div', '', 'bar30');
  const loadAll = el('button', 'Check all ' + studies.length + ' projects');
  loadAll.type = 'button';
  actions.append(loadAll, el('span', a30(across, cohort181 ? 'All groups · project means' : tissue ? 'Whole-project means' : 'Across-project means')));
  if (tissue && filter.ids) actions.append(el('span', a30(url30({
    ids: '',
    study: 'all'
  }), 'Include all matching projects')));
  f.after(actions);
  if (tissue) root.querySelector('h2').textContent = [x + ' and ' + y, cell, tissue, filter.dx && dx[filter.dx]?.label + ' projects', filter.tech, filter.has && 'Contains ' + filter.has].filter(Boolean).join(' · ');
  if (tissue) root.querySelector('details').append(document.createTextNode(' The tissue filter applies to individual profiles. Project links show all tissues.'));
  if (cohort181) root.querySelector('h2').textContent = [x + ' and ' + y, cell, tissue, groupName181, filter.tech, filter.has && 'Contains ' + filter.has].filter(Boolean).join(' · ');
  if (paired184) root.querySelector('details summary').textContent = 'Group definitions';
  const tsv = el('button', 'All results TSV');
  tsv.type = 'button';
  tsv.hidden = true;
  tsv.id = 'export172';
  actions.append(tsv);
  const resume = el('button', 'Resume');
  resume.type = 'button';
  resume.hidden = true;
  actions.append(resume);
  const cache = new Map();
  let donorAbort188;
  const donorArea188 = el('div');
  w.before(donorArea188);
  function resetDonors188() {
    donorAbort188?.abort();
    donorArea188.replaceChildren();
  }
  function coverage188(rows) {
    resetDonors188();
    if (!cohort181) return;
    const chosen = rows.filter(t => paired184 ? t.eligible : !!t.measured);
    if (!chosen.length) return;
    const box = el('details', '<summary>Donor coverage</summary>');
    donorArea188.append(box);
    box.id = 'donors188';
    const bar = el('div', '', 'bar30');
    const wrap = el('label', 'Minimum profiles per donor<select>' + levels192.map(n => '<option>' + n + '</option>').join('') + '</select>');
    const minimum = wrap.querySelector('select');
    const batches = new Map();
    minimum.value = par.get('donor188') || '1';
    let busy = false;
    const status = el('p');
    status.setAttribute('role', 'status');
    const body = el('div');
    const btn = el('button', 'Donor summary TSV'),
      again = el('button', 'Retry');
    btn.hidden = again.hidden = true;
    btn.type = again.type = 'button';
    bar.append(wrap, btn, again);
    const help = el('div', '', 'reason188');
    help.textContent = 'Counts are specific to each project. Profiles must have both genes measured. The mean gives each eligible donor equal weight. Rates require at least three verified donors.';
    box.append(bar, status, body, help);
    const arms = paired184 ? ['case', 'healthy'] : [group181];
    const descriptions = {
      no_linked_donors: 'No donor link',
      donor_source_not_verified: 'Donor ID source missing',
      below_minimum: 'Below minimum',
      fewer_than_three: 'Fewer than 3 donors'
    };
    const headers = {
      project: 'Project',
      arm: 'Group',
      linked: 'Profiles linked',
      qualified: 'Eligible donors',
      positive: 'Donors with double positives',
      rate: 'Mean double-positive rate',
      sources: 'Evidence'
    };
    const fmtRate = n => Number(n.toPrecision(4)) + '%';
    function show(items, threshold) {
      const display = items.map(({
        project,
        arm,
        d
      }) => {
        const s = d.distribution?.both;
        const reason = descriptions[d.reason] || '';
        return {
          project: shortid(project),
          arm: arm === 'case' ? 'Cases' : 'Healthy',
          linked: fmt(d.linked_profiles) + ' / ' + fmt(d.measured),
          qualified: d.donors ? fmt(d.qualified_donors) + ' / ' + fmt(d.donors) : '—',
          positive: s ? fmt(s.detecting_donors) : '—',
          rate: s ? fmtRate(s.mean_pct) : '—',
          sources: [d.source, reason, d.sample_only_count && fmt(d.sample_only_count) + ' sample IDs only', d.unverified_profiles && fmt(d.unverified_profiles) + ' profiles without verified donor IDs', d.missing_profiles && fmt(d.missing_profiles) + ' unlinked'].filter(Boolean).join(' · ')
        };
      });
      body.innerHTML = table30(headers, display);
      labelRows187(body, true);
      const scroll = body.querySelector('.scroll30');
      scroll.tabIndex = 0;
      scroll.setAttribute('aria-label', 'Donor coverage by study and group');
      status.textContent = items.filter(v => v.d.distribution).length + ' of ' + items.length + ' project groups with donor rates';
      btn.hidden = false;
      btn.onclick = () => saveRows(('Donors_' + filter.dx + '_' + x + '_' + y + '_' + cell + '_min' + threshold).replace(/[^A-Za-z0-9_.-]+/g, '_'), items.map(({
        id,
        project,
        arm,
        d
      }) => {
        const {
          distribution,
          ...summary
        } = d;
        const more = {};
        for (const k of ['x', 'y', 'both']) for (const field of ['detecting_donors', 'mean_pct', 'median_pct', 'q25_pct', 'q75_pct']) more[k + '_' + field] = distribution?.[k]?.[field];
        return {
          project,
          id,
          arm,
          disease_tag: filter.dx,
          tissue: tissue || 'All tissues',
          cell_type: cell,
          gene_x: x,
          gene_y: y,
          ...summary,
          ...more,
          query: url30({
            donor188: threshold
          })
        };
      }));
    }
    async function calculate() {
      par.set('donor188', minimum.value);
      history.replaceState(history.state, '', url30({}));
      if (busy) return;
      busy = true;
      donorAbort188?.abort();
      donorAbort188 = new AbortController();
      const {
        signal
      } = donorAbort188;
      btn.hidden = again.hidden = true;
      body.replaceChildren();
      let pending = null;
      try {
        for (const v of chosen) {
          if (batches.has(v.id)) continue;
          status.textContent = 'Checking ' + shortid(srow(v.id).project);
          const url = ur('/api/browse30/partners', {
            id: v.id,
            gene: gs.join(','),
            lineage: filter.lineage,
            pair172: 1,
            tissue177: tissue,
            dx: filter.dx,
            group181,
            donor188: minimum.value,
            batch192: 1
          });
          const r = await fetch(url, {
            signal
          });
          if (!r.ok) throw Error();
          const obj = await r.json();
          if (signal.aborted) return;
          if (obj.id !== v.id) throw Error();
          batches.set(v.id, obj);
        }
        const threshold = Number(minimum.value),
          items = [];
        for (const v of chosen) {
          pending = v.id;
          const obj = batches.get(v.id);
          for (const arm of arms) {
            const row = paired184 ? obj.groups184[arm] : obj,
              d = row.thresholds192[String(threshold)];
            const base = paired184 ? v.groups184[arm].paired172 : v;
            if (row.group181.dx !== filter.dx || row.group181.group !== arm || d.minimum !== threshold || d.measured !== base.measured || d.both !== base.both || d.linked_profiles + d.sample_only_profiles + d.unverified_profiles + d.missing_profiles !== d.measured || d.qualified_donors > d.donors || !!d.distribution !== d.qualified_donors >= 3) throw Error();
            items.push({
              id: v.id,
              project: srow(v.id).project,
              arm,
              d
            });
          }
        }
        pending = null;
        show(items, threshold);
      } catch {
        batches.delete(pending);
        if (signal.aborted) return;
        body.replaceChildren();
        status.textContent = 'Could not verify donor coverage.';
        again.hidden = false;
      } finally {
        busy = false;
      }
    }
    let started = false;
    box.ontoggle = () => {
      if (box.isConnected && box.open && !started) {
        started = true;
        calculate();
      }
    };
    minimum.onchange = again.onclick = calculate;
    if (par.has('donor188')) box.open = true;
  }
  let ticket = 0,
    stopFlag = false,
    control;
  const submit = el('p', '<button type="submit" form="gf">Update correlations</button>');
  root.before(submit);
  submit.hidden = true;
  function cancel() {
    resetDonors188();
    ++ticket;
    control?.abort();
    start.disabled = loadAll.disabled = false;
    stop.disabled = true;
    tsv.hidden = resume.hidden = true;
    warning207.replaceChildren();
    msg.textContent = note177.textContent = '';
    for (const n of [nav, w, chart]) n.replaceChildren();
  }
  function sync() {
    root.hidden = values() !== before;
    submit.hidden = !root.hidden;
    if (root.hidden) cancel();
  }
  gf.addEventListener('input', sync);
  window.addEventListener('pageshow', () => requestAnimationFrame(sync));
  function setQuery() {
    cancel();
    par.set('study', choice.value);
    history.replaceState(history.state, '', url30({}));
    loadAll.hidden = choice.value === 'all' || studies.length === 1;
  }
  choice.onchange = setQuery;
  const detail = id => studyURL(id, {
    tab: 'pair',
    group: 'lineage',
    index: filter.lineage ? cat.studies[id].lineage.indexOf(filter.lineage) + 1 : 0,
    gene: gs.join(',')
  });
  async function read(id, signal) {
    if (cache.has(id)) return cache.get(id);
    const url = ur('/api/browse30/partners', {
      id,
      gene: gs.join(','),
      lineage: filter.lineage,
      pair172: 1,
      tissue177: tissue,
      ...(cohort181 ? {
        group181,
        dx: filter.dx
      } : {}),
      ...(paired184 ? {
        shared207: 1
      } : {})
    });
    const res = await fetch(url, {
      signal
    });
    if (!res.ok) throw Error('Could not read this project.');
    const d = await res.json();
    function check184(d, key184) {
      const p = d?.paired172,
        t = d?.rows?.[0];
      if (d.id !== id || !p || !Array.isArray(d.rows) || d.rows.length > 1 || typeof p.reason !== 'string' || [p.measured, p.positive_x, p.positive_y, p.both].some(v => !Number.isSafeInteger(v) || v < 0) || p.measured > cat.studies[id].n || Math.max(p.positive_x, p.positive_y) > p.measured || p.both > Math.min(p.positive_x, p.positive_y) || p.positive_x + p.positive_y - p.both > p.measured || (t ? t.gene !== y || p.reason || p.measured < 20 || Math.min(p.positive_x, p.positive_y) < 5 || !Number.isFinite(t.r) || Math.abs(t.r) > 1 || t.measured !== p.measured || t.both !== p.both : !p.reason)) throw Error('Invalid result.');
      if (tissue && (d.scope177?.tissue !== tissue || !Array.isArray(d.scope177.labels) || !Number.isSafeInteger(d.scope177.profiles) || d.scope177.profiles < p.measured || d.scope177.profiles > cat.studies[id].n)) throw Error('Invalid tissue selection.');
      if (cohort181 && (d.group181?.dx !== filter.dx || d.group181?.group !== key184 || !Number.isSafeInteger(d.group181?.project_profiles) || d.group181.project_profiles > cat.studies[id].n || !Number.isSafeInteger(d.scope177?.profiles) || d.scope177.profiles < p.measured || d.scope177.profiles > d.group181.project_profiles)) throw Error('Invalid clinical group.');
    }
    if (paired184) {
      if (d?.id !== id || !d.groups184) throw Error('Missing groups.');
      for (const key of ['case', 'healthy']) check184(d.groups184[key], key);
      if (d.eligible !== ['case', 'healthy'].every(k => d.groups184[k].paired172.measured > 0)) throw Error('Incomplete comparison.');
      if (!Array.isArray(d.shared207) || !d.eligible && d.shared207.length || d.shared207.some(z => !dx[z.dx] || z.dx === filter.dx || typeof z.disease !== 'string' || !Number.isSafeInteger(z.cases) || z.cases < 1 || !Number.isSafeInteger(z.both) || z.both < 0 || z.both > z.cases || z.cases + d.groups184.case.paired172.measured + d.groups184.healthy.paired172.measured > cat.studies[id].n) || new Set(d.shared207.map(z => z.dx)).size !== d.shared207.length) throw Error('Invalid shared control scope.');
      cache.set(id, d);
      return d;
    }
    check184(d, group181);
    const p = d.paired172,
      t = d.rows[0];
    const item = {
      id,
      cohort: d.group181,
      scope: d.scope177,
      project: srow(id).project,
      gene: y,
      r: t?.r ?? null,
      ...p
    };
    cache.set(id, item);
    return item;
  }
  function dot172(data, page = 0) {
    const n = 18,
      part = data.slice(n * page, n * (page + 1));
    const width = Math.min(866, Math.max(340, chart.clientWidth)),
      small = width < 520;
    const start = small ? 144 : 196,
      end = width - 72,
      mid = (start + end) / 2;
    const top = 63,
      bottom = top + part.length * 31;
    const axis = v => mid + v * (end - start) / 2;
    const lbl = (cohort181 ? groupName181 + ' · ' : '') + x + ' × ' + y + ' · ' + cell + (tissue ? ' · ' + tissue : '');
    let svg = tx30(4, 19, tip30(lbl, Math.floor((width - 20) / 8)), 'start', 'font-weight="bold"') + tx30(4, 45, 'Project') + tx30(width - 5, 45, 'Pearson r', 'end');
    svg += '<g stroke="#315676" stroke-width="1" fill="none"><rect x="' + start + '" y="' + top + '" width="' + (end - start) + '" height="' + (bottom - top) + '"/></g>';
    for (const v of small ? [-1, 0, 1] : [-1, -.5, 0, .5, 1]) {
      const px = axis(v);
      svg += tx30(px, 45, String(v).replace('-', '−'), 'middle');
      if (!Math.abs(v) || Math.abs(v) === .5) svg += line30(px, top, px, bottom, v === 0 ? '#315676' : '#dae3ed');
    }
    part.forEach((t, i) => {
      const cy = top + 31 * i + 15.5,
        px = axis(t.r),
        title = shortid(t.project);
      const color = t.r < 0 ? '#1a619c' : t.r > 0 ? '#bc432f' : '#334a63';
      svg += '<a href="' + e(detail(t.id)) + '"><title>' + e(t.project + ' · ' + lbl + ' · r = ' + t.r + ' · measured ' + t.measured) + '</title>' + tx30(4, cy + 4, tip30(title, small ? 18 : 24), 'start', 'fill="#034f92"') + '<path d="M' + mid + ' ' + cy + 'H' + px + '" stroke="' + color + '" stroke-width="2.5"/>' + '<circle cx="' + px + '" cy="' + cy + '" r="5.2" fill="' + color + '" stroke="white"/>' + tx30(width - 5, cy + 4, t.r.toFixed(6).replace('-', '−'), 'end') + '</a>';
    });
    chart.replaceChildren();
    plot30(chart, svg30(width, bottom + 9, svg), 'Within_' + x + '_' + y + '_' + (page + 1));
    chart.querySelector('svg').style.cssText = 'max-width:100%;height:auto;display:block';
    nav.innerHTML = pager30(data.length, page, n);
    for (const a of all('[data-page]', nav)) a.onclick = () => dot172(data, +a.dataset.page);
  }
  function labelRows187(host = w, donor = false) {
    const box = host.querySelector('.scroll30'),
      table = box?.querySelector('table');
    if (!table || !table.tHead || !table.tBodies.length) return;
    const headers = Array.from(table.tHead.rows[0].cells, h => h.textContent);
    box.classList.add('mobile187');
    box.classList.toggle('isPair187', paired184 && !donor);
    table.setAttribute('role', 'table');
    table.setAttribute('aria-label', donor ? 'Donor coverage' : paired184 ? 'Double positive / jointly measured by project' : 'Within-project co-detection');
    for (const row of table.rows) {
      row.setAttribute('role', 'row');
      Array.from(row.cells).forEach((td, i) => {
        const th = td.tagName === 'TH';
        td.setAttribute('role', th ? 'columnheader' : 'cell');
        if (!th) td.dataset.title187 = headers[i];else td.scope = 'col';
      });
    }
  }
  function matchedTable184(req, rows) {
    const arms = ['case', 'healthy'],
      label = {
        case: 'Cases',
        healthy: 'Healthy'
      };
    const fmtPair = p => p?.measured ? fmt(p.both) + ' / ' + fmt(p.measured) + ' (' + Number((100 * p.both / p.measured).toPrecision(3)) + '%)' : '—';
    const kept = rows.filter(t => t.eligible),
      pending = req.length - rows.length,
      failed = rows.filter(t => t.failed).length;
    const totals = arms.map(arm => {
      const p = {
        measured: 0,
        both: 0
      };
      for (const t of kept) {
        const v = t.groups184[arm].paired172;
        p.measured += v.measured;
        p.both += v.both;
      }
      return label[arm] + ' ' + fmtPair(p);
    });
    msg.textContent = kept.length + ' of ' + req.length + ' projects with both groups' + (pending ? ' · ' + pending + ' not checked' : '') + (failed ? ' · ' + failed + ' unavailable' : '');
    note177.textContent = (pending || failed ? 'Partial · ' : '') + (kept.length ? 'Double positive / jointly measured · ' + totals.join(' · ') : 'No project with both genes measured in each group.');
    if (pending || failed) {
      resume.hidden = false;
      resume.textContent = pending ? 'Resume' : 'Retry unavailable';
    }
    const go207 = (row, other) => url30({
      dx: other.dx,
      study: row.id,
      donor188: '',
      ids: ''
    });
    const shared = kept.filter(t => t.shared207.length);
    if (shared.length) {
      const sum = (list, arm, metric) => list.reduce((n, r) => n + r.groups184[arm].paired172[metric], 0);
      const n = sum(shared, 'healthy', 'measured'),
        m = sum(kept, 'healthy', 'measured');
      const details = el('details'),
        title = el('summary');
      details.id = 'shared207';
      title.textContent = fmt(n) + ' of ' + fmt(m) + ' healthy profiles also used for ' + [...new Set(shared.flatMap(t => t.shared207.map(a => dx[a.dx].label)))].join(', ') + (pending || failed ? ' · partial' : '');
      details.append(title);
      for (const row of shared) for (const other of row.shared207) {
        const text = el('p');
        const count = row.groups184.healthy.paired172.measured;
        const target = el('a');
        target.href = go207(row, other);
        target.textContent = other.disease + ' · ' + shortid(srow(row.id).project);
        text.append(target, document.createTextNode(' · ' + fmt(other.both) + ' / ' + fmt(other.cases) + ' double-positive case profiles. Both comparisons use the same ' + fmt(count) + ' healthy profiles in this project.'));
        details.append(text);
      }
      if (!pending && !failed) {
        const retained = kept.filter(t => !t.shared207.length);
        const note = el('p');
        note.textContent = retained.length ? 'Excluding projects with reused controls · ' + retained.length + (retained.length === 1 ? ' project' : ' projects') + ' · ' + arms.map(k => label[k] + ' ' + fmtPair({
          both: sum(retained, k, 'both'),
          measured: sum(retained, k, 'measured')
        })).join(' · ') : 'No projects remain after excluding projects with reused controls.';
        details.append(note);
      }
      warning207.replaceChildren(details);
    }
    const seen = new Map(rows.map(v => [v.id, v]));
    const entries = req.map(t => seen.get(t.id) || {
      id: t.id,
      project: srow(t.id).project,
      reason: 'Not checked'
    });
    function reason(v) {
      if (!v.groups184) return v.reason;
      if (v.eligible) return 'Included';
      const missing = arms.filter(a => !v.groups184[a].paired172.measured);
      if (missing.length === 2) return 'Neither group measured';
      return 'No ' + (missing[0] === 'healthy' ? 'healthy' : 'case') + ' measurements';
    }
    const forTable = entries.map(t => ({
      ...t,
      project: srow(t.id).project,
      one: fmtPair(t.groups184?.case.paired172),
      two: fmtPair(t.groups184?.healthy.paired172),
      status: reason(t)
    }));
    const view = [...forTable].sort((a, b) => Number(!!b.eligible) - Number(!!a.eligible));
    w.innerHTML = table30({
      project: 'Project (all groups)',
      one: 'Cases',
      two: 'Healthy',
      status: 'In totals'
    }, view, {
      project: t => a30(detail(t.id), shortid(t.project))
    });
    labelRows187();
    const scroll = w.querySelector('.scroll30');
    scroll.setAttribute('tabindex', '0');
    scroll.setAttribute('aria-label', 'Same-project case and healthy counts');
    scroll.style.maxHeight = '28rem';
    tsv.hidden = false;
    tsv.textContent = 'Both groups TSV (' + req.length + ')';
    tsv.onclick = () => saveRows(('Matched_' + filter.dx + '_' + x + '_' + y + '_' + cell).replace(/[^A-Za-z0-9_.-]+/g, '_'), forTable.flatMap(v => arms.map(arm => {
      const d = v.groups184?.[arm],
        p = d?.paired172;
      return {
        project: v.project,
        id: v.id,
        disease_tag: filter.dx,
        group: arm,
        cell_type: cell,
        tissue_filter: tissue || 'All tissues',
        gene_x: x,
        gene_y: y,
        include_in_totals: v.eligible ? 'yes' : 'no',
        status: v.status,
        jointly_measured: p?.measured,
        x_positive: p?.positive_x,
        y_positive: p?.positive_y,
        both_positive: p?.both,
        double_positive_fraction: p?.measured ? p.both / p.measured : '',
        pearson_r: d?.rows[0]?.r,
        pearson_status: d ? p.reason || 'Estimated' : v.reason,
        reused_with_disease: arm === 'healthy' && v.eligible ? v.shared207.map(a => a.disease).join(' | ') : '',
        shared_healthy_profiles_within_project: arm === 'healthy' && v.eligible ? v.shared207.length ? p.measured : 0 : '',
        other_case_measurements: arm === 'healthy' && v.eligible ? v.shared207.map(a => a.cases).join(' | ') : '',
        other_comparison: arm === 'healthy' && v.eligible ? v.shared207.map(a => go207(v, a)).join(' | ') : '',
        selected_profiles: d?.scope177.profiles,
        group_source: d?.group181.basis,
        profile_sites: d?.scope177.labels.join(' | '),
        verified_profiles_in_project: d?.group181.project_profiles,
        project_link_scope: 'Whole project',
        project_view: detail(v.id),
        query: url30({})
      };
    })));
  }
  function render(req, rows) {
    if (paired184) return matchedTable184(req, rows);
    const estimates = rows.filter(t => t.r != null),
      pending = req.length - rows.length;
    const shown = estimates.length;
    if (shown) dot172(estimates);
    const ids = new Set(rows.map(t => t.id)),
      skipped = req.filter(t => !ids.has(t.id));
    const data = [...rows, ...skipped.map(t => ({
      id: t.id,
      project: srow(t.id).project,
      reason: 'Not checked',
      r: null
    }))];
    const failed = rows.filter(t => t.failed).length;
    msg.textContent = shown + ' of ' + req.length + ' estimated' + (pending ? ' · ' + pending + ' not checked' : '') + (failed ? ' · ' + failed + ' unavailable' : '');
    if (shown > 1) {
      const pos = estimates.filter(t => t.r > 0).length,
        neg = estimates.filter(t => t.r < 0).length;
      msg.textContent += ' · ' + pos + ' positive · ' + neg + ' negative' + (pos + neg !== shown ? ' · ' + (shown - pos - neg) + ' rounded to zero' : '');
    }
    const expressed = rows.reduce((a, r) => a + (r.both || 0), 0);
    const tested = rows.reduce((a, r) => a + (r.measured || 0), 0);
    if (tested) {
      const rate = 100 * expressed / tested;
      note177.textContent = (pending || failed ? 'Partial · ' : '') + fmt(expressed) + ' / ' + fmt(tested) + ' jointly measured profiles positive for both genes (' + (rate > 0 && rate < 0.001 ? '<0.001' : Number(rate.toFixed(3))) + '%) · ' + (tissue || 'All tissues') + ' · ' + groupName181;
      if (cohort181) {
        const peak = rows.filter(t => t.both).sort((a, b) => b.both - a.both)[0];
        const used = rows.filter(t => t.measured).length;
        note177.textContent += ' · ' + used + ' projects with data';
        if (peak && used > 1 && peak.both * 2 > expressed) note177.textContent += ' · ' + shortid(peak.project) + ' contributed ' + fmt(peak.both) + ' of ' + fmt(expressed) + ' double positives';
      }
    } else if (!pending && !failed) note177.textContent = 'No jointly measured profiles.';
    if (pending || failed) {
      resume.hidden = false;
      resume.textContent = pending ? 'Resume' : 'Retry unavailable';
    }
    tsv.hidden = false;
    tsv.textContent = 'Results TSV (' + req.length + ')';
    tsv.onclick = () => saveRows(('Within_' + x + '_' + y + '_' + cell + (cohort181 ? '_' + groupName181 : '')).replace(/[^A-Za-z0-9_.-]+/g, '_'), data.map(t => ({
      project: t.project,
      id: t.id,
      gene_x: x,
      gene_y: y,
      cell_type: cell,
      jointly_measured: t.measured,
      x_positive: t.positive_x,
      y_positive: t.positive_y,
      both_positive: t.both,
      pearson_r: t.r,
      status: t.reason || 'Estimated',
      disease_tag: filter.dx || '',
      method: 'Pearson r within project across jointly measured profiles',
      tissue_filter: tissue || 'All tissues',
      profile_sites: t.scope?.labels.join(' | '),
      tissue_annotation: t.scope?.annotation,
      selected_profiles: t.scope?.profiles,
      study_groups: groupName181,
      ...(cohort181 ? {
        study_group: group181,
        group_source: t.cohort?.basis,
        verified_profiles_in_project: t.cohort?.project_profiles
      } : {}),
      project_link_scope: 'Whole project',
      selected_projects: req.length,
      project_view: detail(t.id),
      query: url30({})
    })));
    const rowsOut = data.map(t => ({
      ...t,
      label: shortid(t.project)
    }));
    w.innerHTML = table30({
      label: cohort181 ? 'Project (all groups)' : tissue ? 'Project (all sites)' : 'Project',
      r: 'Pearson r',
      measured: 'Measured together',
      positive_x: x + '⁺',
      positive_y: y + '⁺',
      both: 'Both positive',
      reason: 'Status',
      ...(tissue ? {
        labels: 'Matched site labels'
      } : {})
    }, rowsOut, {
      labels: t => e(t.scope?.labels.join(', ') || '—'),
      label: t => a30(detail(t.id), t.label),
      r: t => t.r == null ? '—' : e(t.r),
      reason: t => e(t.reason || 'Estimated')
    });
    labelRows187();
    const scroll = w.querySelector('.scroll30');
    scroll.style.maxHeight = '28rem';
    scroll.setAttribute('tabindex', '0');
    scroll.setAttribute('aria-label', 'Within-project estimates and coverage');
  }
  async function run() {
    if (!choice.value || values() !== before) return;
    setQuery();
    const job = ticket,
      req = choice.value === 'all' ? studies : studies.filter(t => t.id === +choice.value);
    stopFlag = false;
    stop.disabled = false;
    start.disabled = loadAll.disabled = true;
    control = new AbortController();
    const rows = [];
    for (const t of req) {
      if (stopFlag) break;
      msg.textContent = 'Reading ' + (rows.length + 1) + ' / ' + req.length + ' · ' + shortid(srow(t.id).project);
      try {
        rows.push(await read(t.id, control.signal));
      } catch {
        if (job !== ticket) return;
        if (stopFlag) break;
        rows.push({
          id: t.id,
          project: srow(t.id).project,
          r: null,
          reason: 'Unavailable',
          failed: true
        });
      }
      if (job !== ticket) return;
    }
    if (job !== ticket) return;
    start.disabled = loadAll.disabled = false;
    stop.disabled = true;
    render(req, rows);
    if (!stopFlag && !rows.some(t => t.failed)) coverage188(rows);
  }
  stop.onclick = () => {
    stopFlag = true;
    control?.abort();
    stop.disabled = true;
  };
  f.onsubmit = ev => {
    ev.preventDefault();
    run();
  };
  resume.onclick = () => run();
  loadAll.onclick = () => {
    choice.value = 'all';
    run();
  };
  if (initial !== null && !['all', ...studies.map(t => String(t.id))].includes(initial)) {
    choice.prepend(new Option('Choose a project', ''));
    choice.value = '';
    msg.textContent = 'This project does not match the filters.';
    loadAll.hidden = studies.length === 1;
    return;
  }
  if (initial) choice.value = initial;
  loadAll.hidden = choice.value === 'all' || studies.length === 1;
  if (initial === 'all') {
    msg.textContent = 'Select Calculate to check all matching projects.';
    return;
  }
  await run();
}
async function geneRanks30(out, a) {
  const level = a.level === 'subtype' ? 'subtype' : 'lineage';
  const t = await api('rankgene', {
    ...a,
    level
  });
  const rows = t.rows.map(v => ({
    ...v,
    project: srow(v.id).project
  }));
  out.innerHTML = '<h2>' + e(t.gene) + ' · ' + (level === 'subtype' ? 'cell subtype' : 'cell type') + ' markers</h2><p>' + fmt(rows.length) + ' tested groups of ' + fmt(t.measured) + ' with measurements.</p><details class="method68"><summary>Marker tests</summary>Each group is compared with the remaining measured profiles in its study. BH correction is across genes within the group.</details><div class="bar30" id="rf">' + sel('dir', 'Expression', opts([['all', 'Both directions'], ['up', 'Higher in group'], ['down', 'Lower in group']])) + sel('q', 'BH q at most', opts(['0.05', '0.01', '0.001'], 'All')) + b30('/v30/HiMOHub30_groups.tsv', 'Population index') + '</div><div id="grt"></div>';
  function show() {
    const dir = $('#rf select[name=dir]').value,
      q = $('#rf select[name=q]').value;
    const cut = rows.filter(x => (!q || x.q <= +q) && (dir === 'all' || (dir === 'up' ? x.delta > 0 : x.delta < 0))).sort((u, v) => dir === 'down' ? u.delta - v.delta : v.delta - u.delta);
    pages30($('#grt'), cut, {
      project: 'Project',
      population: 'Population',
      n: 'In',
      rest: 'Rest',
      mean: 'Mean in',
      other: 'Mean rest',
      delta: 'Difference',
      pct: 'In (%)',
      pct_rest: 'Rest (%)',
      log2fc: 'log₂ FC',
      z: 'Z',
      p: 'P',
      q: 'BH q',
      log10q: '−log₁₀ q'
    }, {
      project: x => studyLink(x.id, {
        group: level,
        gene: t.gene
      }),
      population: x => a30(studyURL(x.id, {
        tab: 'markers',
        group: level,
        index: x.group,
        gene: t.gene,
        direction: 'all'
      }), x.population),
      p: x => pval(x.p),
      q: x => pval(x.q)
    }, 'Marker_' + t.gene, 25);
  }
  $('#rf').onchange = show;
  show();
}
function studyTabs30(tabs, tab, id, sub, gene) {
  const names = Object.fromEntries(tabs),
    href = k => studyURL(id, {
      tab: k,
      group: sub,
      gene: k === 'markers' || gene.length > 150 ? '' : gene
    });
  const groups = [['Atlas', ['overview', 'map', ...(names.clusters ? ['clusters'] : []), 'figures', 'annotation', 'hvg']], ['Expression', ['expression', 'signature', 'pair', 'programs']], ['Markers', ['markers', 'markerplots']], ['Composition', ['composition', 'groups', 'pairs']], ['Differential analysis', ['genes', 'proportions', 'tf_de', 'enrich']], ['Regulation & pathways', ['gsea', 'networks', 'tf', 'tfscore']], ['Cell communication', ['cci']], ['Pseudotime', ['order', 'trajectory']], ['Download', ['download']]];
  const t = cat.studies[id];
  const show = k => ({
    trajectory: t.fixed44,
    order: t.paths44,
    genes: t.contrasts || t.clinical42.multiple,
    proportions: t.clinical42.multiple || t.clinical42.abundance,
    tf_de: t.tfContrast44,
    enrich: t.enrich44,
    pairs: t.paired44,
    tfscore: t.signed44
  })[k] ?? true;
  for (let j = groups.length - 1; j >= 0; j--) {
    groups[j][1] = groups[j][1].filter(show);
    if (!groups[j][1].length) groups.splice(j, 1);
  }
  const current = groups.find(v => v[1].includes(tab)) || groups[0];
  let a = nav30(groups.map(([label, t]) => [label, label, href(t[0])]), current[0]);
  let second = current[1].length < 2 ? '' : nav30(current[1].map(k => [k, names[k], href(k)]), tab);
  return '<div class="studyNav30">' + a + second + '</div>';
}
