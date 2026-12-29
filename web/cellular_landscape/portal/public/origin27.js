'use strict';

// S76 is the only source of contribution estimates. F2 supplies the common family labels and genes.
function origin27(view, par, figure) {
  const box = el('details', '<summary>Compare cellular sources across tissues</summary><section></section>', 'origin27');
  view.append(box);
  const host = box.querySelector('section');
  const colors = {
    B: '#EA945A',
    Endothelial: '#86A667',
    Epithelial: '#E05F48',
    Fibroblast: '#60A897',
    Mast: '#6488B9',
    Mural: '#ACD48A',
    MonoMac: '#8AB6D6',
    NK: '#726BAE',
    Plasma: '#F5BC6E',
    T: '#C7AED5'
  };
  const byShare = (a, b) => b.share - a.share || a.lineage.localeCompare(b.lineage);
  const pct = x => x === 0 ? '0%' : x < .001 ? '&lt;0.1%' : (x * 100).toFixed(1) + '%';
  const downloadName = (...keys) => ['HiMOHub', ...keys].join('_').replace(/[^A-Za-z0-9_-]+/g, '_');
  const bar = r => '<span class="meter27"><span><i style="width:' + 100 * r.share + '%;background:' + (colors[r.lineage] || '#276D9F') + '"></i></span>' + pct(r.share) + '</span>';
  const table = (cols, body) => '<table><thead><tr>' + cols.map(h => '<th scope="col">' + h + '</th>').join('') + '</tr></thead><tbody>' + body + '</tbody></table>';
  const cached = new Map();
  let initialized = false;
  async function init() {
    if (!box.open || initialized) return;
    initialized = true;
    host.textContent = 'Loading program families…';
    try {
      const data = await query16({
        view: 'paper',
        fig: 'F2'
      });
      if (!box.isConnected) return;
      const catalog = data.Family_summary.slice().sort((a, b) => a.name.localeCompare(b.name));
      const genes = new Map(catalog.map(p => [p.short, data.Consensus_genes.filter(g => g.short === p.short).sort((a, b) => a.rank - b.rank).map(r => r.gene)]));
      const search = new Map(catalog.map(p => [p.short, [p.short, p.name, ...genes.get(p.short)].join(' ').toLowerCase()]));
      host.innerHTML = '<div class="select27"><label>Gene or family<input type="search" placeholder="S100A8" maxlength="70" autocomplete="off"></label>' + '<label>Program<select name="program"></select></label><label>Assay<select name="assay"><option value="cell">Single cell</option><option value="nucleus">Single nucleus</option></select></label>' + '<label>Cell class<select name="lineage"></select></label></div>' + '<div class="status27" role="status"></div><section class="report27" hidden>' + '<div class="nav27"></div><details class="pairtest27"><summary>Held-out study comparison · equal cell numbers</summary><article></article></details>' + '<div class="pair27"><section><h3>Share by tissue</h3><div class="scroll27 tissue27"></div>' + '<button class="export27" type="button">Tissue comparison ↓</button></section>' + '<section><h3 class="label27"></h3><div class="scroll27 class27"></div><button type="button" class="classes27">Cell classes ↓</button></section></div>' + '<p>Share is the fraction of a program’s total score in a tissue, averaged equally over contributing study sources. Cell abundance and expression both affect this fraction. Sources count study groups. Select a cell class above to inspect its subtypes. Only positive contributions appear here.</p>' + '<h3 class="labelSub27"></h3><div class="scroll27 sub27"></div><button type="button" class="exportSub27">Subtype shares ↓</button></section>';
      const q = s => host.querySelector(s);
      const input = q('input'),
        program = q('[name=program]'),
        assay = q('[name=assay]'),
        lineage = q('[name=lineage]');
      const status = q('.status27'),
        report = q('.report27'),
        area = q('.tissue27'),
        detail = q('.class27'),
        nav = q('.nav27');
      let site = par.get('site') || 'Skin',
        source = par.get('cellclass') || '',
        serial = 0,
        values = [],
        pair = par.get('pair') || 'Epithelial vs MonoMac';
      if (par.get('assay') === 'nucleus') assay.value = 'nucleus';
      const pairBox = q('.pairtest27');
      pairBox.open = true;
      function compare() {
        const tests = cached.get(program.value).contrasts;
        pairBox.hidden = !tests.length || assay.value !== 'cell';
        if (pairBox.hidden) return;
        const pairs = [...new Set(tests.map(t => t.pair))];
        if (!pairs.includes(pair)) pair = pairs[0];
        const selected = tests.filter(t => t.pair === pair);
        const title = x => x.split(' vs ').map(cap).join(' vs ');
        const comp = pairBox.querySelector('article');
        const pp = x => (100 * x).toFixed(1).replace('-', '−');
        const prob = x => x == null ? '—' : x < .001 ? x.toExponential(2) : x.toFixed(3);
        const [a] = pair.split(' vs ').map(cap);
        comp.innerHTML = '<label>Cell pair <select name="pair">' + options(pairs.map(p => [p, title(p)])) + '</select></label>' + '<p>Share from <b>' + e(a) + '</b> relative to this pair only, using the mean score per cell in each class. Each study group contributes once. These estimates exclude discovery sources and previous examples.</p>' + '<div class="scroll27">' + table(['Organ 1', 'Sources', 'Share', 'Organ 2', 'Sources', 'Share', 'Difference in pp (95% CI)', 'P', 'BH q'], selected.map(t => '<tr><td>' + e(t.first) + '</td><td>' + t.n1 + '</td><td>' + pct(t.mean1) + '</td><td>' + e(t.second) + '</td><td>' + t.n2 + '</td><td>' + pct(t.mean2) + '</td><td>' + pp(t.beta) + ' (' + pp(t.lo) + ' to ' + pp(t.hi) + ')</td><td>' + prob(t.p) + '</td><td>' + prob(t.q) + '</td></tr>').join('')) + '</div><button type="button">Study contrasts ↓</button> <span>Organ 2 minus organ 1, in percentage points.</span>';
        const choose = comp.querySelector('select');
        choose.value = pair;
        choose.onchange = () => {
          pair = choose.value;
          compare();
          inspect(site);
          q('[name=pair]').focus({
            preventScroll: true
          });
        };
        csvButton(comp.querySelector('button'), downloadName('S76', program.value, pair, 'held_out'), () => selected);
      }
      function inspect(chosen) {
        site = chosen;
        const rows = values.filter(r => r.tissue === site).sort(byShare);
        for (const b of area.querySelectorAll('button')) b.setAttribute('aria-pressed', String(b.dataset.site === site));
        const target = new URLSearchParams({
          fig: figure,
          source: program.value,
          assay: assay.value,
          site
        });
        if (source) target.set('cellclass', source);
        if (!pairBox.hidden) target.set('pair', pair);
        const f2 = new URLSearchParams({
          fig: 'F2',
          family: program.value
        });
        const paired = new URLSearchParams({
          fig: 'S77',
          table: 'Source27_paired',
          filter: program.value
        });
        nav.innerHTML = '<span>' + genes.get(program.value).slice(0, 6).map(geneLink).join(' · ') + '</span><a href="#tables?' + e(f2) + '">All program genes</a><a href="#tables?' + e(paired) + '">Paired treatment data</a><a class="link27" href="#tables?' + e(target) + '">Link to this view</a>';
        q('.label27').textContent = site + ' · ' + fmt(rows[0].profiles) + ' profiles';
        const focal = rows.find(r => r.lineage === source) || rows[0];
        detail.innerHTML = table(['Cell class', 'Share', 'Leading subtype'], rows.map(r => '<tr><td><button type="button" data-type="' + e(r.lineage) + '" aria-pressed="' + (r === focal) + '">' + e(cap(r.lineage)) + '</button></td><td>' + bar(r) + '</td><td>' + e(r.share > 0 && r.top_subtype ? r.top_subtype : '—') + '</td></tr>').join(''));
        detail.scrollTop = 0;
        csvButton(q('.classes27'), downloadName('S76', program.value, assay.value, site), () => rows);
        const subrows = cached.get(program.value).subtypes.filter(r => r.tissue === site && r.modality === assay.value && r.lineage === focal.lineage).sort(byShare).map(r => ({
          program: program.value,
          ...r,
          within_class: r.share / focal.share
        }));
        q('.labelSub27').textContent = site + ' · ' + cap(focal.lineage);
        q('.sub27').innerHTML = table(['Subtype', 'Share of tissue', 'Share of class'], subrows.map(s => '<tr><td>' + e(s.name) + '</td><td>' + bar(s) + '</td><td>' + pct(s.within_class) + '</td></tr>').join(''));
        q('.sub27').scrollTop = 0;
        csvButton(q('.exportSub27'), downloadName('S76', program.value, assay.value, site, focal.lineage), () => subrows);
        for (const button of detail.querySelectorAll('button')) button.onclick = () => {
          source = button.dataset.type;
          lineage.value = source;
          render();
          q('.labelSub27').scrollIntoView({
            block: 'center'
          });
        };
      }
      function render() {
        values = cached.get(program.value).rows.filter(r => r.modality === assay.value);
        const classes = [...new Set(values.map(r => r.lineage))].sort((a, b) => cap(a).localeCompare(cap(b)));
        lineage.innerHTML = options([['', 'Leading class'], ...classes.map(c => [c, cap(c)])]);
        lineage.disabled = !values.length;
        if (!classes.includes(source)) source = '';
        lineage.value = source;
        const best = new Map();
        for (const r of values) {
          if (source && r.lineage !== source) continue;
          if (!best.has(r.tissue) || byShare(r, best.get(r.tissue)) < 0) best.set(r.tissue, r);
        }
        const rows = Array.from(best.values()).sort((a, b) => b.share - a.share || a.tissue.localeCompare(b.tissue));
        if (!rows.length) {
          report.hidden = true;
          status.textContent = 'No results for this assay. Try the other assay.';
          return;
        }
        report.hidden = false;
        status.textContent = rows.length + ' tissues. Select a tissue to inspect its cell classes.';
        compare();
        area.innerHTML = table(['Tissue', 'Sources', 'Cell class', 'Share'], rows.map(r => '<tr><td><button type="button" data-site="' + e(r.tissue) + '">' + e(r.tissue) + '</button></td><td>' + fmt(r.sources) + '</td><td>' + e(cap(r.lineage)) + '</td><td>' + bar(r) + '</td></tr>').join(''));
        for (const b of area.querySelectorAll('button')) b.onclick = () => inspect(b.dataset.site);
        csvButton(q('.export27'), downloadName('S76', program.value, assay.value, source || 'leading'), () => rows);
        inspect(best.has(site) ? site : rows[0].tissue);
        const b = area.querySelector('button[aria-pressed=true]');
        area.scrollTop = Math.max(0, b.offsetTop - area.clientHeight / 2);
      }
      async function load() {
        const current = ++serial,
          key = program.value;
        report.hidden = true;
        lineage.innerHTML = '';
        lineage.disabled = true;
        if (!key) {
          status.textContent = 'No match. Try a different gene or program name.';
          return;
        }
        status.textContent = 'Loading contributions…';
        try {
          if (!cached.has(key)) {
            const data = await query16({
              view: 'sources27',
              program: key
            });
            if (data.program !== key || !data.rows?.length) throw Error('Missing program');
            cached.set(key, data);
            if (cached.size > 6) cached.delete(cached.keys().next().value);
          }
          if (current === serial && box.isConnected) render();
        } catch (err) {
          if (current === serial) {
            status.textContent = 'Unable to load this program. Choose a different family or reopen the page.';
            report.hidden = true;
          }
        }
      }
      function filter(wanted) {
        const term = input.value.trim().toLowerCase();
        const matches = catalog.filter(x => search.get(x.short).includes(term));
        program.innerHTML = options(matches.map(x => [x.short, x.name]));
        if (matches.some(v => v.short === wanted)) program.value = wanted;
        program.disabled = !matches.length;
        load();
      }
      input.oninput = () => filter(program.value);
      program.onchange = assay.onchange = load;
      lineage.onchange = () => {
        source = lineage.value;
        render();
      };
      const requested = par.get('source');
      if (requested && !search.has(requested)) input.value = requested.slice(0, 70);
      filter(requested || 'Epithelial stress');
    } catch (err) {
      initialized = false;
      host.textContent = 'Unable to load the source explorer. Close and reopen this section to retry.';
    }
  }
  box.ontoggle = init;
  if (par.has('source')) {
    box.open = true;
    init();
  }
}
