'use strict';

const query16 = p => get('/api/results16?' + new URLSearchParams(p));
async function enrich16(host, id, par) {
  const info = await get('/api/donor15?view=info&id=' + enc(id)),
    list = info.contrasts.filter(c => c.models.length);
  if (!list.length) {
    host.textContent = info.reason || 'No donor contrast for this project.';
    return;
  }
  host.innerHTML = '<div class="choices15"><label>Comparison<select name="comparison"></select></label><label>Population<select name="population"></select></label><label>Filter<input placeholder="Program or gene"></label></div><p></p><div class="plot16"></div><section></section>';
  const [cmp, cell] = host.querySelectorAll('select'),
    q = host.querySelector('input'),
    msg = host.querySelector('p'),
    chart = host.querySelector('div.plot16'),
    table = host.querySelector('section');
  let seq = 0,
    rows = [];
  cmp.innerHTML = options(list.map((v, i) => [i, v.title]));
  function show() {
    const hits = rows.filter(a => (a.program + ' ' + a.genes).toLowerCase().includes(q.value.trim().toLowerCase()));
    chart.innerHTML = hits.length ? '<h3>Program enrichment</h3><div class="sbar16"><b>Down</b><b>Up</b></div>' + forest15(hits.filter(a => a.overlap > 0).map(a => ({
      ...a,
      effect: (a.direction === 'Up' ? 1 : -1) * -Math.log10(Math.max(a.p, 1e-300))
    })), 'program') + '<p>Signed −log₁₀ P</p>' : '';
    table15(table, {
      program: 'Program',
      direction: 'Change',
      overlap: 'Overlap',
      measured: 'Set size',
      hits: 'DE genes',
      background: 'Tested',
      p: 'P',
      q: 'BH q',
      genes: 'Shared genes'
    }, hits, 'program_enrichment_' + id + '_' + cell.value);
  }
  async function update() {
    let j = ++seq;
    try {
      const d = await query16({
        view: 'enrich',
        id,
        model: cell.value
      });
      if (j !== seq) return;
      const c = list[cmp.value],
        m = c.models[cell.selectedIndex];
      rows = d.rows;
      msg.textContent = c.case + ' (n = ' + m.n_case + ') vs ' + c.ref + ' (n = ' + m.n_ref + ')' + (c.paired ? ' · paired' : '') + ' · ' + fmt(d.background) + ' tested genes';
      show();
    } catch (err) {
      msg.textContent = err.message;
      rows = [];
      show();
    }
  }
  function rebuild() {
    cell.innerHTML = options(list[cmp.value].models.map(m => [m.key, m.label + ' · ' + m.cluster]));
    update();
  }
  cmp.onchange = rebuild;
  cell.onchange = update;
  q.oninput = show;
  rebuild();
  host.append(el('details', '<summary>Statistical test</summary><p>One-sided hypergeometric overlap with upregulated or downregulated genes at BH q &lt; 0.05. The background includes all tested genes in this population. At least five program genes must have been tested. BH adjustment covers both directions across programs in this model. The test assesses gene overlap, not donor-level program activity.</p>'));
}
async function explore16(t, b, data) {
  const tracks = data.filter(r => ['Signal track', 'Indexed intervals', 'Genomic intervals', 'Variant summary'].includes(r.kind));
  for (let region of [false, true]) {
    if (region ? !tracks.length : !data.some(d => d.file_id)) continue;
    const host = el('div', '', 'explore16 extra15');
    b.before(host);
    host.innerHTML = '<form class="choices15">' + (region ? '<label>Track<select name="key">' + options(tracks.map(r => [r.key, r.source])) + '</select></label><label>Chromosome<select name="chr"></select></label><label>Start<input name="start" type="number" min="0"></label><label>End<input name="end" type="number" min="1"></label>' : '<label>Find a feature<input name="q" maxlength="500" placeholder="Up to ten exact labels, comma separated"></label>') + '<button class="btn">Search</button></form><div class="try16"></div><p></p><section></section>';
    const form = host.querySelector('form'),
      f = form.elements,
      note = host.querySelector('p'),
      grid = host.querySelector('section'),
      tip = host.querySelector('.try16');
    let seq = 0;
    async function load(ev) {
      ev?.preventDefault();
      const j = ++seq;
      note.textContent = 'Loading…';
      grid.replaceChildren();
      try {
        const d = await query16({
          idx: t.idx,
          view: region ? 'track' : 'features',
          ...Object.fromEntries(new FormData(form))
        });
        if (j !== seq) return;
        let cols = {
          feature: 'Feature',
          source: 'File',
          n: 'Values',
          mean: 'Mean',
          minimum: 'Min',
          maximum: 'Max',
          sd_population: 'SD',
          measurement: 'Measure',
          row: 'Row'
        };
        if (region) {
          f.chr.innerHTML = options(d.chromosomes.map(v => [v, v]));
          f.chr.value = d.chr;
          f.start.value = d.start;
          f.end.value = d.end;
          const g = d.kind === 'Variant summary',
            sig = d.kind === 'Signal track',
            values = d.rows.map(z => g ? z.p == null ? 0 : -Math.log10(Math.max(1e-300, z.p)) : sig ? z.mean : z.count),
            max = Math.max(...values.map(a => Math.abs(a)), 1e-20);
          note.textContent = (g ? 'Peak −log₁₀ P · submitted variant positions' : sig ? 'Mean signal · blue bars indicate negative values' : 'Overlaps per window · intervals can span several windows') + ' · [start, end) · source coordinates';
          tip.innerHTML = '<div class="track16">' + d.rows.map((a, i) => '<i title="' + a.start + '–' + a.end + ' · ' + (values[i] ?? 'no data') + '" style="height:' + Math.abs(values[i]) * 100 / max + '%;background:' + (values[i] < 0 ? '#2062a4' : '#d25a42') + '"></i>').join('') + '</div>';
          cols = {
            chr: 'Chr',
            start: 'Start',
            end: 'End',
            ...(sig ? {
              mean: 'Mean'
            } : {
              count: 'Count'
            }),
            ...(g ? {
              variant: 'Lead variant',
              position: 'Position',
              p: 'Min P'
            } : {}),
            source: 'File'
          };
        } else {
          f.q.value = d.q;
          tip.replaceChildren();
          for (const k of d.examples) {
            const btn = el('button', e(k));
            btn.onclick = () => {
              f.q.value = k;
              load();
            };
            tip.append(btn);
          }
          note.textContent = d.missing.length ? 'No exact match for ' + d.missing.join(', ') : 'Submitted labels and units';
          if (!d.rows.some(r => r.maximum != null)) {
            delete cols.minimum;
            delete cols.maximum;
            delete cols.sd_population;
            cols.mean = 'Value';
          }
        }
        table15(grid, cols, d.rows, 'study_' + t.idx + '_' + (region ? d.chr + '_' + d.start + '_' + d.end : 'features'));
      } catch (err) {
        if (j === seq) note.textContent = err.message;
      }
    }
    form.onsubmit = load;
    if (region) {
      f.key.onchange = () => {
        f.chr.innerHTML = '';
        f.start.value = f.end.value = '';
        load();
      };
      f.chr.onchange = () => {
        f.start.value = f.end.value = '';
        load();
      };
    }
    load();
  }
}
async function signature16(out, id, group, gene) {
  out.classList.add('extra15');
  out.textContent = 'Computing expression…';
  try {
    let d = await query16({
      view: 'signature',
      id,
      group,
      gene
    });
    if (!out.isConnected) return;
    const pair = d.genes.slice(0, 2).join(' × '),
      others = d.genes.map((g, j) => ['m' + j, g]);
    out.innerHTML = '<h3>Mean expression by group</h3><p>' + d.genes.map(e).join(' · ') + ' &nbsp; | &nbsp; ' + fmt(d.n) + ' profiles</p><div class="mat16"></div><section></section>';
    const chart = out.querySelector('.mat16');
    const mx = others.map(([k]) => Math.max(.000001, ...d.rows.map(r => r[k])));
    chart.innerHTML = '<table><thead><tr><th>Group</th><th>N</th>' + d.genes.map(g => '<th>' + e(g) + '</th>').join('') + '<th>' + e(pair) + ' (r)</th></tr></thead><tbody>' + d.rows.slice(0, 15).map(row => '<tr><td>' + e(row.label) + '</td><td>' + fmt(row.n) + '</td>' + others.map(([k], j) => '<td style="background:rgba(32,153,161,' + .51 * row[k] / mx[j] + ')">' + v15(row[k]) + '</td>').join('') + '<td style="background:rgba(' + (row.r < 0 ? '49,107,171' : '222,106,71') + ',' + .67 * Math.abs(row.r) + ')">' + v15(row.r) + '</td></tr>').join('') + '</tbody></table>';
    table15(out.querySelector('section'), {
      label: 'Group',
      n: 'Profiles',
      mean: 'Gene set mean',
      sd: 'SD',
      ...Object.fromEntries(others),
      both: 'Both (%)',
      r: 'Pearson r'
    }, d.rows, 'signature_' + id + '_' + group + '_' + d.genes.join('_'));
    out.querySelector('section').before(el('p', 'The heatmap shows the top 15 groups by mean score. Each gene has its own color scale. Pearson r and joint detection refer to ' + e(pair) + '. Scores average log-normalized expression across the entered genes. Only profiles with all genes measured contribute.'));
  } catch (er) {
    out.textContent = er.message;
  }
}
function resultTables16(view, k, par = new URLSearchParams()) {
  const data = el('details', '<summary>Analysis tables</summary>', 'paper16 extra15');
  view.append(data);
  data.ontoggle = async () => {
    if (!data.open) {
      if (data.isConnected) history.replaceState(null, '', '#tables?fig=' + k);
      return;
    }
    if (data.dataset.loaded) {
      const choice = data.querySelector('select');
      if (choice) history.replaceState(null, '', '#tables?' + new URLSearchParams({
        fig: k,
        table: choice.value
      }));
      return;
    }
    data.dataset.loaded = 'yes';
    try {
      const endpoint = /^S3[4-9]$/.test(k) ? '/api/results17?view=research&figure=' + k : '/api/results16?view=paper&fig=' + k;
      const d = await get(endpoint);
      if (!data.isConnected) return;
      const names = Object.keys(d).filter(k => Array.isArray(d[k]) && d[k].length);
      if (!names.length) {
        data.append(el('p', 'No rows are available for this topic.'));
        return;
      }
      const shortcuts = (route18[k] ? route18[k][2] : supp18[k] || []).filter(([, link]) => String(link).startsWith('tables?fig=' + k + '&table='));
      const labels = new Map(shortcuts.map(([title, link]) => [link.split('&table=')[1], title]));
      if (/^(F3|F8|S5[5-9]|S6[0-9]|S7[0-9])$/.test(k)) names.splice(0, names.length, ...[...labels.keys()].filter(t => names.includes(t)), ...names.filter(t => !labels.has(t)));
      let bar = el('div', '<label>Analysis<select>' + options(names.map(t => [t, /^(F3|F8|S5[5-9]|S6[0-9]|S7[0-9])$/.test(k) ? labels.get(t) || t.replace(/^\w+2[34567]_/, '').replaceAll('_', ' ') : t])) + '</select></label><label>Filter<input type="search" placeholder="Gene, study or program"></label><a download="HiMOHub_' + k + '.json" href="' + e(endpoint) + '">All tables · JSON ↓</a>', 'choices15');
      const sel = bar.querySelector('select'),
        inp = bar.querySelector('input'),
        tab = el('section');
      data.append(bar, tab);
      function render() {
        const rows = d[sel.value],
          q = inp.value.trim().toLowerCase();
        let cols = Object.fromEntries(Object.keys(rows[0]).map(n => [n, n.replaceAll('_', ' ')]));
        const format = {};
        if (sel.value === 'Clinical24_cohorts') {
          cols = {
            study: 'Study',
            source: 'Reference',
            ...cols
          };
          format.source = row => /^https:\/\/(www\.ncbi\.nlm\.nih\.gov|pmc\.ncbi\.nlm\.nih\.gov|pubmed\.ncbi\.nlm\.nih\.gov|www\.ebi\.ac\.uk|www\.nature\.com)\//.test(row.source) ? '<a href="' + e(row.source) + '" target="_blank" rel="noopener noreferrer">Source ↗</a>' : e(row.source);
        }
        table15(tab, cols, rows.filter(t => !q || Object.values(t).join(' ').toLowerCase().includes(q)), k + '_' + sel.value.replaceAll(' ', '_'), format);
      }
      if (names.includes(par.get('table'))) {
        sel.value = par.get('table');
        if (par.get('filter')) inp.value = par.get('filter').slice(0, 120);
      }
      function link() {
        const u = new URLSearchParams({
          fig: k,
          table: sel.value
        });
        if (inp.value.trim()) u.set('filter', inp.value.trim());
        history.replaceState(null, '', '#tables?' + u);
      }
      sel.onchange = () => {
        inp.value = '';
        link();
        render();
      };
      inp.oninput = () => {
        link();
        render();
      };
      render();
      if (data.open) link();
    } catch (err) {
      data.append(el('p', e(err.message)));
    }
  };
  if (par.has('table') || !['source', 'family', 'groups', 'exclude'].some(v => par.has(v))) data.open = true;
}
