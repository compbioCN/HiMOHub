'use strict';

// F2 exposes the source votes behind each label in the atlas heatmap.
function familyViewer20(view, par) {
  const box = el('details', '<summary>Explore 85 program families, their genes and cell classes</summary><section aria-live="polite"></section>', 'families20');
  view.append(box);
  const area = box.querySelector('section');
  let loaded = false;
  async function load() {
    if (!box.open || loaded) return;
    loaded = true;
    area.textContent = 'Loading program families…';
    try {
      const data = await query16({
        view: 'paper',
        fig: 'F2'
      });
      if (!box.isConnected) return;
      const families = data.Family_summary,
        genes = data.Consensus_genes,
        activity = data.Program_activity;
      if (!families?.length || !genes?.length || !activity?.length) throw Error('Missing program data');
      const catalog = families.slice().sort((a, b) => a.name.localeCompare(b.name));
      const index = new Map(catalog.map(v => [v.short, [v.name, v.short, v.theme, ...genes.filter(g => g.short === v.short).map(g => g.gene)].join(' ').toLowerCase()]));
      area.innerHTML = '<div class="find20"><label>Gene or family<input type="search" placeholder="CXCL8" autocomplete="off" maxlength="60"></label><label>Program family<select name="family"></select></label><a class="share20">Link to family</a></div><div class="summary20"></div><div class="columns20"><div><h3>Consensus genes</h3><div class="votes20"></div><button type="button">Gene list ↓</button></div><div><h3>Activity by cell class</h3><div class="scores20"></div><button type="button">Scores ↓</button></div></div>';
      const inp = area.querySelector('input'),
        sel = area.querySelector('select');
      const status = area.querySelector('.summary20'),
        cols = area.querySelector('.columns20');
      const link = area.querySelector('.share20');
      function draw() {
        const model = catalog.find(v => v.short === sel.value);
        link.hidden = cols.hidden = !model;
        if (!model) {
          status.textContent = 'No matching family. Try a gene symbol or a shorter name.';
          return;
        }
        link.href = '#tables?' + new URLSearchParams({
          fig: 'F2',
          family: model.short
        });
        const rows = genes.filter(g => g.short === model.short).sort((a, b) => a.rank - b.rank);
        const ranks = activity.filter(r => r.short === model.short).sort((a, b) => (b.z ?? -Infinity) - (a.z ?? -Infinity));
        status.innerHTML = '<a href="#tables?' + e(new URLSearchParams({
          fig: 'S76',
          source: model.short
        })) + '">Compare cellular sources across tissues →</a><br><b>' + e(model.name) + '</b> · ' + e(model.factors) + ' factors from ' + e(model.sources) + ' sources. Each source can contribute one vote per gene. Scores are standardized across cell classes.';
        const table = (headers, rows) => '<table><thead><tr>' + headers.map(s => '<th scope="col">' + s + '</th>').join('') + '</tr></thead><tbody>' + rows.map(s => '<tr>' + s + '</tr>').join('') + '</tbody></table>';
        area.querySelector('.votes20').innerHTML = table(['Rank', 'Gene', 'Sources'], rows.map(g => '<td>' + e(g.rank) + '</td><td>' + geneLink(g.gene) + '</td><td><i style="width:' + Math.round(62 * g.votes / g.sources) + 'px"></i>' + e(g.votes) + ' / ' + e(g.sources) + '</td>'));
        area.querySelector('.scores20').innerHTML = table(['Cell class', 'Profiles', 'z score'], ranks.map(r => {
          let bg = 'white',
            v = '—';
          if (r.z != null && Number.isFinite(+r.z)) {
            bg = 'rgba(' + (r.z < 0 ? '138,182,214' : '229,148,142') + ',' + Math.min(.92, Math.abs(r.z) / 3) + ')';
            v = Number(r.z).toFixed(2).replace('-', '−');
          }
          return '<td>' + e(cap(r.lineage)) + '</td><td>' + e(fmt(r.n)) + '</td><td style="background:' + bg + '">' + v + '</td>';
        }));
        const base = 'HiMOHub_F2_' + model.short.replace(/[^A-Za-z0-9_-]+/g, '_');
        const buttons = area.querySelectorAll('button');
        csvButton(buttons[0], base + '_genes', () => rows);
        csvButton(buttons[1], base + '_activity', () => ranks);
      }
      function update(wanted) {
        const q = inp.value.trim().toLowerCase();
        const list = catalog.filter(x => index.get(x.short).includes(q));
        sel.innerHTML = options(list.map(x => [x.short, x.name]));
        if (list.some(x => x.short === wanted)) sel.value = wanted;
        sel.disabled = !list.length;
        draw();
      }
      sel.onchange = draw;
      inp.oninput = () => update(sel.value);
      update(par.get('family') || 'Early response');
    } catch (err) {
      loaded = false;
      area.textContent = 'The family tables are unavailable. Reopen this section to try again.';
    }
  }
  box.ontoggle = load;
  if (par.has('family')) {
    box.open = true;
    load();
  }
}
