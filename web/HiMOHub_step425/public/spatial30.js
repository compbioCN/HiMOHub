(() => {
  'use strict';

  const esc = s => String(s ?? '').replace(/[&<>"']/g, z => ({
    '&': '&amp;',
    '<': '&lt;',
    '>': '&gt;',
    '"': '&quot;',
    "'": '&#39;'
  })[z]);
  const url = (params, dl = false) => '/api/spatial30' + (dl ? '/download' : '') + '?' + new URLSearchParams(params);
  const fmt = x => Number(x).toLocaleString('en-US', {
    maximumFractionDigits: 1
  });
  const num = x => x == null ? '—' : x === 0 ? '0' : Math.abs(x) < 0.001 ? x > 0 && +x <= 1e-300 ? '<1e−300' : x.toExponential(2) : String(+x.toPrecision(4));
  const options = (rows, selected) => rows.map(([id, text]) => '<option value="' + esc(id) + '"' + (id === selected ? ' selected' : '') + '>' + esc(text) + '</option>').join('');
  async function api(params) {
    const r = await fetch(url(params));
    let data;
    try {
      data = await r.json();
    } catch {}
    if (!r.ok || !data) throw Error(data?.error || data?.message || 'Section data could not be read.');
    return data;
  }
  const labelName = {
    MonoMac: 'Monocytes & macrophages',
    T: 'T cells',
    B: 'B cells',
    Mural: 'Mural cells',
    NK: 'NK cells',
    DC: 'Dendritic cells'
  };
  const colors = HimoPalette.base;
  const cr = (i, t) => HimoPalette.cat(i, t);
  const short = p => p.startsWith('GEO/') ? p.slice(4) : p.startsWith('ArrayExpress/') ? p.slice(13) : p.includes('/') ? p.slice(p.indexOf('/') + 1) : p;
  const palettes = [['#ffffff', '#276D9F'], ['#ffffff', '#726BAE'], ['#ffffff', '#EA945A', '#E05F48']];
  function mix(a, b, t) {
    let v = [1, 3, 5].map(i => Math.round((1 - t) * parseInt(a.slice(i, i + 2), 16) + t * parseInt(b.slice(i, i + 2), 16)));
    return 'rgb(' + v.join(',') + ')';
  }
  function ramp(x, cs) {
    x = Math.max(0, Math.min(.99999, x)) * (cs.length - 1);
    return mix(cs[Math.floor(x)], cs[Math.floor(x) + 1], x % 1);
  }
  function downloadImage(c, name) {
    const a = document.createElement('a');
    a.href = c.toDataURL('image/png');
    a.download = name + '.png';
    a.click();
  }
  function link(p, label) {
    return '<a class="b30" href="' + esc(url(p, true)) + '">' + esc(label) + '</a>';
  }
  window.spatial30 = async (root, params, index318) => {
    const entryMoran361 = location.hash === '#moran';
    const entry365 = location.hash;
    document.body.classList.add('study68', 'spatial68');
    const $ = id => root.querySelector('#st-' + id);
    const data = index318 || (await api({
      view: 'list'
    }));
    const {
      projects,
      samples
    } = data;
    if (!projects.length) throw Error('No indexed sections found.');
    let tissue = '',
      proj = params.get('project'),
      id = params.get('id'),
      gene = params.get('gene') || '';
    let view = params.get('view') || (gene ? 'expression' : 'qc'),
      m,
      token = 0,
      serial = 0;
    let start366 = null,
      pin366 = null;
    const hash366 = () => location.hash.startsWith('#panel366=');
    function read366() {
      const value = location.hash.slice(10);
      if (!hash366() || value.length > 220) return;
      const fields = /^([0-9a-f]{16})\.(pso|lp|atd|psa)\.(paired|sections|donors)\.(moran|detection)\.([1-9][0-9]?)\.([1-9][0-9]{0,4}(?:,[1-9][0-9]{0,4}){1,23})$/.exec(value);
      if (!fields) return;
      const [, version, dx, level, metric, pos, list] = fields;
      const codes = list.split(',').map(Number);
      if (new Set(codes).size !== codes.length || +pos > codes.length) return;
      return {
        value,
        version,
        dx,
        level,
        metric,
        index: +pos - 1,
        codes
      };
    }
    if (hash366()) {
      const fragment = location.hash;
      const shared = read366();
      try {
        const source = samples.find(s => s.id === id);
        if (!shared || [...params.keys()].join(',') !== 'id' || !source || !['GEO/GSE206391', 'GEO/GSE202011'].includes(source.project)) throw Error();
        const found = await api({
          view: 'panel322',
          id,
          panel366: shared.value
        });
        if (!root.isConnected) return;
        if (fragment !== location.hash) {
          location.reload();
          return;
        }
        if (found.id !== id || found.project !== source.project || found.n !== source.n || found.panel366?.version !== shared.version || found.panel366.codes.join() !== shared.codes.join() || found.rows.length !== shared.codes.length || found.rows.some(r => r.positive == null || !/^[A-Za-z0-9][A-Za-z0-9._-]{0,63}$/.test(r.gene))) throw Error();
        start366 = found;
        view = 'expression';
        gene = found.rows[shared.index].gene;
        pin366 = {
          id,
          gene,
          job: 1
        };
      } catch {
        root.innerHTML = '<section class="wrap sp30"><h1>Spatial transcriptomics</h1><p role="alert">This comparison could not be verified.</p><a href="/spatial">Browse spatial datasets</a></section>';
        return;
      }
    }
    // A history entry can belong to another order of genes or a previous panel.
    // Resolve that entry against the current assay before displaying any values.
    const onBack366 = () => {
      if (!root.isConnected) {
        window.removeEventListener('popstate', onBack366);
        return;
      }
      if (location.pathname !== '/spatial') return;
      if (hash366()) {
        if (!pin366?.restore?.()) location.reload();
      } else if (pin366) location.reload();
    };
    window.addEventListener('popstate', onBack366);
    const titles = {
      qc: 'Overview & QC',
      expression: 'Gene expression',
      svg: 'Variable genes',
      association: 'Cell association',
      communication: 'Communication',
      network: 'Interaction network',
      linked: 'Linked maps',
      mix: 'Cell mixtures',
      role: 'Signaling roles',
      links: 'Spatial contacts',
      profile: 'Region markers'
    };
    if (!(view in titles)) view = 'qc';
    if (proj && !proj.includes('/')) proj = 'GEO/' + proj;
    if (id && !samples.find(s => s.id === id) || proj && !projects.find(p => p.project === proj)) {
      root.innerHTML = '<section class="wrap sp30"><h1>Spatial transcriptomics</h1><p>No indexed spatial map for this selection.</p><a href="/spatial">Browse spatial datasets</a></section>';
      return;
    }
    id = id || projects.find(r => r.project === proj)?.example || 'GSM8674625';
    const list = [...new Set(samples.map(r => r.tissue))].sort();
    const chosen = params.get('tissue');
    if (chosen && samples.some(s => s.id === id && s.tissue === chosen)) tissue = chosen;
    const activeProjects = () => projects.map(p => {
      const rows = samples.filter(z => z.project === p.project && (!tissue || z.tissue === tissue));
      return {
        ...p,
        tissue: [...new Set(rows.map(r => r.tissue))].join(' / '),
        samples: rows.length,
        example: rows[0]?.id
      };
    }).filter(p => p.samples);
    root.innerHTML = '<section class="sp30"><div class="st-head"><div class="st-count">' + projects.length + ' datasets &nbsp; · &nbsp; ' + samples.length + ' sections and regions &nbsp; · &nbsp; ' + list.length + ' tissue groups</div></div><div class="st-body"><details id="st-choose224" open><summary><span id="st-selection224"></span><span>Section &amp; files</span></summary><div class="st-pick"><label>Tissue<select id="st-tissue">' + options([['', 'All tissues'], ...list.map(t => [t, t])], tissue) + '</select></label><label>Dataset<select id="st-project"></select></label><label>Section or region<select id="st-sample"></select></label><span id="st-zip"></span></div></details><label id="st-select224">Analysis<select id="st-view224">' + options(Object.entries(titles), view) + '</select></label><nav id="st-tabs" aria-label="Spatial analysis">' + Object.entries(titles).map(([k, n]) => '<button data-tab="' + k + '">' + n + '</button>').join('') + '</nav><div id="st-result"></div><div id="st-meta44"></div><div id="st-notes"></div></div></section>';
    const fields283 = ['row283', 'table283', 'ref283'];
    let request283 = fields283.some(k => params.has(k)) ? new URLSearchParams(params) : null;
    const resume283 = !!(request283 && history.state?.section276?.id === request283.get('row283'));
    function note283(text = 'The requested section review is unavailable for this view.') {
      request283 = null;
      const note = document.createElement('p');
      note.dataset.alert283 = '';
      note.setAttribute('role', 'status');
      note.textContent = text;
      const table = $('across253')?.querySelector('[data-changes265],[data-limits257]');
      if (table) {
        table.before(note);
        requestAnimationFrame(() => requestAnimationFrame(() => {
          if (note.isConnected) note.scrollIntoView({
            block: 'center',
            behavior: 'instant'
          });
        }));
      } else $('result').before(note);
    }
    if (request283 && (!params.get('across') || !params.get('gene') || !params.get('id') || params.has('box') || view !== 'expression')) note283();
    const compact224 = matchMedia('(max-width: 820px)');
    const choose224 = $('choose224'),
      select224 = $('view224');
    const size224 = () => {
      if (!root.isConnected) {
        compact224.removeEventListener('change', size224);
        return;
      }
      choose224.open = !compact224.matches;
    };
    compact224.addEventListener('change', size224);
    size224();
    select224.onchange = e => {
      view = e.target.value;
      show();
    };
    let within241 = params.get('within') || '',
      minimum241 = params.get('min_n') || '1';
    let lastSection231 = id,
      box231 = '',
      field231 = '',
      type231 = '',
      pair231 = null;
    const linked231 = ['qc', 'expression', 'svg', 'communication'];
    const initial231 = params.get('id') === id && linked231.includes(view);
    function bad231(message) {
      const path = '/spatial?' + new URLSearchParams({
        id,
        view,
        ...(tissue ? {
          tissue
        } : {})
      });
      root.innerHTML = '<section class="wrap sp30"><p role="alert">' + esc(message) + '</p><a href="' + esc(path) + '">Open full section</a></section>';
    }
    if (initial231) {
      if (params.has('box')) {
        const parts = params.get('box').split(',');
        const numbers = parts.map(Number);
        if (parts.length !== 4 || !parts.every(s => s.trim() && s.length < 40 && Number.isFinite(Number(s))) || numbers[0] >= numbers[2] || numbers[1] >= numbers[3]) return bad231('Invalid region coordinates.');
        box231 = numbers.join(',');
      }
      if (view === 'qc') {
        field231 = params.get('layer') || '';
        type231 = field231 === 'atlas' ? params.get('cell') || '' : '';
      }
      if (view === 'communication' && (params.has('ligand') || params.has('receptor'))) {
        pair231 = {
          ligand: params.get('ligand'),
          receptor: params.get('receptor')
        };
      }
    }
    function refresh() {
      if (lastSection231 !== id) {
        lastSection231 = id;
        box231 = '';
        field231 = '';
        type231 = '';
        pair231 = null;
      }
      m = samples.find(z => z.id === id);
      proj = m.project;
      $('selection224').textContent = short(proj) + ' · ' + id;
      const project318 = projects.find(t => t.project === proj);
      const r = project318 && Object.hasOwn(project318, 'idx') ? Number.isInteger(project318.idx) ? project318 : null : cat?.rows?.find(t => t.project === proj && t.assay === 'Spatial RNA');
      const meta = $('meta44');
      if (meta.dataset.project !== proj) {
        meta.replaceChildren();
        meta.dataset.project = proj;
        if (r) detail44(r).then(() => {
          if (proj === r.project) meta.innerHTML = window.meta44(r);
        }).catch(() => {
          if (proj === r.project) {
            meta.textContent = 'Study details unavailable.';
            delete meta.dataset.project;
          }
        });
      }
      $('project').innerHTML = options(activeProjects().map(z => [z.project, z.tissue + ' · ' + short(z.project) + ' · ' + z.platform + ' (' + z.samples + ')']), proj);
      $('sample').innerHTML = options(samples.filter(z => z.project === proj && (!tissue || z.tissue === tissue)).map(z => [z.id, z.id + ' · ' + z.condition + ' (' + fmt(z.n) + ')']), id);
      $('zip').innerHTML = link({
        id
      }, 'Matrix ZIP') + ' <a class="b30" href="/api/sp31/download?view=pdf&id=' + encodeURIComponent(id) + '">Section PDF</a>';
      show();
    }
    $('tissue').onchange = e => {
      tissue = e.target.value;
      id = activeProjects()[0].example;
      gene = '';
      refresh();
    };
    $('project').onchange = e => {
      id = activeProjects().find(z => z.project === e.target.value).example;
      gene = '';
      refresh();
    };
    $('sample').onchange = e => {
      id = e.target.value;
      refresh();
    };
    $('tabs').onclick = e => {
      if (e.target.dataset.tab) {
        view = e.target.dataset.tab;
        show();
      }
    };
    // Old links remain valid. A controlled fragment specifies the reading level
    // and metric, never chat content or measurement values.
    const donors360 = {
      "GSM6086615": "D001",
      "GSM6086616": "D001",
      "GSM6086617": "D002",
      "GSM6086618": "D002",
      "GSM6086619": "D002",
      "GSM6086620": "D003",
      "GSM6086621": "D003",
      "GSM6086622": "D003",
      "GSM6086623": "D004",
      "GSM6086624": "D004",
      "GSM6086625": "D005",
      "GSM6086626": "D005",
      "GSM6086627": "D006",
      "GSM6086628": "D006",
      "GSM6086629": "D006",
      "GSM6086630": "D007",
      "GSM6086631": "D007",
      "GSM6086632": "D008",
      "GSM6086633": "D008",
      "GSM6086634": "D009",
      "GSM6086635": "D009",
      "GSM6086636": "D010",
      "GSM6086637": "D011",
      "GSM6086638": "D012",
      "GSM6086639": "D012",
      "GSM6086640": "D013",
      "GSM6086641": "D013",
      "GSM6086642": "D014",
      "GSM6086643": "D014",
      "GSM6086644": "D013",
      "S206391-01": "D001",
      "S206391-02": "D001",
      "S206391-03": "D001",
      "S206391-04": "D001",
      "S206391-05": "D002",
      "S206391-06": "D002",
      "S206391-07": "D002",
      "S206391-08": "D002",
      "S206391-09": "D003",
      "S206391-10": "D003",
      "S206391-11": "D003",
      "S206391-12": "D003",
      "S206391-13": "D004",
      "S206391-14": "D004",
      "S206391-15": "D004",
      "S206391-16": "D004",
      "S206391-17": "D005",
      "S206391-18": "D005",
      "S206391-19": "D005",
      "S206391-20": "D005",
      "S206391-21": "D006",
      "S206391-22": "D006",
      "S206391-23": "D006",
      "S206391-24": "D006",
      "S206391-25": "D007",
      "S206391-26": "D007",
      "S206391-27": "D007",
      "S206391-28": "D007",
      "S206391-29": "D008",
      "S206391-30": "D008",
      "S206391-31": "D008",
      "S206391-32": "D008",
      "S206391-33": "D009",
      "S206391-34": "D009",
      "S206391-35": "D009",
      "S206391-36": "D009",
      "S206391-37": "D010",
      "S206391-38": "D010",
      "S206391-39": "D010",
      "S206391-40": "D010",
      "S206391-41": "D011",
      "S206391-42": "D011",
      "S206391-43": "D011",
      "S206391-44": "D011",
      "S206391-45": "D012",
      "S206391-46": "D012",
      "S206391-47": "D012",
      "S206391-48": "D012"
    };
    const paired360 = params.get('paired335') === '1' && params.get('id') === id && /^[a-zA-Z0-9][a-zA-Z0-9._-]{0,63}$/.test(gene) && view === 'expression' && [...params.keys()].sort().join(',') === 'gene,id,paired335,view' && Object.hasOwn(donors360, id);
    const roster360 = location.hash === '#donors' && params.get('id') === id && view === 'qc' && [...params.keys()].join(',') === 'id' && Object.hasOwn(donors360, id);
    const start360 = location.search;
    let restore360 = null;
    function keep360() {
      const same = token === 1 && params.get('id') === id && start360 === location.search && !box231;
      return same && (roster360 && view === 'qc' && !type231 && (!field231 || field231 === (m.native ? 'native' : 'depth')) || paired360 && view === 'expression' && gene.toUpperCase() === params.get('gene').toUpperCase());
    }
    function drop360() {
      if (!keep360()) return;
      const u = new URLSearchParams({
        id,
        view,
        gene
      });
      history.replaceState(null, '', '/spatial?' + u);
    }
    function showRoster360() {
      const dx = m.condition?.split(' · ')[0];
      const records = samples.filter(s => s.project === m.project && Object.hasOwn(donors360, s.id) && [dx + ' · lesional', dx + ' · nonlesional'].includes(s.condition));
      if (!records.some(s => s.id === id)) return;
      const node = document.createElement('section');
      node.className = 'unit360';
      node.innerHTML = '<strong>' + esc(short(m.project)) + ' · ' + esc(dx) + '</strong>' + rosterTable360(records.map(s => [donors360[s.id], s.condition === dx + ' · lesional', s.id, '/spatial?' + new URLSearchParams({
        id: s.id
      })]));
      $('upper').append(node);
    }
    function rosterTable360(entries) {
      const donors = new Map();
      for (const [donor, lesional, k, href] of entries) {
        if (!donors.has(donor)) donors.set(donor, [[], []]);
        donors.get(donor)[lesional ? 0 : 1].push('<a target="_blank" rel="noopener" href="' + esc(href) + '">' + esc(k) + '</a>');
      }
      const pairs = [...donors.values()].filter(a => a.every(side => side.length)).length;
      return '<p role="status">' + pairs + ' paired donors of ' + donors.size + ' · ' + entries.length + ' records</p>' + '<div class="scroll360"><table><thead><tr><th>Donor</th><th>Lesional</th><th>Nonlesional</th></tr></thead><tbody>' + [...donors.entries()].sort(([a], [b]) => a.localeCompare(b)).map(([k, sides]) => '<tr><th scope="row">' + esc(k) + '</th>' + sides.map(a => '<td>' + (a.join(' ') || '—') + '</td>').join('') + '</tr>').join('') + '</tbody></table></div>';
    }
    if (paired360) {
      const pop360 = () => {
        if (!root.isConnected) {
          window.removeEventListener('popstate', pop360);
          return;
        }
        if (location.pathname !== '/spatial' || location.search !== start360) return;
        if (!keep360() || !restore360?.()) location.reload();
      };
      window.addEventListener('popstate', pop360);
    }
    let pairURL403 = null;
    function update403(job, key, d, hash = '') {
      if (job !== token || view !== 'expression' || box231 || key !== id || gene.toUpperCase() !== d.x.toUpperCase() || keep360() || pin366) return;
      const base = '/spatial?' + new URLSearchParams({
        id: key,
        view: 'expression',
        gene: d.x,
        other394: d.y
      });
      pairURL403 = {
        job,
        id: key,
        gene: d.x.toUpperCase(),
        url: base + hash
      };
      history.replaceState(null, '', pairURL403.url);
    }
    function state() {
      const share = root.querySelector('.copy366');
      if (share) share.disabled = !!box231;
      if (pin366) {
        if (token === pin366.job && view === 'expression' && id === pin366.id && !box231 && (pin366.gene === gene || pin366.focus?.(gene))) return;
        pin366 = null;
      }
      const active = linked231.includes(view);
      const url = new URLSearchParams({
        id,
        view
      });
      if (tissue) url.set('tissue', tissue);
      if ((view === 'expression' || view === 'svg') && gene) url.set('gene', gene);
      if (view === 'qc' && field231) {
        url.set('layer', field231);
        if (field231 === 'atlas' && type231) url.set('cell', type231);
      }
      if (view === 'communication' && pair231) {
        url.set('ligand', pair231.ligand);
        url.set('receptor', pair231.receptor);
      }
      if (active && box231) url.set('box', box231);
      if (keep360()) return;
      if (pairURL403) {
        if (token === pairURL403.job && id === pairURL403.id && view === 'expression' && !box231 && gene.toUpperCase() === pairURL403.gene) {
          history.replaceState(null, '', pairURL403.url);
          return;
        }
        pairURL403 = null;
      }
      history.replaceState(null, '', '/spatial?' + url);
    }
    function notes() {
      const assay = m.grid === 'knn' ? 'Edges connect up to six nearest neighbors within each field, capped at 1.5 times the field median terminal distance and symmetrized.' : m.grid === 'square' ? 'Edges join adjacent bins on the square lattice.' : 'Edges join adjacent spots on the hexagonal lattice.';
      $('notes').innerHTML = '<details><summary>Methods and reference profiles</summary><p>' + esc(m.platform) + ' · ' + esc(m.source) + '. At least ' + m.minimum[0] + ' counts and ' + m.minimum[1] + ' detected genes per position. ' + assay + ' Uniquely named genes are indexed. Mitochondrial QC appears only for panels containing MT genes. Each map represents one assay area. Repeat sections, related studies and treatment time points may share donors.</p><p>Counts are divided by depth, scaled to 10,000 and transformed with log1p. Relative weights come from a nonnegative ridge fit to lineage profiles from the 23,031,807-profile reference. A matched lineage requires two projects with at least 80% of profiles in the relevant tissue group. Other lineages use a cross-tissue reference. Weights describe relative RNA similarity. They are not measured cell fractions. Domains cluster neighborhood-smoothed weights within each section.</p><p>Variable genes have at least five positive positions. Moran’s I uses the binary neighborhood graph. One-sided P values use a randomization variance and normal approximation, with Benjamini–Hochberg correction per section. Values below 1e−300 are displayed at that bound. These exploratory comparisons use spatial positions, not independent donors.</p><p>Cell association shows Pearson correlations of reference weights or local fractions of native labels. Adjacency enrichment divides the observed contact weight by its expectation under independent edge endpoints. The communication screen uses 4,587 LIANA consensus pairs mapped to HiMOHub. Complex scores use the geometric mean of all subunits. Edge scores average ligand × neighboring receptor expression over directed edges. A positive edge records nearby RNA, not a demonstrated signaling event.</p><a href="' + esc(url({
        id,
        view: 'reference'
      })) + '">Reference projects and marker genes (JSON)</a></details>';
    }
    const err = e => '<p role="alert">' + esc(e.message) + '</p>';
    let draft322 = '',
      open322 = false;
    let guided327 = params.get('example327') === 'skin' && id === 'S206391-03' && view === 'expression' && gene === 'S100A8' && [...params.keys()].sort().join(',') === 'example327,gene,id,view';
    let main397 = null,
      panel397 = null,
      used402 = false;
    const tag397 = ([a, b]) => a.toFixed(3) + '|' + b.toFixed(3);
    function pin397(marker, p, w, h) {
      marker.hidden = !p;
      if (p) {
        marker.style.left = p[0] * 100 / w + '%';
        marker.style.top = p[1] * 100 / h + '%';
      }
    }
    function register397(result, coords, canvas) {
      if (view !== 'expression' || !result.gene || !$('upper').querySelector('#spot394')) return;
      const frame = canvas.parentElement;
      let circle = frame.querySelector('.pin397');
      if (!circle) {
        circle = document.createElement('i');
        circle.className = 'pin397';
        circle.hidden = true;
        frame.append(circle);
      }
      let byKey;
      main397 = {
        id: result.id,
        gene: result.gene,
        canvas,
        mark(row) {
          if (!row || !panel397 || panel397.id !== result.id || !panel397.open() || !canvas.isConnected) {
            circle.hidden = true;
            return false;
          }
          if (!byKey) byKey = new Map(result.xy.map((t, i) => [tag397(t), i]));
          const pixel = coords[byKey.get(tag397(row))];
          pin397(circle, pixel, canvas.width, canvas.height);
          return !!pixel;
        }
      };
      panel397?.sync();
    }
    function mount397({
      d,
      output,
      fold,
      add,
      job,
      key,
      share
    }, entry365) {
      const path = '/api/spotmap397/';
      const labels = ['Neither', d.x + ' only', d.y + ' only', 'Both genes'];
      const names = ['neither', 'x_only', 'y_only', 'both'];
      const colors = ['#b6c6d4', '#2367a0', '#168277', '#ce4227'];
      const state = ([u, v, a, b]) => Number(a > 0) + 2 * Number(b > 0);
      const request = (name, id) => path + name + '?' + new URLSearchParams({
        id,
        x: d.x,
        y: d.y
      });
      const route = id => '/spatial?' + new URLSearchParams({
        id,
        view: 'expression',
        gene: d.x,
        other394: d.y
      });
      const byID = new Map(d.sections.map(s => [s.id, s]));
      const stored = new Map([[key, d.record397]]);
      const box = add(output, 'div', null, 'map397');
      const toolbar = add(box, 'div', null, 'tools397');
      const pick = add(toolbar, 'select');
      pick.setAttribute('aria-label', 'Donor and record');
      const list = [...d.sections].sort((a, b) => a.donor.localeCompare(b.donor) || a.condition.localeCompare(b.condition) || a.id.localeCompare(b.id));
      for (const z of list) {
        const suffix = d.has_blocks ? ' · ' + z.sample : d.paired && z.arm ? ' · ' + (z.arm === 'case' ? 'Lesional' : 'Nonlesional') : '';
        add(pick, 'option', z.donor + ' · ' + z.id + suffix).value = z.id;
      }
      const heading = add(toolbar, 'strong', null, 'title397');
      const anchor = add(toolbar, 'button', 'Return to ' + key);
      anchor.type = 'button';
      anchor.className = 'anchor397';
      const body = add(box, 'div', null, 'body397');
      const hint = add(box, 'div', null, 'load397');
      hint.setAttribute('role', 'status');
      let active = null,
        controller = null,
        last = null,
        paused = false;
      const ok = () => box.isConnected && job === token && fold.open;
      // Only S394's verified patient-matched skin comparisons can open a pair.
      function paired402(z, r, current) {
        const start = !used402 && job === 1 && !last && params.get('id') === r.id && key === r.id && params.get('view') === 'expression' && [...params.keys()].sort().join(',') === 'gene,id,other394,view' && params.get('gene') === d.x && params.get('other394') === d.y && entry365.startsWith('#pair402=');
        if (start) used402 = true;
        const bad = 'The saved records do not match this donor comparison.';
        function unavailable() {
          if (start) hint.textContent = bad;
          return null;
        }
        if (!d.paired || !['GEO/GSE206391', 'GEO/GSE202011'].includes(d.project) || d.unmeasured.length || z.status !== 'included' || !['case', 'ref'].includes(z.arm)) return unavailable();
        const groups = d.groups.filter(g => g.name === z.comparison && g.design === 'paired' && g.weighting === 'records');
        if (groups.length !== 1) return unavailable();
        const g = groups[0],
          people = g.donors.filter(t => t.donor === z.donor);
        if (people.length !== 1) return unavailable();
        const p = people[0];
        if (p.status !== 'included' || !Number.isFinite(p.delta_pp)) return unavailable();
        const arms = ['case', 'ref'],
          titles = {
            case: 'Lesional',
            ref: 'Nonlesional'
          },
          cards = {};
        const check = new Set();
        const agreement = (x, y) => Number.isFinite(x) && Number.isFinite(y) && Math.abs(x - y) < 1e-9;
        for (const arm of arms) {
          const a = p[arm];
          if (!a?.ids?.length || a.ids.length !== a.n_records || a.ids.length !== a.n_measured) return unavailable();
          const values = [];
          for (const rid of a.ids) {
            const s = byID.get(rid);
            if (check.has(rid) || s?.arm !== arm || s.condition !== g[arm] || s.comparison !== g.name || s.donor !== z.donor || s.status !== 'included' || s.n_spots < 1 || s.jointly_measured !== s.n_spots || !agreement(s.joint_pct, 100 * s.both / s.n_spots)) return unavailable();
            check.add(rid);
            values.push(s.joint_pct);
          }
          values.sort((a, b) => a - b);
          const i = values.length >> 1;
          if (!agreement(a.joint_pct, values.length % 2 ? values[i] : (values[i - 1] + values[i]) / 2)) return unavailable();
        }
        if (!check.has(z.id) || d.sections.some(t => t.donor === z.donor && !check.has(t.id)) || !agreement(p.delta_pp, p.case.joint_pct - p.ref.joint_pct)) return unavailable();
        const pct = v => num(v) + '%',
          pp = v => (v > 0 ? '+' : '') + num(v) + ' pp';
        const states = ['all', ...names];
        const button = (parent, text, cls) => {
          const b = add(parent, 'button', text, cls);
          b.type = 'button';
          return b;
        };
        const switcher = button(toolbar, 'Paired records', 'pairToggle402');
        switcher.setAttribute('aria-pressed', 'false');
        const parent = document.createElement('div');
        parent.className = 'paired402';
        parent.hidden = true;
        const more = check.size > 2;
        const comparisons = [];
        for (const a of p.case.ids) for (const b of p.ref.ids) comparisons.push(byID.get(a).joint_pct - byID.get(b).joint_pct);
        const min = Math.min(...comparisons),
          max = Math.max(...comparisons);
        const details = add(parent, 'div', null, 'context402');
        const med = arm => pct(p[arm].joint_pct) + ' (' + p[arm].n_records + (p[arm].n_records === 1 ? ' record)' : ' records)');
        add(details, 'b', 'Both genes · all records · ' + pp(p.delta_pp));
        add(details, 'span', 'Lesional median ' + med('case') + ' − nonlesional median ' + med('ref'));
        const range = more ? add(details, 'div', null, 'range402') : null;
        const selected410 = add(details, 'div', null, 'metricPair410');
        const controls = add(parent, 'div', null, 'filters402');
        controls.setAttribute('role', 'group');
        controls.setAttribute('aria-label', 'Filter both records');
        const grid = add(parent, 'div', null, 'grid402');
        const foot = add(parent, 'nav', null, 'foot402');
        const link = add(foot, 'a', 'Pair link ↗', 'link402');
        const copy = button(foot, 'Copy link', 'copy402');
        const save = button(foot, 'Donor TSV ↓', 'save402');
        add(foot, 'span', 'Spots are identified independently on each coordinate grid.');
        let alive = true,
          enabled = false,
          mode = -1;
        const pins = new Map(),
          requested = new Map();
        const visible = () => enabled && alive && ok() && parent.isConnected;
        const ready = () => cards.case?.data && cards.ref?.data;
        const activeRow = card => card?.data && card.at >= 0 ? card.data.positions[card.at] : null;
        const matches = k => mode === -1 || mode === k;
        function present() {
          save.disabled = copy.hidden = link.hidden = !ready();
          copy.textContent = 'Copy link';
          if (ready()) {
            const c = cards.case,
              f = cards.ref;
            link.href = route(c.id) + '#pair402=' + [f.id, states[mode + 1], c.at + 1, f.at + 1].join('.');
          } else link.removeAttribute('href');
          if (range) {
            range.textContent = 'Single-record differences ' + pp(min) + ' to ' + pp(max);
            if (ready()) range.textContent += ' · Selected records ' + pp(byID.get(cards.case.id).joint_pct - byID.get(cards.ref.id).joint_pct);
          }
          pair410(selected410, ready() && byID.get(cards.case.id), ready() && byID.get(cards.ref.id), pp);
          for (const b of controls.children) b.setAttribute('aria-pressed', String(+b.dataset.filter402 === mode));
          if (enabled) bridge.sync();
        }
        const bridge = {
          id: key,
          open: visible,
          sync() {
            const c = Object.values(cards).find(t => t.id === key && t.data);
            const valid = visible() && main397?.id === key && [d.x, d.y].includes(main397.gene);
            main397?.mark(valid && c ? activeRow(c) : null);
          },
          inspect(point) {
            if (!visible() || main397?.id !== key || ![d.x, d.y].includes(main397.gene)) return '';
            const c = Object.values(cards).find(t => t.id === key && t.data);
            if (!c) return '';
            const j = c.index.get(tag397(point));
            if (j === undefined) return '';
            const t = c.data.positions[j];
            return ' · ' + labels[state(t)] + ' · ' + d.x + ' ' + t[2] + ' · ' + d.y + ' ' + t[3];
          }
        };
        for (const k of [-1, 3, 1, 2, 0]) {
          const b = button(controls, '');
          b.dataset.filter402 = String(k);
          if (k >= 0) add(b, 'i').style.background = colors[k];
          add(b, 'span', k < 0 ? 'All spots' : labels[k]);
          b.onclick = () => {
            mode = k === mode ? -1 : k;
            for (const c of Object.values(cards)) c.paint();
            present();
          };
        }
        function panel(arm) {
          const ids = p[arm].ids;
          const part = add(grid, 'div', null, 'card402');
          part.dataset.arm402 = arm;
          const header = add(part, 'div', null, 'header402');
          add(header, 'strong', titles[arm]);
          const pickOne = add(header, 'select');
          pickOne.setAttribute('aria-label', titles[arm] + ' record');
          if (ids.length > 1) add(pickOne, 'option', 'Choose one of ' + ids.length + ' records').value = '';
          for (const id of ids) add(pickOne, 'option', id).value = id;
          if (ids.length === 1) {
            pickOne.hidden = true;
            add(header, 'span', ids[0]);
          }
          const content = add(part, 'div', null, 'content402');
          const c = {
            id: '',
            data: null,
            at: -1,
            paint() {},
            pending: null
          };
          cards[arm] = c;
          function draw(q, s) {
            if (q.id !== s.id || q.project !== d.project || q.donor !== p.donor || q.condition !== g[arm] || q.x !== d.x || q.y !== d.y || q.unmeasured.length || q.n_spots !== s.n_spots || q.jointly_measured !== s.n_spots || q.positions.length !== s.n_spots) throw Error();
            const n = [0, 0, 0, 0],
              rows = q.positions;
            for (const t of rows) {
              if (!Array.isArray(t) || t.length !== 4 || !t.every(Number.isFinite) || t[2] < 0 || t[3] < 0) throw Error();
              n[state(t)]++;
            }
            if (names.some((k, i) => q.bins[k] !== n[i] || s[k] !== n[i])) throw Error();
            const indices = new Map(rows.map((v, i) => [tag397(v), i]));
            if (indices.size !== rows.length) throw Error();
            if (requested.has(q.id)) {
              const entry = requested.get(q.id);
              requested.delete(q.id);
              if (entry.mode === -1 || state(rows[entry.index]) === entry.mode) pins.set(q.id, entry.index);else hint.textContent = 'A saved position did not match the linked filter.';
            }
            c.data = q;
            c.index = indices;
            content.replaceChildren();
            const line = add(content, 'div', null, 'status402');
            const stat = add(line, 'b');
            const zoom = button(line, '2×');
            zoom.title = 'Enlarge ' + q.id;
            const viewport = add(content, 'div', null, 'window402');
            const field = add(viewport, 'div', null, 'field402');
            const plot = add(field, 'canvas');
            plot.tabIndex = 0;
            plot.setAttribute('aria-label', titles[arm] + ' · ' + q.id + ' · select a spot or use the arrow keys');
            const pin = add(field, 'i', null, 'pin397');
            pin.hidden = true;
            const read = add(content, 'div', null, 'read402');
            const links = add(content, 'nav');
            const single = add(links, 'a', 'Open record ↗');
            const down = add(links, 'a', 'Spots TSV ↓');
            down.href = request('spots.tsv', q.id);
            down.download = '';
            const width = plot.width = 1200,
              height = plot.height = 840,
              ctx = plot.getContext('2d');
            const x = rows.map(t => t[0]),
              y = rows.map(t => t[1]);
            const x0 = Math.min(...x),
              x1 = Math.max(...x),
              y0 = Math.min(...y),
              y1 = Math.max(...y);
            const scale = Math.min(940 / Math.max(1, x1 - x0), 690 / Math.max(1, y1 - y0));
            const left = 648 - scale * (x1 - x0) / 2,
              top = 385 - scale * (y1 - y0) / 2;
            const px = rows.map(([u, v]) => [left + (u - x0) * scale, top + (v - y0) * scale]);
            const radius = Math.min(22, scale * .41);
            const coord = v => String(+v.toFixed(3));
            let shown = [],
              enlarged = false;
            function center() {
              const [x, y] = px[c.at] || [width / 2, height / 2];
              viewport.scrollLeft = field.clientWidth * x / width - viewport.clientWidth / 2;
              viewport.scrollTop = field.clientHeight * y / height - viewport.clientHeight / 2;
            }
            zoom.onclick = () => {
              enlarged = !enlarged;
              field.style.width = enlarged ? '200%' : '100%';
              zoom.textContent = enlarged ? 'Fit' : '2×';
              center();
            };
            function position(i) {
              c.at = i;
              pin397(pin, px[i], width, height);
              single.href = route(q.id) + (i < 0 ? '' : '#spot397=' + (i + 1));
              single.textContent = i < 0 ? 'Open record ↗' : 'Spot ' + (i + 1) + ' ↗';
              read.replaceChildren();
              if (i < 0) {
                delete pin.dataset.position402;
                read.textContent = shown.length ? 'Select a spot to see counts.' : 'No spots in this group.';
              } else {
                pin.dataset.position402 = String(i + 1);
                const [u, v, a, b] = rows[i];
                add(read, 'strong', 'Spot ' + (i + 1) + ' · ' + labels[state(rows[i])]);
                add(read, 'div', d.x + ' ' + fmt(a) + ' · ' + d.y + ' ' + fmt(b) + ' counts');
                add(read, 'div', 'x ' + coord(u) + ' · y ' + coord(v));
              }
            }
            c.paint = () => {
              ctx.fillStyle = '#fff';
              ctx.fillRect(0, 0, width, height);
              const bottom = top + scale * (y1 - y0),
                right = left + scale * (x1 - x0);
              ctx.strokeStyle = '#394e60';
              ctx.lineWidth = 4;
              ctx.beginPath();
              ctx.moveTo(left - 32, top);
              ctx.lineTo(left - 32, bottom + 32);
              ctx.lineTo(right, bottom + 32);
              ctx.stroke();
              ctx.fillStyle = '#101928';
              ctx.font = '39px Arial';
              ctx.textAlign = 'right';
              for (const [v, y] of [[y0, top], [y1, bottom]]) ctx.fillText(coord(v), left - 43, y + 11, left - 48);
              ctx.fillText('y', left - 43, (top + bottom) / 2 + 11);
              ctx.textAlign = 'center';
              for (const [v, x] of [[x0, left], [x1, right]]) ctx.fillText(coord(v), x, bottom + 80);
              ctx.fillText('x', (left + right) / 2, bottom + 80);
              shown = [];
              rows.forEach((t, i) => {
                const k = state(t);
                if (!matches(k)) return;
                shown.push(i);
                ctx.fillStyle = colors[k];
                ctx.beginPath();
                ctx.arc(px[i][0], px[i][1], radius, 0, Math.PI * 2);
                ctx.fill();
              });
              plot.dataset.record402 = q.id;
              plot.dataset.visible402 = String(shown.length);
              stat.textContent = mode === -1 ? fmt(q.n_spots) + ' spots · ' + fmt(n[3]) + ' both (' + pct(s.joint_pct) + ')' : labels[mode] + ' · ' + fmt(shown.length) + ' / ' + fmt(q.n_spots) + ' (' + pct(100 * shown.length / q.n_spots) + ')';
              const j = pins.get(q.id);
              position(j != null && shown.includes(j) ? j : -1);
            };
            function chooseSpot(i) {
              if (i < 0) pins.delete(q.id);else pins.set(q.id, i);
              position(i);
              present();
            }
            plot.onclick = e => {
              const b = plot.getBoundingClientRect(),
                x = width * (e.clientX - b.left) / b.width,
                y = height * (e.clientY - b.top) / b.height;
              let best = -1,
                limit = (scale * .69) ** 2;
              for (const j of shown) {
                const distance = (px[j][0] - x) ** 2 + (px[j][1] - y) ** 2;
                if (distance < limit) {
                  best = j;
                  limit = distance;
                }
              }
              if (best >= 0) chooseSpot(best === c.at ? -1 : best);
            };
            plot.onkeydown = e => {
              if (e.key === 'Escape') {
                chooseSpot(-1);
                return;
              }
              if (!shown.length || !['ArrowLeft', 'ArrowRight', 'ArrowDown', 'ArrowUp', 'Home', 'End'].includes(e.key)) return;
              e.preventDefault();
              const dir = ['ArrowLeft', 'ArrowUp'].includes(e.key) ? -1 : 1;
              const j = e.key === 'End' ? shown.length - 1 : e.key === 'Home' || c.at < 0 ? 0 : (shown.indexOf(c.at) + dir + shown.length) % shown.length;
              chooseSpot(shown[j]);
              if (enlarged) center();
            };
            c.paint();
          }
          function halt() {
            c.pending?.abort();
            c.pending = null;
          }
          c.load = async rid => {
            halt();
            c.id = rid;
            c.data = null;
            c.at = -1;
            c.index = null;
            c.paint = () => {};
            pickOne.value = rid;
            content.replaceChildren();
            present();
            if (!rid) {
              const placeholder = add(content, 'div', null, 'noChoice402');
              add(placeholder, 'strong', 'Both genes · ' + ids.length + ' records');
              for (const id of ids) {
                const s = byID.get(id);
                const choose = button(placeholder, id + ' · ' + s.both + ' / ' + s.n_spots + ' (' + pct(s.joint_pct) + ')');
                choose.onclick = () => c.load(id);
              }
              return;
            }
            const s = byID.get(rid);
            if (!ids.includes(rid) || s?.arm !== arm || s.donor !== p.donor) {
              content.textContent = bad;
              return;
            }
            const req = c.pending = new AbortController();
            const still = () => visible() && c.pending === req && !req.signal.aborted;
            try {
              let item = rid === r.id ? r : stored.get(rid);
              if (!item) {
                content.textContent = 'Loading ' + rid + '…';
                const result = await fetch(request('record.json', rid), {
                  signal: req.signal
                });
                if (!result.ok) throw Error();
                item = await result.json();
              }
              if (!still()) return;
              draw(item, s);
              if (rid !== key) {
                stored.delete(rid);
                stored.set(rid, item);
                if (stored.size > 5) stored.delete([...stored.keys()][1]);
              }
              present();
            } catch {
              if (!still()) return;
              c.data = null;
              c.paint = () => {};
              content.textContent = 'Record unavailable. ';
              button(content, 'Try again').onclick = () => c.load(rid);
              present();
            } finally {
              if (c.pending === req) c.pending = null;
            }
          };
          c.halt = halt;
          pickOne.onchange = () => c.load(pickOne.value);
        }
        panel('case');
        panel('ref');
        copy.onclick = async () => {
          if (!ready()) return;
          const target = link.href;
          try {
            await navigator.clipboard.writeText(target);
            if (visible() && link.href === target) copy.textContent = 'Copied';
          } catch {
            if (visible() && link.href === target) {
              copy.textContent = 'Use Pair link';
              link.focus();
            }
          }
        };
        save.onclick = () => {
          if (!ready()) return;
          const rows = [['project', 'donor', 'comparison', 'x', 'y', 'arm', 'record', 'source', 'condition', 'both', 'n_spots', 'joint_pct', 'all_records_arm_median_pct', 'all_records_lesional_minus_nonlesional_pp', 'single_record_min_pp', 'single_record_max_pp', 'selected_record', 'selected_records_only_pp', 'visible_filter', 'n_visible', 'spot_row', 'x_coord', 'y_coord', 'x_count', 'y_count', 'spot_detection', 'record_url', 'source_url']];
          const delta = byID.get(cards.case.id).joint_pct - byID.get(cards.ref.id).joint_pct;
          for (const arm of arms) {
            const c = cards[arm];
            for (const id of p[arm].ids) {
              const s = byID.get(id),
                selected = id === c.id,
                t = selected ? activeRow(c) : null;
              rows.push([d.project, p.donor, g.name, d.x, d.y, arm, id, s.source, s.condition, s.both, s.n_spots, s.joint_pct, p[arm].joint_pct, p.delta_pp, min, max, Number(selected), delta, states[mode + 1], mode < 0 ? s.n_spots : s[names[mode]], t ? c.at + 1 : '', ...(t || ['', '', '', '']), t ? names[state(t)] : '', route(id) + (t ? '#spot397=' + (c.at + 1) : ''), d.source_url]);
            }
          }
          const blob = new Blob([rows.map(a => a.join('\t') + '\n').join('')], {
            type: 'text/tab-separated-values;charset=utf-8'
          });
          const a = document.createElement('a');
          a.download = [short(d.project), p.donor, d.x, d.y, 'records.tsv'].join('_').replaceAll('/', '_');
          a.href = URL.createObjectURL(blob);
          a.click();
          setTimeout(() => URL.revokeObjectURL(a.href), 3000);
        };
        const originalHeading = heading.textContent;
        let initialized = false;
        function begin(saved) {
          enabled = true;
          switcher.setAttribute('aria-pressed', 'true');
          switcher.textContent = 'Back to ' + z.id;
          pick.hidden = true;
          anchor.hidden = true;
          body.hidden = true;
          parent.hidden = false;
          box.append(parent);
          heading.textContent = p.donor + ' · ' + g.name;
          hint.textContent = '';
          panel397 = bridge;
          if (!initialized) {
            initialized = true;
            const {
              selected,
              at
            } = current();
            mode = saved ? saved.mode : selected;
            if (!saved && at >= 0) pins.set(r.id, at);
            for (const arm of arms) {
              const rid = saved ? saved[arm] : z.arm === arm ? z.id : p[arm].ids.length === 1 ? p[arm].ids[0] : '';
              if (saved?.spots[arm]) requested.set(rid, {
                mode,
                index: saved.spots[arm] - 1
              });
              cards[arm].load(rid);
            }
          } else {
            for (const c of Object.values(cards)) if (c.id && !c.data) c.load(c.id);
          }
          present();
        }
        function close() {
          enabled = false;
          for (const c of Object.values(cards)) c.halt();
          parent.remove();
          body.hidden = false;
          pick.hidden = false;
          anchor.hidden = z.id === key;
          switcher.setAttribute('aria-pressed', 'false');
          switcher.textContent = 'Paired records';
          heading.textContent = originalHeading;
          hint.textContent = '';
          panel397 = controller;
          controller?.sync();
        }
        switcher.onclick = () => enabled ? close() : begin();
        if (start) {
          const parts = /^#pair402=([a-zA-Z0-9-]{1,32})\.(all|neither|x_only|y_only|both)\.(0|[1-9]\d{0,3})\.(0|[1-9]\d{0,3})$/.exec(entry365);
          if (!parts || z.arm !== 'case' || !p.ref.ids.includes(parts[1]) || +parts[3] > z.n_spots || +parts[4] > byID.get(parts[1]).n_spots) hint.textContent = bad;else {
            update403(job, key, d, entry365);
            begin({
              case: z.id,
              ref: parts[1],
              mode: states.indexOf(parts[2]) - 1,
              spots: {
                case: +parts[3],
                ref: +parts[4]
              }
            });
          }
        }
        return {
          active: () => enabled,
          toggle(open) {
            for (const c of Object.values(cards)) {
              if (!open) c.halt();else if (c.id && !c.data) c.load(c.id);
            }
            bridge.sync();
          },
          dispose() {
            if (enabled) close();
            alive = false;
            switcher.remove();
            parent.remove();
          }
        };
      }
      let pair402 = null;
      function end() {
        pair402?.dispose();
        pair402 = null;
        active?.abort();
        active = null;
        if (panel397 === controller) panel397 = null;
        controller = null;
        main397?.mark(null);
      }
      function dispose() {
        end();
        body.replaceChildren();
        stored.clear();
      }
      function render(z, r) {
        const total = r.n_spots;
        if (r.id !== z.id || r.project !== d.project || r.donor !== z.donor || r.condition !== z.condition || r.x !== d.x || r.y !== d.y || r.unmeasured.length || total !== z.n_spots || r.positions.length !== total || r.jointly_measured !== total) throw Error();
        const counts = [0, 0, 0, 0];
        for (const t of r.positions) {
          if (!Array.isArray(t) || t.length !== 4 || !t.every(Number.isFinite)) throw Error();
          counts[state(t)]++;
        }
        if (names.some((k, i) => counts[i] !== r.bins[k] || counts[i] !== z[k])) throw Error();
        body.replaceChildren();
        hint.textContent = '';
        heading.dataset.record397 = z.id;
        heading.textContent = (d.paired && z.comparison ? z.comparison : z.condition) + (z.status === 'unpaired' ? ' · Unpaired' : z.status === 'outside_contrast' ? ' · Outside comparison' : '');
        const viewport = add(body, 'div', null, 'viewport397');
        const frame = add(viewport, 'div', null, 'lattice397');
        const c = add(frame, 'canvas');
        const dot = add(frame, 'i', null, 'pin397');
        dot.hidden = true;
        const ctx = c.getContext('2d');
        const w = c.width = 1280,
          h = c.height = 840;
        c.tabIndex = 0;
        c.setAttribute('aria-label', z.id + ' · ' + d.x + ' and ' + d.y + ' spot detection. Arrow keys move between spots.');
        const side = add(body, 'div', null, 'side397');
        const stats = add(side, 'div', null, 'stats397');
        add(stats, 'b', r.coordinate_system);
        const zoom = add(stats, 'div', null, 'zoom397');
        const control = (text, name) => {
          const button = add(zoom, 'button', text);
          button.type = 'button';
          button.setAttribute('aria-label', name);
          button.title = name;
          return button;
        };
        const less = control('−', 'Zoom out'),
          reset = control('1×', 'Reset zoom'),
          more = control('+', 'Zoom in');
        const groups = add(side, 'div', null, 'keys397');
        groups.setAttribute('role', 'group');
        groups.setAttribute('aria-label', 'Show spots');
        const rows = r.positions;
        const byKey = new Map(rows.map((t, i) => [tag397(t), i]));
        const us = rows.map(t => t[0]),
          vs = rows.map(t => t[1]);
        const left = Math.min(...us),
          top = Math.min(...vs),
          dx = Math.max(...us) - left,
          dy = Math.max(...vs) - top;
        const scale = Math.min((w - 56) / Math.max(1, dx), (h - 56) / Math.max(1, dy));
        const radius = Math.max(1.3, Math.min(18, .41 * scale));
        const pixels = rows.map(([u, v]) => [(u - left - dx / 2) * scale + w / 2, (v - top - dy / 2) * scale + h / 2]);
        const buttons = new Map();
        let selected = -1,
          at = -1,
          shown = [];
        for (const code of [-1, 3, 1, 2, 0]) {
          const n = code < 0 ? total : counts[code],
            text = code < 0 ? 'All spots' : labels[code];
          const b = add(groups, 'button');
          b.type = 'button';
          b.dataset.state397 = String(code);
          const mark = add(b, 'i');
          mark.style.background = code < 0 ? 'linear-gradient(90deg,' + colors.slice(1).join(',') + ')' : colors[code];
          add(b, 'span', text);
          add(b, 'b', fmt(n));
          add(b, 'span', code < 0 ? '100%' : num(n * 100 / total) + '%');
          b.onclick = () => paint(selected === code ? -1 : code);
          buttons.set(code, b);
        }
        const read = add(side, 'div', null, 'read397');
        const jump = add(side, 'nav');
        const trace = add(jump, 'button', 'Expression map ↓');
        trace.type = 'button';
        trace.hidden = true;
        const open = add(jump, 'a', 'Open record ↗');
        open.href = route(z.id);
        const download = add(jump, 'a', 'TSV ↓');
        download.title = 'All spots in ' + z.id;
        download.href = request('spots.tsv', z.id);
        download.download = '';
        const image = add(jump, 'button', 'PNG ↓');
        image.title = 'Full lattice with the selected filter';
        image.type = 'button';
        const deep = add(jump, 'a', '');
        deep.hidden = true;
        image.onclick = () => {
          const saved = document.createElement('canvas');
          saved.width = w;
          saved.height = h + 248;
          const cx = saved.getContext('2d');
          cx.fillStyle = '#fff';
          cx.fillRect(0, 0, w, saved.height);
          cx.fillStyle = '#101723';
          cx.font = 'bold 32px Arial';
          cx.fillText(z.id + ' · ' + z.donor + ' · ' + z.condition, 22, 43, w - 44);
          cx.font = '26px Arial';
          cx.fillText(d.x + ' + ' + d.y + ' · ' + (selected < 0 ? 'All spots' : labels[selected]) + ' · ' + fmt(shown.length) + ' / ' + fmt(total), 22, 83, w - 44);
          cx.drawImage(c, 0, 104);
          for (const [j, k] of [3, 1, 2, 0].entries()) {
            const x = 24 + j % 2 * (w / 2),
              y = h + 136 + 48 * Math.floor(j / 2);
            cx.fillStyle = colors[k];
            cx.beginPath();
            cx.arc(x + 12, y - 9, 11, 0, Math.PI * 2);
            cx.fill();
            cx.fillStyle = '#101723';
            cx.fillText(labels[k] + ' · ' + fmt(counts[k]), x + 38, y, w / 2 - 72);
          }
          cx.fillText('Counts per record · A spot may contain multiple cells', 22, h + 228, w - 44);
          downloadImage(saved, (z.id + '_' + d.x + '_' + d.y + '_' + (selected < 0 ? 'all' : names[selected])).replaceAll('/', '_'));
        };
        function sync() {
          const same = main397?.id === r.id && (main397.gene === d.x || main397.gene === d.y);
          const marked = main397?.mark(same && at >= 0 ? rows[at] : null);
          trace.hidden = !same || at >= 0 && !marked || !main397?.canvas.isConnected;
          if (!trace.hidden) trace.textContent = main397.gene + ' map ↓';
          open.hidden = !trace.hidden;
          share.href = route(r.id);
          deep.hidden = at < 0;
          if (at >= 0) {
            deep.href = share.href + '#spot397=' + (at + 1);
            deep.textContent = 'Spot ' + (at + 1) + ' ↗';
            deep.title = 'Direct link to this spot in ' + z.id;
          }
          if (!open.hidden) open.href = at < 0 ? share.href : deep.href;
        }
        trace.onclick = () => {
          if (!trace.hidden && main397) main397.canvas.scrollIntoView({
            block: 'center'
          });
        };
        let factor = 1;
        function center(pos) {
          viewport.scrollLeft = frame.clientWidth * pos[0] / w - viewport.clientWidth / 2;
          viewport.scrollTop = frame.clientHeight * pos[1] / h - viewport.clientHeight / 2;
        }
        function resize(value) {
          const target = at >= 0 ? pixels[at] : [(viewport.scrollLeft + viewport.clientWidth / 2) * w / frame.clientWidth, (viewport.scrollTop + viewport.clientHeight / 2) * h / frame.clientHeight];
          factor = value;
          frame.style.width = factor * 100 + '%';
          reset.textContent = factor + '×';
          less.disabled = factor === 1;
          more.disabled = factor === 4;
          if (value > 1) center(target);else {
            viewport.scrollLeft = 0;
            viewport.scrollTop = 0;
          }
        }
        less.onclick = () => resize(factor / 2);
        more.onclick = () => resize(factor * 2);
        reset.onclick = () => resize(1);
        resize(1);
        function focus(i) {
          if (i === at) return;
          at = i;
          pin397(dot, pixels[i], w, h);
          read.replaceChildren();
          if (i < 0) read.textContent = shown.length ? 'Select a spot to see counts.' : 'No spots in this group.';else {
            const [u, v, a, b] = rows[i];
            dot.dataset.position397 = String(i + 1);
            add(read, 'strong', 'Spot ' + fmt(i + 1) + ' · ' + labels[state(rows[i])]);
            add(read, 'div', d.x + ' ' + fmt(a) + ' · ' + d.y + ' ' + fmt(b) + ' counts');
            add(read, 'div', 'x ' + Number(u.toFixed(3)) + ' · y ' + Number(v.toFixed(3)));
          }
          sync();
        }
        function paint(code) {
          selected = code;
          for (const [j, b] of buttons) b.setAttribute('aria-pressed', String(code === j));
          ctx.fillStyle = '#ffffff';
          ctx.fillRect(0, 0, w, h);
          shown = [];
          for (let i = 0; i < total; i++) {
            const k = state(rows[i]);
            if (code >= 0 && k !== code) continue;
            shown.push(i);
            const [u, v] = pixels[i];
            ctx.fillStyle = colors[k];
            ctx.beginPath();
            ctx.arc(u, v, radius, 0, Math.PI * 2);
            ctx.fill();
          }
          c.dataset.visible397 = String(shown.length);
          at = -2;
          focus(-1);
        }
        function hit(e) {
          const rect = c.getBoundingClientRect(),
            x = (e.clientX - rect.left) * w / rect.width,
            y = (e.clientY - rect.top) * h / rect.height;
          let dist = Math.max(radius * 1.4, Math.min(scale * .7, 12 * w / rect.width)) ** 2,
            best = -1;
          for (const i of shown) {
            const [u, v] = pixels[i],
              sq = (u - x) ** 2 + (v - y) ** 2;
            if (sq < dist) {
              best = i;
              dist = sq;
            }
          }
          if (best >= 0) focus(best);
        }
        c.onpointermove = e => {
          if (e.pointerType === 'mouse') hit(e);
        };
        c.onclick = hit;
        c.onkeydown = e => {
          if (e.key === 'Escape') {
            focus(-1);
            return;
          }
          if (!shown.length || !['ArrowLeft', 'ArrowUp', 'ArrowRight', 'ArrowDown', 'Home', 'End'].includes(e.key)) return;
          e.preventDefault();
          const dir = e.key === 'ArrowLeft' || e.key === 'ArrowUp' ? -1 : 1;
          const j = e.key === 'End' ? shown.length - 1 : e.key === 'Home' || at < 0 ? 0 : (shown.indexOf(at) + dir + shown.length) % shown.length;
          focus(shown[j]);
          if (factor > 1) center(pixels[at]);
        };
        panel397 = controller = {
          id: r.id,
          sync,
          open: ok,
          inspect(row) {
            if (!ok() || main397?.id !== r.id || ![d.x, d.y].includes(main397.gene)) return '';
            const i = byKey.get(tag397(row));
            if (i === undefined) return '';
            const k = state(rows[i]);
            if (selected === -1 || k === selected) {
              focus(i);
              if (factor > 1) center(pixels[i]);
            }
            return ' · ' + labels[k] + ' · ' + d.x + ' ' + rows[i][2] + ' · ' + d.y + ' ' + rows[i][3];
          }
        };
        paint(-1);
        if (!last && job === 1 && params.get('id') === r.id && key === r.id && params.get('gene') === r.x && params.get('other394') === r.y && /^#spot397=[1-9]\d{0,3}$/.test(entry365)) {
          const n = Number(entry365.slice(9));
          if (n <= total) {
            focus(n - 1);
            update403(job, key, d, entry365);
          }
        }
        pair402 = paired402(z, r, () => ({
          selected,
          at
        }));
        last = r.id;
      }
      async function choose(id, scroll = false) {
        const z = byID.get(id);
        if (!z || !ok()) return;
        end();
        pick.value = id;
        anchor.hidden = id === key;
        body.replaceChildren();
        heading.textContent = '';
        delete heading.dataset.record397;
        hint.textContent = 'Loading ' + id + '…';
        share.href = route(id);
        const req = active = new AbortController();
        const current = () => active === req && ok() && !req.signal.aborted;
        if (scroll) {
          box.scrollIntoView({
            block: 'start'
          });
          pick.focus({
            preventScroll: true
          });
        }
        try {
          let r = stored.get(id);
          if (!r) {
            const res = await fetch(request('record.json', id), {
              signal: req.signal
            });
            if (!res.ok) throw Error();
            r = await res.json();
          }
          if (!current()) return;
          render(z, r);
          if (id !== key) {
            stored.delete(id);
            stored.set(id, r);
            if (stored.size > 5) stored.delete([...stored.keys()][1]);
          }
        } catch {
          if (!current()) return;
          body.replaceChildren();
          heading.textContent = '';
          hint.textContent = 'Record unavailable. ';
          const retry = add(hint, 'button', 'Try again');
          retry.type = 'button';
          retry.onclick = () => choose(id);
        }
      }
      anchor.onclick = () => choose(key);
      pick.onchange = () => choose(pick.value);
      choose(key);
      return {
        dispose,
        toggle(open) {
          if (pair402?.active()) {
            pair402.toggle(open);
            return;
          }
          if (!open) {
            paused = !controller;
            if (paused) end();else main397?.mark(null);
          } else if (paused) {
            paused = false;
            choose(pick.value);
          } else controller?.sync();
        },
        bind(a, rid) {
          a.href = route(rid);
          a.onclick = e => {
            if (e.button === 0 && !e.metaKey && !e.ctrlKey && !e.shiftKey && !e.altKey) {
              e.preventDefault();
              choose(rid, true);
            }
          };
        }
      };
    }
    function sign408(a, b) {
      return a === 1 ? 'higher' : b === -1 ? 'lower' : a === 0 && b === 0 ? 'equal' : a === 0 ? 'higher_or_equal' : b === 0 ? 'lower_or_equal' : 'both_signs';
    }
    // Retain rational numbers until reporting. A shared reference remains a single
    // record of the corresponding donor, even if there are several lesional records.
    const metrics410 = {
      joint_pct: 'Double detection',
      marginal_product_pct: 'Marginal product',
      excess_pp: 'Observed − product'
    };
    // Work with the exact counts from a single measured record throughout.
    function counts410(s) {
      const n = s.n_spots,
        b = s.both,
        x = s.x_detected,
        y = s.y_detected;
      if (![n, b, x, y].every(Number.isSafeInteger) || n <= 0 || s.jointly_measured !== n || b < 0 || x < b || y < b || x > n || y > n || x + y - b > n || x - b !== s.x_only || y - b !== s.y_only || n - x - y + b !== s.neither) throw Error('Invalid record counts');
      const N = BigInt(n),
        B = BigInt(b),
        P = BigInt(x) * BigInt(y);
      const readings = {
        joint_pct: {
          n: B,
          d: N
        },
        marginal_product_pct: {
          n: P,
          d: N * N
        },
        excess_pp: {
          n: B * N - P,
          d: N * N
        }
      };
      for (const k of Object.keys(metrics410)) {
        const v = readings[k];
        if (!Number.isFinite(s[k]) || Math.abs(100 * Number(v.n) / Number(v.d) - s[k]) > 1e-10) throw Error('Invalid record metric');
      }
      return readings;
    }
    function pair410(target, left, right, pp) {
      target.hidden = !(left && right);
      target.textContent = '';
      if (target.hidden) return;
      try {
        const a = counts410(left),
          b = counts410(right);
        const gap = k => 100 * Number(a[k].n * b[k].d - b[k].n * a[k].d) / Number(a[k].d * b[k].d);
        const product = gap('marginal_product_pct'),
          excess = gap('excess_pp');
        target.textContent = 'Selected pair · product ' + pp(product) + ' · observed − product ' + pp(excess);
      } catch {
        target.hidden = true;
      }
    }
    function ranges408(d, metric = 'joint_pct') {
      if (!Object.hasOwn(metrics410, metric)) throw Error('Unknown metric');
      const check = ok => {
        if (!ok) throw Error('Inconsistent paired records');
      };
      const known = {
        'GEO/GSE206391': {
          'Atopic dermatitis': 4,
          'Lichen planus': 5,
          'Psoriasis': 3
        },
        'GEO/GSE202011': {
          'Psoriasis': 5,
          'Psoriatic arthritis': 4
        }
      };
      if (!d.paired || !Object.hasOwn(known, d.project) || d.unmeasured.length) return [];
      const cohorts = known[d.project];
      const compare = (a, b) => sign(a.n * b.d - b.n * a.d);
      const sign = n => n === 0n ? 0 : n > 0n ? 1 : -1;
      const diff = (a, b) => ({
        n: a.n * b.d - b.n * a.d,
        d: a.d * b.d
      });
      const avg = (a, b) => ({
        n: a.n * b.d + b.n * a.d,
        d: 2n * a.d * b.d
      });
      const med = values => {
        const z = [...values].sort(compare),
          j = z.length >> 1;
        return z.length % 2 ? z[j] : avg(z[j - 1], z[j]);
      };
      const value = a => 100 * Number(a.n) / Number(a.d);
      const near = (x, y) => Number.isFinite(y) && Math.abs(value(x) - y) < 1e-10;
      function limits(full, low, high) {
        check(compare(low, full) <= 0 && compare(full, high) <= 0);
        const a = sign(low.n),
          b = sign(high.n);
        const direction = sign408(a, b);
        return {
          full: value(full),
          low: value(low),
          high: value(high),
          direction
        };
      }
      const route = (l, r) => '/spatial?' + new URLSearchParams({
        id: l,
        view: 'expression',
        gene: d.x,
        other394: d.y
      }) + '#pair402=' + r + (metric === 'joint_pct' ? '.both.0.0' : '.all.0.0');
      const allRows = new Map(d.sections.map(s => [s.id, s])),
        used = new Set(),
        seen = new Set();
      check(allRows.size === d.sections.length && d.n_records === d.sections.length);
      check(d.groups.length === Object.keys(cohorts).length && new Set(d.groups.map(g => g.name)).size === d.groups.length);
      const results = [];
      for (const g of d.groups) {
        const prior = g.metrics[metric];
        check(g.design === 'paired' && g.weighting === 'records' && Object.hasOwn(cohorts, g.name));
        check(g.eligible_pairs === cohorts[g.name] && prior.n_pairs === g.eligible_pairs);
        const included = g.donors.filter(p => p.status === 'included');
        check(included.length === prior.n_pairs && prior.n_case === prior.n_pairs && prior.n_ref === prior.n_pairs);
        const people = [],
          fulls = [],
          lows = [],
          highs = [];
        const groups = {
          higher: 0,
          lower: 0,
          equal: 0,
          higher_or_equal: 0,
          lower_or_equal: 0,
          both_signs: 0
        };
        let repeats = 0;
        for (const p of included) {
          check(p.donor && !seen.has(p.donor));
          seen.add(p.donor);
          const sides = {};
          for (const arm of ['case', 'ref']) {
            const a = p[arm];
            check(a && a.ids.length >= 1 && a.ids.length === a.n_records && a.n_measured === a.n_records);
            let n = 0,
              hits = 0;
            const items = [...a.ids].sort().map(id => {
              const s = allRows.get(id);
              check(!used.has(id) && s?.status === 'included' && s.comparison === g.name && s.donor === p.donor && s.arm === arm && s.condition === g[arm] && /^[A-Za-z0-9-]+$/.test(id));
              used.add(id);
              check(Number.isSafeInteger(s.n_spots) && s.n_spots > 0 && s.jointly_measured === s.n_spots && Number.isSafeInteger(s.both) && s.both >= 0 && s.both <= s.n_spots);
              const ratio = counts410(s)[metric];
              check(near(ratio, s[metric]));
              n += s.n_spots;
              hits += s.both;
              return {
                id,
                ratio,
                both: s.both,
                n: s.n_spots,
                x: s.x_detected,
                y: s.y_detected
              };
            });
            const m = med(items.map(i => i.ratio));
            check(n === a.n_spots && n === a.jointly_measured && hits === a.both && near(m, a[metric]));
            sides[arm] = {
              m,
              items
            };
          }
          const full = diff(sides.case.m, sides.ref.m);
          check(near(full, p.deltas_pp[metric]) && (metric !== 'joint_pct' || near(full, p.delta_pp)));
          if (sides.case.items.length > 1 || sides.ref.items.length > 1) repeats++;
          // Extremal record choices are witnesses, never extra observations.
          let low, high;
          for (const l of sides.case.items) for (const r of sides.ref.items) {
            const sample = {
              v: diff(l.ratio, r.ratio),
              case: l.id,
              ref: r.id
            };
            if (!low || compare(sample.v, low.v) < 0) low = sample;
            if (!high || compare(sample.v, high.v) > 0) high = sample;
          }
          const selected = t => ({
            case: t.case,
            ref: t.ref,
            link: route(t.case, t.ref)
          });
          const armInfo = side => ({
            median: value(side.m),
            records: side.items.map(({
              id,
              both,
              n,
              x,
              y
            }) => ({
              id,
              both,
              n,
              x,
              y
            }))
          });
          const pResult = {
            donor: p.donor,
            ...limits(full, low.v, high.v),
            case: armInfo(sides.case),
            ref: armInfo(sides.ref),
            minimum: selected(low),
            maximum: selected(high)
          };
          groups[pResult.direction]++;
          people.push(pResult);
          fulls.push(full);
          lows.push(low.v);
          highs.push(high.v);
        }
        // Median is coordinate-wise monotonic. The lower (upper) endpoint is
        // attained by selecting one minimizing (maximizing) pair per donor.
        const observed = med(fulls);
        check(near(observed, prior.delta_pp));
        check([prior.up, prior.down, prior.tied].every((n, i) => n === fulls.filter(t => sign(t.n) === [1, -1, 0][i]).length));
        results.push({
          name: g.name,
          n: people.length,
          repeats,
          ...limits(observed, med(lows), med(highs)),
          groups,
          people
        });
      }
      check(d.sections.every(s => used.has(s.id) === (s.status === 'included')));
      return results;
    }
    function panel408(d, host, add) {
      const fold = add(host, 'details', null, 'ranges408');
      add(fold, 'summary', 'Record choice by disease');
      const chooser = add(fold, 'label', null, 'chooser410');
      add(chooser, 'strong', 'Measure');
      const select = add(chooser, 'select');
      select.dataset.metric410 = '';
      for (const [key, name] of Object.entries(metrics410)) add(select, 'option', name).value = key;
      let metric = 'joint_pct';
      const info = add(chooser, 'span');
      const body = add(fold, 'div');
      const caption = {
        joint_pct: 'Spots positive for both genes.',
        marginal_product_pct: 'Product of the two detection rates within each record.',
        excess_pp: 'Double detection minus the marginal product within each record, before taking medians.'
      };
      select.onchange = () => {
        if (!Object.hasOwn(metrics410, select.value) || metric === select.value) return;
        metric = select.value;
        render410();
      };
      function render410() {
        const expanded = new Set([...body.querySelectorAll('[open][data-disease408]')].map(t => t.dataset.disease408));
        body.replaceChildren();
        info.textContent = caption[metric];
        try {
          const groups = ranges408(d, metric);
          if (!groups.length) throw Error();
          draw(groups);
          for (const t of body.querySelectorAll('[data-disease408]')) if (expanded.has(t.dataset.disease408)) t.open = true;
        } catch {
          body.textContent = 'No verified record-choice comparison is available.';
        }
      }
      const fmtPP = v => (v > 0 ? '+' : '') + num(v);
      const direction = {
        higher: 'Always higher',
        lower: 'Always lower',
        equal: 'Always equal',
        higher_or_equal: 'Higher or equal',
        lower_or_equal: 'Lower or equal',
        both_signs: 'Both directions'
      };
      function save(rows, kind) {
        const fields = Object.keys(rows[0]);
        const data = [fields, ...rows.map(r => fields.map(k => r[k]))];
        const blob = new Blob([data.map(line => line.join('\t') + '\n').join('')], {
          type: 'text/tab-separated-values;charset=utf-8'
        });
        const a = document.createElement('a');
        a.href = URL.createObjectURL(blob);
        a.download = [short(d.project), d.x, d.y, 'sensitivity', ...(metric === 'joint_pct' ? [] : [metric]), kind + '.tsv'].join('_').replaceAll('/', '_');
        a.click();
        setTimeout(() => URL.revokeObjectURL(a.href), 3000);
      }
      function rows(cohorts, details) {
        const out = [];
        for (const g of cohorts) {
          const head = {
            project: d.project,
            disease: g.name,
            x: d.x,
            y: d.y,
            site: d.site,
            platform: d.platform,
            record_type: d.record_type,
            metric: metric === 'joint_pct' ? 'spot_double_detection_pct' : metric,
            source_metric: metric,
            contrast: 'lesional_minus_nonlesional',
            summary: 'median_of_paired_differences',
            paired_donors: g.n,
            donors_with_repeats: g.repeats,
            all_records_median_pp: g.full,
            attainable_low_pp: g.low,
            attainable_high_pp: g.high,
            group_direction: g.direction
          };
          if (!details) {
            for (const k of Object.keys(g.groups)) head['donors_' + k] = g.groups[k];
            out.push({
              ...head,
              source_url: d.source_url
            });
            continue;
          }
          const compact = arm => arm.records.map(s => s.id + '=' + s.both + '/' + s.n).join(',');
          const counts = arm => arm.records.map(s => s.id + '=' + [s.x, s.y, s.both, s.n].join('/')).join(',');
          const suffix = metric === 'excess_pp' ? 'pp' : 'pct';
          for (const p of g.people) {
            out.push({
              ...head,
              donor: p.donor,
              lesional_records: p.case.records.length,
              nonlesional_records: p.ref.records.length,
              lesional_both_over_spots: compact(p.case),
              nonlesional_both_over_spots: compact(p.ref),
              lesional_x_y_both_spots: counts(p.case),
              nonlesional_x_y_both_spots: counts(p.ref),
              ['lesional_median_' + suffix]: p.case.median,
              ['nonlesional_median_' + suffix]: p.ref.median,
              donor_all_records_pp: p.full,
              donor_direction: p.direction,
              donor_low_pp: p.low,
              low_lesional: p.minimum.case,
              low_nonlesional: p.minimum.ref,
              low_link: p.minimum.link,
              donor_high_pp: p.high,
              high_lesional: p.maximum.case,
              high_nonlesional: p.maximum.ref,
              high_link: p.maximum.link,
              source_url: d.source_url
            });
          }
        }
        return out;
      }
      function draw(cohorts) {
        const top = add(body, 'div', null, 'top408');
        add(top, 'strong', short(d.project) + ' · ' + d.x + ' + ' + d.y);
        for (const [kind, title] of [['disease', 'Disease TSV ↓'], ['donor', 'Donor choices TSV ↓']]) {
          const button = add(top, 'button', title);
          button.type = 'button';
          button.dataset.download408 = kind;
          button.onclick = () => save(rows(cohorts, kind === 'donor'), kind);
        }
        add(body, 'div', metrics410[metric] + ' · lesional minus nonlesional (pp). Each donor contributes one difference.');
        const head = add(body, 'div', null, 'line408 columns408');
        for (const v of ['Disease', 'All records', 'One record per side', 'Direction']) add(head, 'span', v);
        for (const g of cohorts) {
          const inner = add(body, 'details', null, 'cohort408');
          inner.dataset.disease408 = g.name;
          const summary = add(inner, 'summary');
          const line = add(summary, 'span', null, 'line408');
          add(line, 'b', g.name + ' (' + g.n + ')', 'name408');
          const full = add(line, 'span', null, 'full408');
          add(full, 'span', 'All records ', 'mobile408');
          add(full, 'b', fmtPP(g.full));
          const range = add(line, 'span', null, 'range408');
          add(range, 'span', 'One per side ', 'mobile408');
          add(range, 'span', fmtPP(g.low) + ' to ' + fmtPP(g.high));
          add(line, 'span', direction[g.direction], 'dir408');
          const box = add(inner, 'div', null, 'people408');
          const n = g.groups.both_signs;
          add(box, 'div', g.n + ' paired donors · ' + g.repeats + ' with multiple records · ' + n + ' with differences in both directions');
          const scale = Math.max(...g.people.flatMap(t => [Math.abs(t.low), Math.abs(t.high)])) || 1;
          const place = v => 50 + 48 * v / scale;
          const legend = add(box, 'div', null, 'legend408');
          add(legend, 'span', '● All records');
          add(legend, 'span', 'Range across record choices · centre = 0');
          add(legend, 'span', 'Open any value link to inspect its records.');
          for (const p of g.people) {
            const row = add(box, 'div', null, 'donor408');
            row.dataset.donor408 = p.donor;
            const identity = add(row, 'div', null, 'identity408');
            add(identity, 'strong', p.donor);
            add(identity, 'span', ' · ' + p.case.records.length + ' / ' + p.ref.records.length + ' records');
            add(row, 'span', direction[p.direction], 'direction408');
            const drawing = add(row, 'div', null, 'plot408');
            drawing.setAttribute('aria-hidden', 'true');
            const band = add(drawing, 'i');
            band.style.left = place(p.low) + '%';
            band.style.width = place(p.high) - place(p.low) + '%';
            add(drawing, 'b').style.left = place(p.full) + '%';
            const value = add(row, 'div', null, 'numbers408');
            add(value, 'b', 'All ' + fmtPP(p.full));
            const endpoints = p.minimum.link === p.maximum.link ? [['Records', 'minimum', p.low]] : [['Min', 'minimum', p.low], ['Max', 'maximum', p.high]];
            for (const [title, k, v] of endpoints) {
              const r = p[k],
                a = add(value, 'a', title + (title === 'Records' ? '' : ' ' + fmtPP(v)) + ' ↗');
              a.href = r.link;
              a.target = '_blank';
              a.rel = 'noopener';
              a.dataset.endpoint408 = k;
              a.title = r.case + ' − ' + r.ref;
              a.setAttribute('aria-label', p.donor + ' · ' + title + ' ' + fmtPP(v) + ' pp · ' + a.title);
            }
          }
        }
        const method = add(body, 'details', null, 'method408');
        add(method, 'summary', 'Reading the range');
        add(method, 'div', 'All three measures are computed in each record. Each measure can reach its limits on different records. The marginal product provides a descriptive reference for detection rates.');
        add(method, 'div', 'All records uses each donor’s lesional median minus their nonlesional median. The disease result is the median of those differences.');
        add(method, 'div', 'For each donor, select one record on each side. Taking every donor’s minimum gives the lowest possible disease median. Taking every maximum gives the highest. The limits describe the effect of record choice. They do not estimate sampling uncertainty.');
        add(method, 'div', 'Only complete pairs enter the calculation. A repeated measurement or a reused reference adds no donors. Always higher or lower requires a strict difference for every choice. Both directions requires both positive and negative differences.');
      }
      let ready = false;
      fold.ontoggle = () => {
        if (!fold.open || ready || !fold.isConnected) return;
        ready = true;
        render410();
      };
    }
    function spot394(job, key, fragment403 = entry365) {
      if (!["GEO/GSE206391", "GEO/GSE202011", "GEO/GSE174647", "GEO/GSE252545", "HCA/4c8e9d75-d85a-47de-9598-06549cf44b91"].includes(m.project)) return;
      const add = (p, tag, text, cls) => {
        const el = document.createElement(tag);
        if (text != null) el.textContent = text;
        if (cls) el.className = cls;
        p.append(el);
        return el;
      };
      const fold = add($('upper'), 'details');
      fold.id = 'spot394';
      add(fold, 'summary', 'Two genes in the same spot · donor comparisons');
      const form = add(fold, 'form');
      const input = (text, value) => {
        const el = add(add(form, 'label', text), 'input');
        el.value = value;
        el.maxLength = 64;
        el.required = true;
        el.autocomplete = 'off';
        return el;
      };
      const address = params.get('other394');
      const fromLink = job === 1 && params.get('id') === key && address && [...params.keys()].sort().join(',') === 'gene,id,other394,view';
      const x = input('Gene 1', gene || 'S100A8'),
        y = input('Gene 2', fromLink ? address : gene.toUpperCase() === 'S100A9' ? 'S100A8' : 'S100A9');
      add(form, 'button', 'Compare', 'primary').type = 'submit';
      const status = add(fold, 'div'),
        output = add(fold, 'div');
      status.setAttribute('role', 'status');
      const path = '/api/spacepair394/';
      let active,
        first = true,
        trace397 = null,
        resume397 = false;
      function clear() {
        trace397?.dispose();
        trace397 = null;
        active?.abort();
        output.replaceChildren();
        status.textContent = '';
      }
      form.oninput = () => {
        clear();
        if (job === token && pairURL403) {
          pairURL403 = null;
          state();
        }
      };
      const f = v => v == null ? '—' : (v > 0 ? '+' : '') + num(v);
      function showData(d) {
        const nav = add(output, 'nav');
        const args = new URLSearchParams({
          id: key,
          x: d.x,
          y: d.y
        });
        const target = '/spatial?' + new URLSearchParams({
          id: key,
          view: 'expression',
          gene: d.x,
          other394: d.y
        });
        const share = add(nav, 'a', d.x + ' + ' + d.y + ' ↗');
        share.href = target;
        for (const [code, title] of [['summary', 'Contrasts'], ['donors', 'Donors'], ['sections', 'Spots per record'], ...(d.has_blocks ? [['blocks', 'Blocks']] : [])]) {
          const a = add(nav, 'a', title + ' TSV ↓');
          a.href = path + code + '.tsv?' + args;
          a.download = '';
        }
        if (d.unmeasured.length) {
          add(output, 'b', 'Unmeasured in this study · ' + d.unmeasured.join(', '));
          return;
        }
        if (fromLink && !d.unmeasured.length) update403(job, key, d);
        trace397 = mount397({
          d,
          output,
          fold,
          add,
          job,
          key,
          share
        }, fragment403);
        add(output, 'div', 'A spot may contain several cells. All changes are in percentage points (pp).');
        if (d.paired) panel408(d, output, add);
        const family = add(output, 'div', null, 'cards394');
        const fields = [['joint_pct', 'Both genes'], ['x_pct', d.x], ['y_pct', d.y], ['marginal_product_pct', 'Product'], ['excess_pp', 'Excess']];
        const scale = Math.max(1e-12, ...d.groups.flatMap(g => fields.map(([k]) => Math.abs(g.metrics[k].delta_pp || 0))));
        for (const g of d.groups) {
          const box = add(family, 'section'),
            r = g.metrics.joint_pct,
            paired = g.design === 'paired';
          const blocks = g.weighting === 'blocks';
          add(box, 'strong', g.name + (d.has_blocks ? blocks ? ' · by block' : ' · by well' : ''));
          add(box, 'div', paired ? 'Lesional − nonlesional' : g.case + ' − ' + g.ref);
          add(box, 'b', f(r.delta_pp) + ' pp · ' + (paired ? r.n_pairs + ' pairs' : r.n_case + ' vs ' + r.n_ref + ' donors'));
          add(box, 'div', 'Medians ' + num(r.case_median) + '% vs ' + num(r.ref_median) + '%');
          if (paired) add(box, 'div', 'Paired changes · ' + r.up + ' higher · ' + r.down + ' lower · ' + r.tied + ' tied');
          if (r.leave_one_low_pp != null) add(box, 'div', 'Omit one donor · ' + f(r.leave_one_low_pp) + ' to ' + f(r.leave_one_high_pp) + ' pp');
          for (const [k, title] of fields) {
            const row = add(box, 'div', null, 'measure394');
            add(row, 'span', title);
            const bar = add(row, 'i'),
              v = g.metrics[k].delta_pp;
            if (v) {
              const w = 50 * Math.abs(v) / scale;
              add(bar, 'span').style.cssText = 'width:' + w + '%;left:' + (v < 0 ? 50 - w : 50) + '%;background:' + (v < 0 ? '#2166ac' : '#bb4435');
            }
            add(row, 'span', f(v));
          }
          const people = add(box, 'details');
          add(people, 'summary', 'Donor records (' + g.n_donors + ')');
          for (const p of g.donors) {
            const line = add(people, 'div', null, 'line394');
            add(line, 'strong', p.donor + (p.status === 'unpaired' ? ' · unpaired' : paired ? ' · ' + f(p.delta_pp) + ' pp' : ''));
            for (const arm of ['case', 'ref']) if (p[arm]) {
              const s = p[arm];
              const armLabel = paired ? arm === 'case' ? 'Lesional' : 'Nonlesional' : g[arm];
              add(line, 'div', armLabel + ' · ' + num(s.joint_pct) + '% · ' + s.n_records + (s.n_records === 1 ? ' record' : ' records'));
              const ids = add(line, 'nav');
              for (const rid of s.ids) trace397.bind(add(ids, 'a', rid), rid);
            }
          }
        }
        add(output, 'div', 'Product uses the two detection rates within each record. Excess is observed minus product, before donor aggregation.');
        add(output, 'div', d.groups[0].design === 'paired' ? 'Paired change is the median of donor differences.' : 'Change is the difference between group medians.');
        const method = add(output, 'details');
        add(method, 'summary', 'Calculations and tissue records');
        add(method, 'div', d.method);
        for (const [name, v] of Object.entries(d.rules)) {
          if (name === 'blocks' && !d.has_blocks) continue;
          if (name === 'paired' && d.groups[0].design !== 'paired' || name === 'independent' && d.groups[0].design === 'paired') continue;
          add(method, 'div', v);
        }
        add(method, 'a', d.project + ' ↗').href = d.source_url;
      }
      form.onsubmit = async e => {
        e.preventDefault();
        clear();
        const args = [x, y].map(o => o.value.trim());
        if (args.some(v => !/^([a-z0-9][a-z0-9_.-]{0,63}|THRA1\/BTR)$/i.test(v)) || args[0].toUpperCase() === args[1].toUpperCase()) {
          status.textContent = 'Enter two different gene symbols.';
          return;
        }
        const req = active = new AbortController();
        const valid = () => !req.signal.aborted && fold.open && fold.isConnected && job === token;
        status.textContent = 'Checking study records…';
        try {
          const r = await fetch('/api/spotmap397/pairs.json?' + new URLSearchParams({
            id: key,
            x: args[0],
            y: args[1]
          }), {
            signal: req.signal
          });
          if (!r.ok) throw Error();
          const d = await r.json();
          if (!valid()) return;
          status.textContent = '';
          x.value = d.x;
          y.value = d.y;
          showData(d);
        } catch {
          if (valid()) {
            output.replaceChildren();
            status.textContent = 'Could not load the measurements. Select Compare to retry.';
          }
        } finally {
          if (active === req) active = null;
        }
      };
      fold.ontoggle = () => {
        trace397?.toggle(fold.open);
        if (!fold.open) {
          resume397 = !!active && !active.signal.aborted;
          active?.abort();
          status.textContent = '';
          return;
        }
        if (resume397) {
          resume397 = false;
          form.requestSubmit();
          return;
        }
        if (first) {
          first = false;
          if (!fromLink && gene) {
            x.value = gene;
            y.value = gene.toUpperCase() === 'S100A9' ? 'S100A8' : 'S100A9';
          }
          form.requestSubmit();
        }
      };
      if (fromLink) {
        const resume403 = () => {
          if (!fold.isConnected || job !== token) {
            window.removeEventListener('popstate', resume403);
            return;
          }
          if (location.search !== start360 || location.pathname !== '/spatial' || view !== 'expression' || box231) return;
          if (location.hash && !/^#(?:pair402|spot397)=/.test(location.hash)) return;
          const hash = location.hash;
          window.removeEventListener('popstate', resume403);
          clear();
          fold.remove();
          pairURL403 = null;
          used402 = false;
          spot394(job, key, hash);
        };
        window.addEventListener('popstate', resume403);
      }
      if (fromLink) {
        fold.open = true;
        requestAnimationFrame(() => fold.isConnected && fold.scrollIntoView({
          block: 'start'
        }));
      }
    }
    function panel322(job, key) {
      const opened335 = params.get('paired335') === '1' && job === 1 && params.get('id') === key && view === 'expression' && /^[a-zA-Z0-9][a-zA-Z0-9._-]{0,63}$/.test(gene) && [...params.keys()].sort().join(',') === 'gene,id,paired335,view';
      const opened361 = params.get('groups361') === '1' && job === 1 && params.get('id') === key && view === 'expression' && ["GEO/GSE174647", "GEO/GSE252545", "HCA/4c8e9d75-d85a-47de-9598-06549cf44b91"].includes(m.project) && /^[a-zA-Z0-9][a-zA-Z0-9._-]{0,63}$/.test(gene) && [...params.keys()].sort().join(',') === 'gene,groups361,id,view';
      if (opened335 || opened361) {
        draft322 = gene;
        open322 = true;
      }
      const opened366 = job === pin366?.job && start366?.id === key;
      if (opened366) {
        draft322 = start366.rows.map(r => r.gene).join(', ');
        open322 = true;
      }
      const demo327 = guided327;
      guided327 = false;
      if (demo327) {
        draft322 = 'S100A8 S100A9 CXCL9 KRTDAP';
        open322 = true;
      }
      const wrap = document.createElement('details');
      wrap.id = 'st-panel322';
      const area353 = m.project === 'BioImage Archive/S-BIAD3788' ? 'Xenium region' : 'section';
      wrap.innerHTML = '<summary>Compare genes in this ' + area353 + '</summary><form class="st-tools"><label>Genes (up to 24)<input maxlength="1559" placeholder="S100A8, S100A9, CXCL9" autocomplete="off"></label><button class="primary">Compare</button><button type="button">Clear</button></form><div role="status"></div><div class="output322"></div>';
      $('upper').append(wrap);
      const input = wrap.querySelector('input'),
        info = wrap.querySelector('[role=status]'),
        out = wrap.lastElementChild;
      let turn = 0;
      wrap.open = open322;
      wrap.ontoggle = () => {
        if (job === token) open322 = wrap.open;
      };
      input.value = draft322;
      const clear = () => {
        if (turn > 0 && job === token && pin366) {
          const previous = pin366.gene;
          pin366 = null;
          history.replaceState(null, '', '/spatial?' + new URLSearchParams({
            id: key,
            view: 'expression',
            gene: previous
          }));
        }
        if (opened361 && turn > 0 && job === token && location.search.includes('groups361=')) {
          history.replaceState(null, '', '/spatial?' + new URLSearchParams({
            id: key,
            view: 'expression',
            gene
          }));
        }
        turn++;
        draft322 = input.value;
        out.replaceChildren();
        info.textContent = '';
      };
      input.oninput = () => {
        drop360();
        clear();
      };
      wrap.querySelector('button[type=button]').onclick = () => {
        drop360();
        input.value = '';
        clear();
        input.focus();
      };
      wrap.querySelector('form').onsubmit = async e => {
        e.preventDefault();
        clear();
        const req = turn,
          current = () => turn === req && token === job && id === key && wrap.isConnected;
        const names = [...new Set(input.value.trim().split(/[\s,;，；]+/).filter(Boolean).map(x => x.toUpperCase()))];
        if (!names.length || names.length > 24 || names.some(x => !/^[A-Z0-9][A-Z0-9._-]{0,63}$/.test(x))) {
          info.textContent = 'Enter 1 to 24 gene symbols separated by spaces or commas.';
          input.focus();
          return;
        }
        info.textContent = 'Reading ' + area353 + ' results…';
        try {
          const data = opened366 && req === 1 ? start366 : await api({
            view: 'panel322',
            id: key,
            genes: names.join(',')
          });
          if (!current()) return;
          const {
            rows,
            n,
            unit,
            tested,
            project
          } = data;
          if (data.id !== id || project !== m.project || n !== m.n || tested !== m.svg || rows?.length !== names.length || rows.some((r, i) => r.gene.toUpperCase() !== names[i])) throw Error();
          const have = rows.filter(r => r.status === 'Tested').length;
          info.textContent = 'Full ' + area353 + ' · ' + key + ' · ' + fmt(n) + ' ' + unit + ' · ' + have + ' of ' + names.length + ' genes tested · BH across ' + fmt(tested);
          const cell = v => v == null ? '—' : v === 1e-300 ? '≤1e−300' : num(v);
          out.innerHTML = '<div class="grid322" tabindex="0" role="region" aria-label="Gene comparison"><table><thead><tr><th>Gene</th><th>Positive ' + esc(unit) + '</th><th>Detected (%)</th><th>Test</th><th>Moran’s I</th><th>P</th><th>BH q</th><th>List position</th></tr></thead><tbody>' + rows.map((r, i) => {
            const name = esc(r.gene);
            return '<tr><th scope="row">' + (r.positive == null ? name : '<button type="button" data-plot322="' + i + '">' + name + '</button>') + '</th><td>' + (r.positive == null ? '—' : fmt(r.positive)) + '</td><td>' + (r.positive == null ? '—' : num(100 * r.positive / n)) + '</td><td>' + esc(r.status) + '</td><td>' + cell(r.I) + '</td><td>' + cell(r.p) + '</td><td>' + cell(r.q) + '</td><td>' + (r.position == null ? '—' : fmt(r.position)) + '</td></tr>';
          }).join('') + '</tbody></table></div><button type="button" class="b30">Download comparison TSV</button>';
          for (const b of out.querySelectorAll('[data-plot322]')) b.onclick = () => {
            if (!current()) return;
            gene = rows[+b.dataset.plot322].gene;
            $('gene').value = gene;
            box231 = '';
            map({
              layer: 'gene',
              gene
            });
            $('mapbox').scrollIntoView({
              block: 'nearest',
              behavior: 'instant'
            });
          };
          out.lastElementChild.onclick = () => {
            if (!current()) return;
            const lines = [['project', 'section', 'gene', 'unit', 'total', 'positive', 'detected_percent', 'status', 'Moran_I', 'P', 'BH_q', 'list_position', 'section_tests', 'map']];
            const safe = x => typeof x === 'string' && /^[=+@-]/.test(x) ? "'" + x : x;
            for (const r of rows) lines.push([project, key, r.gene, unit, n, r.positive, r.positive == null ? null : 100 * r.positive / n, r.status, r.I, r.p, r.q, r.position, tested, r.positive == null ? '' : location.origin + '/spatial?' + new URLSearchParams({
              id: key,
              view: 'expression',
              gene: r.gene
            })]);
            const tsv = lines.map(row => row.map(safe).join('\t')).join('\n') + '\n';
            const a = document.createElement('a');
            a.href = URL.createObjectURL(new Blob([tsv], {
              type: 'text/tab-separated-values;charset=utf-8'
            }));
            a.download = 'HiMOHub_' + key + '_section_genes.tsv';
            a.click();
            setTimeout(() => URL.revokeObjectURL(a.href), 30000);
          };
          const more = document.createElement('button');
          more.type = 'button';
          more.className = 'b30 open325';
          const areaName353 = project === 'BioImage Archive/S-BIAD3788' ? 'regions' : 'sections';
          more.textContent = 'Compare matched ' + areaName353;
          const host = document.createElement('div');
          host.className = 'related325';
          host.setAttribute('role', 'region');
          host.setAttribute('aria-label', 'Matched ' + areaName353);
          out.append(more, host);
          let loaded = false;
          more.onclick = async () => {
            if (!current()) return;
            if (loaded) {
              host.hidden = !host.hidden;
              more.textContent = (host.hidden ? 'Compare matched ' : 'Hide matched ') + areaName353;
              more.setAttribute('aria-expanded', String(!host.hidden));
              return;
            }
            more.disabled = true;
            host.innerHTML = '<span role="status">Matching ' + areaName353 + '…</span>';
            try {
              const response = opened366 && req === 1 && pin366?.pack ? pin366.pack : await api({
                view: 'multi325',
                id: key,
                genes: names.join(',')
              });
              if (!current()) return;
              const pack = response.sections;
              if (response.id !== key || response.project !== project || response.unit !== unit || response.tissue !== m.tissue || response.platform !== m.platform || !pack?.length || !pack.some(s => s.id === key) || new Set(pack.map(s => s.id)).size !== pack.length || pack.some(s => s.project !== project || s.unit !== unit || s.rows?.length !== names.length || s.rows.some((r, i) => r.gene.toUpperCase() !== names[i]))) throw Error();
              const excluded = response.excluded ? ' · ' + fmt(response.excluded) + ' excluded for a different gene panel' : '';
              const evidence347 = response.linked335?.evidence347;
              function source347() {
                if (!evidence347) return;
                const source = response.linked335;
                const node = document.createElement('details');
                node.className = 'source347';
                const caption = document.createElement('summary');
                caption.textContent = 'Donor source · ' + evidence347.donors + (evidence347.donors === 1 ? ' donor' : ' donors') + ' in ' + pack.length + (pack.length === 1 ? ' matched record' : ' matched records');
                const text = document.createElement('p');
                text.textContent = source.donor_field + '. ' + evidence347.note;
                const link = document.createElement('a');
                link.textContent = project + ' ↗';
                link.href = evidence347.url;
                link.target = '_blank';
                link.rel = 'noopener';
                const list = document.createElement('ul');
                for (const s of pack) {
                  const r = source.records[s.id];
                  const item = document.createElement('li');
                  const id = document.createElement('strong');
                  id.textContent = s.id + ' · ' + r.donor;
                  const label = [s.condition, r.source === s.id ? '' : r.source].filter(Boolean).join(' · ');
                  item.append(id, document.createTextNode(label));
                  list.append(item);
                }
                node.append(caption, text, link, list);
                // Singletons bypass the multi-record export below.
                if (pack.length === 1) {
                  const save = document.createElement('button');
                  save.type = 'button';
                  save.className = 'b30';
                  save.textContent = 'Source record TSV';
                  save.onclick = () => {
                    if (!current() || !node.isConnected) return;
                    const s = pack[0],
                      r = source.records[s.id];
                    const fields = ['project', 'tissue', 'platform', 'section', 'condition', 'unit', 'total', 'donor', 'sample', 'source', 'source_site', 'donor_evidence', 'donor_field', 'metadata', 'source_url', 'scope_note'];
                    const row = [project, response.tissue, response.platform, s.id, s.condition, s.unit, s.n, r.donor, r.sample, r.source, r.site, evidence347.basis, source.donor_field, evidence347.metadata, evidence347.url, evidence347.note];
                    const safe = x => typeof x === 'string' ? x.replace(/[\r\n\t]+/g, ' ').replace(/^(?=\s*[=+@-])/, "'") : x;
                    const body = fields.join('\t') + '\n' + row.map(safe).join('\t') + '\n';
                    const a = document.createElement('a');
                    a.href = URL.createObjectURL(new Blob([body], {
                      type: 'text/tab-separated-values;charset=utf-8'
                    }));
                    a.download = 'HiMOHub_' + key + '_source_record.tsv';
                    a.click();
                    setTimeout(() => URL.revokeObjectURL(a.href), 30000);
                  };
                  node.append(save);
                }
                const before = host.querySelector('.coverage345,.compare329,.st-tools');
                host.insertBefore(node, before);
              }
              if (pack.length === 1) {
                host.textContent = 'No other section matches this project, tissue, platform, unit and gene panel' + excluded + '.';
                source347();
                more.remove();
                return;
              }
              // Eligibility requires the frozen study and both original GEO records.
              // Whitespace stripping is never used as a general grouping rule.
              const raw345 = pack;
              const link345 = response.linked335;
              const hasLink345 = link345 && raw345.every(s => link345.records[s.id]?.donor);
              const proof345 = {
                "GSM8522424": {
                  "label": "CAL + cortex",
                  "n": 3644
                },
                "GSM8522425": {
                  "label": "CAL +cortex",
                  "n": 3349
                }
              };
              const pair345 = Object.keys(proof345);
              const names345 = Object.values(proof345).map(r => r.label);
              const canFold345 = hasLink345 && project === 'GEO/GSE277435' && response.tissue === 'Brain' && response.platform === 'Visium' && unit === 'spots' && raw345.length === 12 && raw345.filter(s => names345.includes(s.condition)).length === 2 && pair345.every(sid => {
                const r = raw345.find(s => s.id === sid);
                return r && r.condition === proof345[sid].label && r.n === proof345[sid].n && link345.records[sid].source === sid;
              }) && link345.records[pair345[0]].donor === link345.records[pair345[1]].donor;
              const src345 = new Map(raw345.map(s => [s.id, s.condition]));
              const mounted345 = current;
              let generation345 = 0;
              function display345(fold345, previous345 = null) {
                const instance345 = ++generation345;
                const current = () => mounted345() && generation345 === instance345;
                const pack = fold345 ? raw345.map(s => pair345.includes(s.id) ? {
                  ...s,
                  condition: names345[0]
                } : s) : raw345;
                const mode345 = fold345 ? 'spacing' : 'source';
                const suffix345 = fold345 ? '_spacing' : '';
                const labels345 = items => [...new Set(items.map(s => src345.get(s.id)))].sort().join(' | ');
                const source345 = items => items.map(s => s.id).sort().join(' | ');
                const levels = Array.from(new Set(pack.map(s => s.condition))).sort();
                const title = [short(project), response.tissue, response.platform, unit, fmt(response.panel_size) + ' genes'].map(esc).join(' · ');
                host.innerHTML = '<p><strong>' + title + '</strong>' + excluded + '</p><div class="st-tools"><label>Condition <select aria-label="Section condition">' + '<option value="">All conditions (' + pack.length + ')</option>' + levels.map((x, i) => '<option value="' + i + '">' + esc(x) + ' (' + pack.filter(s => s.condition === x).length + ')</option>').join('') + '</select></label><button type="button" class="b30">Section results TSV</button></div>' + '<div class="values325"></div><div class="single325"></div>';
                const sel = host.querySelector('select'),
                  summary = host.querySelector('.values325'),
                  detail = host.querySelector('.single325');
                function raw329(list) {
                  if (!list.length) return null;
                  const z = list.sort((a, b) => a - b),
                    j = Math.floor(z.length / 2);
                  return z.length % 2 ? z[j] : (z[j - 1] + z[j]) / 2;
                }
                function stats329(scope, i) {
                  const tested = scope.filter(s => s.rows[i].status === 'Tested');
                  const measured = scope.filter(s => s.rows[i].positive != null);
                  return {
                    total: scope.length,
                    measured: measured.length,
                    detected: raw329(measured.map(s => 100 * s.rows[i].positive / s.n)),
                    tested: tested.length,
                    I: raw329(tested.map(s => s.rows[i].I)),
                    pass: tested.filter(s => s.rows[i].q < .05).length
                  };
                }
                if (levels.length > 1 || evidence347?.donors < pack.length) {
                  const section = document.createElement('details');
                  section.className = 'compare329';
                  section.innerHTML = levels.length === 1 ? '<summary>Compare record and donor medians</summary>' : '<summary>Compare all ' + levels.length + ' conditions</summary>';
                  host.insertBefore(section, host.querySelector('.st-tools'));
                  section.ontoggle = () => {
                    if (!current() || !section.open || section.childElementCount > 1) return;
                    const groups = levels.map(condition => pack.filter(s => s.condition === condition));
                    let cols = [['project', 'tissue', 'platform', 'unit', 'panel_reference_section', 'condition', 'gene', 'sections', 'sections_in_panel', 'median_detected_percent', 'tested_sections', 'median_tested_Moran_I', 'sections_BH_q_lt_0.05', 'BH_scope']];
                    const cards = rows.map(({
                      gene
                    }, i) => {
                      const results = groups.map((group, j) => {
                        const v = stats329(group, i);
                        cols.push([project, response.tissue, response.platform, unit, key, levels[j], gene, v.total, v.measured, v.detected, v.tested, v.I, v.tested ? v.pass : null, 'within section']);
                        return '<div class="line329"><button type="button" class="gene325" data-gene329="' + i + '" data-group329="' + j + '" aria-label="' + esc(gene + ' · ' + levels[j] + ', show sections') + '">' + esc(levels[j]) + ' (' + v.total + ')</button>' + (!v.measured ? '<span>Not in panel</span>' : '<span data-col="Median detected">' + num(v.detected) + '%</span><span data-col="Tested / all">' + v.tested + ' / ' + v.total + '</span>' + '<span data-col="Median Moran’s I">' + (v.tested ? num(v.I) : '—') + '</span><span data-col="q &lt; 0.05 / tested">' + (v.tested ? v.pass + ' / ' + v.tested : '—') + '</span>') + '</div>';
                      });
                      return '<section><div class="head329"><strong>' + esc(gene) + '</strong><span>Median detected</span><span>Tested / all</span><span>Median Moran’s I</span><span>q &lt; 0.05 / tested</span></div>' + results.join('') + '</section>';
                    }).join('');
                    section.insertAdjacentHTML('beforeend', '<div class="st-tools"><span>Section medians · BH within each section · donors may recur</span><button type="button" class="b30">All conditions TSV</button></div><div role="region" aria-label="All conditions" tabindex="0" class="grid329">' + cards + '</div>');
                    const export332 = section.querySelector('.st-tools button');
                    const grid332 = section.querySelector('.grid329');
                    const bar332 = document.createElement('div');
                    bar332.className = 'filter332';
                    bar332.innerHTML = '<input aria-label="Filter conditions and genes" placeholder="Filter by condition or gene" type="search" maxlength="128" autocomplete="off"><button type="button" class="b30">Clear filter</button><span role="status"></span>';
                    section.insertBefore(bar332, grid332);
                    const input332 = bar332.querySelector('input'),
                      status332 = bar332.querySelector('span');
                    const clear332 = bar332.querySelector('button');
                    const index343 = () => [...grid332.querySelectorAll('.line329')].map((row, i) => {
                      const r = cols[i + 1];
                      return [row, r, (r[5] + ' ' + r[6]).toLowerCase()];
                    });
                    let entries332 = index343();
                    // Keep section statistics and the donor-balanced view separate.
                    // All values derive from this one verified, already loaded response.
                    let donor343 = false;
                    const labels343 = section.querySelector('.st-tools span');
                    if (linked335 && pack.every(s => linked335.records[s.id]?.donor)) {
                      const rawCols = cols,
                        rawGrid = grid332.innerHTML,
                        rawLabel = labels343.textContent;
                      const choose = document.createElement('label');
                      choose.className = 'switch343';
                      choose.innerHTML = '<input type="checkbox" aria-label="Summarize by donor"> Summarize by donor';
                      labels343.parentElement.prepend(choose);
                      labels343.setAttribute('aria-live', 'polite');
                      const donorGroups = groups.map(samples => {
                        const by = new Map();
                        for (const s of samples) {
                          const donor = linked335.records[s.id].donor;
                          if (!by.has(donor)) by.set(donor, []);
                          by.get(donor).push(s);
                        }
                        return Array.from(by.values());
                      });
                      const unitName = linked335.unit;
                      function rollup(i, j) {
                        const det = [],
                          moran = [];
                        let measured = 0,
                          tested = 0;
                        const by = donorGroups[j];
                        for (const replicates of by) {
                          const records = stats329(replicates, i);
                          measured += records.measured;
                          tested += records.tested;
                          if (records.measured) det.push(records.detected);
                          if (records.tested) moran.push(records.I);
                        }
                        const total = by.length;
                        const pct = raw329(det),
                          I = raw329(moran);
                        const n = groups[j].length;
                        cols.push([project, response.tissue, response.platform, unit, key, levels[j], rows[i].gene, unitName, n, measured, tested, total, det.length, moran.length, pct, I, !measured ? 'Not in panel' : !tested ? 'Not tested' : 'Tested', 'Median within each donor and condition, then median across donors with data']);
                        const label = levels[j] + ' (' + total + (total === 1 ? ' donor)' : ' donors)');
                        const show = rows[i].gene + ' · ' + levels[j] + ', show sections';
                        return '<div class="line329"><button type="button" class="gene325" data-gene329="' + i + '" data-group329="' + j + '" aria-label="' + esc(show) + '">' + esc(label) + '</button>' + (!det.length ? '<span>Not in panel</span>' : '<span data-col="Median detected">' + num(pct) + '%</span><span data-col="Measured / all">' + det.length + ' / ' + total + '</span>' + '<span data-col="Median Moran’s I">' + (moran.length ? num(I) : 'Not tested') + '</span><span data-col="Tested / all">' + moran.length + ' / ' + total + '</span>') + '</div>';
                      }
                      choose.querySelector('input').onchange = e => {
                        if (!current()) return;
                        donor343 = e.target.checked;
                        labels343.textContent = donor343 ? 'Medians within donor, then across donors with data. Includes unpaired donors.' : rawLabel;
                        if (donor343) {
                          cols = [['project', 'tissue', 'platform', 'unit', 'panel_reference_section', 'condition', 'gene', 'record_type', 'records', 'records_in_panel', 'records_tested', 'donors', 'donors_measured', 'donors_tested', 'median_donor_detected_percent', 'median_donor_Moran_I', 'status', 'aggregation']];
                          grid332.innerHTML = rows.map(({
                            gene
                          }, i) => '<section><div class="head329"><strong>' + esc(gene) + '</strong><span>Median detected</span><span>Measured / all</span><span>Median Moran’s I</span><span>Tested / all</span></div>' + groups.map((_, j) => rollup(i, j)).join('') + '</section>').join('');
                        } else {
                          cols = rawCols;
                          grid332.innerHTML = rawGrid;
                        }
                        entries332 = index343();
                        filter332();
                      };
                    }
                    let visible332 = cols;
                    function filter332() {
                      const q = input332.value.trim().toLowerCase();
                      const parts = q ? q.match(/[\p{L}\p{N}_-]+/gu) || [q] : [];
                      visible332 = [cols[0]];
                      for (const [line, data, tag] of entries332) {
                        line.hidden = !parts.every(t => tag.split(/[^\p{L}\p{N}_-]+/u).some(word => word.startsWith(t)));
                        if (!line.hidden) visible332.push(data);
                      }
                      for (const block of grid332.children) block.hidden = !block.querySelector('.line329:not([hidden])');
                      const count = visible332.length - 1;
                      export332.disabled = !count;
                      export332.textContent = donor343 ? count === entries332.length ? 'Donor medians TSV' : 'Filtered donor medians TSV' : count === entries332.length ? 'All conditions TSV' : 'Filtered conditions TSV';
                      clear332.disabled = !input332.value;
                      status332.textContent = count ? count + ' / ' + entries332.length + ' rows' : 'No matches';
                      grid332.scrollTop = 0;
                    }
                    input332.oninput = filter332;
                    input332.onkeydown = e => {
                      if (e.key === 'Enter') e.preventDefault();
                    };
                    clear332.onclick = () => {
                      input332.value = '';
                      filter332();
                      input332.focus();
                    };
                    filter332();
                    export332.onclick = () => {
                      if (!current()) return;
                      const safe = x => typeof x === 'string' ? x.replace(/[\r\n\t]+/g, ' ').replace(/^(?=\s*[=+@-])/, "'") : x;
                      const exported345 = fold345 ? visible332.map((r, i) => {
                        if (!i) return r.concat('source_conditions', 'source_sections', 'grouping');
                        const members = groups[levels.indexOf(r[5])];
                        return r.concat(labels345(members), source345(members), 'Verified spacing group');
                      }) : visible332;
                      const txt = exported345.map(r => r.map(safe).join('\t')).join('\n') + '\n';
                      const a = document.createElement('a');
                      a.href = URL.createObjectURL(new Blob([txt], {
                        type: 'text/tab-separated-values;charset=utf-8'
                      }));
                      a.download = 'HiMOHub_' + key + suffix345 + (donor343 ? '_donor_medians' : '') + (visible332.length === cols.length ? '_all_conditions.tsv' : '_filtered_conditions.tsv');
                      a.click();
                      setTimeout(() => URL.revokeObjectURL(a.href), 30000);
                    };
                    section.querySelector('.grid329').onclick = e => {
                      const b = e.target.closest('button[data-group329]');
                      if (!b || !current()) return;
                      sel.value = b.dataset.group329;
                      render325();
                      const gene = summary.querySelector('[data-pick325="' + b.dataset.gene329 + '"]');
                      gene.focus({
                        preventScroll: true
                      });
                      gene.click();
                    };
                  };
                }
                function url325(s, g) {
                  return '/spatial?' + new URLSearchParams({
                    id: s.id,
                    view: 'expression',
                    gene: g
                  });
                }
                const linked335 = response.linked335;
                const columns335 = linked335 ? ['donor', 'sample', 'slide', 'region', 'replicate_group', 'replicate', 'batch', 'source'] : [];
                function describe335(scope) {
                  const ids = scope.map(s => linked335.records[s.id]);
                  const count = k => new Set(ids.map(v => v[k]).filter(Boolean)).size;
                  const label = (n, k) => n + ' ' + k + (n === 1 ? '' : 's');
                  const samples = count('sample');
                  const kind = linked335.sample_type;
                  return [label(ids.length, linked335.unit), samples && kind ? kind === 'biopsy' && samples > 1 ? samples + ' biopsies' : label(samples, kind) : '', label(count('donor'), 'donor')].filter(Boolean).join(' · ');
                }
                const study361 = response.independent361;
                if (linked335 && study361) {
                  const z = study361,
                    labels = [z.case, z.control];
                  const shell = document.createElement('details');
                  shell.className = 'independent361';
                  host.insertBefore(shell, host.children[1]);
                  shell.innerHTML = '<summary>Independent donors · ' + esc(z.case) + ' vs ' + esc(z.control) + ' · ' + esc(z.site) + '</summary>' + '<div class="tools361" role="group" aria-label="Independent comparison gene">' + z.rows.map((r, i) => '<button class="b30" type="button" data-gene361="' + i + '">' + esc(r.gene) + '</button>').join('') + '</div><div class="tools361">' + '<div role="group" aria-label="Donor metric"><button type="button" class="b30" data-key361="detection">Detection</button>' + '<button type="button" class="b30" data-key361="moran">Moran’s I</button></div>' + '<button type="button" class="b30 save361">All donor results TSV</button>' + '<a class="link361" target="_blank" rel="noopener">Open comparison ↗</a></div>' + '<div class="display361"></div>' + '<details class="method361"><summary>Calculation and source</summary>' + '<p>' + esc(z.note) + '</p><p>For each donor, take the median of the available records. Detection is the percentage of positive spots per record, including measured zeros. Moran’s I uses tested records only. Counts show donors with values / all donors in each group.</p>' + '<p>Difference = case median − control median. Detection differences use percentage points (pp). A difference requires at least two donors with data in each group. The range shows the smallest and largest differences after omitting each contributing donor once. It requires at least three per group and does not estimate a confidence interval.</p>' + '<p>' + esc(z.field) + ' · <a href="' + esc(z.url) + '" target="_blank" rel="noopener">' + esc(short(project)) + ' ↗</a></p></details>';
                  const outlet = shell.querySelector('.display361'),
                    picks = [...shell.querySelectorAll('[data-gene361]')];
                  const options = [...shell.querySelectorAll('[data-key361]')];
                  const records = new Map(pack.map(s => [s.id, s]));
                  let idx = 0,
                    metric = opened361 && req === 1 && entryMoran361 ? 'moran' : 'detection';
                  const blocks365 = response.blocks365;
                  let useBlocks365 = Boolean(blocks365 && opened361 && req === 1 && ['#blocks', '#blocks-moran'].includes(entry365));
                  if (useBlocks365 && entry365 === '#blocks-moran') metric = 'moran';
                  const extra365 = blocks365 ? ['donor_aggregation', 'donor_input_unit', 'donor_inputs_used', 'donor_inputs_total', 'blocks_with_value', 'blocks_available', 'delta_wells', 'delta_blocks', 'direction_change', 'block_field'] : [];
                  function selected365(i, k) {
                    return (useBlocks365 ? blocks365 : z).rows[i][k];
                  }
                  function extend365(i, k, j) {
                    if (!blocks365) return [];
                    const w = z.rows[i][k],
                      b = blocks365.rows[i][k];
                    return [useBlocks365 ? 'median of valid block medians' : 'median of valid chip wells', useBlocks365 ? 'block' : 'chip well', selected365(i, k).used[j], (useBlocks365 ? blocks365 : z).people[j].records.length, b.used[j], blocks365.people[j].records.length, w.delta, b.delta, b.change, blocks365.field];
                  }
                  function breakdown365(j, x, val) {
                    if (!blocks365) return '';
                    const stats = blocks365.rows[idx][metric];
                    const summary = blocks365.groups.flatMap((g, t) => {
                      if (g.donor !== z.people[j].donor) return [];
                      return ['<span><b>' + esc(g.block) + '</b> · ' + val(stats.block_values[t]) + ' · ' + stats.well_counts[t] + ' / ' + g.wells.length + ' wells</span>'];
                    });
                    return '<div class="blockList365">' + summary.join('') + '</div>';
                  }
                  let box365;
                  if (blocks365) {
                    box365 = document.createElement('div');
                    box365.className = 'blocks365';
                    box365.innerHTML = '<div class="tools361"><strong>Within each donor</strong><div role="group" aria-label="Donor aggregation">' + '<button type="button" class="b30" data-unit365="well">All wells</button>' + '<button type="button" class="b30" data-unit365="block">Equal tissue blocks</button></div>' + '<button class="b30 save365" type="button">Block weights TSV</button></div>' + '<div class="result365" aria-live="polite"></div>' + '<details class="audit365"><summary>Panel sensitivity and examples</summary><div></div></details>';
                    shell.insertBefore(box365, outlet);
                    for (const toggle of box365.querySelectorAll('[data-unit365]')) {
                      toggle.onclick = () => {
                        if (!current()) return;
                        useBlocks365 = toggle.dataset.unit365 === 'block';
                        draw361();
                      };
                    }
                    box365.querySelector('.save365').onclick = export365;
                    const notes = shell.querySelector('.method361');
                    notes.querySelector('p').textContent = '174 chip wells span 32 tissue blocks in 13 cases and 4 blocks in 4 controls. Each case has two or three blocks. Each control has one.';
                    notes.querySelector('p:nth-of-type(2)').textContent = 'All wells uses the median of available wells per donor. Equal tissue blocks uses the median of that donor’s available block medians. Each donor contributes once to the group median. The TSV reports each block’s share of inputs. Its influence on the median can differ from that share.';
                    notes.insertAdjacentHTML('beforeend', '<p>' + esc(blocks365.field) + ' identifies a block. Four source labels recur across donors. The two fields are always used together. Measured zeros count for detection. Moran’s I uses tested wells only.</p>');
                  }
                  function show365(diff) {
                    if (!blocks365) return;
                    for (const toggle of box365.querySelectorAll('[data-unit365]')) toggle.setAttribute('aria-pressed', String(useBlocks365 === (toggle.dataset.unit365 === 'block')));
                    const w = z.rows[idx][metric],
                      b = blocks365.rows[idx][metric];
                    const change = {
                      insufficient: 'Insufficient donor data',
                      both_zero: 'Both differences zero',
                      same_sign: 'Same direction',
                      from_zero: 'Zero to nonzero',
                      to_zero: 'Nonzero to zero',
                      reversed: 'Opposite directions'
                    }[b.change];
                    const counts = blocks365.rows.map(x => x[metric].change);
                    const eligible = counts.filter(x => x === 'reversed' || x === 'same_sign').length;
                    const n = counts.filter(x => x === 'reversed').length;
                    box365.querySelector('.result365').innerHTML = '<span>All wells <b>' + diff(w.delta) + '</b></span><span>Equal blocks <b>' + diff(b.delta) + '</b></span><strong>' + esc(change) + '</strong>' + (counts.length > 1 && eligible ? '<span>' + n + ' / ' + eligible + ' nonzero contrasts changed sign</span>' : '');
                    const panel = blocks365.census[metric],
                      det = metric === 'detection';
                    const demo = det ? 'S100A6' : 'IFI16';
                    const url = '/spatial?' + new URLSearchParams({
                      id: key,
                      view: 'expression',
                      gene: demo,
                      groups361: '1'
                    }) + (det ? '#blocks' : '#blocks-moran');
                    box365.querySelector('.audit365 div').innerHTML = '<p>GSE174647 · ' + (det ? 'Detection' : 'Moran’s I') + ' · ' + fmt(panel.total) + ' indexed genes. ' + fmt(panel.reversed) + ' / ' + fmt(panel.nonzero) + ' differences that were nonzero under both methods changed sign. ' + (det ? fmt(panel.both_zero) + ' stayed zero and ' + fmt(panel.from_zero) + ' moved from zero to nonzero.' : fmt(panel.insufficient) + ' had fewer than two tested donors in at least one group.') + '</p>' + '<p>Changes refer to the direction of a descriptive difference. <a href="' + esc(url) + '" target="_blank" rel="noopener">' + demo + ' example ↗</a></p>';
                  }
                  function export365() {
                    if (!current() || !blocks365) return;
                    const lines = [['project', 'site', 'gene', 'metric', 'group', 'donor', 'block', 'source_label_code', 'label_shared_across_donors', 'record_ids', 'contributing_ids', 'well_count', 'wells_with_value', 'block_median', 'well_inputs_in_donor', 'block_inputs_in_donor', 'selected_input_unit', 'inputs_from_block', 'inputs_in_donor', 'share_of_median_inputs', 'donor_all_wells', 'donor_equal_blocks', 'delta_all_wells', 'delta_equal_blocks', 'direction_change', 'block_field', 'source_url']];
                    const owner = new Map(z.people.map((p, i) => [p.donor, i]));
                    for (const [i, r] of z.rows.entries()) for (const k of ['detection', 'moran']) {
                      const w = r[k],
                        b = blocks365.rows[i][k];
                      blocks365.groups.forEach((g, t) => {
                        const j = owner.get(g.donor);
                        const use = g.wells.filter(id => {
                          const row = records.get(id).rows[i];
                          return k === 'detection' ? row.positive != null : row.status === 'Tested' && row.I != null;
                        });
                        const inputs = useBlocks365 ? Number(use.length > 0) : use.length;
                        const total = selected365(i, k).used[j];
                        lines.push([project, z.site, r.gene, k, labels[z.people[j].arm], g.donor, g.block, g.label, g.reused, g.wells.join(';'), use.join(';'), g.wells.length, b.well_counts[t], b.block_values[t], w.used[j], b.used[j], useBlocks365 ? 'block' : 'chip well', inputs, total, total ? inputs / total : null, w.values[j], b.values[j], w.delta, b.delta, b.change, blocks365.field, z.url]);
                      });
                    }
                    const safe = x => typeof x === 'string' ? x.replace(/[\r\n\t]+/g, ' ').replace(/^(?=\s*[=+@-])/, "'") : x;
                    const text = lines.map(row => row.map(safe).join('\t')).join('\n') + '\n';
                    const a = document.createElement('a');
                    a.href = URL.createObjectURL(new Blob([text], {
                      type: 'text/tab-separated-values;charset=utf-8'
                    }));
                    a.download = 'HiMOHub_' + key + '_' + (useBlocks365 ? 'blocks' : 'wells') + '_weights.tsv';
                    a.click();
                    setTimeout(() => URL.revokeObjectURL(a.href), 30000);
                  }
                  function draw361() {
                    if (!current()) return;
                    picks.forEach((button, i) => button.setAttribute('aria-pressed', String(i === idx)));
                    const marker = z.rows[idx],
                      x = selected365(idx, metric),
                      det = metric === 'detection';
                    const gene = marker.gene,
                      datum = det ? 'Detection' : 'Moran’s I';
                    const measured = z.people.some(p => p.records.some(id => records.get(id).rows[idx].positive != null));
                    const val = v => v == null ? '—' : num(v) + (det ? '%' : '');
                    const diff = v => v == null ? '—' : (v > 0 ? '+' : '') + num(v) + (det ? ' pp' : '');
                    const status = !measured ? 'Not in panel' : !det && !x.n.some(Boolean) ? 'Not tested' : x.delta == null ? 'Fewer than 2 donors with data in a group' : diff(x.delta);
                    const excluded = z.excluded.length ? ' · Treated celiac disease excluded (1 donor)' : '';
                    show365(diff);
                    const label = useBlocks365 ? metric === 'moran' ? '#blocks-moran' : '#blocks' : metric === 'moran' ? '#moran' : '';
                    const jump = '/spatial?' + new URLSearchParams({
                      id: key,
                      view: 'expression',
                      gene,
                      groups361: '1'
                    }) + label;
                    const link = shell.querySelector('.link361');
                    link.href = jump;
                    if (opened361 && req === 1) history.replaceState(null, '', jump);
                    options.forEach(b => b.setAttribute('aria-pressed', String(b.dataset.key361 === metric)));
                    const valid = x.values.filter(Number.isFinite);
                    const lo = det ? 0 : Math.min(0, ...valid),
                      hi = Math.max(...valid, 0);
                    const pos = v => Math.max(0, Math.min(100, (v - lo) * 100 / (hi - lo || 1)));
                    const heading = labels.map((name, i) => '<div><span>' + esc(name) + ' · ' + x.n[i] + ' / ' + z.donors[i] + ' donors</span>' + '<strong>' + val(x.medians[i]) + '</strong></div>').join('');
                    const title = esc(z.site) + ' · ' + esc(z.technology) + ' · ' + z.n.join(' vs ') + ' ' + esc(z.unit) + 's' + esc(excluded);
                    outlet.innerHTML = '<p class="meta361">' + title + '</p><div class="summary361" role="status">' + heading + '<div><span>Difference</span><strong>' + status + '</strong></div>' + '<div><span>Leave-one-donor-out range</span><strong>' + (x.limits ? x.limits.map(diff).join(' to ') : '—') + '</strong></div></div>' + '<div class="row361 head361"><span>Donor</span><span>' + datum + '</span><span>' + (useBlocks365 ? 'Blocks used' : blocks365 ? 'Wells used' : 'Records used') + '</span><span>Difference if omitted</span></div>' + labels.map((name, a) => {
                      const med = x.medians[a];
                      const items = z.people.flatMap((p, j) => p.arm === a ? [j] : []).sort((u, v) => (x.values[u] ?? Infinity) - (x.values[v] ?? Infinity));
                      return '<div class="group361 arm361-' + a + '"><strong>' + esc(name) + '</strong>' + items.map(j => {
                        const p = z.people[j],
                          value = x.values[j];
                        const bar = value == null ? '' : '<span class="track361" aria-hidden="true">' + '<i style="left:' + pos(med) + '%"></i><b style="left:' + pos(value) + '%"></b></span>';
                        const links = p.records.map(id => {
                          const s = records.get(id),
                            r = s.rows[idx],
                            v = det ? r.positive == null ? null : 100 * r.positive / s.n : r.I;
                          const label = v == null ? esc(r.status) : val(v);
                          const code = r.positive == null ? esc(id) : '<a href="' + esc(url325(s, gene)) + '" target="_blank" rel="noopener">' + esc(id) + ' ↗</a>';
                          const sample = linked335.records[id].sample;
                          return '<span>' + code + (sample ? ' · ' + esc(sample) : '') + ' · ' + label + '</span>';
                        }).join('');
                        return '<details class="person361" data-donor361="' + esc(p.donor) + '"><summary class="row361">' + '<strong>' + esc(p.donor) + '</strong><span>' + val(value) + bar + '</span>' + '<span>' + x.used[j] + ' / ' + (useBlocks365 ? blocks365.people[j].records.length : p.records.length) + '</span><span>' + diff(x.omit_delta[j]) + '</span></summary>' + '<div class="sources361">' + breakdown365(j, x, val) + links + '</div></details>';
                      }).join('') + '</div>';
                    }).join('') + (valid.length ? '<div class="legend361">● Donor median &nbsp; | Group median &nbsp; · &nbsp; ' + val(lo) + ' to ' + val(hi) + '</div>' : '');
                  }
                  picks.forEach((b, i) => b.onclick = () => {
                    idx = i;
                    draw361();
                  });
                  options.forEach(b => b.onclick = () => {
                    metric = b.dataset.key361;
                    draw361();
                  });
                  shell.querySelector('.save361').onclick = () => {
                    if (!current()) return;
                    const lines = [['project', 'site', 'platform', 'position_unit', 'record_type', 'case', 'control', 'gene', 'metric', 'difference_unit', 'case_donors', 'case_with_value', 'case_median', 'control_donors', 'control_with_value', 'control_median', 'case_minus_control', 'leave_one_min', 'leave_one_max', 'group', 'donor', 'records', 'used', 'donor_median', 'difference_if_omitted', 'record_ids', 'contributing_ids', 'source_records', 'sample_codes', 'excluded_record_ids', 'donor_field', 'source_url', ...extra365]];
                    for (const [i, r] of z.rows.entries()) for (const k of ['detection', 'moran']) {
                      const x = selected365(i, k);
                      z.people.forEach((p, j) => {
                        const use = p.records.filter(id => {
                          const row = records.get(id).rows[i];
                          return k === 'detection' ? row.positive != null : row.status === 'Tested';
                        });
                        const join = name => [...new Set(p.records.map(id => linked335.records[id][name]).filter(Boolean))].join(';');
                        lines.push([project, z.site, z.technology, unit, z.unit, z.case, z.control, r.gene, k, k === 'detection' ? 'percentage points' : 'Moran I', z.donors[0], x.n[0], x.medians[0], z.donors[1], x.n[1], x.medians[1], x.delta, x.limits?.[0], x.limits?.[1], labels[p.arm], p.donor, p.records.length, r[k].used[j], x.values[j], x.omit_delta[j], p.records.join(';'), use.join(';'), join('source'), join('sample'), z.excluded.join(';'), z.field, z.url, ...extend365(i, k, j)]);
                      });
                    }
                    const safe = x => typeof x === 'string' ? x.replace(/[\r\n\t]+/g, ' ').replace(/^(?=\s*[=+@-])/, "'") : x;
                    const text = lines.map(row => row.map(safe).join('\t')).join('\n') + '\n';
                    const a = document.createElement('a');
                    a.href = URL.createObjectURL(new Blob([text], {
                      type: 'text/tab-separated-values;charset=utf-8'
                    }));
                    a.download = 'HiMOHub_' + key + (useBlocks365 ? '_block_donors.tsv' : '_independent_donors.tsv');
                    a.click();
                    setTimeout(() => URL.revokeObjectURL(a.href), 30000);
                  };
                  shell.ontoggle = () => {
                    if (shell.open && !outlet.children.length) draw361();
                  };
                  if ((opened335 || opened361) && req === 1) {
                    shell.open = true;
                    draw361();
                    requestAnimationFrame(() => {
                      if (current()) shell.scrollIntoView({
                        block: 'start'
                      });
                    });
                  }
                }
                if (linked335 && linked335.groups.length) {
                  const area = document.createElement('details');
                  area.className = 'pairs335';
                  area.innerHTML = '<summary>Paired donors · lesional vs nonlesional</summary><div class="tabs335"></div><div class="analysis335"></div>';
                  host.insertBefore(area, host.children[1]);
                  const choices = area.querySelector('.tabs335'),
                    results = area.querySelector('.analysis335');
                  const groups = linked335.groups;
                  let active = Math.max(0, groups.findIndex(g => pack.find(s => s.id === key).condition.startsWith(g.disease + ' · ')));
                  let selected = 0,
                    metric = 'detection';
                  let level360 = 'paired';
                  const initial360 = active;
                  const codes360 = {
                    'Psoriasis': 'pso',
                    'Atopic dermatitis': 'atd',
                    'Lichen planus': 'lp',
                    'Psoriatic arthritis': 'psa'
                  };
                  const medianLabel360 = short(project) === 'GSE202011' ? 'Record medians' : 'Section medians';
                  const toggle360 = document.createElement('div');
                  toggle360.className = 'level360';
                  toggle360.setAttribute('role', 'group');
                  toggle360.setAttribute('aria-label', 'Comparison level');
                  choices.before(toggle360);
                  const levels360 = Object.entries({
                    paired: 'Paired differences',
                    sections: medianLabel360,
                    donors: 'Donor records'
                  }).map(([key, label]) => {
                    const b = document.createElement('button');
                    b.type = 'button';
                    b.textContent = label;
                    b.dataset.level360 = key;
                    b.onclick = () => {
                      level360 = key;
                      draw();
                      remember360();
                    };
                    toggle360.append(b);
                    return b;
                  });
                  function mark360() {
                    levels360.forEach(b => b.setAttribute('aria-pressed', String(level360 === b.dataset.level360)));
                    buttons.forEach((b, i) => b.title = groups[i].disease + ' · ' + groups[i].n_pairs + ' paired donors');
                    area.querySelector('summary').textContent = {
                      paired: 'Paired donors',
                      sections: medianLabel360,
                      donors: 'Donor records'
                    }[level360] + ' · lesional vs nonlesional';
                  }
                  const panel366 = data.panel366;
                  const eligible366 = rows.map((r, i) => {
                    const code = panel366?.codes?.[i];
                    if (!Number.isInteger(code) || code < 1 || code > response.panel_size || r.positive == null) return null;
                    if (!groups.every(g => g.markers[i]?.gene === r.gene && g.markers[i].n_detection === g.n_pairs)) return null;
                    return code;
                  });
                  const list366 = eligible366.filter(Boolean);
                  const valid366 = view === 'expression' && list366.length >= 2 && new Set(list366).size === list366.length && /^[0-9a-f]{16}$/.test(panel366?.version) && !response.excluded && ['GEO/GSE206391', 'GEO/GSE202011'].includes(project);
                  const complete366 = valid366 && list366.length === rows.length;
                  const tools366 = document.createElement('div');
                  const copy366 = document.createElement('button');
                  const spare366 = document.createElement('div');
                  let epoch366 = 0;
                  if (valid366) {
                    tools366.className = 'tools366';
                    copy366.type = 'button';
                    copy366.className = 'b30 copy366';
                    copy366.setAttribute('aria-live', 'polite');
                    spare366.className = 'spare366';
                    toggle360.before(tools366);
                    tools366.append(toggle360, copy366);
                    tools366.after(spare366);
                  }
                  function refresh366() {
                    if (!valid366) return;
                    epoch366++;
                    spare366.replaceChildren();
                    copy366.hidden = !eligible366[selected];
                    copy366.disabled = !!box231;
                    copy366.textContent = complete366 ? 'Copy panel link' : 'Copy link · ' + list366.length + ' of ' + rows.length + ' genes';
                    copy366.title = complete366 ? 'Share these genes and the current comparison' : 'Share only genes measured in this study';
                  }
                  function anchor366() {
                    const name = groups[active].disease;
                    if (m.condition?.startsWith(name + ' · ')) return key;
                    const state = m.condition?.endsWith(' · nonlesional') ? 'nonlesional' : 'lesional';
                    return pack.find(s => s.condition === name + ' · ' + state)?.id;
                  }
                  function url366(target = anchor366()) {
                    if (!valid366 || !current() || !eligible366[selected] || view !== 'expression' || box231 || id !== key) return;
                    const dx = codes360[groups[active].disease];
                    const position = list366.indexOf(eligible366[selected]) + 1;
                    if (!dx || position < 1 || !target) return;
                    const value = [panel366.version, dx, level360, metric, position, list366.join(',')].join('.');
                    return '/spatial?' + new URLSearchParams({
                      id: target
                    }) + '#panel366=' + value;
                  }
                  function bind366(path, method) {
                    if (!path || !complete366 || !current()) return;
                    const symbol = rows[selected].gene;
                    const ref = new URL(path, location.origin).searchParams.get('id');
                    if (location.pathname + location.search + location.hash !== path) history[method]({
                      panel366: true
                    }, '', path);
                    if (ref !== key) {
                      // This study's entire matched panel was already checked. Switch
                      // the source section and map without re-querying the comparison.
                      const next = pack.find(s => s.id === ref);
                      id = ref;
                      gene = symbol;
                      pin366 = {
                        id,
                        gene,
                        job: token + 1,
                        pack: {
                          ...response,
                          id
                        }
                      };
                      start366 = {
                        ...next,
                        panel366
                      };
                      refresh();
                      return;
                    }
                    pin366 = {
                      id: key,
                      gene: symbol,
                      job,
                      restore: restore366,
                      focus: focus366
                    };
                    if (gene !== symbol) {
                      gene = symbol;
                      $('gene').value = gene;
                      map({
                        layer: 'gene',
                        gene
                      });
                    }
                  }
                  function focus366(symbol) {
                    if (!current() || !complete366) return false;
                    const i = rows.findIndex(r => r.gene === symbol);
                    if (i < 0) return false;
                    selected = i;
                    draw();
                    remember366();
                    return true;
                  }
                  function remember366() {
                    refresh366();
                    if (pin366?.restore !== restore366) return false;
                    bind366(url366(), 'pushState');
                    return true;
                  }
                  function restore366() {
                    const ref = new URL(location.href).searchParams.get('id');
                    if (!current() || !complete366 || location.search !== '?id=' + encodeURIComponent(ref)) return false;
                    const s = read366();
                    if (!s || s.version !== panel366.version || list366.join() !== s.codes.join()) return false;
                    const group = groups.findIndex(g => codes360[g.disease] === s.dx);
                    if (group < 0 || !pack.some(s => s.id === ref && s.condition.startsWith(groups[group].disease + ' · '))) return false;
                    active = group;
                    selected = s.index;
                    metric = s.metric;
                    level360 = s.level;
                    area.open = wrap.open = true;
                    host.hidden = false;
                    more.textContent = 'Hide matched ' + areaName353;
                    more.setAttribute('aria-expanded', 'true');
                    draw();
                    bind366(url366(ref), 'replaceState');
                    return true;
                  }
                  copy366.onclick = async () => {
                    const path = url366();
                    if (!path || !copy366.isConnected || !area.open || !wrap.open || host.hidden) return;
                    const href = location.origin + path;
                    const ticket = ++epoch366;
                    const live = () => ticket === epoch366 && copy366.isConnected && path === url366();
                    spare366.replaceChildren();
                    try {
                      await navigator.clipboard.writeText(href);
                      if (!live()) return;
                      // Preserve an unshared mixed list. A complete shared set may
                      // now follow the user's selection and browser history.
                      if (complete366) bind366(path, 'replaceState');
                      const node = copy366.isConnected ? copy366 : root.querySelector('.copy366');
                      if (!node) return;
                      const old = node.textContent;
                      node.textContent = 'Link copied';
                      setTimeout(() => {
                        if (node.isConnected && node.textContent === 'Link copied') node.textContent = old;
                      }, 1800);
                    } catch {
                      if (!live()) return;
                      const field = document.createElement('input');
                      field.type = 'text';
                      field.readOnly = true;
                      field.setAttribute('aria-label', 'Copy panel link manually');
                      field.value = href;
                      spare366.replaceChildren(field);
                      field.select();
                    }
                  };
                  const can360 = () => opened335 && req === 1 && paired360 && current() && keep360();
                  function remember360() {
                    if (remember366()) return;
                    if (!can360()) return;
                    const what = level360 === 'paired' ? '' : level360;
                    const value = metric === 'moran' ? 'moran' : '';
                    const scope = active === initial360 ? '' : codes360[groups[active].disease];
                    const hash = [what, value, scope].filter(Boolean).join('-');
                    if (location.hash.slice(1) !== hash) history.pushState({
                      metric360: true
                    }, '', location.pathname + location.search + (hash ? '#' + hash : ''));
                  }
                  function load360() {
                    if (!current()) return false;
                    const hash = location.hash.slice(1);
                    const match = can360() && /^((?:sections|donors)(?=-|$))?(?:-?(moran)(?=-|$))?(?:-?(pso|atd|lp|psa))?$/.exec(hash);
                    const index = match && match[3] ? groups.findIndex(g => codes360[g.disease] === match[3]) : initial360;
                    const ok = match && index >= 0 && match.slice(1).filter(Boolean).join('-') === hash;
                    active = ok ? index : initial360;
                    metric = ok && match[2] ? 'moran' : 'detection';
                    level360 = ok && match[1] || 'paired';
                    area.open = true;
                    host.hidden = false;
                    wrap.open = true;
                    if (match && !ok) {
                      results.replaceChildren();
                      buttons.forEach(b => b.setAttribute('aria-pressed', 'false'));
                      levels360.forEach(b => b.setAttribute('aria-pressed', 'false'));
                      area.querySelector('summary').textContent = 'Lesional vs nonlesional';
                      const missing = document.createElement('p');
                      missing.setAttribute('role', 'status');
                      missing.textContent = 'The selected comparison is unavailable in this study.';
                      results.append(missing);
                      return true;
                    }
                    draw();
                    return true;
                  }
                  if (opened335 && req === 1) restore360 = load360;
                  function other360(g) {
                    const cases = pack.filter(s => s.condition === g.disease + ' · lesional');
                    const refs = pack.filter(s => s.condition === g.disease + ' · nonlesional');
                    const chosen = g.markers[selected].gene;
                    const geneSwitch = () => results.querySelectorAll('[data-gene335]').forEach((b, i) => b.onclick = () => {
                      selected = i;
                      draw();
                      remember360();
                      results.querySelectorAll('[data-gene335]')[i].focus({
                        preventScroll: true
                      });
                    });
                    if (level360 === 'donors') {
                      results.innerHTML = '<div class="line335"><span>Usable pairs</span><span>Detection</span><span>Moran’s I</span></div>' + g.markers.map((r, j) => '<button type="button" class="line335" aria-pressed="' + (j === selected) + '" data-gene335="' + j + '"><strong>' + esc(r.gene) + '</strong><span>' + r.n_detection + '/' + g.n_pairs + '</span><span>' + r.n_moran + '/' + g.n_pairs + '</span></button>').join('') + rosterTable360([...cases, ...refs].map(s => [linked335.records[s.id].donor, cases.includes(s), s.id, s.rows[selected].positive == null ? '/spatial?' + new URLSearchParams({
                        id: s.id
                      }) : url325(s, chosen)]));
                      geneSwitch();
                      return;
                    }
                    const det = metric === 'detection';
                    const values = (a, b, j) => {
                      const rec = v => det ? v.measured ? num(v.detected) + '%' : '—' : v.tested ? num(v.I) : '—';
                      const n = v => (det ? v.measured : v.tested) + '/' + v.total;
                      return '<button type="button" class="line335" aria-pressed="' + (j === selected) + '" data-gene335="' + j + '">' + '<strong>' + esc(g.markers[j].gene) + '</strong>' + [a, b].map(v => '<span><strong>' + rec(v) + '</strong><small>' + n(v) + '</small></span>').join('') + '</button>';
                    };
                    const title = det ? 'Detection' : 'Moran’s I';
                    results.innerHTML = '<div class="tools335"><strong>' + esc(chosen) + '</strong><div><button type="button" class="b30" aria-pressed="' + det + '">Detection</button> <button type="button" class="b30" aria-pressed="' + !det + '">Moran’s I</button></div></div>' + '<div class="line335"><span>Gene</span><span>Lesional</span><span>Nonlesional</span></div>' + g.markers.map((r, j) => values(stats329(cases, j), stats329(refs, j), j)).join('') + '<div class="scroll360"><table><thead><tr><th>Record</th><th>Condition</th><th>Donor</th><th>' + title + '</th></tr></thead><tbody>' + [...cases, ...refs].map(s => {
                      const r = s.rows[selected];
                      const value = r.positive == null ? 'Not measured' : det ? num(100 * r.positive / s.n) + '%' : r.status === 'Tested' ? num(r.I) : 'Not tested';
                      const ref = r.positive == null ? esc(s.id) : '<a href="' + esc(url325(s, r.gene)) + '" target="_blank" rel="noopener">' + esc(s.id) + '</a>';
                      return '<tr><th scope="row">' + ref + '</th><td>' + (cases.includes(s) ? 'Lesional' : 'Nonlesional') + '</td><td>' + esc(linked335.records[s.id].donor) + '</td><td>' + value + '</td></tr>';
                    }).join('') + '</tbody></table></div>';
                    results.querySelectorAll('.tools335 button').forEach((b, i) => b.onclick = () => {
                      metric = i ? 'moran' : 'detection';
                      draw();
                      remember360();
                      results.querySelectorAll('.tools335 button')[i].focus({
                        preventScroll: true
                      });
                    });
                    geneSwitch();
                  }
                  const buttons = groups.map((g, i) => {
                    const b = document.createElement('button');
                    b.className = 'b30';
                    b.type = 'button';
                    b.textContent = g.disease + ' (' + g.n_pairs + ')';
                    b.onclick = () => {
                      active = i;
                      draw();
                      remember360();
                    };
                    choices.append(b);
                    return b;
                  });
                  const val = x => x == null ? '—' : num(x);
                  const signed = x => x == null ? '—' : (x > 0 ? '+' : '') + num(x);
                  function draw() {
                    const g = groups[active];
                    buttons.forEach((b, i) => b.setAttribute('aria-pressed', String(i === active)));
                    mark360();
                    refresh366();
                    if (level360 !== 'paired') return other360(g);
                    function stat(r, k, suffix) {
                      const n = r['n_' + k];
                      if (!n) return '<span>—<small>0 pairs</small></span>';
                      const sign = r['median_delta_' + suffix];
                      return '<span><strong>' + signed(sign) + '</strong><small>' + n + ' pair' + (n === 1 ? '' : 's') + ' · ↑ ' + r[k + '_up'] + ' ↓ ' + r[k + '_down'] + (r[k + '_tied'] ? ' = ' + r[k + '_tied'] : '') + '</small></span>';
                    }
                    results.innerHTML = '<div class="tools335"><strong role="status">' + g.n_pairs + ' paired donors of ' + g.n_donors + ' · ' + g.n_lesional_records + ' lesional and ' + g.n_nonlesional_records + ' nonlesional records</strong><button class="b30 export335" type="button">Donor pairs TSV</button></div>' + '<div class="scope335">Median within-donor change · lesional − nonlesional</div>' + '<div class="line335"><span>Gene</span><span>Detection (pp)</span><span>Moran’s I</span></div>' + g.markers.map((r, j) => '<button class="line335" aria-pressed="' + (selected === j) + '" type="button" data-gene335="' + j + '"><strong>' + esc(r.gene) + '</strong>' + stat(r, 'detection', 'pp') + stat(r, 'moran', 'I') + '</button>').join('') + '<div class="pairedPlot335"></div><details class="method335"><summary>Calculation and source</summary><p>Each donor contributes one median per condition. Changes use donors with both values, separately for detection and Moran’s I. Detection is the percentage of positive spots. Its change is in percentage points (pp). Arrows count donors with higher or lower values in lesions. Unmeasured values are excluded.</p><p>' + esc(short(project)) + ' · ' + esc(linked335.donor_field) + ' · Donor codes apply within this study.</p></details>';
                    results.querySelectorAll('[data-gene335]').forEach((b, i) => b.onclick = () => {
                      selected = i;
                      results.querySelectorAll('[data-gene335]').forEach((x, j) => x.setAttribute('aria-pressed', String(j === selected)));
                      plot();
                      remember360();
                    });
                    results.querySelector('.export335').onclick = () => {
                      if (!current()) return;
                      const fields = ['donor', 'lesional', 'nonlesional', 'n_detection_lesional', 'detection_lesional', 'n_detection_nonlesional', 'detection_nonlesional', 'delta_pp', 'n_moran_lesional', 'moran_lesional', 'n_moran_nonlesional', 'moran_nonlesional', 'delta_I'];
                      const lines = [['project', 'disease', 'gene', 'paired_donors', 'detection_pairs', 'moran_pairs', 'median_delta_pp', 'median_delta_I', ...fields]];
                      for (const r of g.markers) for (const x of r.details) {
                        lines.push([project, g.disease, r.gene, g.n_pairs, r.n_detection, r.n_moran, r.median_delta_pp, r.median_delta_I, ...fields.map(k => Array.isArray(x[k]) ? x[k].join(';') : x[k])]);
                      }
                      const safe = x => typeof x === 'string' ? x.replace(/[\r\n\t]+/g, ' ').replace(/^(?=\s*[=+@-])/, "'") : x;
                      const body = lines.map(row => row.map(safe).join('\t')).join('\n') + '\n';
                      const link = document.createElement('a');
                      link.href = URL.createObjectURL(new Blob([body], {
                        type: 'text/tab-separated-values;charset=utf-8'
                      }));
                      link.download = 'HiMOHub_' + short(project) + '_' + g.disease.replaceAll(' ', '_') + '_pairs.tsv';
                      link.click();
                      setTimeout(() => URL.revokeObjectURL(link.href), 30000);
                    };
                    plot();
                  }
                  function plot() {
                    const r = groups[active].markers[selected],
                      det = metric === 'detection';
                    const part = results.querySelector('.pairedPlot335');
                    const left = metric + '_nonlesional',
                      right = metric + '_lesional';
                    const pts = r.details.flatMap(x => [x[left], x[right]]).filter(Number.isFinite);
                    const lo = det ? 0 : Math.min(0, ...pts),
                      hi = det ? 100 : Math.max(.001, ...pts);
                    const scale = x => x == null ? 0 : 3 + 94 * (x - lo) / (hi - lo);
                    const sym = x => x == null ? '—' : val(x) + (det ? '%' : '');
                    const item = (x, arm) => {
                      const ids = x[arm];
                      return ids.map(id => '<a href="' + esc(url325({
                        id
                      }, r.gene)) + '" target="_blank" rel="noopener">' + esc(id) + '</a>').join(' ');
                    };
                    part.innerHTML = '<div class="tools335"><strong>' + esc(r.gene) + '</strong><div><button class="b30" type="button" aria-pressed="' + det + '">Detection</button> <button class="b30" type="button" aria-pressed="' + !det + '">Moran’s I</button></div></div>' + '<div class="dots335"><strong>Donor</strong><span>○ Nonlesional</span><span>● Lesional</span><span>Δ' + (det ? ' (pp)' : '') + '</span></div>' + r.details.map(x => {
                      const a = x[left],
                        b = x[right];
                      const l = scale(a),
                        m = scale(b);
                      const line = Number.isFinite(a) && Number.isFinite(b) ? '<i style="left:' + Math.min(l, m) + '%;width:' + Math.abs(m - l) + '%"></i>' : '';
                      const dots = line + (a != null ? '<em style="left:' + l + '%"></em>' : '') + (b != null ? '<em class="les335" style="left:' + m + '%"></em>' : '');
                      return '<div class="dots335"><strong>' + esc(x.donor) + '</strong><span>' + sym(a) + '</span><span>' + sym(b) + '</span><span>' + signed(x[det ? 'delta_pp' : 'delta_I']) + '</span><div class="track335" aria-hidden="true">' + dots + '</div></div>';
                    }).join('') + '<div class="axis335"><span>' + sym(lo) + '</span><span>' + sym(hi) + '</span></div>' + '<details><summary>Source records</summary>' + r.details.map(x => '<div><strong>' + esc(x.donor) + '</strong> · Nonlesional ' + item(x, 'nonlesional') + ' · Lesional ' + item(x, 'lesional') + '</div>').join('') + '</details>';
                    part.querySelectorAll('button').forEach((b, i) => b.onclick = () => {
                      metric = i ? 'moran' : 'detection';
                      plot();
                      remember360();
                      part.querySelectorAll('button')[i].focus({
                        preventScroll: true
                      });
                    });
                    window.Workflow356?.spatial(part, short(project), groups[active].disease, r.gene, metric, current);
                  }
                  area.ontoggle = () => {
                    if (area.open && !results.children.length) draw();
                  };
                  if (opened366 && req === 1) {
                    if (!restore366()) throw Error('Comparison unavailable');
                    requestAnimationFrame(() => {
                      if (current()) area.scrollIntoView({
                        block: 'start'
                      });
                    });
                  } else if (opened335 && req === 1) {
                    area.open = true;
                    load360();
                    requestAnimationFrame(() => {
                      if (current()) area.scrollIntoView({
                        block: 'start'
                      });
                    });
                  }
                }
                // Technical aggregates require the complete verified panel. No clinical or donor joins.
                const tech353 = response.regions353;
                const fields353 = tech353 ? ['panel_reference', 'selection', 'experiment', 'slide_group', 'slide_label', 'reused_slide_label', 'region_label', 'repeated_label', 'other_region', 'preparation', 'input_cells', 'source_url'] : [];
                function meta353(s) {
                  return tech353.records[s.id];
                }
                function values353(s) {
                  if (!tech353) return [];
                  const v = meta353(s);
                  return [tech353.panel, sel.value || 'all', v.experiment, v.slide_group, v.slide_label, v.reused_slide_label, v.region_label, v.repeated_label, v.other_region, v.preparation, v.input_cells, tech353.source];
                }
                function detail353(s) {
                  const v = meta353(s);
                  return esc([v.experiment, v.slide_group, v.slide_label, v.region_label, v.preparation === 'ffpe' ? 'FFPE' : 'Fresh frozen'].join(' · ')) + (v.other_region ? '<br>Same name as ' + esc(v.other_region) : '');
                }
                const choices353 = new Map();
                let techwrap353;
                function filter353() {
                  return choices353.get(sel.value);
                }
                if (tech353) {
                  sel.closest('label').firstChild.textContent = 'Regions ';
                  sel.setAttribute('aria-label', 'Filter technical regions');
                  sel.replaceChildren();
                  sel.closest('.st-tools').classList.add('controls353');
                  sel.closest('.st-tools').querySelector('button').textContent = 'Region results TSV';
                  const option = (parent, key, text, group) => {
                    choices353.set(key, group);
                    parent.append(new Option(text + ' (' + group.length + ')', key));
                  };
                  option(sel, '', 'All regions', pack);
                  const menu = (name, items) => {
                    const box = document.createElement('optgroup');
                    box.label = name;
                    for (const [key, title, predicate] of items) {
                      const picked = pack.filter(s => predicate(meta353(s)));
                      if (picked.length && picked.length !== pack.length) option(box, key, title, picked);
                    }
                    if (box.children.length) sel.append(box);
                  };
                  menu('Preservation', [['fresh_frozen', 'Fresh frozen', v => v.preparation === 'fresh_frozen'], ['ffpe', 'FFPE', v => v.preparation === 'ffpe']]);
                  menu('Labels in this study', [['unique', 'Unique region names', v => v.repeated_label === 'unique'], ['same_slide_label', 'Repeated name, same slide label', v => v.repeated_label === 'same_slide_label'], ['different_slide_label', 'Repeated name, different slide labels', v => v.repeated_label === 'different_slide_label'], ['reused_slide_label', 'Slide labels in two experiments', v => v.reused_slide_label]]);
                  const distinct = name => [...new Set(pack.map(s => meta353(s)[name]))].sort();
                  menu('Experiment', distinct('experiment').map(e => [e, e, v => v.experiment === e]));
                  menu('Slide group within experiment', distinct('slide_group').map(a => {
                    const m = meta353(pack.find(s => meta353(s).slide_group === a));
                    return [a, [a, m.experiment, m.slide_label].join(' · '), v => v.slide_group === a];
                  }));
                  techwrap353 = document.createElement('details');
                  techwrap353.className = 'tech353';
                  host.insertBefore(techwrap353, summary);
                }
                function statistics353(scope, selection, show = true) {
                  const set = name => [...new Set(scope.map(s => meta353(s)[name]))].sort();
                  const groups = set('slide_group'),
                    experiments = set('experiment');
                  const groupIndex = groups.map(a => scope.filter(s => meta353(s).slide_group === a));
                  const byExperiment = experiments.map(e => groups.flatMap((_, j) => meta353(groupIndex[j][0]).experiment === e ? [j] : []));
                  const n = scope.length;
                  const label = (c, name) => c + ' ' + name + (c === 1 ? '' : 's');
                  const titles = ['Regions', 'Slide groups', 'Experiments'];
                  const rules = ['region median', 'median across slide-group medians', 'median across experiment medians of slide-group medians'];
                  const body = [['project', 'panel_reference', 'selection', 'gene', 'level', 'units', 'measured', 'median_detected_percent', 'tested', 'median_Moran_I', 'aggregation', 'regions', 'slide_groups', 'experiments', 'source_url']];
                  const valid = a => a.filter(Number.isFinite);
                  const med = a => raw329(valid(a));
                  const results = rows.map((r, i) => {
                    const calc = groupIndex.map(g => stats329(g, i));
                    const hierarchy = (regionValues, k) => {
                      const slideValues = calc.map(x => x[k]);
                      return [valid(regionValues), valid(slideValues), valid(byExperiment.map(j => med(j.map(t => slideValues[t]))))];
                    };
                    const det = hierarchy(scope.map(s => s.rows[i].positive == null ? null : 100 * s.rows[i].positive / s.n), 'detected');
                    const moran = hierarchy(scope.map(s => s.rows[i].status === 'Tested' ? s.rows[i].I : null), 'I');
                    return '<div class="marker353"><strong>' + esc(r.gene) + '</strong>' + titles.map((title, j) => {
                      const total = [n, groups.length, experiments.length][j];
                      const d = med(det[j]),
                        m = med(moran[j]);
                      body.push([project, tech353.panel, selection, r.gene, title, total, det[j].length, d, moran[j].length, m, rules[j], n, groups.length, experiments.length, tech353.source]);
                      if (!show) return '';
                      const stat = (name, x, suffix, count) => '<span><span>' + name + '</span><b>' + (x == null ? '—' : num(x) + suffix) + '</b> (' + count + ' / ' + total + ')</span>';
                      return '<div class="level353"><strong>' + title + '</strong>' + stat('Detected ', d, '%', det[j].length) + stat('Moran’s I ', m, '', moran[j].length) + '</div>';
                    }).join('') + '</div>';
                  }).join('');
                  return {
                    set,
                    body,
                    n,
                    groups,
                    experiments,
                    label,
                    results
                  };
                }
                function render353(scope) {
                  const {
                    set,
                    body,
                    n,
                    groups,
                    experiments,
                    label,
                    results
                  } = statistics353(scope, sel.value || 'all');
                  const preparations = set('preparation').map(p => p === 'ffpe' ? 'FFPE' : 'Fresh frozen').join(' + ');
                  const repeats = scope.filter(s => meta353(s).other_region).length;
                  const reused = scope.filter(s => meta353(s).reused_slide_label).length;
                  const title = 'Technical medians · ' + label(groups.length, 'slide group') + ' · ' + label(experiments.length, 'experiment');
                  techwrap353.innerHTML = '<summary>' + esc(title) + '</summary><div class="tools335"><strong>' + esc(preparations) + '</strong><button class="b30" type="button">Technical summary TSV</button><button class="b30" type="button">All breakdowns TSV</button></div>' + '<p>Each slide group combines regions from one experiment, slide label and cassette. Median detection and Moran’s I are summarized first by slide group, then by experiment. Counts show units with data / all selected units.</p>' + '<p>' + repeats + ' of ' + n + ' selected regions have a repeated name in this study. ' + reused + ' use a slide label shared across experiments. Records stay separate. Exported breakdowns overlap.</p>' + '<div class="grid353" tabindex="0" role="region" aria-label="Technical summaries">' + results + '</div>' + '<p>' + esc(tech353.panel_name) + ' · <a href="' + esc(tech353.source) + '" target="_blank" rel="noopener">BioImage Archive ↗</a> · <a href="' + esc(tech353.section_data) + '" target="_blank" rel="noopener">Tissue section resources ↗</a></p>' + '<p>E = experiment, A = slide group, S = slide label, R = region name. One region can contain multiple tissue sections.</p>';
                  const buttons = techwrap353.querySelectorAll('button');
                  buttons[0].onclick = () => save(body, sel.value || 'all');
                  buttons[1].onclick = () => {
                    if (!current()) return;
                    const all = [body[0]];
                    for (const [name, items] of choices353) all.push(...statistics353(items, name || 'all', false).body.slice(1));
                    save(all, 'breakdowns');
                  };
                  function save(data, suffix) {
                    if (!current()) return;
                    const safe = x => typeof x === 'string' ? x.replace(/[\r\n\t]+/g, ' ').replace(/^(?=\s*[=+@-])/, "'") : x;
                    const text = data.map(row => row.map(safe).join('\t')).join('\n') + '\n';
                    const a = document.createElement('a');
                    a.href = URL.createObjectURL(new Blob([text], {
                      type: 'text/tab-separated-values;charset=utf-8'
                    }));
                    a.download = 'HiMOHub_' + key + '_technical_' + suffix + '.tsv';
                    a.click();
                    setTimeout(() => URL.revokeObjectURL(a.href), 30000);
                  }
                  return label(n, 'region') + ' · BH within each region · donor and clinical groups unavailable';
                }
                function render325() {
                  const scope = tech353 ? filter353() : pack.filter(s => sel.value === '' || s.condition === levels[+sel.value]);
                  detail.replaceChildren();
                  const status335 = tech353 ? render353(scope) : linked335 ? 'Record medians · ' + describe335(scope) + ' · BH within each section' : scope.length + ' sections · BH within each section · donors may recur';
                  summary.innerHTML = '<p role="status">' + esc(status335) + '</p>' + '<div class="cohort325">' + rows.map((r, i) => {
                    const v = stats329(scope, i);
                    const percent = num(v.detected);
                    return '<section><button class="gene325" type="button" data-pick325="' + i + '" aria-expanded="false">' + esc(r.gene) + '</button>' + (!v.measured ? '<span>Not in panel</span>' : '<span>Median detected<b>' + percent + '%</b></span><span>Tested / all<b>' + v.tested + ' / ' + scope.length + '</b></span>' + '<span>Median Moran’s I<b>' + (v.tested ? num(v.I) : '—') + '</b></span><span>q &lt; 0.05 / tested<b>' + (v.tested ? v.pass + ' / ' + v.tested : '—') + '</b></span>') + '</section>';
                  }).join('') + '</div>';
                  const buttons = [...summary.querySelectorAll('[data-pick325]')];
                  for (const [i, b] of buttons.entries()) b.onclick = () => {
                    const show = b.getAttribute('aria-expanded') === 'false';
                    buttons.forEach(x => x.setAttribute('aria-expanded', String(x === b && show)));
                    detail.replaceChildren();
                    if (!show) return;
                    detail.innerHTML = '<strong>' + esc(rows[i].gene) + ' · ' + scope.length + (tech353 ? ' regions' : ' sections') + '</strong><div tabindex="0" role="region" aria-label="Section details"><table><thead><tr><th>' + (tech353 ? 'Region' : 'Section') + '</th><th>' + (tech353 ? 'Technical codes' : fold345 ? 'Source condition' : 'Condition') + '</th>' + (linked335 ? '<th>Donor</th>' : '') + '<th>Positive / total</th><th>Moran’s I</th><th>P</th><th>BH q</th></tr></thead><tbody>' + scope.map(s => {
                      const row = s.rows[i];
                      const url = url325(s, row.gene);
                      return '<tr><th scope="row">' + (row.positive == null ? esc(s.id) : '<a href="' + esc(url) + '" target="_blank" rel="noopener">' + esc(s.id) + ' ↗</a>') + '</th><td>' + (tech353 ? detail353(s) : esc(src345.get(s.id))) + '</td>' + (linked335 ? '<td>' + esc(linked335.records[s.id].donor) + '</td>' : '') + '<td>' + (row.positive == null ? '—' : fmt(row.positive) + ' / ' + fmt(s.n)) + '</td>' + (row.status === 'Tested' ? '<td>' + cell(row.I) + '</td><td>' + cell(row.p) + '</td><td>' + cell(row.q) + '</td>' : '<td colspan="3">' + esc(row.status) + '</td>') + '</tr>';
                    }).join('') + '</tbody></table></div>';
                    // The Donor column is optional. Follow the real table header at any width.
                    const headings343 = Array.from(detail.querySelectorAll('thead th'), v => v.textContent);
                    for (const cell of detail.querySelectorAll('tbody td:not([colspan])')) {
                      cell.dataset.col343 = headings343[cell.cellIndex];
                    }
                    detail.scrollIntoView({
                      block: 'nearest',
                      behavior: 'instant'
                    });
                  };
                  sel.closest('.st-tools').querySelector('button').onclick = () => {
                    if (!current()) return;
                    const lines = [['project', 'tissue', 'platform', 'section', 'condition', 'unit', 'gene', 'total', 'positive', 'detected_percent', 'status', 'Moran_I', 'P', 'BH_q', 'list_position', 'section_tests', 'map', ...columns335, ...fields353, ...(evidence347 ? ['source_site', 'donor_evidence', 'donor_field', 'metadata', 'source_url', 'scope_note'] : []), ...(fold345 ? ['source_condition', 'grouping'] : [])]];
                    for (const s of scope) for (const r of s.rows) lines.push([project, response.tissue, response.platform, s.id, s.condition, unit, r.gene, s.n, r.positive, r.positive == null ? null : 100 * r.positive / s.n, r.status, r.I, r.p, r.q, r.position, s.tested, r.positive == null ? '' : location.origin + url325(s, r.gene), ...columns335.map(k => linked335.records[s.id][k]), ...values353(s), ...(evidence347 ? [linked335.records[s.id].site, evidence347.basis, linked335.donor_field, evidence347.metadata, evidence347.url, evidence347.note] : []), ...(fold345 ? [src345.get(s.id), 'Verified spacing group'] : [])]);
                    const safe = x => typeof x === 'string' ? x.replace(/[\r\n\t]+/g, ' ').replace(/^(?=\s*[=+@-])/, "'") : x;
                    const text = lines.map(line => line.map(safe).join('\t')).join('\n') + '\n';
                    const a = document.createElement('a');
                    a.href = URL.createObjectURL(new Blob([text], {
                      type: 'text/tab-separated-values;charset=utf-8'
                    }));
                    a.download = 'HiMOHub_' + key + suffix345 + (tech353 ? '_regions_' + (sel.value || 'all') + '.tsv' : '_matched_sections.tsv');
                    a.click();
                    setTimeout(() => URL.revokeObjectURL(a.href), 30000);
                  };
                }
                if (demo327 && req === 1 && levels.includes('Psoriasis · lesional')) sel.value = String(levels.indexOf('Psoriasis · lesional'));
                if (hasLink345 && levels.length > 1) {
                  const node = document.createElement('div');
                  node.className = 'coverage345';
                  const memberships = new Map();
                  const sets = levels.map(label => {
                    const donors = new Set();
                    for (const s of pack) {
                      if (s.condition !== label) continue;
                      const d = link345.records[s.id].donor;
                      donors.add(d);
                      if (!memberships.has(d)) memberships.set(d, new Set());
                      memberships.get(d).add(label);
                    }
                    return donors;
                  });
                  const n = memberships.size;
                  const overlap = Array.from(memberships.values()).filter(x => x.size > 1).length;
                  const output = [['project', 'mode', 'condition_a', 'condition_b', 'donors_a', 'donors_b', 'shared_donors', 'unique_donors', 'study_donors', 'study_donors_in_multiple_conditions', 'source_conditions_a', 'source_conditions_b', 'scope']];
                  const shared = [];
                  const sources = levels.map(x => labels345(pack.filter(s => s.condition === x)));
                  for (let i = 0; i < sets.length; i++) {
                    const left = sets[i];
                    for (let j = i + 1; j < sets.length; j++) {
                      const right = sets[j],
                        common = [...left].filter(x => right.has(x)).length;
                      output.push([project, mode345, levels[i], levels[j], left.size, right.size, common, left.size + right.size - common, n, overlap, sources[i], sources[j], 'All matched records before gene-specific exclusions']);
                      if (common) shared.push('<li><span>' + esc(levels[i]) + ' (' + left.size + ') × ' + esc(levels[j]) + ' (' + right.size + ')</span>' + '<b>' + common + ' shared</b></li>');
                    }
                  }
                  node.innerHTML = (canFold345 ? '<label class="fold345"><input type="checkbox" ' + (fold345 ? 'checked' : '') + '> Group “' + esc(names345[0]) + '” and “' + esc(names345[1]) + '” (2 sections, 1 donor)</label>' : '') + '<details><summary>Donor overlap · ' + overlap + ' of ' + n + ' in multiple conditions</summary>' + '<div>All matched records before gene-specific exclusions.</div>' + (shared.length ? '<ul>' + shared.join('') + '</ul>' : '') + (canFold345 ? '<div class="sources345">GEO tissue pathology' + pair345.map(id => '<a rel="noopener" target="_blank" href="https://www.ncbi.nlm.nih.gov/geo/query/acc.cgi?acc=' + id + '">' + esc(id) + ' · ' + esc(proof345[id].label) + ' ↗</a>').join('') + '</div>' : '') + '<button type="button" class="b30">All condition overlaps TSV</button></details>';
                  const target = host.querySelector('.compare329');
                  host.insertBefore(node, target);
                  node.querySelector('button').onclick = () => {
                    if (!current()) return;
                    const safe = x => typeof x === 'string' ? x.replace(/[\r\n\t]+/g, ' ').replace(/^(?=\s*[=+@-])/, "'") : x;
                    const text = output.map(line => line.map(safe).join('\t')).join('\n') + '\n';
                    const a = document.createElement('a');
                    a.download = 'HiMOHub_' + key + suffix345 + '_donor_overlap.tsv';
                    a.href = URL.createObjectURL(new Blob([text], {
                      type: 'text/tab-separated-values;charset=utf-8'
                    }));
                    a.click();
                    setTimeout(() => URL.revokeObjectURL(a.href), 30000);
                  };
                  if (canFold345) {
                    const toggle = node.querySelector('input');
                    toggle.onchange = () => {
                      if (!current()) return;
                      const condition = sel.value === '' ? null : levels[+sel.value];
                      // When reverting a combined scope there is no unique original selection.
                      const selected = names345.includes(condition) ? toggle.checked ? names345[0] : null : condition;
                      display345(toggle.checked, {
                        condition: selected,
                        open: target.open,
                        filter: target.querySelector('.filter332 input')?.value || '',
                        donor: !!target.querySelector('.switch343 input:checked'),
                        trace: node.querySelector('details').open
                      });
                    };
                    if (previous345) {
                      node.querySelector('details').open = previous345.trace;
                      if (previous345.condition !== null && levels.includes(previous345.condition)) sel.value = String(levels.indexOf(previous345.condition));
                      if (previous345.open || previous345.filter || previous345.donor) {
                        target.open = true;
                        target.ontoggle();
                        if (previous345.donor) target.querySelector('.switch343 input').click();
                        const filter = target.querySelector('.filter332 input');
                        filter.value = previous345.filter;
                        filter.dispatchEvent(new Event('input'));
                        if (!previous345.open) target.open = false;
                      }
                      toggle.focus({
                        preventScroll: true
                      });
                    }
                  }
                }
                sel.onchange = render325;
                render325();
              }
              display345(false);
              source347();
              loaded = true;
              more.textContent = 'Hide matched ' + areaName353;
              more.setAttribute('aria-expanded', 'true');
            } catch {
              if (current()) host.textContent = 'Section comparison unavailable. Try again.';
            } finally {
              more.disabled = false;
            }
          };
          if ((opened366 || demo327 || opened335 || opened361) && req === 1 && wrap.open) more.click();
        } catch {
          if (current()) {
            info.textContent = 'Comparison unavailable. Select Compare to retry.';
            out.replaceChildren();
          }
        }
      };
      if (opened366 || demo327 || opened335 || opened361) wrap.querySelector('form').requestSubmit();
    }
    async function show() {
      main397 = null;
      panel397 = null;
      clear276();
      window.View71?.clear();
      if (!request283 && token) root.querySelector('[data-alert283]')?.remove();
      let n = ++token;
      serial++;
      if (!linked231.includes(view)) box231 = '';
      state();
      notes();
      select224.value = view;
      for (const btn of $('tabs').children) btn.setAttribute('aria-pressed', String(btn.dataset.tab === view));
      $('result').innerHTML = '<div class="st-summary"><strong>' + esc(m.condition === m.tissue || m.condition?.startsWith(m.tissue + ' · ') ? m.condition : [m.tissue, m.condition].filter(Boolean).join(' · ')) + '</strong><span>' + esc(m.platform) + ' &nbsp; ' + fmt(m.n) + ' ' + m.unit + ' &nbsp; ' + fmt(m.genes) + ' genes &nbsp; ' + fmt(m.edges) + ' neighbor pairs</span></div><div id="st-upper"></div><div class="st-panels"><div id="st-mapbox"></div><div id="st-aside"></div></div><div id="st-bottom"></div>';
      try {
        if (['linked', 'mix', 'role', 'links', 'profile'].includes(view)) {
          const slot = document.createElement('div');
          $('result').replaceChildren(slot);
          const selected = new URLSearchParams((!params.get('id') || params.get('id') === id) && params.get('view') === view ? params : '');
          if (tissue) selected.set('tissue', tissue);else selected.delete('tissue');
          return await window.sp31(slot, id, view, selected);
        }
        if (view === 'qc') {
          const choices = [['depth', 'Counts'], ['richness', 'Genes detected'], ...(m.mt ? [['mt', 'Mitochondrial RNA (%)']] : []), ['domains', 'Spatial domains'], ['atlas', 'Top reference lineage'], ...(m.native ? [['native', 'Native labels']] : [])];
          if (field231 && !choices.some(x => x[0] === field231)) return bad231('This layer is unavailable in this section.');
          $('upper').innerHTML = '<div class="st-tools"><label>Color by <select id="st-field">' + options(choices, field231 || (m.native ? 'native' : 'depth')) + '</select></label><label>Reference profile <select id="st-types"><option>All</option></select></label></div>';
          $('aside').innerHTML = '<h3>Section profile</h3><dl>' + [['Source', short(m.project)], ['Coordinate system', m.source], ['Positions entering QC', fmt(m.input)], ['Retained ' + m.unit, fmt(m.n)], ['Median counts', fmt(m.median_depth)], ['Median genes detected', fmt(m.median_genes)], ['Spatial domains', m.domains], ['Variable genes, q < 0.05', fmt(m.fdr)], ['Ligand–receptor pairs with positive edges', fmt(m.pairs)]].map(([a, b]) => '<dt>' + esc(a) + '</dt><dd>' + esc(b) + '</dd>').join('') + '</dl><a href="/datasets?q=' + encodeURIComponent(m.project) + '">View source dataset</a>';
          if (roster360 && keep360()) showRoster360();
          $('field').onchange = () => {
            $('types').selectedIndex = 0;
            map({
              layer: $('field').value
            });
          };
          $('types').onchange = () => {
            $('field').value = 'atlas';
            map({
              layer: 'atlas',
              cell: $('types').value
            });
          };
          map({
            layer: $('field').value,
            ...(type231 ? {
              cell: type231
            } : {})
          });
          const info = await api({
            view: 'info',
            id
          });
          if (n !== token) return;
          $('types').innerHTML = options([['', 'All lineages'], ...info.labels.map(x => [x, labelName[x] || x])], type231);
        } else if (view === 'expression' || view === 'svg') {
          $('upper').innerHTML = '<form class="st-tools" id="st-search"><label>Gene <input id="st-gene" value="' + esc(gene) + '" list="st-genes" autocomplete="off" placeholder="Gene symbol"></label><datalist id="st-genes"></datalist><button class="primary">Plot expression</button><span id="st-hits"></span></form>';
          panel322(n, id);
          if (view === 'expression') spot394(n, id);
          $('search').onsubmit = e => {
            e.preventDefault();
            gene = $('gene').value.trim();
            map({
              layer: 'gene',
              gene
            });
          };
          let timer,
            search = 0;
          $('gene').oninput = () => {
            clearTimeout(timer);
            const ticket = ++search,
              q = $('gene').value;
            timer = setTimeout(async () => {
              if (n !== token || ticket !== search) return;
              try {
                const x = await api({
                  view: 'genes',
                  id,
                  q
                });
                if (n === token && ticket === search) $('genes').innerHTML = x.genes.map(g => '<option value="' + esc(g) + '"></option>').join('');
              } catch {
                if (n === token && ticket === search) $('genes').replaceChildren();
              }
            }, 180);
          };
          map({
            layer: 'gene',
            gene
          });
          $('aside').innerHTML = '<h3>Spatially variable genes</h3><div>' + fmt(m.svg) + ' tested &nbsp; · &nbsp; ' + fmt(m.fdr) + ' with q &lt; 0.05</div><div id="st-grid">Loading gene ranks…</div>';
          const section315 = id;
          const z = await api({
            view: 'svg',
            id,
            first: 33
          });
          if (n !== token) return;
          if (z.total != null && z.total !== m.svg) throw Error('Reload the section to refresh gene ranks.');
          grid(z.rows, ['gene', 'I', 'q', 'positive', 'p'], ['Gene', 'Moran’s I', 'BH q', 'Sites +', 'P'], 'svg', row => {
            gene = row.gene;
            map({
              layer: 'gene',
              gene
            });
          }, z.total, section315, n);
        } else if (view === 'communication') {
          $('aside').innerHTML = '<h3>Ligand–receptor contacts</h3><div>' + fmt(m.pairs) + ' pairs with positive edges · ' + fmt(m.assayed_pairs) + ' assayed pairs</div><div id="st-grid">Loading pair scores…</div>';
          $('upper').innerHTML = '<div id="st-hits"></div>';
          const z = await api({
            view: 'communication',
            id
          });
          if (n !== token) return;
          const choose = r => map({
            layer: 'pair',
            ligand: r.ligand,
            receptor: r.receptor
          });
          grid(z.rows, ['ligand', 'receptor', 'score', 'fold', 'positive_edges'], ['Ligand', 'Receptor', 'Score', 'Fold', 'Edges +'], 'communication', choose);
          const entry = selectedPair || (!pair231 ? z.rows[0] : z.rows.find(x => x.ligand === pair231.ligand && x.receptor === pair231.receptor));
          if (pair231 && !entry) return bad231('This pair is unavailable in this section.');
          if (entry) choose(entry);
          selectedPair = null;
        } else if (view === 'network') {
          await network();
        } else if (view === 'association') {
          $('upper').innerHTML = '<div class="st-tools"><label>Layer <select id="st-ass">' + options([['atlas', 'Reference weights'], ...(m.native ? [['native', 'Native cell labels']] : [])], 'atlas') + '</select></label><label>Association <select id="st-stat"><option value="r">Pearson correlation</option><option value="fold">Adjacency enrichment</option></select></label><span id="st-asslink"></span></div>';
          $('ass').onchange = $('stat').onchange = association;
          await association();
        }
      } catch (e) {
        if (n === token) $('aside').innerHTML = err(e);
      }
    }
    function grid(rows, cols, names, v, choose, total = rows.length, section = null, job = null) {
      let page = 0,
        active = v === 'svg' ? 'I' : 'score',
        order = -1,
        r = rows.slice(),
        picked = null;
      $('grid').innerHTML = '<div class="st-tools"><input id="st-filter" placeholder="' + (v === 'svg' ? 'Filter genes' : 'Ligand or receptor') + '" aria-label="Filter table">' + link({
        id,
        view: v
      }, 'Full TSV') + '</div><div class="st-scroll"><table><thead><tr>' + cols.map((k, i) => '<th><button data-key="' + k + '">' + names[i] + '</button></th>').join('') + '</tr></thead><tbody id="st-rows"></tbody></table></div><div id="st-pager"></div>';
      let complete = rows.length === total,
        pending = null,
        action = 0;
      const pane = $('grid');
      const current = () => pane.isConnected && (section == null || job === token && section === id);
      async function expand(cb) {
        if (complete) {
          cb();
          return;
        }
        const ticket = ++action;
        const message = html => {
          $('rows').innerHTML = '<tr><td colspan="5" role="status">' + html + '</td></tr>';
          $('pager').replaceChildren();
        };
        message('Loading all gene ranks…');
        try {
          pending ||= api({
            view: 'svg',
            id: section
          });
          const z = await pending;
          if (!current() || action !== ticket) return;
          if (z.rows?.length !== total || !rows.every((x, i) => cols.every(k => x[k] === z.rows[i]?.[k]))) throw Error();
          if (picked) picked = z.rows[rows.indexOf(picked)];
          rows = z.rows;
          r = rows.slice();
          complete = true;
          pending = null;
          cb();
        } catch {
          if (!current() || action !== ticket) return;
          pending = null;
          message('Gene ranks unavailable. <button type="button">Retry</button>');
          $('rows').querySelector('button').onclick = () => expand(cb);
        }
      }
      function render() {
        const length = complete ? r.length : total;
        let z = r.slice(page * 11, (page + 1) * 11);
        $('rows').innerHTML = z.map((o, j) => '<tr data-idx="' + j + '" class="' + (o === picked ? 'st-sel' : '') + '">' + cols.map((k, i) => '<td>' + (i === 0 ? '<button>' + esc(o[k]) + '</button>' : esc(typeof o[k] === 'string' ? o[k] : num(o[k]))) + '</td>').join('') + '</tr>').join('') || '<tr><td colspan="5">No matching rows.</td></tr>';
        $('rows').onclick = e => {
          let tr = e.target.closest('[data-idx]');
          if (tr) {
            picked = z[+tr.dataset.idx];
            choose(picked);
            render();
          }
        };
        $('pager').innerHTML = '<button ' + (page ? '' : 'disabled') + '>Previous</button><span>' + fmt(r.length ? page * 11 + 1 : 0) + '–' + fmt(page * 11 + z.length) + ' / ' + fmt(length) + '</span><button ' + ((page + 1) * 11 >= length ? 'disabled' : '') + '>Next</button>';
        $('pager').firstChild.onclick = () => {
          if (page > 0) {
            page--;
            render();
          }
        };
        $('pager').lastChild.onclick = () => {
          const next = () => {
            page++;
            render();
          };
          if ((page + 1) * 11 >= r.length && !complete) expand(next);else if ((page + 1) * 11 < r.length) next();
        };
      }
      function filter() {
        let term = $('filter').value.toUpperCase().trim();
        r = rows.filter(z => (z.gene || z.ligand + ' ' + z.receptor).toUpperCase().includes(term));
        r.sort((a, b) => order * (typeof a[active] === 'string' ? a[active].localeCompare(b[active]) : a[active] - b[active]));
        page = 0;
        render();
      }
      $('filter').oninput = () => expand(filter);
      for (let b of $('grid').querySelectorAll('[data-key]')) b.onclick = () => {
        order = active === b.dataset.key ? -order : ['q', 'p', 'gene', 'ligand', 'receptor'].includes(b.dataset.key) ? 1 : -1;
        active = b.dataset.key;
        expand(filter);
      };
      render();
    }
    let selectedPair = null;
    async function network() {
      const n = token;
      let mode = 'strength',
        pathway = '',
        src = '',
        dst = '',
        result;
      const simple = k => k.replace(/^KEGG_/, '').replace(/_PATHWAY$/, '').replaceAll('_', ' ').toLowerCase().replace(/^./, v => v.toUpperCase()).replace('Ecm ', 'ECM ').replace('Jak stat', 'JAK–STAT');
      async function reread() {
        let serial0 = ++serial;
        const par = {
          id,
          view: 'network',
          pathway,
          sender: src,
          receiver: dst
        };
        try {
          const data = await api(par);
          if (n !== token || serial0 !== serial) return;
          result = data;
          $('upper').innerHTML = '<div class="st-tools"><label>Interaction set <select id="st-path">' + options([['', 'All pairs'], ...Object.entries(data.pathways).sort((a, b) => b[1] - a[1]).map(([k, v]) => [k, simple(k) + ' (' + v + ')'])], pathway) + '</select></label><label>Weight <select id="st-kind">' + options([['strength', 'Edge strength'], ['count', 'Distinct pairs']], mode) + '</select></label>' + link(par, 'Matrix TSV') + (pathway ? '<a target="_blank" rel="noopener" href="' + esc(data.reference) + '">Gene set</a>' : '') + '</div>';
          $('path').onchange = e => {
            pathway = e.target.value;
            reread();
          };
          $('kind').onchange = e => {
            mode = e.target.value;
            drawNet();
          };
          $('aside').innerHTML = '<h3>Ligand and receptor sources</h3><div class="st-tools"><select id="st-from" aria-label="Sender">' + options([['', 'All senders'], ...data.names.map(x => [x, x])], src) + '</select> → <select id="st-to" aria-label="Receiver">' + options([['', 'All receivers'], ...data.names.map(x => [x, x])], dst) + '</select></div><table><thead><tr><th>Ligand</th><th>Receptor</th><th>Strength</th></tr></thead><tbody id="st-nettable">' + data.best.map((x, i) => '<tr><td><button data-link="' + i + '">' + esc(x.ligand) + '</button></td><td>' + esc(x.receptor) + '</td><td>' + esc(num(x.value)) + '</td></tr>').join('') + '</tbody></table>' + (data.best.length ? '' : '<p>No measured contacts for this selection.</p>');
          $('from').onchange = e => {
            src = e.target.value;
            reread();
          };
          $('to').onchange = e => {
            dst = e.target.value;
            reread();
          };
          $('nettable').onclick = e => {
            let b = e.target.closest('[data-link]');
            if (b) {
              selectedPair = data.best[+b.dataset.link];
              view = 'communication';
              show();
            }
          };
          drawNet();
        } catch (e) {
          if (n === token) $('aside').innerHTML = err(e);
        }
      }
      function drawNet() {
        const {
            names,
            selected
          } = result,
          values = result[mode];
        const sum = x => x.reduce((a, b) => a + b, 0);
        let send = values.map(sum),
          recv = names.map((a, i) => sum(values.map(t => t[i]))),
          edges = [];
        values.forEach((row, i) => row.forEach((v, j) => {
          if (v > 0 && (!src || src === names[i]) && (!dst || dst === names[j])) edges.push({
            i,
            j,
            v
          });
        }));
        edges.sort((a, b) => b.v - a.v);
        const visible = edges.slice(0, 27),
          group = names.map((s, i) => [Math.cos(2 * Math.PI * i / names.length - Math.PI / 2), Math.sin(2 * Math.PI * i / names.length - Math.PI / 2)]);
        const xy = group.map(([a, b]) => [320 + a * 213, 290 + b * 213]);
        let z = '<svg viewBox="0 0 640 580" class="st-net" role="img" aria-label="Directed ligand and receptor contact weights"><defs>' + names.map((s, i) => '<marker id="st-arr' + i + '" viewBox="0 0 10 10" refX="9" refY="5" markerWidth="10" markerHeight="10" markerUnits="userSpaceOnUse" orient="auto-start-reverse"><path d="M0 0L10 5L0 10Z" fill="' + cr(i, names[i]) + '"/></marker>').join('') + '</defs>';
        for (const {
          i,
          j,
          v
        } of [...visible].reverse()) {
          const [a, b] = xy[i],
            [x, y] = xy[j],
            dist = Math.hypot(x - a, y - b),
            ux = (x - a) / dist,
            uy = (y - b) / dist;
          const line = i === j ? 'M' + (x - 10) + ' ' + (y + 9) + ' c -42 52 48 52 20 0' : 'M' + (a + ux * 14) + ' ' + (b + uy * 14) + ' Q' + ((x + a) / 2 - uy * 53) + ' ' + ((y + b) / 2 + ux * 53) + ' ' + (x - ux * 18 - uy * 5) + ' ' + (y - uy * 18 + ux * 5);
          z += '<path d="' + line + '" stroke="' + cr(i, names[i]) + '" opacity=".76" fill="none" stroke-width="' + (1 + 7 * Math.sqrt(v / visible[0].v)) + '" marker-end="url(#st-arr' + i + ')"><title>' + esc(names[i] + ' → ' + names[j] + ': ' + num(v)) + '</title></path>';
        }
        names.forEach((name, i) => {
          const [x, y] = xy[i],
            [u, v] = group[i];
          z += '<g data-sender="' + i + '"><circle cx="' + x + '" cy="' + y + '" r="12" fill="' + cr(i, names[i]) + '"/><text x="' + (x + u * 30) + '" y="' + (y + v * 30 + 5) + '" text-anchor="' + (Math.abs(u) < .3 ? 'middle' : u > 0 ? 'start' : 'end') + '" fill="#112343" font-family="Arial" font-size="15">' + esc(name) + '</text></g>';
        });
        $('mapbox').innerHTML = '<div class="st-tools"><strong>' + fmt(selected) + ' ligand–receptor pairs</strong><button id="st-netpng">Save SVG</button></div>' + z + '</svg><p>Arrows show the ' + visible.length + ' strongest contacts in this selection, colored by sender. Cell groups use the leading atlas weight at each position. Self-contacts join distinct positions.</p>';
        $('mapbox').querySelector('.st-net').onclick = e => {
          let g = e.target.closest('[data-sender]');
          if (g) {
            let z = names[g.dataset.sender];
            src = src === z ? '' : z;
            reread();
          }
        };
        $('netpng').onclick = () => {
          let svg = $('mapbox').querySelector('svg').cloneNode(true);
          svg.setAttribute('xmlns', 'http://www.w3.org/2000/svg');
          let a = document.createElement('a');
          a.href = URL.createObjectURL(new Blob([new XMLSerializer().serializeToString(svg)], {
            type: 'image/svg+xml'
          }));
          a.download = id + '_contacts.svg';
          a.click();
          setTimeout(() => URL.revokeObjectURL(a.href), 500);
        };
        let mx = Math.max(...send, ...recv, 1e-12);
        const meter = (h, color) => '<div><i class="meter61" style="display:inline-block;height:10px;background:' + color + ';width:' + 65 * h / mx + '%"></i> ' + esc(num(h)) + '</div>';
        $('bottom').innerHTML = '<h3>Signaling roles</h3><p>Summed ' + (mode === 'count' ? 'pair counts per cell-group edge' : 'interaction strength') + ' over the full network. KEGG legacy groups require every ligand and receptor subunit in the selected gene set. This grouping describes pair membership.</p><table><thead><tr><th>Lineage</th><th>Outgoing</th><th>Incoming</th></tr></thead><tbody>' + names.map((z, i) => '<tr><td>' + esc(labelName[z] || z) + '</td><td>' + meter(send[i], '#236cb0') + '</td><td>' + meter(recv[i], '#bd4b69') + '</td></tr>').join('') + '</tbody></table>';
      }
      await reread();
    }
    async function association() {
      const n = token,
        sn = ++serial,
        layer = $('ass').value,
        stat = $('stat').value,
        p = {
          id,
          view: 'association',
          layer
        };
      try {
        const r = await api(p);
        if (n !== token || sn !== serial) return;
        $('asslink').innerHTML = link(p, 'Matrix TSV');
        const names = r.names,
          offset = 132,
          size = names.length > 18 ? 18 : 32,
          w = offset + size * names.length + 15;
        $('mapbox').innerHTML = '<div class="st-scroll"><canvas aria-label="Cell association heatmap" id="st-heat" width="' + w * 2 + '" height="' + w * 2 + '"></canvas></div><div class="st-tools"><span>' + (stat === 'r' ? '−1' : '0.25×') + '</span><span id="st-diverge"></span><span>' + (stat === 'r' ? '+1' : '4×') + '</span><button id="st-img">Save PNG</button></div>';
        const c = $('heat'),
          ctx = c.getContext('2d');
        c.style.width = w + 'px';
        ctx.scale(2, 2);
        ctx.fillStyle = 'white';
        ctx.fillRect(0, 0, w, w);
        ctx.font = '13px Arial';
        ctx.textAlign = 'right';
        const pos = i => offset + size * i;
        names.forEach((name, i) => {
          ctx.fillStyle = '#122140';
          ctx.fillText(name, offset - 6, pos(i) + size * .5 + 4, offset - 10);
          ctx.save();
          ctx.translate(pos(i) + size * .5 + 4, offset - 6);
          ctx.rotate(Math.PI / 2);
          ctx.fillText(name, 0, 0, offset - 10);
          ctx.restore();
          names.forEach((b, j) => {
            let x = r[stat][i][j],
              v = stat === 'r' ? x : Math.log2(Math.max(x, .25)) / 2;
            ctx.fillStyle = x === null ? '#dbdee6' : ramp((v + 1) / 2, ['#276D9F', '#fcfbff', '#E05F48']);
            ctx.fillRect(pos(j), pos(i), size - 1, size - 1);
          });
        });
        window.plotFrame61.canvas(ctx, offset - .5, offset - .5, size * names.length, size * names.length);
        $('img').onclick = () => downloadImage(c, id + '_' + stat);
        const pairs = [];
        names.forEach((name, i) => names.slice(i + 1).forEach((b, k) => {
          let j = i + 1 + k;
          if (r[stat][i][j] !== null) pairs.push({
            i,
            j,
            x: r[stat][i][j]
          });
        }));
        pairs.sort((a, b) => b.x - a.x);
        $('aside').innerHTML = '<h3>' + (stat === 'r' ? 'Cell associations' : 'Adjacent cell pairs') + '</h3><p>' + (stat === 'r' ? layer === 'native' ? 'Pearson r between neighborhood fractions.' : 'Pearson r between relative reference weights across positions.' : 'Observed contacts divided by the expected value using edge-endpoint weights.') + '</p><p id="st-read" role="status"></p><table><thead><tr><th>Cell type</th><th>Partner</th><th>' + (stat === 'r' ? 'r' : 'Fold') + '</th></tr></thead><tbody>' + pairs.slice(0, 12).map(({
          i,
          j,
          x
        }) => '<tr><td>' + esc(names[i]) + '</td><td>' + esc(names[j]) + '</td><td>' + esc(num(x)) + '</td></tr>').join('') + '</tbody></table>';
        const pair = (i, j) => names[i] + ' × ' + names[j] + '  ·  r = ' + num(r.r[i][j]) + '  ·  fold = ' + num(r.fold[i][j]);
        if (pairs.length) $('read').textContent = pair(pairs[0].i, pairs[0].j);
        c.onpointermove = e => {
          let b = c.getBoundingClientRect(),
            j = Math.floor(((e.clientX - b.left) * w / b.width - offset) / size),
            i = Math.floor(((e.clientY - b.top) * w / b.height - offset) / size);
          if (names[i] && names[j]) $('read').textContent = pair(i, j);
        };
      } catch (e) {
        if (n === token) $('aside').innerHTML = err(e);
      }
    }
    function strata241(section, record, url, preset) {
      const host = document.createElement('div');
      host.id = 'st-strata241';
      const choices = [['', 'Choose grouping'], ['domains', 'Spatial domain'], ['atlas', 'Top atlas reference']];
      if (m.native) choices.push(['native', 'Original label']);
      host.innerHTML = '<div class="st-tools"><label>Compare within groups <select>' + options(choices, '') + '</select></label><label hidden>Minimum per side <select name="minimum241"><option>1</option><option>5</option><option>10</option><option>25</option></select></label></div><div aria-live="polite"></div>';
      const select = host.querySelector('select'),
        target = host.lastElementChild;
      section.append(host);
      const min = host.querySelector('[name=minimum241]');
      min.parentElement.style.display = "none";
      let turn = 0;
      function present241(factor) {
        if (!host.isConnected || !section.capture246) return;
        section.capture246(factor, factor ? min.value : '', factor ? select.selectedOptions[0].textContent : '');
      }
      function link241(factor) {
        const page = new URL(url);
        if (factor) {
          page.searchParams.set('within', factor);
          page.searchParams.set('min_n', min.value);
        }
        if (host.isConnected) history.replaceState(null, '', page.pathname + page.search);
        return page.pathname + page.search;
      }
      min.onchange = select.onchange = async () => {
        const seq = ++turn,
          factor = select.value;
        target.replaceChildren();
        min.parentElement.hidden = !factor;
        min.parentElement.style.display = factor ? "" : "none";
        present241('');
        const path = link241(factor);
        if (!factor) return;
        const q = {
          view: 'strata241',
          id: record.id,
          box: record.box.join(','),
          gene: record.title,
          factor,
          min_n: min.value
        };
        target.textContent = 'Matching positions…';
        try {
          const r = await api(q);
          if (!host.isConnected || turn !== seq) return;
          if (r.min_n !== Number(min.value) || r.factor !== factor || r.id !== record.id || r.gene !== q.gene || r.box.join(',') !== q.box || r.n !== record.inside || r.other !== record.outside) throw Error('Reopen the map and select a region.');
          const delta = x => x == null ? '—' : (x > 0 ? '+' : '') + num(x);
          const mean = (x, n) => n ? num(x) + ' <span style="display:inline-block;white-space:nowrap">(' + fmt(n) + ')</span>' : '— (0)';
          const cols = r.rows.map(row => '<tr><th scope="row" style="min-width:86px;text-align:left;overflow-wrap:break-word">' + esc(row.label) + '</th>' + '<td>' + esc(delta(row.delta)) + '</td><td>' + mean(row.region_mean, row.region_n) + '</td><td>' + mean(row.rest_mean, row.rest_n) + '</td>' + '<td>' + (row.shared ? num(row.pooled_weight * 100) + '%' : '—') + '</td></tr>');
          present241(factor);
          const note = factor === 'atlas' ? ' Labels identify the highest reference weight at each position.' : '';
          target.innerHTML = '<div class="st-tools"><strong>' + fmt(r.labels) + (r.labels === 1 ? ' shared group' : ' shared groups') + '</strong><button>Within-group TSV</button></div>' + (r.labels ? '<p>Region minus rest <b>' + esc(delta(r.raw_delta)) + '</b> overall, <b>' + esc(delta(r.common_delta)) + '</b> in shared groups, <b>' + esc(delta(r.equal_mix_delta)) + '</b> with the same group proportions.</p>' + '<div style="display:flex;gap:4px 14px;flex-wrap:wrap"><b>Matched</b><span>Region ' + fmt(r.common_n) + ' / ' + fmt(r.n) + '</span><span>Rest ' + fmt(r.common_other) + ' / ' + fmt(r.other) + '</span></div>' : '<p>No group meets this minimum on both sides.</p>') + '<div style="overflow:auto;max-height:355px"><table style="font:14px Arial;width:100%;font-variant-numeric:tabular-nums;text-align:right"><thead><tr><th>Group</th><th>Δ</th><th>Region (n)</th><th>Rest (n)</th><th>Weight</th></tr></thead><tbody>' + cols.join('') + '</tbody></table></div>' + '<p>Means include zeros. Weights reflect each group’s share of all matched positions.' + note + '</p>';
          for (const el of target.querySelectorAll('tr > :not(:first-child)')) el.style.textAlign = 'right';
          target.querySelector('button').onclick = () => {
            const prefix = {
              section: r.id,
              gene: r.gene,
              grouping: r.factor,
              minimum_per_side: r.min_n,
              position_unit: r.unit,
              expression: 'log1p per 10000',
              direction: 'region minus rest',
              x_min: r.box[0],
              y_min: r.box[1],
              x_max: r.box[2],
              y_max: r.box[3],
              region_total: r.n,
              rest_total: r.other,
              region_matched: r.common_n,
              rest_matched: r.common_other,
              overall_delta: r.raw_delta,
              matched_delta: r.common_delta,
              standardized_delta: r.equal_mix_delta,
              path
            };
            const rows = r.rows.map(x => ({
                ...x,
                ...prefix
              })),
              keys = Object.keys(rows[0]);
            const safe = x => {
              if (x == null) return '';
              if (typeof x !== 'string') return String(x);
              const s = x.replace(/[\t\r\n]/g, ' ');
              return /^\s*[=+@-]/.test(s) ? "'" + s : s;
            };
            const file = [keys.join('\t'), ...rows.map(row => keys.map(k => safe(row[k])).join('\t'))].join('\n') + '\n';
            const a = document.createElement('a');
            a.download = 'HiMOHub_' + r.id + '_' + r.gene + '_' + factor + '_within.tsv';
            a.href = URL.createObjectURL(new Blob([file], {
              type: 'text/tab-separated-values;charset=utf-8'
            }));
            a.click();
            setTimeout(() => URL.revokeObjectURL(a.href), 30000);
          };
        } catch (e) {
          if (turn === seq) {
            select.value = '';
            min.parentElement.hidden = true;
            min.parentElement.style.display = "none";
            link241("");
            target.textContent = e.message;
          }
        }
      };
      if (preset && choices.some(([k]) => k === preset)) {
        select.value = preset;
        min.value = ['1', '5', '10', '25'].includes(minimum241) ? minimum241 : '1';
        select.onchange();
      }
    }
    function compare253(host, anchor, symbol, original283) {
      const box = document.createElement('details');
      box.id = 'st-across253';
      box.style.cssText = 'border-block-start:1px solid #b3cadf;padding:12px 0;margin-top:12px;max-width:100%';
      box.innerHTML = '<summary style="font-weight:bold;cursor:pointer">Compare full sections · ' + esc(symbol) + '</summary><div style="padding-top:10px" role="status"></div>';
      host.append(box);
      const body = box.lastElementChild;
      const initial = params.get('across') && anchor === params.get('id') && symbol === params.get('gene') && view === 'expression' && !box231 && !root.dataset.across253;
      if (initial) root.dataset.across253 = '1';
      const safe260 = !box231 && /^[A-Za-z][A-Za-z0-9._-]{0,59}$/.test(symbol);
      if (request283 && (!initial || !safe260)) note283();
      let initial273 = '',
        activeURL257 = '',
        selected260 = null,
        focus260 = initial && params.get('focus260');
      const valid260 = () => !!(box.isConnected && box.open && !box231 && view === 'expression' && anchor === id && symbol === gene);
      function sync260() {
        if (!safe260 || !selected260) return;
        if (!box.open) {
          window.View71?.sync();
          return;
        }
        if (!valid260()) return;
        const {
          a,
          b,
          condition,
          floor
        } = selected260;
        const caption = [anchor, symbol, a + ' − ' + b, (initial273 ? '≥' + initial273 + ' → ' : '') + '≥' + floor + ' per side', condition].filter(Boolean).join(' · ');
        window.View71?.set(box, selected260, caption, valid260);
      }
      function track257() {
        if (!box.isConnected || box231 || view !== 'expression' || anchor !== id || symbol !== gene || !activeURL257) return;
        if (!box.open) {
          state();
          return;
        }
        const target = new URL(activeURL257, location.href);
        if (tissue) target.searchParams.set('tissue', tissue);
        history.replaceState(null, '', target.pathname + target.search);
      }
      let started = false;
      box.ontoggle = async () => {
        if (started) {
          track257();
          sync260();
        }
        if (started || !box.open) return;
        started = true;
        body.textContent = 'Matching sections…';
        try {
          const r = await api({
            view: 'across253',
            id: anchor,
            gene: symbol
          });
          if (!box.isConnected) return;
          if (r.id !== anchor || r.gene !== symbol || !r.rows.some(q => q.id === anchor)) throw Error('Reopen this section.');
          draw253(r);
        } catch (e) {
          started = false;
          body.textContent = e.message;
        }
      };
      if (initial) box.open = true;
      function draw253(r) {
        const {
          id: key,
          gene: g,
          layer,
          n,
          region,
          detected,
          max,
          scale
        } = original283;
        const calibration279 = {
          panel: r,
          anchor: null,
          main: {
            id: key,
            gene: g,
            layer,
            n,
            region,
            detected,
            max,
            scale
          }
        };
        const name = s => labelName[s] || s;
        const info = [r.project, r.tissue, r.platform, fmt(r.panel_size) + ' genes'].map(esc).join(' · ');
        const omitted = r.excluded ? '<p>' + r.excluded + ' other sections used a different gene panel. ' + r.unmeasured + ' did not measure ' + esc(symbol) + '.</p>' : '';
        if (r.rows.length < 2) {
          if (request283) note283();
          body.innerHTML = '<strong>' + info + '</strong><p>Only this section matches the tissue, platform, panel and position unit.</p>' + omitted;
          return;
        }
        const ref = r.rows.find(q => q.id === anchor);
        const choices = r.names.map((s, i) => ({
          s,
          n: ref.counts[i],
          all: r.rows.reduce((a, q) => a + q.counts[i], 0)
        })).filter(x => x.all).sort((a, b) => b.n - a.n || b.all - a.all);
        if (choices.length < 2) {
          if (request283) note283();
          body.textContent = 'Only one top reference is represented.';
          return;
        }
        const valid = s => choices.some(x => x.s === s);
        const [la, lb] = (initial ? params.get('across') : '').split(',');
        const custom = valid(la) && valid(lb) && la !== lb;
        const pair = custom ? [la, lb] : [choices[0].s, choices[1].s];
        const keys = choices.map(({
          s
        }) => [s, name(s)]);
        const conditions = [...new Set(r.rows.map(q => q.condition))].sort();
        const control = (k, caption, vals, value) => '<label style="display:grid;max-width:100%;gap:4px">' + caption + '<select style="max-width:100%;width:100%;min-width:0" name="' + k + '">' + options(vals, value) + '</select></label>';
        const hasCondition257 = conditions.length > 1;
        const meta257 = hasCondition257 ? '' : ' · ' + esc(conditions[0]);
        body.removeAttribute('role');
        body.innerHTML = '<p style="margin-top:0">' + info + ' · ' + fmt(r.rows.length) + ' sections' + meta257 + '</p>' + '<div class="st-tools" style="align-items:flex-end">' + control('first253', 'Top reference A', keys, pair[0]) + '<button type="button" data-swap253 aria-label="Swap references">⇄</button>' + control('second253', 'Top reference B', keys, pair[1]) + control('min253', 'Min. ' + esc(r.unit) + ' per side', ['1', '5', '10', '25'].map(x => [x, x]), initial && ['1', '5', '10', '25'].includes(params.get('floor')) ? params.get('floor') : '10') + (conditions.length > 1 ? control('condition253', 'Condition', [['', 'All conditions'], ...conditions.map(s => [s, s || 'Unspecified'])], initial ? params.get('condition') : '') : '') + '</div><div data-results253></div>' + omitted + '<details><summary>How sections are compared</summary><p>Each position is grouped by its highest atlas reference weight. Unassigned positions are excluded. These labels use RNA and do not identify the cellular source independently. Means include zeros on the log1p per 10,000 scale. +% is the percentage with nonzero counts. The median gives each eligible section one vote. Sections can share donors.</p></details>';
        const query = s => body.querySelector(s);
        const a = query('[name=first253]'),
          b = query('[name=second253]'),
          min = query('[name=min253]'),
          condition = query('[name=condition253]'),
          target = query('[data-results253]');
        // The existing Minimum selector still determines the full table and its TSV.
        // A comparison adds a baseline only for the same unboxed public view.
        function picker273() {
          const old = min.parentElement,
            title = old.firstChild.textContent;
          const holder = document.createElement('div');
          holder.style.cssText = 'display:grid;gap:4px;max-width:100%;min-width:0';
          holder.dataset.minima273 = '';
          const tools = document.createElement('div');
          tools.style.cssText = 'display:flex;gap:5px;align-items:center;max-width:100%;min-width:0';
          tools.setAttribute('role', 'group');
          tools.setAttribute('aria-label', title);
          old.replaceWith(holder);
          const caption = document.createElement('label');
          min.id = 'st-min253';
          caption.htmlFor = min.id;
          caption.textContent = title;
          holder.append(caption, tools);
          const before = min.cloneNode(true),
            start = min.cloneNode(true);
          before.removeAttribute('id');
          start.removeAttribute('id');
          before.name = 'from273';
          start.name = 'compare273';
          before.setAttribute('aria-label', 'Starting minimum per side');
          start.setAttribute('aria-label', 'Compare with another minimum per side');
          const blank = new Option('Compare…', '');
          blank.disabled = true;
          start.prepend(blank);
          for (const sel of [min, before, start]) sel.style.cssText = 'min-height:36px;padding:5px 6px;min-width:0;max-width:100%';
          const arrow = () => {
            const el = document.createElement('span');
            el.setAttribute('aria-hidden', 'true');
            el.textContent = '→';
            return el;
          };
          const button = (action, text, title) => {
            const el = document.createElement('button');
            el.dataset[action] = '';
            el.textContent = text;
            el.type = 'button';
            el.title = title;
            el.setAttribute('aria-label', title);
            el.style.cssText = 'min-height:36px;min-width:36px;padding:4px 7px';
            return el;
          };
          const swap = button('reverse273', '⇄', 'Reverse the two minima');
          const undo = button('undo273', 'Undo', 'Undo comparison');
          const left = arrow(),
            right = arrow();
          tools.append(before, left, min, right, start, swap, undo);
          function select273(x, y) {
            if (!valid260() || !['1', '5', '10', '25'].includes(y)) return;
            initial273 = x;
            min.value = y;
            render();
          }
          start.onchange = () => {
            select273(min.value, start.value);
            min.focus({
              preventScroll: true
            });
          };
          before.onchange = () => select273(before.value, min.value);
          swap.onclick = () => select273(min.value, initial273);
          undo.onclick = () => {
            select273('', initial273);
            min.focus({
              preventScroll: true
            });
          };
          // A baseline-only edit leaves the final cutoff in View71 unchanged.
          // Clear chat-only refinements on this explicit change of screen scope.
          let previous;
          return () => {
            if (previous !== undefined && previous !== initial273) document.dispatchEvent(new Event('screen85'));
            previous = initial273;
            const paired = !!initial273;
            for (const el of [before, left, swap, undo]) el.hidden = !paired;
            for (const el of [right, start]) el.hidden = paired;
            before.value = paired ? initial273 : min.value;
            start.value = '';
            for (const option of [...before.options, ...start.options]) option.disabled = !option.value || option.value === min.value;
            for (const option of min.options) option.disabled = option.value === initial273;
            min.setAttribute('aria-label', paired ? 'New minimum per side' : title);
            undo.title = 'Return to ' + initial273 + ' per side';
          };
        }
        const sync273 = safe260 ? picker273() : () => {};
        function set(changed) {
          initial273 = '';
          const other = changed === a ? b : a;
          if (a.value === b.value) other.value = pair[changed === a ? 0 : 1];
          pair[0] = a.value;
          pair[1] = b.value;
          render();
        }
        a.onchange = () => set(a);
        b.onchange = () => set(b);
        min.onchange = render;
        if (condition) condition.onchange = () => {
          initial273 = '';
          render();
        };
        query('[data-swap253]').onclick = () => {
          a.value = pair[1];
          b.value = pair[0];
          set(a);
        };
        render();
        function render() {
          const i = r.names.indexOf(a.value),
            j = r.names.indexOf(b.value);
          const cut = +min.value,
            which = condition?.value || '';
          if (focus260 === 'changes' && valid260() && safe260 && custom && params.getAll('from265').length === 1 && params.getAll('focus260').length === 1 && params.get('floor') === String(cut) && params.getAll('floor').length === 1 && params.getAll('condition').length <= 1 && (params.get('condition') || '') === which && params.get('across') === pair.join(',') && params.getAll('across').length === 1 && params.getAll('gene').length === 1 && params.getAll('id').length === 1) {
            initial273 = params.get('from265');
          }
          if (!safe260 || !valid260() || !['1', '5', '10', '25'].includes(initial273) || initial273 === min.value) initial273 = '';
          sync273();
          const details = r.rows.filter(q => !which || q.condition === which).map(q => {
            const n = q.counts[i],
              m = q.counts[j],
              eligible = !!q.means && Math.min(n, m) >= cut;
            return {
              q,
              n,
              m,
              eligible,
              d: eligible ? q.means[i] - q.means[j] : null
            };
          });
          const good = details.filter(o => o.eligible).sort((x, y) => y.d - x.d);
          const other = details.filter(o => !o.eligible);
          const ordered = good.concat(other);
          const length = good.length,
            h = Math.floor(length / 2);
          const median = length ? (good[h].d + good[Math.floor((length - 1) / 2)].d) / 2 : null;
          const more = good.filter(o => o.d > 0).length,
            less = good.filter(o => o.d < 0).length;
          const sign = x => x == null ? '—' : (x > 0 ? '+' : '') + num(x);
          const pct = (x, n) => n ? fmt(100 * x / n) + '%' : '—';
          const vals257 = (q, k, n) => '<td style="text-align:right">' + fmt(n) + '</td><td style="text-align:right">' + (q.means ? num(q.means[k]) : '—') + '</td><td style="text-align:right">' + (q.positive ? pct(q.positive[k], n) : '—') + '</td>';
          const link253 = (key, selection) => '/spatial?' + new URLSearchParams({
            id: key,
            view: 'expression',
            gene: symbol,
            ...(selection ? {
              across: pair.join(','),
              floor: min.value,
              ...(which ? {
                condition: which
              } : {})
            } : {})
          });
          function limits257(details, cut) {
            const compare = [1, 5, 10, 25].map(floor => {
              const values = details.filter(o => o.q.means && Math.min(o.n, o.m) >= floor).map(o => o.q.means[i] - o.q.means[j]).sort((a, b) => a - b);
              const n = values.length,
                up = values.filter(x => x > 0).length,
                dn = values.filter(x => x < 0).length;
              const median = n ? (values[n - 1 >> 1] + values[n >> 1]) / 2 : null;
              return '<tr' + (floor === cut ? ' style="background:#e0f3fa;font-weight:bold"' : '') + '>' + '<th scope="row"><button style="min-width:30px;min-height:32px;color:#0058a5;text-decoration:underline;text-underline-offset:3px;cursor:pointer" data-floor257="' + floor + '" type="button" aria-label="At least ' + floor + ' positions per side" aria-pressed="' + (floor === cut) + '">' + floor + '</button></th>' + '<td>' + n + '</td><td>' + up + '</td><td>' + dn + '</td><td>' + (n - up - dn) + '</td><td>' + sign(median) + '</td></tr>';
            }).join('');
            return '<details style="margin-bottom:8px" data-limits257' + (keep257 ? ' open' : '') + '><summary>Compare minimum counts</summary>' + '<div style="max-width:100%;overflow:auto;margin-top:8px"><table style="font-variant-numeric:tabular-nums;font-size:14px;white-space:nowrap;width:100%"><thead><tr>' + '<th title="Positions per side">Min.</th><th>Sections</th><th>A &gt; B</th><th>B &gt; A</th><th>Ties</th><th>Median Δ</th>' + '</tr></thead><tbody>' + compare + '</tbody></table></div></details>';
          }
          const metrics = length ? '<strong>Median A − B ' + sign(median) + '</strong> · ' + esc(name(a.value)) + ' higher in ' + more + ' · ' + esc(name(b.value)) + ' higher in ' + less + ' · ' + (length - more - less) + ' tied' : 'No section meets this minimum on both sides.';
          selected260 = {
            kind: 'sections',
            id: anchor,
            gene: symbol,
            a: a.value,
            b: b.value,
            floor: min.value,
            condition: which
          };
          sync260();
          activeURL257 = link253(anchor, true) + (initial273 ? '&from265=' + initial273 + '&focus260=changes' : '');
          track257();
          const keep257 = !!target.querySelector('details[open]');
          target.innerHTML = '<div role="status"><b>' + length + ' / ' + details.length + ' sections</b> · ' + metrics + '</div>' + '<div class="st-tools" style="margin:10px 0"><button type="button" data-download253>Sections TSV</button><a href="' + esc(link253(anchor, true)) + '">Link to comparison</a>' + (safe260 ? '<button type="button" data-ask260>Ask HiMOAgent</button>' : '') + '</div>' + limits257(details, cut) + '<div class="st-scroll" style="max-height:332px" tabindex="0" aria-label="Section results"><table style="font-size:14px;white-space:nowrap;font-variant-numeric:tabular-nums;width:100%"><thead><tr>' + ['Section', 'A − B', 'A n', 'A mean', 'A +%', 'B n', 'B mean', 'B +%', ...(hasCondition257 ? ['Condition'] : [])].map((s, i) => '<th scope="col" style="' + (i === 0 ? 'position:sticky;left:0;z-index:2;background:#e9f2fa' : i === 8 ? '' : 'text-align:right') + '"' + (s.includes('+%') ? ' title="Percent detected"' : '') + '>' + s + '</th>').join('') + '</tr></thead><tbody>' + ordered.map(({
            q,
            n,
            m,
            eligible,
            d
          }) => '<tr style="background:' + (q.id === anchor ? '#dcefff;font-weight:700' : 'white') + '"><td style="position:sticky;left:0;background:inherit"><a href="' + esc(link253(q.id, false)) + '">' + esc(q.id) + '</a></td><td style="text-align:right;font-weight:700;color:' + (d > 0 ? '#a93824' : d < 0 ? '#075c97' : '#13233b') + '">' + (eligible ? sign(d) : !q.means ? 'Not measured' : 'Below min.') + '</td>' + vals257(q, i, n) + vals257(q, j, m) + (hasCondition257 ? '<td>' + esc(q.condition) + '</td>' : '') + '</tr>').join('') + '</tbody></table></div>';
          if (safe260) query('[data-ask260]').onclick = () => {
            if (valid260()) window.askSections260?.(initial273);
          };
          if (initial273) {
            const first = initial273;
            const before = Number(first);
            if (['1', '5', '10', '25'].includes(first) && before !== cut) {
              const strict = Math.max(before, cut);
              const old = details.filter(({
                q,
                n,
                m
              }) => q.means && Math.min(n, m) >= before);
              const changes = details.filter(({
                q,
                n,
                m,
                eligible
              }) => q.means && Math.min(n, m) >= before !== eligible);
              const name = before < cut ? 'Removed' : 'Added';
              const td = x => '<td style="text-align:right">' + x + '</td>';
              const line = ({
                q,
                n,
                m
              }) => '<tr><td><a href="' + esc(link253(q.id, false)) + '">' + esc(q.id) + '</a></td>' + td(n) + td(m) + td(n < strict ? m < strict ? 'Both' : 'A' : 'B') + td(sign(q.means[i] - q.means[j])) + '</tr>';
              const title = esc(pair[0]) + ' (A) / ' + esc(pair[1]) + ' (B)';
              const text = '<div data-changes265 style="margin:10px 0 16px"><b>' + name + ' at ≥' + cut + ' per side · ' + changes.length + '</b><p style="margin:4px 0">' + title + ' · Eligible sections ' + old.length + '/' + details.length + ' → ' + length + '/' + details.length + ' · Min. ' + before + ' → ' + cut + '</p>' + (changes.length ? '<div aria-label="Changed sections" style="max-height:250px;overflow:auto" tabindex="0"><table style="width:100%;font-size:14px;white-space:nowrap;font-variant-numeric:tabular-nums"><thead><tr>' + ['Section', 'A n', 'B n', 'Below ' + strict, 'A − B'].map((s, x) => '<th scope="col" style="text-align:' + (x ? 'right' : 'left') + '">' + s + '</th>').join('') + '</tr></thead><tbody>' + changes.map(line).join('') + '</tbody></table></div>' : '') + '</div>';
              query('[data-limits257]').insertAdjacentHTML('beforebegin', text);
              // Both percentages refer to the sign of the first median. All
              // eligible sections, including zero differences, stay in the base.
              const pane = query('[data-changes265]');
              pane.dataset.previous269 = first;
              const diff = q => q.means[i] - q.means[j];
              const sorted = old.map(x => diff(x.q)).sort((x, y) => x - y);
              const n0 = old.length,
                n1 = good.length;
              const median0 = n0 ? (sorted[n0 - 1 >> 1] + sorted[n0 >> 1]) / 2 : null;
              const ref = median0 == null || median0 === 0 ? '' : median0 > 0 ? 'A' : 'B';
              const signName = d => d > 0 ? 'A' : d < 0 ? 'B' : 'tie';
              const count = (items, key) => items.reduce((total, x) => total + Number(signName(diff(x.q)) === key), 0);
              const p0 = count(old, 'A'),
                q0 = count(old, 'B'),
                p1 = more,
                q1 = less;
              const aligned0 = ref ? ref === 'A' ? p0 : q0 : null;
              const aligned1 = ref && n1 ? ref === 'A' ? p1 : q1 : null;
              const delta = ref && n1 ? aligned1 * n0 - aligned0 * n1 : null;
              const pct269 = (x, n, signed = false) => {
                const k = x && Math.abs(x) * 2000 < n ? 1000 : 10;
                const scaled = Math.floor((Math.abs(x) * 200 * k + n) / (2 * n));
                return (x < 0 ? '−' : signed && x > 0 ? '+' : '') + String(scaled / k);
              };
              const row = document.createElement('p');
              row.dataset.shares269 = '';
              row.style.margin = '4px 0 8px';
              if (!n0 || !n1) row.textContent = 'A share change requires eligible sections at both cutoffs.';else if (!ref) row.textContent = 'The initial median is zero. No reference direction. A higher / B higher / tied · ' + p0 + '/' + q0 + '/' + (n0 - p0 - q0) + ' → ' + p1 + '/' + q1 + '/' + (n1 - p1 - q1) + '.';else {
                const matched = count(changes, ref);
                const opposite = count(changes, ref === 'A' ? 'B' : 'A');
                const share = (x, n) => x + '/' + n + ' (' + pct269(x, n) + '%)';
                const status = median === 0 ? ' The second median is zero.' : signName(median) !== ref ? ' The second median reverses sign.' : '';
                row.textContent = 'Fixed to the initial median (' + (ref === 'A' ? pair[0] : pair[1]) + ' higher) · ' + share(aligned0, n0) + ' → ' + share(aligned1, n1) + ' (' + pct269(delta, n0 * n1, true) + ' pp).' + status + (changes.length ? ' ' + name + ' ' + matched + ' aligned, ' + opposite + ' opposite, ' + (changes.length - matched - opposite) + ' tied. Retained differences are unchanged.' : ' Both cutoffs select the same sections.');
              }
              pane.querySelector('p').after(row);
              const pairURL = link253(anchor, true) + '&from265=' + first + '&focus260=changes';
              const copy = query('[data-download253]').parentElement.querySelector('a');
              if (copy) {
                copy.href = pairURL;
                copy.textContent = 'Link to changes';
              }
              if (changes.length) {
                const button = document.createElement('button');
                button.type = 'button';
                button.dataset.download269 = '';
                button.textContent = 'Changes TSV';
                button.style.cssText = 'color:#0058a5;min-height:36px;font-weight:600;cursor:pointer;text-decoration:underline;text-underline-offset:2px;margin-left:10px';
                pane.querySelector('b').after(button);
                button.onclick = () => {
                  if (!pane.isConnected || !valid260()) return;
                  const meta = {
                    project: r.project,
                    tissue: r.tissue,
                    platform: r.platform,
                    unit: r.unit,
                    panel_anchor: anchor,
                    panel_genes: r.panel_size,
                    gene: symbol,
                    selected_condition: which || 'All conditions',
                    reference_A: pair[0],
                    reference_B: pair[1],
                    grouping: 'top atlas reference',
                    measure: 'log1p per 10000',
                    minimum_before: before,
                    minimum_after: cut,
                    stricter_minimum: strict,
                    selected_sections: details.length,
                    measured_sections: details.filter(x => x.q.means).length,
                    other_panels: r.excluded,
                    other_panels_unmeasured: r.unmeasured,
                    eligible_before: n0,
                    eligible_after: n1,
                    shared_sections: Math.min(n0, n1),
                    A_higher_before: p0,
                    B_higher_before: q0,
                    tied_before: n0 - p0 - q0,
                    A_higher_after: p1,
                    B_higher_after: q1,
                    tied_after: n1 - p1 - q1,
                    median_before: median0,
                    median_after: median,
                    initial_higher_side: ref,
                    aligned_before: aligned0,
                    aligned_after: aligned1,
                    percent_before: ref ? 100 * aligned0 / n0 : null,
                    percent_after: ref && n1 ? 100 * aligned1 / n1 : null,
                    change_pp: delta === null ? null : 100 * delta / (n0 * n1),
                    comparison_link: new URL(pairURL, location.origin).href
                  };
                  const records = changes.map(({
                    q,
                    n,
                    m,
                    eligible
                  }) => ({
                    section: q.id,
                    section_condition: q.condition,
                    change: eligible ? 'added' : 'removed',
                    n_A: n,
                    n_B: m,
                    below_stricter_minimum: n < strict ? m < strict ? 'both' : 'A' : 'B',
                    shortfall_A: Math.max(0, strict - n),
                    shortfall_B: Math.max(0, strict - m),
                    mean_A: q.means[i],
                    mean_B: q.means[j],
                    A_minus_B: diff(q),
                    higher_side: signName(diff(q)),
                    relative_to_initial: !ref ? '' : !diff(q) ? 'tie' : signName(diff(q)) === ref ? 'aligned' : 'opposite',
                    section_link: new URL(link253(q.id, false), location.origin).href,
                    ...meta
                  }));
                  const safe = x => typeof x === 'string' ? x.replace(/[\t\r\n]/g, ' ').replace(/^([=+@-])/, "'$1") : x ?? '';
                  const text = [Object.keys(records[0]), ...records.map(item => Object.values(item).map(safe))].map(cols => cols.join('\t')).join('\n') + '\n';
                  const el = document.createElement('a');
                  el.href = URL.createObjectURL(new Blob([text], {
                    type: 'text/tab-separated-values;charset=utf-8'
                  }));
                  el.download = 'HiMOHub_' + anchor + '_' + symbol + '_changes_' + before + '_to_' + cut + '.tsv';
                  el.click();
                  setTimeout(() => URL.revokeObjectURL(el.href), 60000);
                };
              }
            }
          }
          if (safe260 && valid260() && typeof HTMLDialogElement !== 'undefined' && HTMLDialogElement.prototype.showModal) {
            const smaller = query('[data-changes265] tbody');
            const list = smaller ? details.filter(({
              q,
              n,
              m,
              eligible
            }) => q.means && Math.min(n, m) >= +initial273 !== eligible) : [];
            bind276({
              calibration279,
              target,
              box,
              valid: valid260,
              records: ordered,
              changes: list,
              first: initial273,
              floor: min.value,
              symbol,
              indexA: i,
              indexB: j,
              A: pair[0],
              B: pair[1],
              unit: r.unit
            });
          }
          if (focus260 && valid260()) {
            const focus = focus260;
            focus260 = '';
            if (focus === 'limits') query('[data-limits257]').open = true;
            const row = ordered.findIndex(x => x.q.id === focus);
            const selected = row >= 0 ? target.querySelectorAll('.st-scroll tbody tr')[row] : null;
            if (selected) {
              selected.style.outline = '2px solid #126394';
              selected.style.outlineOffset = '-2px';
            }
            const node = query("[data-changes265]") || selected || target;
            requestAnimationFrame(() => {
              if (valid260() && node.isConnected) node.scrollIntoView({
                block: 'center',
                behavior: 'instant'
              });
            });
          }
          for (const button of target.querySelectorAll('[data-floor257]')) {
            button.onclick = () => {
              const val = button.dataset.floor257;
              initial273 = '';
              min.value = val;
              render();
              query('[data-floor257="' + val + '"]').focus({
                preventScroll: true
              });
            };
          }
          query('[data-download253]').onclick = () => {
            const out = ordered.map(({
              q,
              n,
              m,
              d,
              eligible
            }) => ({
              project: r.project,
              tissue: r.tissue,
              platform: r.platform,
              panel_genes: r.panel_size,
              unit: r.unit,
              section: q.id,
              condition: q.condition,
              gene: symbol,
              section_positions: q.n,
              unassigned: q.unassigned,
              grouping: 'top atlas reference',
              measure: 'log1p per 10000',
              A: a.value,
              B: b.value,
              minimum: cut,
              n_A: n,
              n_B: m,
              mean_A: q.means?.[i],
              mean_B: q.means?.[j],
              positive_A: q.positive?.[i],
              positive_B: q.positive?.[j],
              status: eligible ? 'included' : !q.means ? 'unmeasured' : 'below minimum',
              A_minus_B: d,
              median_delta: median,
              eligible_sections: length,
              sections_in_filter: ordered.length,
              other_panels: r.excluded,
              other_panels_unmeasured: r.unmeasured,
              section_link: new URL(link253(q.id, false), location.origin).href,
              comparison_link: new URL(link253(anchor, true), location.origin).href
            }));
            const safe = x => typeof x === 'string' ? x.replace(/[\t\n\r]/g, ' ').replace(/^([=+@-])/, "'$1") : x ?? '';
            const text = [Object.keys(out[0]), ...out.map(o => Object.values(o).map(safe))].map(row => row.join('\t')).join('\n') + '\n';
            const el = document.createElement('a');
            el.href = URL.createObjectURL(new Blob([text], {
              type: 'text/tab-separated-values;charset=utf-8'
            }));
            el.download = 'HiMOHub_' + anchor + '_' + symbol + '_sections.tsv';
            el.click();
            setTimeout(() => URL.revokeObjectURL(el.href), 60000);
          };
        }
      }
    }
    function summary234(host, params, record) {
      const section = document.createElement('details');
      section.id = 'st-area234';
      section.style.marginTop = '14px';
      const title = document.createElement('summary');
      title.textContent = 'Region vs rest of section';
      title.style.cursor = 'pointer';
      title.style.color = '#124c80';
      title.style.fontWeight = 'bold';
      const body = document.createElement('div');
      body.style.cssText = 'overflow:auto;max-height:360px;padding-top:6px';
      section.append(title, body);
      host.append(section);
      const initial241 = within241;
      within241 = '';
      if (record.gene && ['atlas', 'domains', 'native'].includes(initial241)) section.open = true;
      let busy = false;
      section.ontoggle = async () => {
        if (!section.open || busy) return;
        busy = true;
        body.textContent = 'Loading positions…';
        try {
          const q = {
            ...params,
            view: 'region234'
          };
          if (record.gene) q.gene = record.gene;
          const r = await api(q);
          if (!section.isConnected) return;
          if (r.title !== record.title || r.id !== record.id || r.inside !== record.region || r.positions !== record.n || r.outside !== r.positions - r.inside || r.box.join(',') !== record.area227.join(',')) throw Error('Reopen the region to compare positions.');
          const numeric = r.metric === 'continuous';
          const box = ['x_min', 'y_min', 'x_max', 'y_max'];
          const url = new URL(location.href);
          const prefix = {
            section: r.id,
            layer: r.layer,
            feature: r.title,
            ...Object.fromEntries(box.map((name, i) => [name, r.box[i]])),
            unit: r.unit,
            region_n: r.inside,
            rest_n: r.outside,
            section_n: r.positions
          };
          const symbol = n => n > 0 ? '+' + num(n) : num(n);
          const rows = [],
            tr = [];
          function add(cols) {
            tr.push('<tr>' + cols.map((v, j) => j ? '<td style="text-align:right;white-space:nowrap">' + esc(v) + '</td>' : '<th scope="row">' + esc(v) + '</th>').join('') + '</tr>');
          }
          if (numeric) {
            const items = {
              mean: 'Mean',
              median: 'Median',
              q1: 'Lower quartile',
              q3: 'Upper quartile'
            };
            if (r.layer === 'gene') Object.assign(items, {
              nonzero: 'Detected',
              nonzero_pct: 'Detected (%)'
            });
            for (const [name, caption] of Object.entries(items)) {
              const a = r.region[name],
                b = r.rest[name],
                count = name === 'nonzero';
              add([caption, count ? fmt(a) : num(a), count ? fmt(b) : num(b), count ? '—' : symbol(a - b)]);
              rows.push({
                ...prefix,
                metric: name,
                measure_unit: count ? r.unit : name === 'nonzero_pct' ? 'percent' : r.layer === 'gene' ? 'log1p per 10000' : r.title,
                region_value: a,
                rest_value: b,
                region_minus_rest: count ? null : a - b,
                delta_unit: count ? '' : name === 'nonzero_pct' ? 'percentage points' : 'as measured'
              });
            }
          } else {
            for (const row of r.rows) {
              const {
                label,
                inside_count: i,
                outside_count: j,
                inside_pct: a,
                outside_pct: b,
                delta_pp: d
              } = row;
              add([label, num(a) + '%', num(b) + '%', symbol(d)]);
              rows.push({
                ...prefix,
                ...row
              });
            }
          }
          const note = numeric ? r.layer === 'gene' ? 'Mean and quartiles use log1p per 10,000 across all positions, including zeros. Δ in detection is in percentage points.' : '' : 'Differences in percentage points include all positions.';
          const first = numeric ? 'Measure' : 'Label';
          body.innerHTML = '<div class="st-tools"><strong>' + esc(r.title) + '</strong><button>Summary TSV</button></div>' + '<table style="width:100%;font:14px Arial;font-variant-numeric:tabular-nums"><thead><tr><th>' + first + '</th><th style="text-align:right">Region (' + fmt(r.inside) + ')</th><th style="text-align:right">Rest (' + fmt(r.outside) + ')</th><th style="text-align:right" title="Region minus rest">Δ' + (numeric ? '' : ' (pp)') + '</th></tr></thead><tbody>' + tr.join('') + '</tbody></table>' + (note ? '<p>' + esc(note) + '</p>' : '');
          if (r.layer === 'gene') strata241(section, r, url, initial241);
          body.querySelector('button').onclick = () => {
            const path = url.pathname + url.search;
            const lines = rows.map(row => ({
              ...row,
              path
            }));
            const fields = Object.keys(lines[0]);
            const clean = v => {
              if (v == null) return '';
              if (typeof v === 'number') return String(v);
              let t = String(v).replace(/[\t\n\r]/g, ' ');
              return /^\s*[=+@-]/.test(t) ? "'" + t : t;
            };
            const tsv = [fields.join('\t'), ...lines.map(row => fields.map(k => clean(row[k])).join('\t'))].join('\n') + '\n';
            const a = document.createElement('a');
            a.href = URL.createObjectURL(new Blob([tsv], {
              type: 'text/tab-separated-values;charset=utf-8'
            }));
            a.download = 'HiMOHub_' + r.id + '_' + r.layer + '_region_summary.tsv';
            a.click();
            setTimeout(() => URL.revokeObjectURL(a.href), 30000);
          };
        } catch (e) {
          busy = false;
          body.textContent = e.message;
        }
      };
    }
    function paint276(r, m, opt, im, ctx, w, h, $, pal, avoid, draw) {
      let coords = [],
        space227 = null;
      const overlay = im && im.naturalWidth && $('image')?.checked;
      const arr = overlay ? r.pixels : r.xy,
        xs = arr.map(t => t[0]),
        ys = arr.map(t => t[1]);
      if (!arr.length) return;
      let x0 = overlay ? 0 : Math.min(...xs),
        y0 = overlay ? 0 : Math.min(...ys),
        x1 = overlay ? im.naturalWidth : Math.max(...xs),
        y1 = overlay ? im.naturalHeight : Math.max(...ys);
      let sc = Math.min((w - 55) / Math.max(.01, x1 - x0), (h - 55) / Math.max(.01, y1 - y0)),
        left = (w - (x1 - x0) * sc) / 2,
        top = (h - (y1 - y0) * sc) / 2;
      space227 = overlay ? null : ([x, y]) => [x0 + (x - left) / sc, y0 + (y - top) / sc];
      ctx.fillStyle = 'white';
      ctx.fillRect(0, 0, w, h);
      if (overlay) ctx.drawImage(im, left, top, im.naturalWidth * sc, im.naturalHeight * sc);
      coords = arr.map(([x, y]) => [left + (x - x0) * sc, top + (y - y0) * sc]);
      let size = Math.min(24, Math.max(2.5, 325 / Math.sqrt(arr.length))) * Number($('size').value) / 10;
      if (m.grid === 'hex' && !overlay) size = Math.min(size, sc * .455 * Number($('size').value) / 10);
      const col = Array.from({
          length: 251
        }, (_, i) => ramp(i / 250, palettes[pal])),
        indices = r.values.map((_, i) => i);
      if (!r.labels.length) indices.sort((i, j) => r.values[i] - r.values[j]);
      for (let i of indices) {
        let v = r.values[i];
        if (v < 0 || avoid.has(v)) continue;
        ctx.fillStyle = r.labels.length ? cr(v, r.labels[v]) : col[Math.min(250, Math.round(250 * v / r.scale))];
        ctx.globalAlpha = overlay ? v === 0 && !r.labels.length ? .25 : .78 : 1;
        ctx.beginPath();
        ctx.arc(coords[i][0], coords[i][1], size, 0, Math.PI * 2);
        ctx.fill();
      }
      ctx.globalAlpha = 1;
      let key = $('key');
      if (r.labels.length) {
        key.innerHTML = r.labels.map((name, i) => '<button data-i="' + i + '" aria-pressed="' + !avoid.has(i) + '"><i style="background:' + cr(i, name) + '"></i>' + esc(name) + ' (' + fmt(r.counts[i]) + ')</button>').join('');
        key.onclick = e => {
          const b = e.target.closest('[data-i]');
          if (b) {
            let j = +b.dataset.i;
            avoid.has(j) ? avoid.delete(j) : avoid.add(j);
            draw();
          }
        };
      } else key.innerHTML = '<span>0</span><span class="st-grad" style="background:linear-gradient(to right,' + palettes[pal].join(',') + ')"></span><span>' + esc(num(r.scale)) + (opt.box ? ' (section 98th percentile)' : ' (98th percentile of positive values)') + (opt.layer === 'gene' ? ' · log1p per 10,000' : '') + '</span>';
      return {
        coords,
        space227
      };
    }

    // The two tables keep their normal full-section hrefs and remain mounted while
    // inspecting a map. Only public section keys go into tab-local history.
    let open276 = null,
      leave276 = null;
    const page276 = String(performance.timeOrigin);
    function clear276() {
      open276 = null;
      leave276?.(false);
    }
    const back276 = e => {
      if (!root.isConnected) {
        window.removeEventListener('popstate', back276);
        return;
      }
      leave276?.(true);
      const saved = e.state?.section276;
      if (saved?.page === page276 && !open276?.(saved, true)) {
        // Forward after an unrelated screen edit must not bind an older row to
        // the new gene. Restore the public comparison at its canonical address.
        location.reload();
      }
    };
    window.addEventListener('popstate', back276);
    function export290({
      c,
      data,
      panel,
      q,
      self,
      fixed,
      reference,
      status,
      first,
      floor,
      A,
      B,
      indexA,
      indexB,
      table,
      missed,
      tissue,
      href
    }) {
      // Assemble the public review URL from validated selection fields. No
      // location hash, client session fields or arbitrary URL parameters.
      const query = new URL(href).searchParams;
      const base = {
        id: panel.id,
        view: 'expression',
        gene: data.gene,
        across: A + ',' + B,
        floor: String(floor)
      };
      const filter = query.get('condition') || '';
      if (filter) {
        if (filter !== q.condition) throw Error();
        base.condition = filter;
      }
      if (first) Object.assign(base, {
        from265: String(first),
        focus260: 'changes'
      });
      if (query.has('tissue')) base.tissue = panel.tissue;
      base.table283 = table;
      base.row283 = q.id;
      if (fixed) base.ref283 = fixed.id;
      if (Object.entries(base).some(([k, v]) => query.getAll(k).length !== 1 || query.get(k) !== v) || !fixed && query.has('ref283') || !reference && fixed || q.id !== data.id || data.gene !== panel.gene || data.n !== q.n || data.values.length !== Math.min(q.n, 35000)) throw Error();
      const link = new URL('/spatial?' + new URLSearchParams(base), location.origin).href;
      const stats = (row, s) => {
        if (!row || s.id !== row.id || !panel.rows.includes(row) || !Number.isSafeInteger(s.positive) || s.positive < 0 || s.positive > row.n || !Number.isFinite(s.peak) || (s.positive ? !(s.cut > 0 && s.peak >= s.cut) : s.peak !== 0)) throw Error();
        return {
          id: row.id,
          condition: row.condition,
          positions: row.n,
          positive: s.positive,
          positive_p98: s.positive ? s.cut : null,
          peak: s.peak
        };
      };
      const current = stats(q, self),
        locked = fixed ? stats(reference, fixed) : null;
      const source = locked || current,
        cut = source.positive_p98;
      const separate = !!locked && locked.id !== q.id;
      const scaleScope = locked ? filter && reference.condition !== filter ? 'outside filter' : Math.min(reference.counts[indexA], reference.counts[indexB]) < +floor ? 'below minimum' : 'included' : null;
      const shown = data.values.length,
        sampled = shown < q.n;
      const groups = [indexA, indexB].map(i => ({
        top_reference: panel.names[i],
        n: q.counts[i],
        positive: q.positive[i],
        mean: q.means[i]
      }));
      const record = {
        format: 'HiMOHub spatial review 1',
        project: panel.project,
        tissue: panel.tissue,
        platform: panel.platform,
        panel_genes: panel.panel_size,
        position_unit: panel.unit,
        gene: data.gene,
        measure: 'log1p per 10,000',
        current,
        reference: locked,
        scale: {
          mode: locked ? 'locked' : cut ? 'section' : 'none',
          source: cut ? source.id : null,
          upper_limit: cut,
          reference_status: scaleScope,
          statistic: 'P98 of positive values over all retained positions in the scale source',
          shared_reference_unavailable: !!missed
        },
        rendering: {
          positions_shown: shown,
          sampled,
          method: sampled ? 'random without replacement' : 'all retained positions',
          seed: sampled ? 17 : null,
          tissue_image: tissue
        },
        comparison: {
          anchor: panel.id,
          table,
          condition_filter: filter || null,
          groups,
          minimum_per_side: +floor,
          previous_minimum_per_side: first ? +first : null,
          status
        },
        review_url: link
      };
      // The viewer has already projected the positions and the optional tissue
      // raster. Capture that canvas once, preserving its exact pixels and scale.
      const bitmap = c.toDataURL('image/png');
      if (!bitmap.startsWith('data:image/png;base64,')) throw Error();
      const title = data.gene + ' · ' + q.id;
      const width = 1580,
        height = separate ? 1750 : 1682,
        ctx = c.getContext('2d');
      const parts = ['<svg xmlns="http://www.w3.org/2000/svg" xmlns:xlink="http://www.w3.org/1999/xlink" width="' + width + '" height="' + height + '" viewBox="0 0 ' + width + ' ' + height + '" font-family="Arial, sans-serif" fill="#000">', '<title>' + esc(title) + '</title><metadata id="himohub-review">' + esc(JSON.stringify(record)) + '</metadata>', '<rect width="100%" height="100%" fill="#fff"/>'];
      const line = y => parts.push('<path d="M 40 ' + y + ' H 1540" stroke="#bdd2df" stroke-width="2"/>');
      function text(x, y, value, size = 30, bold = false, max = 1490, style = '') {
        const weight = bold ? '700' : '400';
        ctx.save();
        ctx.font = weight + ' ' + size + 'px Arial, sans-serif';
        const fit = Math.min(size, Math.floor(size * max / Math.max(1, ctx.measureText(value).width) * .95));
        ctx.restore();
        parts.push('<text x="' + x + '" y="' + y + '" font-size="' + fit + '" font-weight="' + weight + '" ' + style + '>' + esc(value) + '</text>');
      }
      text(40, 65, title, 48, true, 1130);
      parts.push('<a xlink:href="' + esc(link) + '" target="_blank" rel="noopener noreferrer">');
      text(1540, 61, 'Reopen in HiMOHub ↗', 31, true, 355, 'fill="#075c97" text-anchor="end" text-decoration="underline"');
      parts.push('</a>');
      text(40, 115, [panel.project, panel.tissue, panel.platform, fmt(panel.panel_size) + ' genes in panel'].filter(Boolean).join('  ·  '), 32);
      line(142);
      parts.push('<image width="1500" height="1120" x="40" y="145" xlink:href="' + bitmap + '"/>');
      line(1268);
      if (cut) {
        const cols = palettes[0];
        parts.push('<defs><linearGradient id="ocean">' + cols.map((v, i) => '<stop offset="' + i / (cols.length - 1) + '" stop-color="' + v + '"/>').join('') + '</linearGradient></defs>', '<rect x="88" y="1300" width="425" height="28" fill="url(#ocean)" stroke="#7396b5" stroke-width="1"/>');
        text(40, 1326, '0', 32);
        text(542, 1326, '≥ ' + num(cut) + '  log1p per 10,000', 32, true, 518);
        text(1540, 1326, locked ? 'Locked to ' + source.id : 'Section scale', 31, true, 450, 'text-anchor="end"');
      } else text(40, 1326, 'No positive ' + panel.unit + ' in this section. No color limit. Expression unit · log1p per 10,000', 32, true);
      const header = ['Section', 'Condition', 'Positive / total ' + panel.unit, 'Positive P98', 'Peak'];
      const xs = [40, 402, 1130, 1375, 1540],
        space = [346, 404, 300, 222, 145];
      function row(y, values, strong) {
        values.forEach((value, i) => text(xs[i], y, value, 30, strong || i === 0, space[i], i > 1 ? 'text-anchor="end"' : ''));
      }
      const body = (y, label, x) => row(y, [label + ' · ' + x.id, x.condition || '—', fmt(x.positive) + ' / ' + fmt(x.positions), num(x.positive_p98), num(x.peak)]);
      row(1394, header, true);
      line(1413);
      body(1460, 'Map', current);
      if (separate) body(1528, 'Scale', locked);
      const y = separate ? 1553 : 1485;
      line(y);
      const mode = {
        none: '',
        on: 'Tissue image on',
        off: 'Tissue image off',
        unavailable: 'Tissue image unavailable'
      }[tissue];
      const visible = (sampled ? 'Random sample of ' : 'All ') + fmt(shown) + (sampled ? ' / ' + fmt(q.n) : '') + ' ' + panel.unit + ' shown';
      text(40, y + 48, [visible, 'Statistics use full sections', mode].filter(Boolean).join('  ·  '), 29);
      const pair = groups.map(x => (labelName[x.top_reference] || x.top_reference) + ' (' + fmt(x.n) + ')').join(' vs ');
      text(40, y + 94, 'Top reference  ·  ' + pair + '  ·  Min. ' + (first ? first + ' → ' : '') + floor + ' per side  ·  ' + status, 29);
      const sourceNote = missed ? 'Shared scale unavailable. ' : locked && !current.positive ? 'No positive ' + panel.unit + ' on this map. ' : separate && scaleScope !== 'included' ? 'Scale source ' + scaleScope + '. ' : '';
      text(40, y + 140, sourceNote + (cut ? 'Top color starts at the 98th percentile of positive values in ' + source.id + '.' : 'Positive P98 is undefined. Peak expression is zero.'), 29);
      parts.push('</svg>');
      const a = document.createElement('a');
      a.download = ['HiMOHub', data.gene, q.id, locked ? 'ref_' + locked.id : 'review'].join('_') + '.svg';
      a.href = URL.createObjectURL(new Blob([parts.join('\n')], {
        type: 'image/svg+xml;charset=utf-8'
      }));
      a.click();
      setTimeout(() => URL.revokeObjectURL(a.href), 60000);
    }
    function bind276({
      calibration279,
      target,
      box,
      valid,
      records,
      changes,
      first,
      floor,
      symbol,
      indexA,
      indexB,
      A,
      B,
      unit
    }) {
      const screen = target.firstElementChild;
      const active = () => valid() && screen.isConnected;
      const address = location.href;
      const rows = (selector, list) => {
        const links = Array.from(target.querySelectorAll(selector + ' tbody tr td:first-child a'));
        if (links.length !== list.length) return [];
        return list.map((entry, i) => ({
          entry,
          link: links[i]
        })).filter(({
          entry,
          link
        }) => entry.q.means && entry.q.id === link.textContent);
      };
      const sets = {
        all: rows('.st-scroll', records),
        changed: rows('[data-changes265]', changes)
      };
      let marked = null;
      function highlight(item) {
        if (marked) {
          marked.tr.style.outline = marked.outline;
          marked.tr.style.outlineOffset = marked.offset;
          marked.tr.removeAttribute('data-reviewed276');
        }
        const tr = item.link.closest('tr');
        marked = {
          tr,
          outline: tr.style.outline,
          offset: tr.style.outlineOffset
        };
        tr.style.outline = '2px solid #1071ae';
        tr.style.outlineOffset = '-2px';
        tr.dataset.reviewed276 = '';
      }
      // Restrict requests to members of the exact S253 cohort and displayed table.
      const reference283 = k => calibration279.panel.rows.find(q => q.id === k && q.means);
      const href283 = (list, id, ref) => {
        const u = new URL(address);
        u.searchParams.set('table283', list);
        u.searchParams.set('row283', id);
        if (ref) u.searchParams.set('ref283', ref);
        return u.href;
      };
      function restore283() {
        if (!request283) return;
        const s = request283;
        request283 = null;
        const table = s.get('table283'),
          id = s.get('row283'),
          ref = s.get('ref283');
        if (!['all', 'changed'].includes(table) || s.getAll('row283').length !== 1 || s.getAll('table283').length !== 1) {
          return note283('Choose a section from the table. The review link was incomplete.');
        }
        const invalidRef = s.has('ref283') && (s.getAll('ref283').length !== 1 || !reference283(ref));
        for (const k of fields283) s.delete(k);
        s.sort();
        const truth = new URL(address).searchParams;
        truth.sort();
        if (s.toString() !== truth.toString()) {
          return note283('The shared filters could not be restored. No section was opened.');
        }
        if (!inspect({
          list: table,
          id,
          url: address,
          ref: invalidRef ? '' : ref || '',
          invalidRef,
          replace: resume283
        })) {
          note283('The requested section is unavailable in this table.');
        }
      }
      function inspect(saved, popping = false) {
        const list = sets[saved.list];
        if (!Array.isArray(list) || !active() || saved.url !== address || location.href !== (popping ? href283(saved.list, saved.id, saved.ref) : address) || leave276) return false;
        let position = list.findIndex(item => item.entry.q.id === saved.id);
        if (position < 0) return false;
        const dialog = document.createElement('dialog');
        dialog.dataset.review276 = '';
        dialog.setAttribute('aria-labelledby', 'section-heading276');
        dialog.style.cssText = 'width:min(650px,96vw);max-width:calc(100vw - 18px);box-sizing:border-box;max-height:94dvh;margin:auto;padding:clamp(10px,2vw,18px);border:1px solid #9dbad5;border-radius:7px;background:white;color:#142744;box-shadow:0 12px 56px #0b23483d;overscroll-behavior:contain';
        dialog.innerHTML = '<div class="st-tools" style="gap:5px;margin:0 0 6px"><button type="button" data-back276 autofocus>← Back to row</button>' + '<span style="margin-left:auto;white-space:nowrap;font-variant-numeric:tabular-nums" data-count276></span>' + '<button type="button" aria-label="Previous section" data-prev276>‹</button><button type="button" aria-label="Next section" data-next276>›</button></div>' + '<h3 style="font-size:17px;margin:0;overflow-wrap:anywhere" id="section-heading276" aria-live="polite"></h3>' + '<div data-status283 role="status" style="font-size:14px;color:#6c4211"></div><div data-details276></div><div data-map276 style="margin-top:5px"></div>' + '<div class="st-tools" style="margin:6px 0 0;justify-content:space-between"><a data-full276 target="_blank" rel="noopener">Full section ↗</a><button type="button" data-share283 disabled title="Copy the section and scale link" style="padding:6px">Copy link</button><button type="button" data-export290 disabled title="Save this map, scale and review link as SVG" style="padding:6px">Save SVG</button><label hidden data-tissue276><input type="checkbox" checked> Tissue image</label><input type="text" aria-label="Section review link" readonly hidden data-manual283 style="width:100%;min-width:0"></div>';
        box.append(dialog);
        const el = s => dialog.querySelector(s),
          back = el('[data-back276]'),
          previous = el('[data-prev276]'),
          next = el('[data-next276]');
        for (const btn of [previous, next]) btn.style.cssText = 'font-size:21px;min-width:36px;min-height:36px;padding:0 6px';
        const mapArea = el('[data-map276]'),
          tissue = el('[data-tissue276]'),
          overlay = tissue.firstElementChild;
        const priorOverflow = document.documentElement.style.overflow;
        let ticket,
          pending = false;
        // A dialog belongs to one matched panel, gene and pair of references.
        // Keep only the two most recent successful whole-section JSON payloads.
        // No derived scale, raster, canvas or user-provided input is retained.
        const maps301 = new Map();
        let ref283 = saved.ref ?? calibration279.anchor?.id ?? '';
        let missed283 = !!saved.invalidRef;
        const save290 = el('[data-export290]');
        Object.assign(dialog.firstElementChild.style, {
          position: 'sticky',
          top: '0',
          background: 'white',
          zIndex: '3',
          boxShadow: '0 -18px 0 white, 0 3px 0 white'
        });
        const explain298 = document.createElement('button'),
          answers298 = document.createElement('section');
        explain298.type = 'button';
        explain298.disabled = true;
        explain298.dataset.explain298 = '';
        explain298.style.padding = '6px';
        explain298.setAttribute('aria-expanded', 'false');
        explain298.setAttribute('aria-controls', 'answers298');
        save290.after(explain298);
        answers298.hidden = true;
        answers298.id = 'answers298';
        answers298.style.cssText = 'margin-top:8px;border-top:1px solid #b6cce0;padding:8px 0 2px;font:15px/1.4 Arial,sans-serif;overflow-wrap:anywhere';
        answers298.innerHTML = '<div style="display:flex;flex-wrap:wrap;gap:6px;align-items:center"><strong style="margin-right:auto">HiMOAgent</strong></div>' + '<p data-text298 role="status" style="margin:7px 0"></p><div style="display:flex;flex-wrap:wrap;gap:6px" data-choices298></div>';
        dialog.append(answers298);
        const text298 = el('[data-text298]'),
          choices298 = el('[data-choices298]');
        let job298 = null;
        function label298() {
          explain298.textContent = answers298.hidden ? 'Explain section' : 'Hide answer';
          explain298.setAttribute('aria-expanded', String(!answers298.hidden));
        }
        label298();
        function clear298() {
          job298?.abort();
          answers298.hidden = true;
          choices298.replaceChildren();
          text298.textContent = '';
          label298();
        }
        async function ask298(mode) {
          if (explain298.disabled || !dialog.open || !active() || pending) return;
          const link = fallback.value,
            s = new URL(link).searchParams;
          const [a, b] = (s.get('across') || '').split(',');
          const chart = {
            kind: 'review',
            a,
            b
          };
          for (const k of ['id', 'gene', 'floor', 'condition', 'row283', 'table283', 'from265', 'ref283']) chart[k] = s.get(k) || '';
          const questions = {
            summary: ['Summary', 'Explain this section'],
            eligibility: ['Inclusion criteria', 'Why is this section included or excluded?'],
            scale: ['Color scale', 'How is this section colored?']
          };
          job298?.abort();
          job298 = new AbortController();
          const {
              signal
            } = job298,
            valid = () => !signal.aborted && dialog.open && active() && fallback.value === link && !answers298.hidden;
          answers298.hidden = false;
          label298();
          choices298.replaceChildren();
          text298.textContent = 'Reading section…';
          const timer = setTimeout(() => {
            if (valid()) {
              job298.abort();
              retry();
            }
          }, 16000);
          function retry() {
            text298.textContent = 'Could not read this section.';
            const button = document.createElement('button');
            button.type = 'button';
            button.textContent = 'Retry';
            button.onclick = () => ask298(mode);
            choices298.replaceChildren(button);
          }
          try {
            const response = await fetch('/api/research65', {
              method: 'POST',
              signal,
              cache: 'no-store',
              referrerPolicy: 'no-referrer',
              headers: {
                'Content-Type': 'application/json',
                'Accept': 'application/json'
              },
              body: JSON.stringify({
                question: questions[mode][1],
                history: [],
                online: false,
                chart
              })
            });
            if (!response.ok) throw Error();
            const d = await response.json();
            if (!valid()) return;
            if (d.version !== 'HiMOAgent 298' || d.review298 !== mode || !d.result?.answer || Object.keys(chart).some(k => d.chart?.[k] !== chart[k])) throw Error();
            text298.textContent = d.result.answer;
            for (const k of Object.keys(questions)) {
              if (mode === k) continue;
              const b = document.createElement('button');
              b.type = 'button';
              b.dataset.follow298 = k;
              b.textContent = questions[k][0];
              b.onclick = () => ask298(k);
              choices298.append(b);
            }
          } catch (e) {
            if (valid()) retry();
          } finally {
            clearTimeout(timer);
            if (valid()) answers298.scrollIntoView({
              block: 'nearest'
            });
          }
        }
        explain298.onclick = () => answers298.hidden ? ask298('summary') : clear298();
        dialog.addEventListener('close', clear298, {
          once: true
        });
        const share = el('[data-share283]'),
          fallback = el('[data-manual283]'),
          status283 = el('[data-status283]');
        const entry = () => ({
          section276: {
            page: page276,
            url: address,
            list: saved.list,
            id: list[position].entry.q.id,
            ref: ref283
          }
        });
        function publish283(push = false) {
          const link = href283(saved.list, list[position].entry.q.id, ref283);
          history[push ? 'pushState' : 'replaceState'](entry(), '', link);
          share.textContent = 'Copy link';
          fallback.hidden = true;
          fallback.value = link;
          clear298();
          return link;
        }
        function ready283(positive) {
          if (missed283) status283.textContent = positive ? 'Shared scale unavailable. Using this section’s scale.' : 'Shared scale unavailable.';
          share.disabled = false;
          publish283();
        }
        share.onclick = async () => {
          const link = fallback.value;
          const latest = () => dialog.open && active() && !share.disabled && link === fallback.value;
          try {
            await navigator.clipboard.writeText(link);
            if (latest()) share.textContent = 'Copied';
          } catch {
            if (latest()) {
              fallback.hidden = false;
              fallback.focus();
              fallback.select();
            }
          }
        };
        if (!popping) publish283(!saved.replace);
        async function resolve283(data, signal) {
          if (!ref283) return null;
          const ref = reference283(ref283);
          const metadata = samples.find(x => x.id === ref283);
          const {
            panel,
            main
          } = calibration279;
          if (!ref || !metadata || !['project', 'tissue', 'platform', 'unit'].every(k => panel[k] === metadata[k])) throw Error();
          if (calibration279.anchor?.id === ref.id) return calibration279.anchor;
          let d = ref.id === data.id ? data : ref.id === main?.id ? main : null;
          if (!d) {
            if (!main || panel.id !== main.id || panel.gene !== symbol || main.gene !== symbol || !panel.rows.some(x => x.id === main.id) || !panel.rows.some(x => x.id === data.id)) throw Error();
            const req = await fetch(url({
              view: 'map',
              layer: 'gene',
              summary287: 'scale',
              anchor287: panel.id,
              id: ref.id,
              gene: symbol
            }), {
              signal
            });
            if (!req.ok || Number(req.headers.get('content-length')) > 2048) {
              await req.body?.cancel();
              throw Error();
            }
            d = await req.json();
            if (!d || d.summary287 !== 'scale' || d.anchor287 !== panel.id || d.measure287 !== 'log1p_per_10000' || d.panel_size !== panel.panel_size || !['project', 'tissue', 'platform', 'unit'].every(k => d[k] === panel[k]) || ['values', 'xy', 'histology', 'pixels', 'depth', 'rich'].some(k => Object.hasOwn(d, k))) throw Error();
          }
          const assigned = ref.positive?.reduce((sum, v) => sum + v, 0);
          const positive = d.detected;
          if (d.id !== ref.id || d.gene !== symbol || d.layer !== 'gene' || d.n !== ref.n || d.region !== ref.n || !Number.isSafeInteger(positive) || positive <= 0 || !Number.isSafeInteger(assigned) || positive < assigned || positive > assigned + ref.unassigned || positive > ref.n || !Number.isFinite(d.scale) || d.scale <= 0 || !Number.isFinite(d.max) || d.max < d.scale) throw Error();
          return {
            id: ref.id,
            positive,
            cut: d.scale,
            peak: d.max
          };
        }
        const close = returning => {
          ticket?.abort();
          maps301.clear();
          leave276 = null;
          dialog.close();
          dialog.remove();
          document.documentElement.style.overflow = priorOverflow;
          if (!returning || !active()) return;
          const item = list[position];
          highlight(item);
          item.link.focus({
            preventScroll: true
          });
          requestAnimationFrame(() => {
            if (!active() || leave276) return;
            item.link.scrollIntoView({
              block: 'nearest',
              inline: 'nearest',
              behavior: 'instant'
            });
          });
        };
        leave276 = close;
        function dismiss() {
          if (pending) return;
          pending = true;
          if (history.state?.section276?.page === page276) history.back();else close(true);
        }
        back.onclick = dismiss;
        dialog.oncancel = e => {
          e.preventDefault();
          dismiss();
        };
        dialog.onkeydown = e => {
          if (e.altKey || e.metaKey || e.ctrlKey || e.shiftKey) return;
          if (e.key === 'ArrowLeft' || e.key === 'ArrowRight') {
            e.preventDefault();
            move(e.key === 'ArrowLeft' ? -1 : 1);
          }
        };
        previous.onclick = () => move(-1);
        next.onclick = () => move(1);
        function move(step) {
          if (pending || !active() || !list[position + step]) return;
          position += step;
          missed283 = false;
          publish283();
          paint();
        }
        async function paint() {
          ticket?.abort();
          share.disabled = true;
          save290.disabled = true;
          save290.onclick = null;
          dialog.scrollTop = 0;
          explain298.disabled = true;
          status283.textContent = '';
          ticket = new AbortController();
          const {
            signal
          } = ticket;
          const current = () => !signal.aborted && dialog.open && active();
          const {
            entry: {
              q,
              n,
              m,
              eligible
            },
            link
          } = list[position];
          const sample = samples.find(x => x.id === q.id);
          previous.disabled = !position;
          next.disabled = position === list.length - 1;
          if (previous.disabled && previous === document.activeElement || next.disabled && next === document.activeElement) back.focus();
          el('[data-count276]').textContent = (saved.list === 'changed' ? 'Changes ' : '') + (position + 1) + ' / ' + list.length;
          el('#section-heading276').textContent = symbol + ' · ' + q.id;
          el('[data-full276]').href = link.href;
          overlay.onchange = null;
          tissue.style.display = 'none';
          const was = first && Math.min(n, m) >= Number(first);
          const changed = first && was !== eligible;
          const status = changed ? eligible ? 'Added' : 'Removed' : eligible ? 'Included' : 'Below min.';
          const cell = (label, k) => '<tr><td style="overflow-wrap:anywhere">' + esc(label) + '</td><td>' + fmt(q.counts[k]) + '</td><td>' + esc(num(q.means[k])) + '</td></tr>';
          const threshold = (first ? first + ' → ' : '') + floor;
          const required = changed ? Math.max(Number(first), Number(floor)) : Number(floor);
          const shortfall = [['A', n], ['B', m]].filter(([, size]) => size < required).map(([side, size]) => '<span style="white-space:nowrap;font-weight:600">' + side + ' falls ' + fmt(required - size) + ' short of ' + required + '</span>').join(' · ');
          const label = String(unit);
          el('[data-details276]').innerHTML = '<div style="font-size:14px;overflow-wrap:anywhere">' + esc(q.condition) + '</div>' + '<div style="font-size:14px">' + status + ' · <span style="white-space:nowrap">Min. ' + threshold + ' per side</span>' + (shortfall ? ' · ' + shortfall : '') + '</div>' + '<table style="font-size:14px;width:100%;font-variant-numeric:tabular-nums;text-align:left;margin-top:6px"><thead><tr><th>Top reference</th><th>' + esc(label.slice(0, 1).toUpperCase() + label.slice(1)) + '</th><th>Mean</th></tr></thead><tbody>' + cell('A · ' + A, indexA) + cell('B · ' + B, indexB) + '</tbody></table>';
          dialog.scrollTop = 0;
          mapArea.textContent = 'Loading section…';
          try {
            const key301 = url({
              view: 'map',
              id: q.id,
              layer: 'gene',
              gene: symbol,
              image221: 1
            });
            let bytes301 = maps301.get(key301);
            if (!bytes301) {
              const response = await fetch(key301, {
                signal
              });
              if (!response.ok) throw Error();
              bytes301 = await response.arrayBuffer();
            }
            if (!current()) return;
            const data = JSON.parse(new TextDecoder().decode(bytes301));
            // Two 1.5 MiB entries at most, using the exact UTF-8 response.
            // Reapply the normal identity, coverage and scale checks on each hit.
            const remember301 = () => {
              const raw = bytes301;
              bytes301 = null;
              if (!raw || !current() || pending || raw.byteLength > 1572864 || data.values.length !== Math.min(q.n, 35000) || data.xy.length !== data.values.length || data.histology && (data.histology !== true || !data.image221 || data.pixels?.length !== data.values.length)) return;
              maps301.delete(key301);
              if (maps301.size >= 2) maps301.delete(maps301.keys().next().value);
              maps301.set(key301, raw);
            };
            if (!current()) return;
            if (!sample || data.gene !== symbol || data.id !== q.id || data.n !== q.n || data.region !== q.n || data.layer !== 'gene' || data.labels.length || !data.values.length) throw Error();
            const panel = calibration279.panel;
            if (panel.gene !== symbol || !panel.rows.includes(q) || !['project', 'tissue', 'platform', 'unit'].every(k => panel[k] === sample[k])) throw Error();
            // S30 computed these over all retained positions before map sampling.
            // A missing result never becomes a zero or a scale inferred from points.
            const positive = data.detected;
            const assigned = q.positive?.reduce((sum, v) => sum + v, 0);
            const coverage = Number.isSafeInteger(positive) && Number.isSafeInteger(assigned) && positive >= assigned && positive <= assigned + q.unassigned && positive <= q.n;
            const available = Number.isFinite(data.scale) && data.scale > 0 && Number.isFinite(data.max) && (positive ? data.max >= data.scale : data.max === 0);
            if (!coverage || !available) {
              mapArea.textContent = !coverage ? 'Whole-section detection count unavailable.' : 'Whole-section color limit unavailable.';
              return;
            }
            try {
              const restored = await resolve283(data, signal);
              if (!current()) return;
              calibration279.anchor = restored;
            } catch {
              if (!current()) return;
              calibration279.anchor = null;
              missed283 = true;
              ref283 = '';
            }
            ready283(positive);
            explain298.disabled = false;
            mapArea.innerHTML = '<canvas width="1500" height="1120" style="display:block;margin:auto;height:auto;width:min(100%,54vh);max-width:100%" aria-label="Whole-section gene expression"></canvas>' + '<div data-key276 style="display:flex;align-items:center;gap:4px 7px;flex-wrap:wrap;font-size:13px"></div>' + '<div style="display:flex;align-items:center;gap:3px 10px;flex-wrap:wrap">' + '<label style="display:inline-flex;align-items:center;min-height:32px;gap:5px;cursor:pointer;white-space:nowrap;color:#085e9c;font-weight:600;font-size:14px"><input type="checkbox" data-lock279 style="margin:0">Lock scale</label>' + '<span data-limit279 style="font-size:13px;overflow-wrap:anywhere" aria-live="polite"></span></div>' + '<div data-units276 style="font-size:13px;overflow-wrap:anywhere"></div>';
            const c = el('canvas'),
              ctx = c.getContext('2d');
            c.setAttribute('aria-label', symbol + ' expression in ' + q.id);
            const im = data.histology ? new Image() : null;
            const local = k => k === 'image' ? overlay : k === 'size' ? {
              value: 10
            } : el('[data-key276]');
            const lock = el('[data-lock279]'),
              limit = el('[data-limit279]'),
              notes = el('[data-units276]');
            // Only this panel can supply the reference. Count and limits always
            // belong to one full section even when it leaves a filtered table.
            const self = {
              id: q.id,
              cut: data.scale,
              positive,
              peak: data.max
            };
            let tissue290 = im ? 'loading' : 'none';
            save290.onclick = () => {
              if (save290.disabled || !current() || pending || !c.isConnected) return;
              const fixed = calibration279.anchor;
              try {
                export290({
                  c,
                  data,
                  panel,
                  q,
                  self,
                  fixed,
                  reference: fixed && reference283(fixed.id),
                  status,
                  first,
                  floor,
                  A,
                  B,
                  indexA,
                  indexB,
                  table: saved.list,
                  missed: missed283,
                  tissue: tissue290 === 'ready' ? overlay.checked ? 'on' : 'off' : tissue290,
                  href: fallback.value
                });
              } catch {
                status283.textContent = 'Export unavailable. Reopen this row and try again.';
              }
            };
            const draw = () => {
              if (!current()) return;
              const fixed = calibration279.anchor;
              const from = fixed || self;
              lock.checked = !!fixed;
              lock.disabled = !fixed && !positive;
              lock.title = fixed ? 'Restore each section’s own scale' : positive ? 'Use this section’s scale for all previews of ' + symbol : 'A scale needs positive positions.';
              const ref = records.find(o => o.q.id === from.id);
              const status = !ref ? ' · outside filter' : !ref.eligible ? ' · below minimum' : '';
              limit.textContent = fixed ? 'Fixed to ' + from.id + status : positive ? 'Per section' : '';
              paint276({
                ...data,
                scale: from.cut
              }, sample, {
                layer: 'gene'
              }, im, ctx, c.width, c.height, local, 0, new Set(), draw);
              const legend = el('[data-key276]');
              legend.dataset.anchor279 = from.id;
              legend.dataset.extent279 = from.positive ? String(from.cut) : '';
              if (from.positive) {
                const bar = legend.querySelector('.st-grad');
                bar.style.width = 'min(25%,105px)';
                legend.lastElementChild.textContent = num(from.cut) + ' · log1p per 10,000';
                legend.title = 'Upper limit ' + from.cut + ' log1p per 10,000';
              } else {
                legend.textContent = 'No positive positions in this section.';
                legend.removeAttribute('title');
              }
              notes.replaceChildren();
              if (from.positive) {
                const word = from.positive === 1 ? unit.replace(/s$/, '') : unit;
                notes.append('Top color at or above the 98th percentile of ' + (fixed ? 'the reference section’s ' : '') + fmt(from.positive) + ' positive ' + word + '. ');
                if (!positive) notes.append('This section has no positive positions. ');
              }
              const shown = document.createElement('span');
              shown.style.whiteSpace = 'nowrap';
              shown.textContent = fmt(data.values.length) + ' / ' + fmt(data.region) + ' ' + unit + ' shown';
              notes.append(shown);
              save290.disabled = tissue290 === 'loading';
              if (tissue290 === 'unavailable') notes.append(' · Tissue image unavailable.');
            };
            lock.onchange = () => {
              if (!current() || lock.disabled) return;
              calibration279.anchor = lock.checked && positive ? self : null;
              ref283 = calibration279.anchor?.id || '';
              missed283 = false;
              status283.textContent = '';
              publish283();
              draw();
            };
            draw();
            if (!im) remember301();
            if (im) {
              im.onload = () => {
                if (!current()) return;
                tissue290 = 'ready';
                tissue.hidden = false;
                tissue.style.display = '';
                overlay.onchange = draw;
                draw();
                remember301();
              };
              im.onerror = () => {
                if (!current()) return;
                bytes301 = null;
                maps301.delete(key301);
                tissue290 = 'unavailable';
                draw();
              };
              signal.addEventListener('abort', () => {
                bytes301 = null;
                im.onload = im.onerror = null;
                im.removeAttribute('src');
              }, {
                once: true
              });
              im.src = data.histology === true ? url({
                view: 'tissue221',
                id: data.id,
                v69: data.image221
              }) : 'data:image/png;base64,' + data.histology;
            }
          } catch {
            if (current()) mapArea.textContent = 'Map unavailable for this section.';
          }
        }
        document.documentElement.style.overflow = 'hidden';
        dialog.showModal();
        paint();
        return true;
      }
      open276 = inspect;
      restore283();
      for (const [kind, list] of Object.entries(sets)) {
        for (const {
          link,
          entry: {
            q
          }
        } of list) {
          link.setAttribute('aria-haspopup', 'dialog');
          link.title = 'Inspect ' + symbol + ' in ' + q.id;
          link.onclick = e => {
            if (e.defaultPrevented || e.button !== 0 || e.metaKey || e.ctrlKey || e.altKey || e.shiftKey) return;
            if (inspect({
              list: kind,
              url: address,
              id: q.id
            })) e.preventDefault();
          };
        }
      }
    }
    async function map(opt) {
      main397 = null;
      panel397?.sync();
      clear276();
      window.View71?.clear();
      if (box231 && !opt.box) opt = {
        ...opt,
        box: box231
      };
      if (view === 'qc') {
        field231 = opt.layer;
        type231 = opt.cell || '';
      }
      if (view === 'communication') pair231 = {
        ligand: opt.ligand,
        receptor: opt.receptor
      };
      const draft394 = $('gene')?.value;
      const s = ++serial,
        p = {
          view: 'map',
          id,
          ...opt
        };
      const el = $('mapbox');
      el.innerHTML = '<p role="status">Loading positions…</p>';
      if ($('hits')) $('hits').innerHTML = '';
      if ($('bottom')) $('bottom').innerHTML = '';
      try {
        const r = await api({
          ...p,
          image221: 1,
          ...(opt.box ? {
            area227: 1
          } : {})
        });
        if (s !== serial) return;
        if (opt.box && !r.area227) throw Error('Reload the section to select a region.');
        box231 = opt.box || '';
        if (!r.gene) state();
        if (r.gene) {
          gene = r.gene;
          if ($('gene').value === draft394) $('gene').value = gene;
          state();
          $('hits').textContent = (opt.box ? 'Region · ' : '') + fmt(r.detected) + ' positive · mean ' + num(r.mean) + (r.I == null ? '' : ' · Moran’s I ' + num(r.I) + ' · BH q ' + num(r.q));
        }
        if (opt.box && opt.layer === 'pair') $('hits').textContent = 'Section-wide neighbor scores at selected positions';
        if ($('aside')?.querySelector('h3') && ['expression', 'svg', 'communication'].includes(view)) {
          const h = $('aside').querySelector('h3');
          if (!h.dataset.heading) h.dataset.heading = h.textContent;
          h.textContent = (box231 ? 'Full section · ' : '') + h.dataset.heading;
        }
        if (r.sources) {
          $('hits').textContent = 'Ligand expression × mean receptor expression in adjacent positions';
          $('bottom').innerHTML = '<h3>Leading contacts for ' + esc(r.title) + '</h3><p>Share of endpoint products among ' + (m.native ? 'native cell labels' : 'top reference lineages') + '.</p><div class="st-flow">' + r.sources.map(o => '<div>' + esc(o.sender) + ' → ' + esc(o.receiver) + ' <strong>' + o.share + '%</strong></div>').join('') + '</div>';
        }
        el.innerHTML = '<div class="st-tools"><strong>' + esc(r.title) + '</strong><button id="st-box227" aria-pressed="false">Select region</button><button id="st-save">Save PNG</button>' + (opt.box ? link({
          ...p,
          area227: 1
        }, 'Region TSV') : '') + link({
          ...p,
          box: ''
        }, 'All positions') + '</div><div id="st-frame"><canvas id="st-canvas" width="1500" height="1120" aria-label="Spatial distribution"></canvas><div id="st-drag" hidden></div></div><div id="st-key"></div><div id="st-read" role="status"></div><div class="st-tools">' + (r.histology ? '<label><input type="checkbox" id="st-image" checked> Tissue image</label>' : '') + (r.labels.length ? '' : '<label>Scale <select id="st-col"><option value="0">Ocean</option><option value="1">Berry</option><option value="2">Amber</option></select></label>') + '<label>Size <input type="range" id="st-size" min="3" max="24" value="10" aria-label="Point size"></label>' + (opt.box ? '<button id="st-reset">Full section</button>' : '') + '</div>';
        const c = $('canvas'),
          ctx = c.getContext('2d'),
          w = c.width,
          h = c.height;
        const im = r.histology ? new Image() : null;
        let coords = [],
          avoid = new Set(),
          pal = 0,
          space227 = null;
        let readDefault = fmt(r.values.length) + ' of ' + fmt(r.region) + ' ' + m.unit + ' · ' + (r.histology ? 'Hide image to select a region' : 'Drag to select a region');
        if (opt.box) readDefault = 'Region · ' + fmt(r.region) + ' of ' + fmt(r.n) + ' ' + m.unit + (r.region > r.values.length ? ' · ' + fmt(r.values.length) + ' displayed' : '') + (r.unassigned227 ? ' · ' + fmt(r.unassigned227) + ' unassigned' : '');
        $('box227').disabled = !r.values.length;
        $('save').disabled = !r.values.length;
        $('read').textContent = readDefault;
        if (!r.values.length) $('read').textContent = 'No positions in this region. Reset to the full section.';
        function draw() {
          const drawn = paint276(r, m, opt, im, ctx, w, h, $, pal, avoid, draw);
          if (drawn) {
            coords = drawn.coords;
            space227 = drawn.space227;
          }
          if (drawn) register397(r, coords, c);
        }
        $('size').oninput = draw;
        if ($('col')) $('col').onchange = e => {
          pal = Number(e.target.value);
          draw();
        };
        if (im) {
          const cb = $('image'),
            save = $('save');
          let ready = false;
          cb.onchange = () => {
            save.disabled = cb.checked && !ready;
            draw();
          };
          save.disabled = true;
          im.onload = () => {
            if (serial !== s) return;
            ready = true;
            draw();
            save.disabled = false;
          };
          im.onerror = () => {
            if (serial !== s) return;
            cb.checked = false;
            cb.closest('label').hidden = true;
            readDefault = fmt(r.values.length) + ' of ' + fmt(r.region) + ' ' + m.unit + ' · Tissue image unavailable. Drag to select a region.';
            $('read').textContent = readDefault;
            draw();
            save.disabled = false;
          };
          im.src = r.histology === true ? url({
            view: 'tissue221',
            id: r.id,
            v69: r.image221
          }) : 'data:image/png;base64,' + r.histology;
        }
        $('save').onclick = () => downloadImage(c, id + '_' + opt.layer + (r.gene ? '_' + r.gene : '') + (opt.box ? '_region' : ''));
        if ($('reset')) $('reset').onclick = () => {
          const {
            box,
            ...rest
          } = opt;
          box231 = '';
          map(rest);
        };
        draw();
        const local = e => {
          const b = c.getBoundingClientRect();
          return [(e.clientX - b.left) * w / b.width, (e.clientY - b.top) * h / b.height];
        };
        if (opt.box && opt.layer !== 'pair' && r.region && r.region < r.n) summary234(el, p, r);
        if (opt.layer === 'gene' && r.gene) compare253(el, p.id, r.gene, r);
        if (opt.box && opt.layer === 'gene' && r.region && r.region < r.n && r.gene && /^[a-zA-Z][a-zA-Z0-9._-]{0,59}$/.test(r.gene)) {
          const view240 = {
            kind: 'region',
            id,
            box: r.area227.join(','),
            gene: r.gene
          };
          const holder = $('area234');
          const cap246 = id + ' · ' + r.gene + ' · ' + fmt(r.region) + ' ' + m.unit;
          const valid246 = () => serial === s && holder.isConnected;
          holder.capture246 = (factor, min_n, label) => {
            if (!valid246()) return;
            const selected = factor ? {
              ...view240,
              factor,
              min_n
            } : view240;
            window.View71?.set(holder, selected, cap246 + (factor ? ' · ' + label + ' · n ≥ ' + min_n : ''), valid246);
          };
          holder.capture246('');
        }
        const select = $('box227'),
          overlayToggle = $('image');
        let start = null,
          activePointer = null,
          armed = false,
          reopen = false;
        function release227() {
          start = null;
          activePointer = null;
          $('drag').hidden = true;
        }
        function choose227(enable) {
          release227();
          armed = enable;
          select.setAttribute('aria-pressed', String(armed));
          select.textContent = armed ? 'Cancel selection' : 'Select region';
          c.style.touchAction = armed ? 'none' : 'auto';
          if (overlayToggle) {
            if (armed) {
              reopen = overlayToggle.checked;
              overlayToggle.checked = false;
            } else overlayToggle.checked = reopen;
            overlayToggle.disabled = armed;
            overlayToggle.onchange();
          }
          $('read').textContent = armed ? 'Drag a rectangle to select positions.' : readDefault;
        }
        select.onclick = () => choose227(!armed);
        select.onkeydown = e => {
          if (armed && e.key === 'Escape') choose227(false);
        };
        c.onpointercancel = c.onlostpointercapture = event => {
          if (event.pointerId === activePointer) release227();
        };
        c.onpointerdown = e => {
          if (!e.isPrimary || e.button !== 0 || activePointer !== null || overlayToggle?.checked || !armed && e.pointerType === 'touch' || !space227) return;
          start = local(e);
          activePointer = e.pointerId;
          c.setPointerCapture(e.pointerId);
        };
        c.onpointermove = e => {
          if (!e.isPrimary || start && activePointer !== e.pointerId) return;
          let [x, y] = local(e);
          if (start) {
            let d = $('drag');
            d.hidden = false;
            Object.assign(d.style, {
              left: 100 * Math.min(start[0], x) / w + '%',
              top: 100 * Math.min(start[1], y) / h + '%',
              width: 100 * Math.abs(start[0] - x) / w + '%',
              height: 100 * Math.abs(start[1] - y) / h + '%'
            });
            return;
          }
          let j = -1,
            best = 48 * 48;
          for (let i = 0; i < coords.length; i++) {
            let [u, v] = coords[i],
              dist = (u - x) ** 2 + (v - y) ** 2;
            if (dist < best && r.values[i] >= 0 && !avoid.has(r.values[i])) {
              best = dist;
              j = i;
            }
          }
          $('read').textContent = j < 0 ? readDefault : 'x ' + r.xy[j][0] + ' · y ' + r.xy[j][1] + ' · ' + (r.labels[r.values[j]] || num(r.values[j])) + ' · ' + fmt(r.depth[j]) + ' counts · ' + fmt(r.rich[j]) + ' genes';
          if (j >= 0 && panel397 && main397?.canvas === c) $('read').textContent += panel397.inspect(r.xy[j]);
        };
        c.onpointerleave = () => {
          $('read').textContent = readDefault;
        };
        c.onpointerup = e => {
          if (!start || e.pointerId !== activePointer || !space227) return;
          const [u, v] = start,
            [x, y] = local(e);
          release227();
          if (Math.min(Math.abs(x - u), Math.abs(y - v)) < 24) return;
          const a = space227([u, v]),
            b = space227([x, y]);
          const rect = [Math.min(a[0], b[0]), Math.min(a[1], b[1]), Math.max(a[0], b[0]), Math.max(a[1], b[1])];
          if (opt.box) {
            const previous = opt.box.split(',').map(Number);
            for (let j = 0; j < 4; j++) rect[j] = (j < 2 ? Math.max : Math.min)(previous[j], rect[j]);
          }
          if (rect[0] >= rect[2] || rect[1] >= rect[3]) return;
          map({
            ...opt,
            box: rect.join(',')
          });
        };
      } catch (e) {
        if (s !== serial) return;
        el.innerHTML = err(e);
        if (opt.box || opt.cell) {
          const a = document.createElement('a');
          a.href = '/spatial?' + new URLSearchParams({
            id,
            view: 'qc',
            ...(tissue ? {
              tissue
            } : {})
          });
          a.textContent = 'Open full section';
          el.append(a);
        }
      }
    }
    refresh();
  };
})();
