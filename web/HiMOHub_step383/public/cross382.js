const css = ".joint382 .filters382{display:grid;grid-template-columns:repeat(3,minmax(0,1fr));gap:.7rem;margin:.75rem 0}\n.joint382 .filters382 label{min-width:0;display:grid;gap:.2rem;font-weight:bold}\n.joint382 .filters382 :is(select,input){min-width:0;width:100%;font-weight:normal}\n.joint382 .count382{background:#edf5fb;padding:.45rem .65rem;color:#173858;font-variant-numeric:tabular-nums}\n.joint382 .tools382{display:flex;align-items:center;gap:.55rem;flex-wrap:wrap;margin:.5rem 0}\n.joint382 .row382{display:grid;grid-template-columns:minmax(0,1fr) repeat(2,minmax(0,1.6fr)) minmax(0,1fr) minmax(0,1.35fr);align-items:center;gap:.7rem;padding:.5rem;border-bottom:1px solid #d1e0ed;word-break:normal;overflow-wrap:anywhere;font-variant-numeric:tabular-nums}\n.joint382 .row382:hover{background:#eff6fb}\n.joint382 .model382 span{display:block}\n.joint382 .labels382{background:#eff6fb;color:#16355a}\n.joint382 .row382 a{font-weight:700}\n@media(max-width:860px){\n .joint382 .filters382{grid-template-columns:repeat(2,minmax(0,1fr))}\n .joint382 .row382{grid-template-columns:repeat(2,minmax(0,1fr));gap:.5rem .4rem;padding:.6rem .18rem}\n .joint382 .labels382{display:none}\n .joint382 .row382 .model382::before{display:block;content:attr(data-study);font-weight:bold}\n .joint382 .row382 div:nth-child(4){grid-area:1/2;font-weight:bold}\n .joint382 .sens382{grid-column:1/-1}\n .joint382 .sens382::before{content:'Sensitivity fits \u00b7 '}\n}\n@media(max-width:550px){.joint382 .filters382{grid-template-columns:minmax(0,1fr);gap:.25rem}}\n";
export function setup(body, box, out, load, initial, link) {
  const pane = body.parentElement;
  const base = '/api/ileal382/comparison';
  const style = document.createElement('style');
  style.textContent = css;
  const fields = {
    criterion: ['Compare', {
      'both': 'Both tested',
      same: 'Same direction',
      both_p: 'Both P < 0.05 · any direction',
      both_q: 'Both BH q < 0.05 · any direction',
      opposite_q: 'Opposite · both BH q < 0.05',
      opposite: 'Opposite directions',
      p: 'Same direction · both P < 0.05',
      q: 'Same direction · both BH q < 0.05',
      opposite_p: 'Opposite · both P < 0.05',
      missing: 'Missing a test',
      atlas_only: 'Only tested in GSE134809',
      s362_only: 'Only tested in GSE266616',
      neither: 'Neither tested',
      all: 'All indexed genes'
    }],
    scope: ['Gene set', {
      all: 'Full index',
      primary_q: 'GSE134809 · BH q < 0.05'
    }],
    direction: ['GSE134809', {
      all: 'Either direction',
      up: 'Higher in involved',
      down: 'Lower in involved'
    }],
    support: ['GSE134809 sensitivity fits', {
      all: 'Any result',
      both: 'Both tested',
      same: 'Both agree with primary',
      q: 'Both agree · both BH q < 0.05',
      opposite: 'At least one reversal',
      missing: 'Incomplete coverage'
    }],
    sort: ['Order', {
      atlas: 'GSE134809 · BH q',
      s362: 'GSE266616 · BH q',
      gene: 'Gene symbol',
      max_p: 'Maximum P · ascending',
      effect: 'GSE134809 · absolute effect'
    }]
  };
  const make = (tag, text, cls = '') => {
    const el = document.createElement(tag);
    el.className = cls;
    if (text != null) el.textContent = text;
    return el;
  };
  function btn(label, run) {
    const b = make('button', label, 'b30');
    b.type = 'button';
    b.onclick = run;
    return b;
  }
  body.replaceChildren();
  const form = make('div', null, 'filters382');
  const choose = {},
    init = new URLSearchParams(initial);
  let offset = Number(init.get('offset')) || 0;
  if (!Number.isInteger(offset) || offset < 0 || offset > 25870 || offset % 15) offset = 0;
  let request,
    timer,
    turn = 0;
  const slot = make('div', null, 'body382');
  const stats = make('div', null, 'count382');
  stats.setAttribute('aria-live', 'polite');
  const tools = make('div', null, 'tools382');
  const download = make('a', 'Filtered TSV ↓');
  download.download = '';
  const prev = btn('Previous', () => draw(Math.max(0, offset - 15)));
  const next = btn('Next', () => draw(offset + 15));
  tools.append(prev, next, download);
  function field(k, title, control) {
    const el = make('label', title);
    control.name = k;
    el.append(control);
    form.append(el);
    choose[k] = control;
  }
  for (const [k, [title, options]] of Object.entries(fields)) {
    const sel = make('select');
    for (const [v, t] of Object.entries(options)) sel.add(new Option(t, v));
    field(k, title, sel);
    if (Object.hasOwn(options, init.get(k))) sel.value = init.get(k);
    sel.onchange = () => draw(0);
  }
  const search = make('input');
  search.type = 'search';
  search.maxLength = 60;
  search.placeholder = 'Symbol or fragment';
  const safe = s => /^[A-Za-z0-9_.-]{0,60}$/.test(s);
  const term = init.get('search') || '';
  search.value = safe(term) ? term : '';
  field('search', 'Gene', search);
  search.oninput = () => {
    pause();
    if (!safe(search.value.trim())) {
      stats.textContent = 'Use a gene symbol.';
      return;
    }
    timer = setTimeout(() => draw(0), 220);
  };
  search.onkeydown = ev => {
    if (ev.key === 'Enter' && !ev.isComposing) {
      ev.preventDefault();
      draw(0);
    }
  };
  tools.append(btn('Reset', () => {
    for (const k in fields) choose[k].selectedIndex = 0;
    search.value = '';
    draw(0);
  }));
  body.append(style, form, stats, tools, slot);
  const number = x => x.toLocaleString('en-US');
  const fmt = x => Number.isFinite(x) ? String(+x.toPrecision(3)) : '—';
  const sign = x => Number.isFinite(x) ? (x > 0 ? '+' : '') + fmt(x) : '—';
  const state = {
    up: 'Both higher',
    down: 'Both lower',
    opposite: 'Opposite',
    untested: 'Incomplete',
    zero: 'Zero effect'
  };
  const reason = {
    outside_common_measurements: 'Outside panel',
    filtered_by_expression: 'Filtered'
  };
  const checks = {
    primary_untested: 'No primary test',
    untested: 'Missing a test',
    opposite: 'Sign reversal',
    zero: 'Zero effect',
    same: 'Both agree',
    same_p: 'Agree · both P < 0.05',
    same_q: 'Agree · both q < 0.05'
  };
  function render(d) {
    const n = d.matches,
      c = d.selected;
    prev.disabled = !offset;
    next.disabled = d.next_offset == null;
    stats.textContent = number(n) + (n === 1 ? " gene" : " genes") + (n ? ' · ' + number(offset + 1) + '–' + number(offset + d.rows.length) : '') + ' · ' + number(c.same) + ' same direction · ' + number(c.opposite) + ' opposite · ' + number(c.missing) + ' missing a test';
    const labels = ['Gene', 'GSE134809', 'GSE266616', 'Direction', 'Sensitivity fits'];
    if (!n) {
      slot.textContent = 'No genes match these filters.';
      return;
    }
    const heading = make('div', null, 'labels382 row382');
    for (const k of labels) heading.append(make('b', k));
    const list = make('div');
    list.append(heading);
    for (const rec of d.rows) {
      const row = make('div', null, 'row382');
      row.dataset.gene = rec.gene;
      const target = make('a', rec.symbol);
      target.href = rec.atlas.url;
      target.onclick = ev => {
        if (ev.button || ev.ctrlKey || ev.metaKey || ev.altKey || ev.shiftKey) return;
        ev.preventDefault();
        load(rec.gene);
        box.scrollIntoView({
          block: 'start'
        });
      };
      row.append(target);
      for (const k of ['atlas', 's362']) {
        const item = rec[k];
        const cell = make('div', null, 'model382');
        cell.dataset.study = k === 'atlas' ? labels[1] : labels[2];
        if (item.status === 'tested') {
          const value = make('strong', sign(item.effect));
          value.title = '95% CI [' + fmt(item.lo) + ', ' + fmt(item.hi) + ']';
          cell.append(value, make('span', 'P ' + fmt(item.p) + ' · q ' + fmt(item.q)));
        } else cell.append(make('span', reason[item.reason] || 'No test'));
        row.append(cell);
      }
      row.append(make('div', state[rec.direction]), make('div', checks[rec.support], 'sens382'));
      list.append(row);
    }
    slot.append(make('p', 'log₂FC · GSE134809 involved − uninvolved (10 pairs) · GSE266616 inflamed − adjacent (11 pairs). Raw P and BH q per model. Sensitivity fits reuse GSE134809.'), list);
  }
  function pause() {
    clearTimeout(timer);
    request?.abort();
    turn++;
    slot.replaceChildren();
    stats.textContent = 'Loading…';
    download.removeAttribute('href');
    download.hidden = true;
    prev.disabled = next.disabled = true;
  }
  async function draw(pos) {
    pause();
    if (!pane.open || !pane.isConnected) return;
    const params = new URLSearchParams();
    const term = search.value.trim();
    if (!safe(term)) {
      stats.textContent = 'Use a gene symbol.';
      return;
    }
    for (const k of Object.keys(fields)) params.set(k, choose[k].value);
    if (term) params.set('search', term);
    const id = turn,
      ref = request = new AbortController();
    offset = pos;
    const path = params.toString() + '&offset=' + pos;
    const symbol = new URLSearchParams(location.search).get('gene') || 'S100A8';
    history.replaceState(null, '', link(symbol).split('#')[0] + '#cross382?' + path);
    try {
      const r = await fetch(base + '.json?' + path, {
        signal: ref.signal
      });
      if (!r.ok) throw Error();
      const data = await r.json();
      if (id !== turn || !pane.isConnected || !pane.open) return;
      if (pos >= data.matches && pos) return draw(0);
      render(data);
      download.href = base + '.tsv?' + params;
      download.hidden = !data.matches;
    } catch (err) {
      if (id === turn && !ref.signal.aborted) stats.textContent = 'Could not read results. Reopen to retry.';
    }
  }
  return {
    open: () => draw(offset),
    close: pause
  };
}
