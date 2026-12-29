const css = "#codetect388{font:1rem/1.48 Arial,sans-serif;color:#132c44;min-width:0;max-width:100%;overflow-wrap:anywhere}\n#codetect388 h3{margin:.45em 0}\n#codetect388 form{display:grid;align-items:end;grid-template-columns:1fr 1fr 2fr auto;gap:.6em;padding:.7em;background:#edf5fb;border-top:2px solid #175a92}\n#codetect388 :is(label,input,select,button){display:block;min-width:0;width:100%;box-sizing:border-box}\n#codetect388 label{font-weight:700}\n#codetect388 nav{display:flex;flex-wrap:wrap;gap:.35em 1.2em;margin:.45em 0;align-items:center}\n#codetect388 .compare388{display:grid;grid-template-columns:repeat(2,minmax(0,1fr));gap:1.1rem;margin:.6em 0}\n#codetect388 article{min-width:0;border-top:2px solid #216293}\n#codetect388 article b{font-variant-numeric:tabular-nums}\n#codetect388 .number388{font-size:1.3rem;font-weight:bold}\n#codetect388 .pair388{display:grid;grid-template-columns:3rem minmax(0,1fr) 5.3rem;gap:.25em;align-items:center;font-variant-numeric:tabular-nums}\n#codetect388 .pair388 span:last-child{text-align:right}\n#codetect388 .range388{border:1px solid #9bb5c9;margin:.55rem 0;padding:.4em;background:#fff}\n#codetect388 .track388{position:relative;height:1rem;background:#f3f8fb}\n#codetect388 .track388::before{content:'';position:absolute;left:50%;height:100%;border-left:1px solid #33475a}\n#codetect388 .track388 i{position:absolute;top:10%;height:80%}\n#codetect388 summary{cursor:pointer;font-weight:700;color:#135a90}\n#codetect388 .donor388{padding:.35em 0;border-bottom:1px solid #c9daec}\n@media(max-width:900px){\n #codetect388 .compare388{grid-template-columns:1fr}\n #codetect388 form{grid-template-columns:repeat(2,minmax(0,1fr))}\n #codetect388 form label:nth-child(3){grid-column:1/-1}\n #codetect388 button{grid-column:1/-1}\n}\n";
const api = '/api/codetect388/';
const make = (parent, tag, text, cls) => {
  const o = document.createElement(tag);
  if (cls) o.className = cls;
  if (text != null) o.textContent = text;
  parent.append(o);
  return o;
};
const link = (parent, title, href, dl = false) => {
  const a = make(parent, 'a', title);
  a.href = href;
  if (dl) a.download = '';
  return a;
};
const fmt = v => Number.isFinite(v) ? String(+v.toPrecision(4)) : '—';
const pp = x => Number.isFinite(x) ? (x > 0 ? '+' : '') + fmt(x) : '—';
const count = x => x.toLocaleString('en-US');
const pct = d => d.joint ? count(d.both) + ' / ' + count(d.joint) + ' (' + fmt(d.pct) + '%)' : d.profiles ? 'Unmeasured' : 'No cells';
const allURL = (id, gene) => id === 51 ? '/study?id=51&tab=genes&model=new51_ileum__Total&gene=' + encodeURIComponent(gene) + '#regional362' : '/study?id=44&tab=genes&gene=' + encodeURIComponent(gene) + '#regional374';
function panel(root, study, d, scale) {
  const s = study.summary;
  const card = make(root, 'article');
  card.dataset.study = study.id;
  const header = make(card, 'h3');
  link(header, study.project, study.source_url);
  make(card, 'b', study.site);
  make(card, 'div', study.case + ' − ' + study.ref);
  if (s.complete) {
    make(card, 'div', pp(s.mean_delta_pp) + ' pp · ' + s.higher + '/' + s.complete + ' higher', 'number388');
    make(card, 'div', 'Donor means ' + fmt(s.mean_case_pct) + '% vs ' + fmt(s.mean_ref_pct) + '% · median change ' + pp(s.median_delta_pp) + ' pp');
    make(card, 'b', s.p != null ? 'Exact P ' + fmt(s.p) + ' · Holm P ' + fmt(s.holm) : 'One complete pair · no test');
    if (s.omit_min_pp != null) make(card, 'div', 'Leave-one-pair-out mean ' + pp(s.omit_min_pp) + ' to ' + pp(s.omit_max_pp) + ' pp');
    make(card, 'div', 'Depth filter · ' + s.supported + '/' + s.complete + ' pairs' + (s.supported ? ' · ' + pp(s.supported_delta_pp) + ' pp' : ''));
    const chart = make(card, 'div', null, 'range388');
    for (const r of study.pairs) {
      const row = make(chart, 'div', null, 'pair388');
      make(row, 'span', r.pair);
      const line = make(row, 'div', null, 'track388');
      if (r.complete) {
        const width = Math.abs(r.delta_pp) * 50 / scale;
        const bar = make(line, 'i');
        const color = r.delta_pp >= 0 ? '#bf4b39' : '#186193';
        bar.style.cssText = 'background:' + color + ';left:' + (r.delta_pp < 0 ? 50 - width : 50) + '%;width:' + width + '%';
      }
      make(row, 'span', pp(r.delta_pp));
      row.title = study.case + ' ' + pct(r.case) + ' · ' + study.ref + ' ' + pct(r.ref);
    }
  } else make(card, 'p', s.status === 'unmeasured' ? 'Outside panel · ' + study.unmeasured.join(', ') : s.status === 'no_profiles' ? 'No cells in this population.' : 'No donor measured in both regions.');
  const list = make(card, 'details');
  make(list, 'summary', 'Donor counts · ' + s.complete + '/' + s.n_pairs + ' complete');
  for (const r of study.pairs) {
    const row = make(list, 'div', null, 'donor388');
    make(row, 'strong', r.pair + (r.complete ? ' · ' + pp(r.delta_pp) + ' pp · ' + (r.supported ? 'passes depth filter' : 'below depth filter') : ''));
    make(row, 'div', study.case + ' · ' + pct(r.case));
    make(row, 'div', study.ref + ' · ' + pct(r.ref));
    if (r.omit_delta_pp != null) make(row, 'div', 'Mean without ' + r.pair + ' · ' + pp(r.omit_delta_pp) + ' pp');
  }
  make(card, 'p', study.selection);
  const links = make(card, 'nav');
  for (const g of [d.x, d.y]) link(links, g + ' regional RNA ↗', allURL(study.id, g));
}
export async function create(root, id, hash) {
  const args = new URLSearchParams(hash);
  const r = await fetch(api + 'catalog.json');
  if (!r.ok) throw Error();
  const meta = await r.json();
  if (!root.isConnected) return;
  root.replaceChildren();
  make(root, 'style', css + '\nbody:has(#codetect388 .inline391) #dock37{display:none!important}');
  make(root, 'h3', 'Paired ileal co-detection');
  const form = make(root, 'form');
  const el = {};
  for (const [name, text] of [['x', 'Gene 1'], ['y', 'Gene 2'], ['lineage', 'Cell type']]) {
    const label = make(form, 'label', text);
    const control = make(label, name === 'lineage' ? 'select' : 'input');
    el[name] = control;
    control.name = name;
    const v = args.get(name);
    if (name === 'lineage') {
      for (const [k, t] of Object.entries(meta.lineages)) control.add(new Option(t, k));
      control.value = Object.keys(meta.lineages).find(k => k === v || meta.lineages[k] === v) || (v ? '' : 'all');
    } else {
      control.value = v || '';
      control.maxLength = 25;
      control.autocomplete = 'off';
    }
  }
  const go = make(form, 'button', 'Compare', 'b30');
  go.type = 'submit';
  const status = make(root, 'div');
  const choice398 = args.get('split398'),
    target398 = args.get('pop398');
  if (args.getAll('split398').length > 1 || args.getAll('pop398').length > 1 || choice398 !== null && !['main', 'strict'].includes(choice398) || target398 !== null && (!choice398 || !Object.hasOwn(meta.lineages, target398))) {
    status.textContent = 'Check the contribution threshold and cell type.';
    return;
  }
  args.delete('split398');
  args.delete('pop398');
  status.setAttribute('role', 'status');
  const output = make(root, 'div');
  let ref;
  function clear() {
    ref?.abort();
    output.replaceChildren();
    status.textContent = '';
  }
  form.oninput = clear;
  async function run(restore398 = false) {
    clear();
    const x = el.x.value.trim(),
      y = el.y.value.trim(),
      lineage = el.lineage.value;
    if (![x, y].every(t => /^[A-Za-z0-9][A-Za-z0-9_.-]{0,24}$/.test(t)) || x.toUpperCase() === y.toUpperCase() || !lineage) {
      status.textContent = 'Choose two different gene symbols and a cell type.';
      return;
    }
    const local = ref = new AbortController();
    status.textContent = 'Checking paired measurements…';
    try {
      const params = new URLSearchParams({
        x,
        y,
        lineage
      });
      const res = await fetch(api + 'pairs.json?' + params, {
        signal: local.signal
      });
      if (local !== ref || !root.isConnected) return;
      if (res.status === 404) {
        status.textContent = 'Gene not indexed. Enter two gene symbols.';
        return;
      }
      if (!res.ok) throw Error();
      const d = await res.json();
      if (local !== ref || !root.isConnected) return;
      status.textContent = '';
      el.x.value = d.x;
      el.y.value = d.y;
      const full = new URLSearchParams({
        x: d.x,
        y: d.y,
        lineage: d.lineage
      });
      const focus398 = {
        choice: restore398 ? choice398 : null,
        lineage: restore398 && target398 || d.lineage
      };
      const sync398 = () => {
        if (local.signal.aborted || !root.isConnected) return;
        const params = new URLSearchParams(full);
        if (focus398.choice) {
          params.set('split398', focus398.choice);
          if (focus398.lineage !== d.lineage) params.set('pop398', focus398.lineage);
        }
        const next = '/study?id=' + id + '&tab=genes#codetect388?' + params;
        if (location.pathname + location.search + location.hash !== next) history.replaceState(history.state, '', next);
      };
      sync398();
      const nav = make(output, 'nav');
      const opener = document.querySelector('button#open37');
      if (opener) {
        const ask = make(nav, 'button', 'Ask HiMOAgent', 'b30 inline391');
        ask.type = 'button';
        ask.style.cssText = 'width:auto;padding:.4em .65em';
        ask.onclick = () => {
          if (!ask.isConnected) return;
          const panel = document.querySelector('#panel37');
          if (!panel || !panel.getClientRects().length) opener.click();
          const input = document.querySelector('#q37');
          if (!input || input.readOnly || input.disabled) return;
          if (!input.value.trim() && !window.Memory66?.active()?.draft?.trim() && !window.View71?.snapshot()) {
            const mode = Array.from(input.form?.querySelectorAll('select') || []).find(m => [...m.options].some(o => o.value === 'research'));
            if (mode && mode.value !== 'research') {
              mode.value = 'research';
              mode.dispatchEvent(new Event('change', {
                bubbles: true
              }));
            }
            if (!input.value.trim()) {
              const fold = output.querySelector('[data-split393]');
              const settings = fold?.querySelectorAll('select');
              const active = fold?.open;
              const cell = active ? settings?.[0]?.value || focus398.lineage : d.lineage;
              const which = settings?.length === 2 ? settings[1].value ? 'strict' : 'main' : focus398.choice || 'main';
              const body = d.x + ' and ' + d.y + ' in ' + meta.lineages[cell];
              input.value = active ? 'Decompose paired ileal co-detection of ' + body + ' at the ' + which + ' threshold?' : 'Paired ileal co-detection of ' + body + '?';
              input.dispatchEvent(new Event('input', {
                bubbles: true
              }));
            }
          }
          input.focus();
        };
      }
      link(nav, 'Donor pairs TSV ↓', api + 'pairs.tsv?' + full, true);
      link(nav, 'All cell types TSV ↓', api + 'summary.tsv?' + new URLSearchParams({
        x: d.x,
        y: d.y
      }), true);
      link(nav, 'Study comparisons ↗', '/study?id=' + id + '&tab=genes');
      make(output, 'b', d.x + ' + ' + d.y + ' · ' + meta.lineages[lineage]);
      make(output, 'div', 'Both detected / jointly measured cells. Each donor contributes one change in percentage points (pp).');
      decompose393(output, d, local.signal, focus398, sync398);
      const list = make(output, 'div', null, 'compare388');
      const scale = Math.max(1, ...d.studies.flatMap(s => s.pairs.map(v => Math.abs(v.delta_pp || 0))));
      for (const s of d.studies) panel(list, s, d, scale);
      const methods = make(output, 'details');
      make(methods, 'summary', 'Methods · ' + d.holm_tests + ' tests for this gene pair');
      for (const v of Object.values(d.method)) make(methods, 'div', v);
    } catch (err) {
      if (!local.signal.aborted && root.isConnected) {
        output.replaceChildren();
        status.textContent = 'Results unavailable. Select Compare to retry.';
      }
    }
  }
  form.onsubmit = e => {
    e.preventDefault();
    run();
  };
  if ([...args].some(([k]) => !Object.hasOwn(el, k) || args.getAll(k).length !== 1)) {
    status.textContent = 'Check the gene pair and cell type.';
    return;
  }
  await run(true);
  if (root.isConnected) root.scrollIntoView({
    block: 'start'
  });
}
function decompose393(output, d, signal, focus398, sync398) {
  const details = make(output, 'details');
  details.dataset.split393 = '';
  details.style.cssText = 'margin:.45rem 0;padding:.4rem 0;border-bottom:1px solid #a8c2d7';
  make(details, 'summary', 'Cell composition and within-lineage contributions');
  const host = make(details, 'div');
  const params = new URLSearchParams({
    x: d.x,
    y: d.y
  });
  const root = '/api/split393/';
  let ready = false,
    req;
  function show(data) {
    host.replaceChildren();
    const controls = make(host, 'div');
    controls.style.cssText = 'display:flex;flex-wrap:wrap;gap:.5rem;align-items:end;margin-top:.45em';
    function choice(name, rows, init) {
      const label = make(controls, 'label', name);
      label.style.cssText = 'flex:1 1 15em;min-width:0';
      const sel = make(label, 'select');
      for (const [key, title] of rows) make(sel, 'option', title).value = key;
      sel.value = init;
      sel.onchange = draw;
      return sel;
    }
    const groups = data.studies[0].lineages.filter((r, i) => data.studies.some(s => s.lineages[i].delta_pp != null) || r.lineage === d.lineage || r.lineage === focus398.lineage);
    const pop = choice('Contribution to overall change', [['all', 'All lineages'], ...groups.map(g => [g.lineage, g.label])], focus398.lineage);
    const cutoff = choice('Minimum per region and lineage', [['', '20 cells · 10,000 mapped counts'], ['strict_', '40 cells · 20,000 mapped counts']], focus398.choice === 'strict' ? 'strict_' : '');
    const info = make(host, 'div');
    info.setAttribute('aria-live', 'polite');
    const nav = make(host, 'nav');
    link(nav, 'Lineage means TSV ↓', root + 'summary.tsv?' + params, true);
    link(nav, 'Donor totals TSV ↓', root + 'pairs.tsv?' + params, true);
    link(nav, 'Donors × lineages TSV ↓', root + 'details.tsv?' + params, true);
    const method = make(host, 'details');
    make(method, 'summary', 'Calculation');
    for (const v of Object.values(data.method)) make(method, 'div', v.replace('S388 exact', 'Exact'));
    function draw() {
      info.replaceChildren();
      const tag = cutoff.value,
        all = pop.value === 'all';
      focus398.choice = tag ? 'strict' : 'main';
      focus398.lineage = pop.value;
      sync398();
      make(info, 'div', 'Percentage points of the overall change, averaged across all donor pairs. Sparse and one-sided lineages are kept separate.');
      const panels = make(info, 'div', null, 'compare388');
      const rows = [['Total', 'delta_pp'], ['Composition', tag + 'composition_pp'], ['Within lineage', tag + 'within_pp'], ['Sparse', tag + 'sparse_pp'], ['One side only', 'one_sided_pp']];
      const selected = data.studies.map(s => all ? s.summary : s.lineages.find(r => r.lineage === pop.value));
      const scale = Math.max(1e-9, ...selected.flatMap(r => rows.map(([, key]) => Math.abs(r[key] || 0))));
      for (const [i, s] of data.studies.entries()) {
        const r = selected[i];
        const card = make(panels, 'section');
        card.dataset.part393 = s.id;
        card.style.cssText = 'min-width:0;border:1px solid #96b4cb;background:white;padding:.55em';
        make(card, 'strong', s.project + ' · ' + s.case + ' − ' + s.ref);
        if (s.unmeasured.length) {
          make(card, 'div', 'Unmeasured · ' + s.unmeasured.join(', '));
          continue;
        }
        if (r.delta_pp == null) {
          make(card, 'div', 'No cells of this type in the paired subset');
          continue;
        }
        make(card, 'div', r[tag + 'supported_donors'] + '/' + s.n_pairs + ' donors with ' + (all ? 'at least one eligible lineage' : 'eligible pairs'));
        for (const [name, key] of rows) {
          const v = r[key];
          const row = make(card, 'div');
          row.style.cssText = 'display:grid;grid-template-columns:7.1em minmax(0,1fr) 5.1em;gap:.25em;align-items:center;font-variant-numeric:tabular-nums';
          make(row, name === 'Total' ? 'b' : 'span', name);
          const track = make(row, 'span', null, 'track388');
          if (v) {
            const w = 50 * Math.abs(v) / scale;
            make(track, 'i').style.cssText = 'left:' + (v < 0 ? 50 - w : 50) + '%;width:' + w + '%;background:' + (v < 0 ? '#226aab' : '#bd4935');
          }
          make(row, 'span', pp(v)).style.textAlign = 'right';
        }
        if (all) {
          make(card, 'div', 'Eligible cells · ' + fmt(r['mean_case_' + tag + 'support_pct']) + '% vs ' + fmt(r['mean_ref_' + tag + 'support_pct']) + '%');
          const check = make(card, 'details');
          make(check, 'summary', 'Omit one donor');
          for (const [name, key] of rows.slice(0, 3)) {
            const stem = 'omit_' + key.slice(0, -3);
            make(check, 'div', name + ' · ' + pp(r[stem + '_min_pp']) + ' to ' + pp(r[stem + '_max_pp']) + ' pp');
          }
        } else {
          make(card, 'div', r[tag + 'sparse_n'] + ' sparse · ' + r.one_sided_n + ' one-sided · ' + r.not_observed_n + ' without this cell type');
        }
      }
      make(info, 'div', 'Components are descriptive. Dashes mark unavailable terms.');
    }
    draw();
  }
  async function run() {
    req?.abort();
    const ticket = req = new AbortController();
    const current = () => !ticket.signal.aborted && ticket === req && details.open && details.isConnected;
    host.textContent = 'Calculating contributions…';
    try {
      const res = await fetch(root + 'summary.json?' + params, {
        signal: ticket.signal
      });
      if (!res.ok) throw Error();
      const data = await res.json();
      if (current()) {
        show(data);
        ready = true;
      }
    } catch {
      if (current()) {
        host.textContent = 'Contributions unavailable. ';
        const retry = make(host, 'button', 'Retry', 'b30');
        retry.type = 'button';
        retry.onclick = run;
      }
    }
  }
  signal.addEventListener('abort', () => req?.abort(), {
    once: true
  });
  details.ontoggle = () => {
    if (signal.aborted || !details.isConnected) return;
    if (!details.open) {
      req?.abort();
      focus398.choice = null;
      sync398();
    } else if (!ready) run();else {
      const [pop, cutoff] = host.querySelectorAll('select');
      focus398.choice = cutoff.value ? 'strict' : 'main';
      focus398.lineage = pop.value;
      sync398();
    }
  };
  if (focus398.choice) details.open = true;
}
