'use strict';

window.View71 = (() => {
  let current = null,
    scopeEnabled = true,
    ui;
  const titleFor = {
    profile284: 'Within-group correlations',
    sections: 'Spatial RNA sections',
    region: 'Spatial RNA region',
    tissue: 'Expression by tissue',
    pair: 'Gene pair',
    expression: 'Study expression',
    correlation: 'Within-group correlations',
    map: 'Study UMAP',
    comparison: 'Study comparison',
    bulk: 'Program replication',
    donor: 'Donor models',
    gene: 'Gene results',
    study: 'Donor comparison'
  };
  const prompt = {
    profile284: 'How many complete observations are there in each group?',
    sections: 'Does the direction change with the minimum positions per side?',
    region: 'How many positions have detectable expression?',
    tissue: 'How many independent sources were measured in each tissue?',
    pair: 'Which populations have the highest co-detection rate?',
    expression: 'Which populations have the highest mean in this study?',
    correlation: 'Do these correlations differ between groups?',
    map: 'How do these annotations overlap?',
    comparison: 'Why do raw P and adjusted q counts differ in this plot?',
    bulk: 'Does this program replicate in both tissues?',
    donor: 'Which cell types were tested in both tissues?',
    gene: 'How many models passed correction in this view?',
    study: 'How many donors are in this comparison?'
  };
  const selected = () => current?.node.isConnected && current.check() ? current : null;
  function clear() {
    current = null;
    sync();
  }
  function set(node, view, caption, check = () => true) {
    if (!node.isConnected) return;
    if (view.kind === 'bulk') {
      const q = new URLSearchParams(location.search);
      if (q.get('ref80') === 'healthy') {
        view = {
          ...view,
          ref80: 'healthy'
        };
        caption += ' · Healthy references';
      }
    }
    if (view.kind === 'map') caption += ' · Study ' + view.id;
    if (view.kind === 'expression' || view.kind === 'pair') {
      const level = {
        local: 'Project types',
        lineage: 'Atlas types',
        subtype: 'Atlas subtypes'
      }[view.level];
      if (level) caption = level + ' · ' + caption.replace(' · All profiles · ', ' · ');
    }
    current = {
      node,
      view,
      caption,
      check
    };
    sync();
  }
  let last82 = '';
  function sync() {
    if (!ui) return;
    const key = JSON.stringify(snapshot()) || '';
    if (key !== last82) {
      last82 = key;
      document.dispatchEvent(new Event('scope82'));
    }
    const full = document.getElementById('full37');
    if (full) full.title = key && ui.mode.value === 'research' ? 'Continue with ' + selected().caption : '';
    const state = selected();
    const {
      root,
      mode,
      pill,
      summary,
      second
    } = ui;
    root.hidden = !state || mode.value !== 'research';
    if (root.hidden) return;
    pill.checked = scopeEnabled;
    summary.textContent = state.caption;
    summary.title = titleFor[state.view.kind] + ' · ' + state.caption;
    root.querySelector('button').textContent = state.view.feature74 ? 'Explain ' + state.view.feature74 : 'Explain this view';
    second.textContent = state.view.kind === 'profile284' ? 'Group sizes' : state.view.kind === 'sections' ? 'Compare cutoffs' : state.view.kind === 'region' ? 'Detection rates' : state.view.kind === 'tissue' ? 'Source counts' : state.view.kind === 'pair' ? 'Top groups' : state.view.kind === 'expression' ? 'Top groups' : state.view.kind === 'correlation' ? 'Compare groups' : state.view.kind === 'map' ? state.view.index === '' ? 'Donors' : 'Compare types' : state.view.kind === 'comparison' ? state.view.metric ? 'P vs q' : 'Donors' : state.view.kind === 'donor' ? 'Common cell types' : state.view.kind === 'bulk' ? 'Replication' : state.view.kind === 'study' ? 'Donors' : 'Significant models';
    second.title = state.view.kind === 'map' && state.view.index === '' ? 'How many donors and samples are represented here?' : state.view.kind === 'comparison' && !state.view.metric ? 'How many donors are in this comparison?' : prompt[state.view.kind];
    if (state.view.kind === 'bulk' && (state.view.ref80 || state.view.a === state.view.b && state.view.siteA === state.view.siteB)) {
      second.textContent = 'Source studies';
      second.title = 'How many source studies show higher or lower program activity?';
    }
    for (const b of root.querySelectorAll('button')) b.disabled = !scopeEnabled || mode.disabled || !!ui.input.value.trim();
  }
  function attach(mode, input, chat, form) {
    const root = document.createElement('div');
    root.className = 'scope71';
    root.innerHTML = '<label><input type="checkbox" aria-label="Use current view"><span></span></label><div><button type="button">Explain this view</button><button type="button"></button></div>';
    const [explain, second] = root.querySelectorAll('button');
    const pill = root.querySelector('input'),
      summary = root.querySelector('span');
    const suggest = question => {
      if (!selected() || !scopeEnabled || mode.disabled) return;
      if (input.value.trim()) {
        input.focus();
        return;
      }
      document.dispatchEvent(new Event('screen85'));
      if (chat.example('research', question)) form.requestSubmit();
    };
    explain.onclick = () => suggest('Explain this view.');
    second.onclick = () => {
      const state = selected();
      if (state) suggest(second.title);
    };
    pill.onchange = () => {
      scopeEnabled = pill.checked;
      sync();
      input.focus();
    };
    form.before(root);
    ui = {
      root,
      mode,
      pill,
      summary,
      second,
      input,
      suggest
    };
    input.addEventListener('input', sync);
    mode.addEventListener('change', sync);
    new MutationObserver(sync).observe(mode, {
      attributes: true,
      attributeFilter: ['disabled']
    });
    sync();
  }
  function snapshot() {
    if (!scopeEnabled) return;
    const active = selected();
    if (active?.view.kind === 'correlation') {
      const prior = window.Memory66?.active()?.turns.at(-1)?.data?.chart;
      if (prior?.kind === 'correlation' && prior.token === active.view.token) return {
        ...prior
      };
    }
    if (active) return {
      ...active.view
    };
  }
  function study(node, id, key, flip, search) {
    const box = node.querySelector('input[type=search]');
    const match = () => String(box?.value ?? search).trim().toUpperCase();
    const gene = match();
    if (!gene || !/^[A-Z0-9._-]{1,60}$/.test(gene)) return clear();
    const view = {
      kind: 'study',
      id: String(id),
      key,
      flip: String(+flip),
      gene
    };
    const field = document.querySelector('select[name=population]');
    const label = field?.selectedOptions[0]?.textContent?.split('  (')[0] || '';
    set(node, view, [gene, label, shortid(srow(id).project)].filter(Boolean).join(' · '), () => match() === gene);
    if (box) box.addEventListener('input', sync);
  }
  // Read only validated display controls and ephemeral identifiers issued by this server.
  const initial72 = new URLSearchParams(location.search);
  let restored72 = false;
  function bind(root, ctx, ora, description = false) {
    if (!ctx || !root.isConnected) {
      sync();
      return;
    }
    root.classList.add('report72');
    const holder = root.querySelector('.volcano44');
    const measure = holder?.querySelector('select[aria-label="Color by"]');
    const threshold = holder?.querySelector('[aria-label=Cutoff]');
    if (!description && (!measure || !threshold)) return clear();
    const library = root.querySelector('.ora44 select');
    const ask = document.createElement('button');
    ask.type = 'button';
    ask.className = 'ask72';
    ask.textContent = description ? 'Explain comparison' : 'Explain plot';
    ask.title = 'HiMOAgent';
    const target = holder.querySelector('.significance63') || holder;
    if (description) target.prepend(ask);else target.append(ask);
    let info = ora;
    let state,
      focus74 = '';
    root.addEventListener('lookup74', event => {
      if (!root.contains(holder)) return;
      focus74 = event.detail;
      ask.textContent = focus74 ? 'Explain ' + focus74 : 'Explain plot';
      refresh();
    });
    function matches() {
      if (!root.isConnected || !root.contains(holder)) return false;
      if (!description && (!threshold.validity.valid || !(threshold.valueAsNumber > 0 && threshold.valueAsNumber <= 1) || threshold.getAttribute('aria-invalid') === 'true')) return false;
      if (library && (library.disabled && library.dataset.loading || library.value !== info?.library)) return false;
      return true;
    }
    function refresh() {
      if (!root.isConnected || !root.contains(holder)) return sync();
      ask.disabled = !matches();
      const cut = description ? '0.05' : String(threshold.valueAsNumber);
      const metric = measure?.value || '';
      state = {
        kind: 'comparison',
        token: ctx.token,
        metric,
        cutoff: cut,
        library: info?.library || '',
        source: info?.source72 || ''
      };
      if (focus74) state.feature74 = focus74;
      const caption = [ctx.project, ctx.caption, focus74, description ? 'Group means' : (metric === 'p' ? 'Raw P' : 'BH q') + ' < ' + cut].filter(Boolean).join(' · ');
      set(root, state, caption, () => matches() && (!threshold || threshold.valueAsNumber === Number(cut) && threshold.dataset.applied === cut));
      if (matches() && (!threshold || threshold.dataset.applied === cut)) {
        const u = new URL(location.href);
        for (const key of ['color72', 'cut72', 'lib72']) u.searchParams.delete(key);
        if (!description) {
          u.searchParams.set('color72', metric);
          u.searchParams.set('cut72', cut);
          if (state.library) u.searchParams.set('lib72', state.library);
        }
        history.replaceState(null, '', u.pathname + u.search + u.hash);
      }
    }
    ask.onclick = () => {
      refresh();
      if (!matches()) return;
      if (document.getElementById('panel37').hidden) document.getElementById('open37').click();
      if (!ui) return;
      scopeEnabled = true;
      ui.mode.value = 'research';
      ui.mode.dispatchEvent(new Event('change'));
      sync();
      if (ui.input.value.trim()) {
        ui.input.focus();
        return;
      }
      ui.root.querySelector('button').click();
    };
    holder.addEventListener('rule72', refresh);
    threshold?.addEventListener('input', refresh);
    threshold?.addEventListener('change', refresh);
    measure?.addEventListener('change', refresh);
    if (library) {
      library.addEventListener('change', refresh);
      library.addEventListener('result72', e => {
        info = e.detail;
        refresh();
      });
    }
    if (!restored72) {
      restored72 = true;
      const marker = initial72.get('color72'),
        cut = Number(initial72.get('cut72')),
        lib = initial72.get('lib72');
      if (measure && [...measure.options].some(o => o.value === marker) && cut > 0 && cut <= 1) {
        threshold.value = String(cut);
        measure.value = marker;
        measure.dispatchEvent(new Event('change'));
      }
      if (library && lib && library.value !== lib && [...library.options].some(o => o.value === lib)) {
        library.value = lib;
        library.dispatchEvent(new Event('change'));
      }
    }
    refresh();
    return refresh;
  }
  // A view key contains just the public project, annotation and group index.
  function map(root, id, level, index, caption) {
    const view = {
      kind: 'map',
      id: String(id),
      level,
      index: String(index)
    };
    const valid = () => {
      const form = document.querySelector('#f');
      return !!form && form.elements.group.value === level && !form.elements.gene.value.trim() && !form.elements.program.value;
    };
    set(root, view, caption, valid);
    if (index === '') return;
    const slot = root.querySelector('.link73');
    if (!slot) return;
    const node = (tag, txt, cls = '') => {
      const el = document.createElement(tag);
      if (txt != null) el.textContent = txt;
      if (cls) el.className = cls;
      return el;
    };
    const num = x => x.toLocaleString('en-US');
    const pct = x => x === 100 ? '100%' : x > 99.99 ? '>99.99%' : x > 0 && x < .01 ? '<0.01%' : Number(x.toFixed(2)) + '%';
    const titles = {
      local: 'Project types',
      lineage: 'Atlas types',
      subtype: 'Atlas subtypes'
    };
    const details = node('details', null, 'overlap73');
    const summary = node('summary', 'Compare annotations');
    const content = node('div');
    details.append(summary, content);
    slot.replaceChildren(details);
    let loading = false;
    const load = async () => {
      if (!details.open || !valid() || loading || details.dataset.ready) return;
      loading = true;
      content.textContent = 'Loading…';
      try {
        const query = new URLSearchParams({
          id,
          level,
          index
        });
        const response = await fetch('/api/annotation73?' + query);
        if (!slot.isConnected || !valid()) return;
        if (!response.ok) throw Error();
        const {
          selection: m,
          rows
        } = await response.json();
        if (!slot.isConnected || !valid()) return;
        if (m.group_index !== Number(index) || m.level !== level || m.study !== Number(id)) throw Error();
        content.replaceChildren();
        const bar = node('div', null, 'overbar73');
        const names = Object.keys(titles).filter(k => k !== level);
        const tabs = [];
        const download = node('button', 'Download TSV', 'export73');
        download.type = 'button';
        download.onclick = () => saveRows('HiMOHub_' + id + '_' + level + '_' + index + '_overlap', rows.map(r => ({
          ...m,
          ...r
        })));
        const panel = node('div');
        function show(key) {
          tabs.forEach(b => b.setAttribute('aria-pressed', String(b.dataset.level === key)));
          const found = rows.filter(r => r.target_level === key);
          const same = found.find(r => r.target === m.group);
          panel.replaceChildren();
          if (same) {
            const banner = node('div', null, 'twoways73');
            for (const [label, value] of [[titles[level] + ' only', same.selected_only], ['Both', same.shared], [titles[key] + ' only', same.target_only]]) {
              const group = node('span');
              group.append(node('b', num(value)), node('span', label));
              banner.append(group);
            }
            banner.setAttribute('aria-label', m.group + ' by annotation');
            panel.append(banner);
          }
          const wrap = node('div', null, 'scroll73');
          const table = node('table');
          table.setAttribute('aria-label', m.group + ' compared with ' + titles[key]);
          const header = table.createTHead().insertRow();
          for (const name of [titles[key], 'Shared', '% of selection', '% of target', 'Target total']) {
            const th = node('th', name);
            th.scope = 'col';
            header.append(th);
          }
          const body = table.createTBody();
          for (const r of found) {
            const row = body.insertRow(),
              link = node('a', r.target);
            link.href = r.url;
            const first = row.insertCell();
            first.append(link);
            const data = [num(r.shared), pct(r.selected_pct), pct(r.target_pct), num(r.target_total)];
            data.forEach((text, i) => {
              const cell = row.insertCell();
              cell.dataset.short = ['Shared', 'Selected %', 'Target %', 'Total'][i];
              cell.textContent = text;
            });
            if (same === r) row.className = 'same73';
          }
          wrap.append(table);
          panel.append(wrap);
        }
        for (const key of names) {
          const b = node('button', titles[key]);
          b.type = 'button';
          b.dataset.level = key;
          b.onclick = () => show(key);
          tabs.push(b);
          bar.append(b);
        }
        bar.append(download);
        content.append(bar, panel);
        show(level === 'subtype' ? 'lineage' : names[0]);
        details.dataset.ready = '1';
      } catch (err) {
        if (!slot.isConnected) return;
        const retry = node('button', 'Retry');
        retry.type = 'button';
        retry.onclick = load;
        content.replaceChildren('Counts unavailable. ', retry);
      } finally {
        loading = false;
      }
    };
    details.ontoggle = load;
  }
  function askMap() {
    if (selected()?.view.kind !== 'map') return;
    askCurrent();
  }
  window.clearCorrelation75 = () => {
    if (current?.view.kind === 'correlation') clear();
  };
  window.askCorrelation75 = ticket => {
    const block = document.querySelector('.m44corr .m44pair'),
      ask = block?.querySelector('.ask75');
    if (!ask || !ask.isConnected || ticket?.source !== 'correlation' || !ticket.token) return;
    const axes = Array.from(document.querySelectorAll('.m44corr select[name=pairX],.m44corr select[name=pairY]'));
    const caption = axes.map(el => el.selectedOptions[0]?.textContent.split(' (#')[0]).filter(Boolean).join(' × ');
    if (!caption) return;
    const chart = {
      kind: 'correlation',
      token: ticket.token
    };
    const live = new URLSearchParams(location.search);
    const keys = ['idx', 'mode', 'key', 'matrix', 'selected', 'field', 'a', 'b', 'rows', 'level', 'cx75', 'cy75'];
    if (initial72.get('corr84') === 'spearman' && axes.length === 2 && axes[0].value === initial72.get('cx75') && axes[1].value === initial72.get('cy75') && keys.every(k => initial72.get(k) === live.get(k))) chart.method = 'spearman';
    set(block, chart, caption, () => ask.isConnected && !ask.disabled);
    askCurrent();
  };
  window.bindExpression76 = (node, fields, caption, check = () => true) => {
    const {
      id,
      level,
      gene,
      program,
      index
    } = fields;
    set(node, {
      kind: 'expression',
      id: String(id),
      level,
      gene: gene || '',
      program: program || '',
      index: String(index ?? '')
    }, caption, check);
  };
  window.askExpression76 = () => {
    if (selected()?.view.kind !== 'expression') return;
    askCurrent();
  };
  window.clearExpression76 = () => {
    if (current?.view.kind === 'expression') clear();
  };
  window.bindPair78 = (node, fields, caption, check = () => true) => {
    const {
      id,
      level,
      x,
      y,
      index
    } = fields;
    set(node, {
      kind: 'pair',
      id: String(id),
      level,
      x,
      y,
      index: String(index ?? '')
    }, caption, check);
  };
  window.askPair78 = () => {
    if (selected()?.view.kind === 'pair') askCurrent();
  };
  window.clearPair78 = () => {
    if (current?.view.kind === 'pair') clear();
  };
  window.askBulk80 = () => {
    if (selected()?.view.kind === 'bulk') askCurrent();
  };
  window.askTissue81 = () => {
    if (selected()?.view.kind === 'tissue') askCurrent();
  };
  window.askAdjusted83 = () => {
    if (selected()?.view.kind === 'tissue') askCurrent('Compare standardized detection at the same subtype composition.');
  };
  window.askProfile284 = token => {
    const state = selected();
    if (!ui || state?.view.kind !== 'profile284' || state.view.token !== token) return;
    if (!scopeEnabled || ui.mode.disabled || ui.input.value.trim()) {
      if (document.getElementById('panel37').hidden) document.getElementById('open37').click();
      ui.input.focus();
      return;
    }
    askCurrent('Explain these correlations.');
  };
  window.askSections260 = first273 => {
    if (selected()?.view.kind !== 'sections' || !ui) return;
    const mode = ui.mode;
    if (mode.disabled || ui.input.value.trim() || !scopeEnabled) {
      if (document.getElementById('panel37').hidden) document.getElementById('open37').click();
      ui.input.focus();
      return;
    }
    const last273 = selected().view.floor;
    const paired = ['1', '5', '10', '25'].includes(first273) && first273 !== last273;
    askCurrent(paired ? 'How did the aligned share change from ' + first273 + ' to ' + last273 + ' positions per side?' : 'How consistent is the direction across sections?');
  };
  function askCurrent(question83) {
    if (document.getElementById('panel37').hidden) document.getElementById('open37').click();
    if (!ui) return;
    scopeEnabled = true;
    ui.mode.value = 'research';
    ui.mode.dispatchEvent(new Event('change'));
    sync();
    if (ui.input.value.trim()) {
      ui.input.focus();
      return;
    }
    if (question83) ui.suggest(question83);else ui.root.querySelector('button').click();
  }
  function carry82() {
    const chart = snapshot();
    if (!chart || !ui || ui.root.hidden || !ui.pill.checked) return;
    const caption = selected()?.caption;
    if (typeof caption === 'string' && caption) return {
      chart,
      caption
    };
  }
  function detach82() {
    if (!ui || !current) return;
    scopeEnabled = false;
    sync();
  }
  return {
    set,
    clear,
    sync,
    attach,
    snapshot,
    study,
    bind,
    map,
    askMap,
    carry82,
    detach82
  };
})();
