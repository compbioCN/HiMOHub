'use strict';

// Two views, one active tab-local conversation, and at most one live team request.
window.Chat66 = (() => {
  const memory = window.Memory66,
    views = [];
  let pending = null;
  // One location per active tab conversation. Only positions, flags and the
  // numeric components of the existing generated chat id cross a page change.
  // No transcript, query, scroll event listener or writes while typing.
  const marks308 = new Map(),
    key308 = 'himohub.research308.positions';
  function numeric308(id) {
    const m = /^([a-z0-9]{7,10})-([a-z0-9]{1,9})([a-z0-9]{0,9})$/.exec(id);
    if (!m) return null;
    const parts = m.slice(1).map(v => parseInt('1' + v, 36));
    return parts.every(Number.isSafeInteger) ? parts : null;
  }
  function load308() {
    if (memory.status() === 'memory') return;
    marks308.clear();
    try {
      const raw = sessionStorage.getItem(key308);
      if (!raw) return;
      // Consume on arrival. Don't reserve space needed by the transcript.
      sessionStorage.removeItem(key308);
      if (memory.status() !== 'session' || raw.length > 1500) return;
      const rows = JSON.parse(raw);
      if (!Array.isArray(rows) || rows.length > 10) return;
      for (const {
        id,
        count
      } of memory.list()) {
        const key = numeric308(id);
        if (!key) continue;
        const row = rows.find(x => Array.isArray(x) && x.length === 7 && x.every(Number.isSafeInteger) && key.every((k, i) => x[i] === k));
        if (!row) continue;
        const [n, j, off, flags] = row.slice(3);
        if (count === n && j >= 0 && j < n && Math.abs(off) < 1000000 && flags >= 0 && flags < 16) marks308.set(id, [n, j, off, flags]);
      }
    } catch {}
  }
  function save308() {
    if (memory.status() !== 'session' || !marks308.size) return;
    const rows = [];
    for (const {
      id,
      count
    } of memory.list()) {
      const key = numeric308(id),
        mark = marks308.get(id);
      if (key && mark?.[0] === count) rows.push([...key, ...mark]);
    }
    try {
      if (rows.length) sessionStorage.setItem(key308, JSON.stringify(rows));
    } catch {}
  }
  load308();
  function keep308() {
    if (!pending) viewActions(v => v.remember());
  }
  const parts308 = ['details.question66', 'details.rest82', 'details.evidence68'];
  function reader308(form, feed, scroll, finder, research) {
    const page = form.id === 'rq';
    function remember() {
      if (!page || !research() || !scroll.clientHeight) return;
      const {
          id,
          turns
        } = memory.active(),
        {
          top,
          bottom
        } = scroll.getBoundingClientRect();
      let best = 0;
      const overlap = b => Math.min(bottom, b.bottom) - Math.max(top, b.top);
      for (const card of feed.querySelectorAll('.turn66[data-index308]')) {
        const b = card.getBoundingClientRect(),
          visible = overlap(b);
        if (visible <= 0 || Number(card.dataset.size308) !== turns.length) continue;
        // The final source at the top can occupy less room than the next
        // answer. Keep it open if a full line of its evidence is in view.
        const evidence = card.querySelector('details.evidence68[open]')?.getBoundingClientRect();
        const score = evidence && evidence.top < top + 32 && overlap(evidence) >= 24 ? bottom - top + 1 : visible;
        if (score <= best) continue;
        best = score;
        const flags = parts308.reduce((f, sel, k) => card.querySelector(sel)?.open ? f | 1 << k : f, finder.selected() ? 8 : 0);
        marks308.set(id, [turns.length, Number(card.dataset.index308), Math.round(b.top - top), flags]);
      }
    }
    function resume() {
      if (!page || pending || carried82 || !scroll.clientHeight) return;
      const {
          id,
          turns
        } = memory.active(),
        mark = marks308.get(id);
      if (!mark || mark[0] !== turns.length) return;
      const [, j, off, flags] = mark;
      const get = () => feed.querySelector('.turn66[data-index308="' + j + '"]');
      // Reopen a search hit or an older page as a single, already supported
      // result, without constructing every answer between it and the newest.
      if (flags & 8 || !get()) finder.resume(j);
      const card = get();
      if (!card) return;
      const place = () => {
        if (!feed.contains(card)) return;
        const b = card.getBoundingClientRect();
        const y = off <= -b.height + 12 || off > scroll.clientHeight - 12 ? 8 : off;
        scroll.scrollTop += b.top - scroll.getBoundingClientRect().top - y;
      };
      const el = card.querySelector('details.evidence68');
      if (el && flags & 4) {
        // Source lists are populated lazily by the native toggle handler.
        el.addEventListener('toggle', () => {
          if (el.open) place();
        }, {
          once: true
        });
      }
      parts308.forEach((sel, k) => {
        const d = card.querySelector(sel);
        if (d) d.open = !!(flags & 1 << k);
      });
      place();
    }
    return {
      remember,
      resume
    };
  }

  // A checked chart can move once with Full workspace, never with a shared URL.
  // Only View71's public selectors are accepted. Do not serialize DOM, observations,
  // upload data, messages, URLs, drafts or literature permissions into this handoff.
  const handoff82 = 'himohub.research82.chart';
  const fields82 = {
    profile284: 'token',
    sections: 'id gene a b floor condition',
    region: 'id box gene factor min_n',
    map: 'id level index',
    expression: 'id level index gene program',
    pair: 'id level index x y',
    tissue: 'gene sites population level filter evidence85',
    study: 'id key gene flip',
    gene: 'gene dx ids has tech category level site70 pair70 cell84 from85 reverse71 exclude87',
    comparison: 'token metric cutoff library source feature74',
    correlation: 'token method',
    bulk: 'a siteA b siteB program programB ref80',
    donor: 'a siteA b siteB program gene category level pop70'
  };
  // Compare only a completed public view in the active conversation. Never
  // attach an older condition, a private upload, client results or reply text.
  function request265(current, previous) {
    if (current?.kind !== 'sections' || !chartKey82(current)) return current;
    if (!previous && chartKey82(window.View71?.snapshot()) === chartKey82(current)) {
      const floor = document.querySelector('#st-across253[open] [data-changes265]')?.dataset.previous269;
      if (['1', '5', '10', '25'].includes(floor) && floor !== current.floor) {
        const {
          id,
          a,
          b,
          gene,
          condition
        } = current;
        return {
          ...current,
          previous265: JSON.stringify({
            kind: 'sections',
            id,
            a,
            b,
            gene,
            condition,
            floor
          })
        };
      }
    }
    const turns = memory.active().turns;
    const index = previous ? Number(previous[1] || previous[2]) - 1 : turns.length - 1;
    const d = turns[index]?.data;
    if (!d || d.compact || d.result?.mode !== 'records' || !d.records?.length || !d.view71) return current;
    const old = d.chart;
    if (old?.kind !== 'sections' || chartKey82({
      ...old,
      floor: current.floor
    }) !== chartKey82(current)) return current;
    const floor = old.floor === current.floor ? d.memory?.previous265 : old.floor;
    if (!['1', '5', '10', '25'].includes(floor) || floor === current.floor) return current;
    const {
      id,
      a,
      b,
      gene,
      condition
    } = current;
    return {
      ...current,
      previous265: JSON.stringify({
        kind: 'sections',
        id,
        a,
        b,
        gene,
        condition,
        floor
      })
    };
  }
  function chartKey82(chart) {
    if (!chart || typeof chart.kind !== 'string' || !Object.hasOwn(fields82, chart.kind)) return '';
    const keys = Object.keys(chart).sort(),
      allowed = fields82[chart.kind].split(' ');
    if (keys.length < 2 || keys.some(k => k !== 'kind' && !allowed.includes(k) || typeof chart[k] !== 'string' || chart[k].length > 2048 || /[\u0000-\u001f]/.test(chart[k]))) return '';
    if (chart.from85 && (!/^\/program-compare\?[^#\\]+$/.test(chart.from85) || chart.from85.length > 1000)) return '';
    if (chart.reverse71 !== undefined && chart.reverse71 !== '1') return '';
    if (chart.exclude87 !== undefined && (chart.exclude87 !== 'healthy' || chart.category !== 'control')) return '';
    if (chart.evidence85 !== undefined && chart.evidence85 !== 'healthy') return '';
    return JSON.stringify(chart, keys);
  }
  // An expired ticket is not evidence. Only offer a navigation back to the
  // exact successful public selection in this chat. Never replay an old answer.
  function expired84(d) {
    const c = d?.chart;
    if (!c || d.result?.mode !== 'no_match' || d.view71 || d.records?.length || !chartKey82(c) || !/^[0-9a-f]{32}$/.test(c.token)) return false;
    if (c.kind === 'comparison') return /^(?:This comparison has expired\.|这次比较的临时结果已过期。)/.test(d.result.answer);
    if (c.kind === 'correlation') return /^(?:This result expired\.|这张散点图的临时结果已过期。)/.test(d.result.answer);
    return false;
  }
  function same84(a, b) {
    if (!a || !b || a.kind !== b.kind || a.token !== b.token || !a.token) return false;
    if (a.kind === 'correlation') return true;
    return a.kind === 'comparison' && chartKey82(a) === chartKey82(b);
  }
  function finish84(d, asked, previous) {
    if (!same84(d.chart, asked) || !same84(active82(), asked)) return;
    if (expired84(d)) {
      if (carried82) forget82();else window.View71?.clear();
    } else if (!previous && carried82 && asked.kind === 'correlation' && d.result?.mode === 'records') {
      carried82.chart = {
        ...d.chart
      };
    }
  }
  function safe84(raw, chart, method) {
    if (typeof raw !== 'string' || raw.length > 6000 || !/^\/(assay|study)\?/.test(raw) || /[#\\\u0000-\u001f]/.test(raw)) return;
    const url = new URL(raw, location.origin);
    if (url.origin !== location.origin) return;
    const p = url.searchParams,
      pair = chart.kind === 'correlation',
      assay = url.pathname === '/assay';
    const fields = (assay ? 'idx mode key matrix selected field a b level rows' : 'id tab model reverse71 by a b population gene').split(' ');
    fields.push(...(pair ? ['cx75', 'cy75'] : ['color72', 'cut72', 'lib72', 'find74']));
    for (const [k, v] of p) if (!fields.includes(k) || p.getAll(k).length !== 1 || !v || /[\u0000-\u001f]/.test(v)) return;
    const number = k => /^\d{1,9}$/.test(p.get(k) || '');
    if (assay) {
      if (!number('idx') || p.get('mode') !== 'contrast' || p.has('key') === p.has('matrix') || p.get('selected') !== (p.get('key') || p.get('matrix')) || !p.has('field') || !p.has('a') || !p.has('b') || p.get('a') === p.get('b')) return;
    } else {
      if (!number('id') || p.get('tab') !== 'genes' || pair) return;
      if (p.has('model') ? !/^[01]$/.test(p.get('reverse71')) : !p.has('by') || !number('a') || !number('b')) return;
    }
    if (pair) {
      if (!number('cx75') || !number('cy75') || p.get('cx75') === p.get('cy75')) return;
      if (method === 'Spearman') p.set('corr84', 'spearman');
    } else {
      if ((p.get('color72') || '') !== chart.metric || (p.get('lib72') || '') !== chart.library) return;
      if (chart.metric && Number(p.get('cut72')) !== Number(chart.cutoff)) return;
      if (chart.feature74 && p.get('find74') !== chart.feature74) return;
    }
    return url.pathname + url.search;
  }
  function recovery84(turns, j, node) {
    const {
        data: d,
        question
      } = turns[j],
      chart = d.chart;
    const pair = chart.kind === 'correlation';
    const rank = (chart.method === 'spearman' || /spearman|ρ|秩|rank/i.test(question)) && !/pearson|线性相关/i.test(question);
    const method = pair ? rank ? 'Spearman' : 'Pearson' : '';
    for (let i = j - 1; i >= 0; i--) {
      const old = turns[i].data;
      if (!same84(old.chart, chart) || old.result.mode !== 'records' || !old.view71) continue;
      const href = safe84(old.view71.url, chart, method);
      if (!href) continue;
      const link = document.createElement('a');
      link.className = 'replay84';
      link.href = href;
      link.textContent = 'Reopen and recalculate · ' + (method || 'Original comparison');
      const box = document.createElement('div');
      box.className = 'viewlink71';
      box.append(link);
      const answer = node.querySelector('.answer68');
      if (answer) {
        answer.textContent = 'These chart results have expired.';
        answer.after(box);
      } else node.append(box);
      return;
    }
  }
  function take82() {
    try {
      const raw = sessionStorage.getItem(handoff82);
      if (!raw) return;
      sessionStorage.removeItem(handoff82);
      if (location.pathname !== '/research' || location.search !== '?mode=research' || location.hash || performance.getEntriesByType('navigation')[0]?.type !== 'navigate' || raw.length > 8192) return;
      const x = JSON.parse(raw),
        age = Date.now() - x.at;
      if (!Number.isFinite(age) || age < 0 || age > 60000 || x.chat !== memory.active().id || !x.tab || x.tab !== sessionStorage.getItem('himohub.research81.tab') || typeof x.caption !== 'string' || !x.caption || x.caption.length > 650 || !chartKey82(x.chart)) return;
      return x;
    } catch {}
  }
  let carried82 = take82(),
    chip82 = null;
  // A follow-up can refine the active public gene or tissue view. The screen
  // selection itself stays intact, including all project and population filters.
  let refinement85 = null,
    revision85 = 0;
  function screen85() {
    return carried82 && carried82.chat === memory.active().id ? carried82.chart : window.View71?.snapshot();
  }
  function valid85(base, next) {
    if (!base || !next || base.kind !== next.kind || !chartKey82(base) || !chartKey82(next)) return false;
    if (!['gene', 'tissue', 'region', 'sections'].includes(base.kind) || !/^[A-Za-z0-9_.-]{1,64}$/.test(next.gene || '')) return false;
    const test = {
      ...next,
      gene: base.gene
    };
    if (base.kind === 'sections') {
      if (!['1', '5', '10', '25'].includes(next.floor)) return false;
      test.floor = base.floor;
    } else if (base.kind === 'gene') {
      if (next.category !== base.category && !['healthy', 'control'].includes(next.category)) return false;
      test.category = base.category;
      for (const key of ['reverse71', 'exclude87']) {
        if (base[key]) test[key] = base[key];else delete test[key];
      }
    } else {
      if (next.evidence85 !== undefined && next.evidence85 !== 'healthy') return false;
      if (base.evidence85) test.evidence85 = base.evidence85;else delete test.evidence85;
    }
    return chartKey82(test) === chartKey82(base);
  }
  function active82() {
    const base = screen85();
    if (refinement85 && refinement85.chat === memory.active().id && refinement85.key === chartKey82(base)) return refinement85.chart;
    return base;
  }
  function reset85() {
    revision85++;
    if (!refinement85) return;
    refinement85 = null;
    for (const row of document.querySelectorAll('.follow85')) row.remove();
    labelTurns82();
  }
  function notice85(form, mode, input) {
    if (!refinement85 || active82() !== refinement85.chart || mode.value !== 'research') return;
    const {
      chart
    } = refinement85;
    const label = document.createElement('strong'),
      back = document.createElement('button');
    const options = ['Follow-up', chart.gene];
    if (chart.kind === 'sections') options.push('Per side ≥ ' + chart.floor);
    if (chart.category === 'healthy' || chart.evidence85 === 'healthy') options.push('Healthy controls');else if (chart.category === 'control' && screen85()?.category !== 'control') options.push('Study controls');
    if (chart.exclude87) options.push('Excluding explicitly healthy controls');
    if (chart.reverse71) options.push('Reversed');else if (screen85()?.reverse71) options.push('Study order');
    label.textContent = options.join(' · ');
    back.textContent = 'Use chart';
    back.type = 'button';
    back.onclick = () => {
      reset85();
      input.focus();
    };
    const row = document.createElement('div');
    row.className = 'follow85';
    row.setAttribute('role', 'status');
    row.append(label, back);
    form.before(row);
  }
  function bind85(form, mode, input) {
    const update = () => {
      form.parentElement.querySelector('.follow85')?.remove();
      notice85(form, mode, input);
    };
    mode.addEventListener('change', update);
    update();
    return update;
  }
  function adopt85(base, chart) {
    if (!valid85(base, chart)) return;
    if (chartKey82(base) === chartKey82(chart)) {
      reset85();
      return;
    }
    refinement85 = {
      chat: memory.active().id,
      key: chartKey82(base),
      chart: {
        ...chart
      }
    };
    viewActions(v => v.update85());
  }
  function capture85(question, previous) {
    if (!previous && /^(?:(?:请|帮我|请帮我)?(?:再|重新)?(?:解释|解读|查看|分析|总结|回到|切回|恢复|看)(?:一下)?(?:当前|原来|原始|最初|屏幕上|现在|这张|这个)?的?(?:这张|这个)?(?:原图|图表?|页面|视图|屏幕)(?:上的?(?:结果|数据|内容))?|(?:原图|当前图表?|这张图|这个图|这个页面|当前屏幕)(?:的结果|说明了?什么|什么意思|呢)?|(?:please )?(?:explain|describe|interpret|show|summari[sz]e|use|return to|back to|go back to|revert to) (?:the )?(?:original|current|this|on-screen|visible) (?:chart|view|plot|screen|figure)(?: again)?|what does (?:the )?(?:this|current|original) (?:chart|view|plot|figure) (?:show|mean)|new topic|换个话题)[?？。!.！\s]*$/i.test(question)) reset85();
    return {
      key: chartKey82(screen85()),
      revision: revision85
    };
  }
  function accept85(request, data, previous) {
    if (previous || !request.key || request.revision !== revision85 || request.key !== chartKey82(screen85())) return;
    if (!data.chart || data.result.mode === 'scope') return;
    adopt85(screen85(), data.chart);
  }
  function handoff85(view) {
    if (!refinement85 || refinement85.chart !== active82() || refinement85.key !== chartKey82(view.chart)) return;
    // Only a reference to a completed turn. Do not copy questions or responses.
    const turns = memory.active().turns;
    for (let n = turns.length - 1; n >= 0; n--) if (chartKey82(turns[n].data.chart) === chartKey82(refinement85.chart)) return n + 1;
  }
  function resume85() {
    if (!carried82 || !Number.isInteger(carried82.turn85)) return;
    const data = memory.active().turns[carried82.turn85 - 1]?.data;
    if (data?.chart) adopt85(carried82.chart, data.chart);
    delete carried82.turn85;
  }
  document.addEventListener('screen85', reset85);
  document.addEventListener('scope82', () => {
    if (!carried82) reset85();
  });
  window.addEventListener('pagehide', reset85);
  function labelTurns82() {
    const key = chartKey82(active82());
    for (const feed of document.querySelectorAll('#hist37,#answer')) {
      for (const node of feed.querySelectorAll('[data-turn82]')) {
        const turn = memory.active().turns[Number(node.dataset.turn82)];
        const other = !!turn?.data?.chart && (!key || chartKey82(turn.data.chart) !== key);
        const source = node.querySelector('.earlier82');
        if (source) source.hidden = !other;
        const ask = node.querySelector('.ask68');
        if (ask) ask.hidden = other;
        const follow = node.querySelector('[data-follow82]');
        if (follow) follow.hidden = !other;
      }
    }
  }
  function forget82() {
    reset85();
    carried82 = null;
    chip82?.remove();
    chip82 = null;
    window.View71?.detach82?.();
    labelTurns82();
  }
  function bind82(form, q, mode, seed) {
    if (form.id !== 'rq') {
      const full = document.getElementById('full37');
      full?.addEventListener('click', ev => {
        if (ev.defaultPrevented || ev.button || ev.metaKey || ev.ctrlKey || ev.shiftKey || ev.altKey || mode.value !== 'research' || full.target && full.target !== '_self') return;
        const view = window.View71?.carry82?.();
        if (!view) return;
        ev.preventDefault();
        // Persist the active ID even for an empty chat. A URL seed cannot check Literature.
        memory.update({});
        try {
          const tab = sessionStorage.getItem('himohub.research81.tab');
          const raw = JSON.stringify({
            ...view,
            turn85: handoff85(view),
            tab,
            chat: memory.active().id,
            at: Date.now()
          });
          if (!tab || !chartKey82(view.chart) || memory.status() === 'memory' || !view.caption || view.caption.length > 650 || raw.length > 8192) throw Error();
          sessionStorage.setItem(handoff82, raw);
          location.assign('/research?mode=research');
        } catch {
          // A blocked tab store must not silently discard the selection.
          if (confirm('This chart cannot move to the full workspace. Open it without the chart?')) location.assign('/research');
        }
      });
      return;
    }
    if (seed || mode.value !== 'research') carried82 = null;
    if (!carried82) return;
    resume85();
    const row = chip82 = document.createElement('div');
    row.className = 'chart82';
    const label = document.createElement('strong');
    label.textContent = carried82.caption;
    const remove = document.createElement('button');
    remove.type = 'button';
    remove.textContent = 'Remove chart';
    remove.onclick = () => {
      forget82();
      q.focus();
    };
    row.append(label, remove);
    form.before(row);
    mode.addEventListener('change', () => {
      row.hidden = mode.value !== 'research';
    });
  }
  document.addEventListener('scope82', labelTurns82);
  // A cached history entry is not a fresh handoff from a chart.
  window.addEventListener('pagehide', () => {
    if (carried82) forget82();
  });
  const deny81 = new RegExp("(?:\\b(?:off[ -]?line|no (?:web|internet|network)|(?:local|database|hi[ ]?mohub|(?:on[ -]?)?platform) (?:data |results |evidence )?only)\\b|\\b(?:no|not|never|don'?t|do not|cannot|can'?t|won'?t|without|skip|avoid|disable|stop|exclude|omit|turn off|opt out of|refrain from)\\b.{0,54}\\b(?:web|internet|network|online|external|pubmed|europe ?pmc|papers?|publications?|articles?|literature|brows\\w*|search\\w*|look ?up|retriev\\w*)\\b|\\b(?:web|internet|network|online|external|pubmed|europe ?pmc|literature)(?: search| lookup)? (?:off|disabled|not needed)\\b|\\b(?:only|just|limit(?:ed)? to|stick to|stay (?:within|in)|solely)\\b.{0,24}\\b(?:hi[ ]?mohub|local|(?:this |the )?(?:database|platform)|internal|on[ -]?site)\\b|(?:\u4e0d(?!\u540c|\u8db3|\u4e00\u81f4|\u5747|\u7b49|\u5e73\u8861)|\u522b|\u65e0\u987b|\u65e0\u9700|\u514d\u53bb|\u8df3\u8fc7|\u7981\u6b62|\u5173\u95ed|\u505c\u7528|\u53d6\u6d88|\u7981\u7528|\u505c\u6b62|\u907f\u514d|\u62d2\u7edd|\u5207\u52ff|\u52ff|\u4e0d\u8981|\u4e0d\u7528|\u65e0).{0,20}(?:\u8054\u7f51|\u4e0a\u7f51|\u8fde\u7f51|\u5916\u7f51|\u7f51\u7edc|\u7f51\u9875|\u7ad9\u5916|\u5916\u90e8|\u5728\u7ebf|\u6587\u732e|\u8bba\u6587|\u68c0\u7d22|\u641c\u7d22|\u67e5\u7f51|pubmed|europe ?pmc)|(?:\u4ec5[\u9650\u7528\u770b\u67e5]?|\u53ea(?:\u9700|\u7528|\u67e5|\u770b|\u60f3|\u5728|\u4ece|\u8981|\u6839\u636e|\u8003\u8651|\u57fa\u4e8e|\u4f7f\u7528|\u4f9d\u8d56|\u53c2\u8003|\u5206\u6790)|\u9650\u4e8e|\u9650\u5b9a\u5728).{0,14}(?:\u672c\u5730|\u672c\u5e93|\u672c\u7ad9|\u672c\u5e73\u53f0|\u7ad9\u5185|\u672c\u6570\u636e\u5e93|\u6570\u636e\u5e93|\u5e73\u53f0\u5185|\u5df2\u6709\u6570\u636e|\u73b0\u6709\u6570\u636e|\u672c\u8eab\u6570\u636e|hi[ ]?mohub|\u5f53\u524d\u6570\u636e\u5e93|\u5f53\u524d\u5e73\u53f0|\u5f53\u524d\u56fe|\u5e93\u5185)|(?:\u79bb\u7ebf|\u65ad\u7f51|(?:\u8054\u7f51|\u7f51\u7edc|\u5728\u7ebf|\u6587\u732e|\u8bba\u6587|pubmed)(?:\u68c0\u7d22|\u641c\u7d22|\u67e5\u8be2)?(?:\u6a21\u5f0f)?(?:\u5173\u6389|\u5173\u95ed|\u53d6\u6d88|\u505c\u7528|\u7981\u7528|\u4e0d\u8981|\u4e0d\u7528|\u4e0d\u9700\u8981)))", 'i');
  const request81 = new RegExp("(?:^|[\uff0c\u3002\uff01\uff1f,;.!?\uff1b:\\n])\\s*(?:(?:please|can you|could you|would you|please also|also|then|now)\\s+){0,3}(?:search|look up|find|retrieve|check|consult|browse|query|fetch)\\b[^?.!;\\n]{0,55}\\b(?:papers?|pubmed|literature|publications?|articles?|europe ?pmc|the web|online)\\b|(?:^|[\uff0c\u3002\uff01\uff1f,;.!?\uff1b:\\n])\\s*(?:(?:\u8bf7|\u5e2e\u6211|\u9ebb\u70e6|\u518d|\u4e5f|\u540c\u65f6|\u80fd\u5426|\u53ef\u4ee5|\u7ee7\u7eed|\u53e6\u5916|\u73b0\u5728|\u5e76|\u7528|\u53bb|\u5728|\u4e00\u4e0b|\u987a\u4fbf)){0,6}(?:(?:\u67e5|\u627e|\u641c|\u68c0\u7d22|\u67e5\u8be2|\u641c\u7d22|\u8c03\u9605|\u67e5\u9605)[^\u3002\uff1f\uff01\uff1b\\n]{0,40}(?:\u6587\u732e|\u8bba\u6587|pubmed|europe ?pmc)|(?:\u8054\u7f51|\u4e0a\u7f51|\u5728\u7ebf|pubmed|europe ?pmc)(?:\u53bb|\u5e2e\u6211|\u4e2d|\u4e0a)?(?:\u67e5|\u627e|\u641c|\u68c0\u7d22|\u67e5\u8be2|\u641c\u7d22|\u8c03\u9605|\u67e5\u9605)|(?:\u6587\u732e|\u8bba\u6587)(?:\u68c0\u7d22|\u641c\u7d22|\u67e5\u8be2))", 'i');
  const clean81 = q => q.normalize('NFKC').replace(/[’‘ʼ]/g, "'").replace(/\s+/g, ' ');
  const toolbar = '<nav class="bar66" aria-label="Research conversations">' + '<select data-chats aria-label="Chat history"></select><button type="button" data-new>+ New chat</button>' + '<details class="clear66"><summary>Clear</summary><div><button type="button" data-remove>Clear chat</button>' + '<button type="button" data-all>Clear all chats</button></div></details>' + '<span data-count></span></nav>';
  const atTurn = (feed, scroll) => {
    const el = feed.lastElementChild;
    if (el && scroll.clientHeight) scroll.scrollTop += el.getBoundingClientRect().top - scroll.getBoundingClientRect().top - 8;else scroll.scrollTop = 0;
  };
  function viewActions(fn) {
    for (const v of views) fn(v);
  }
  function cancel() {
    const job = pending;
    if (!job) return;
    pending = null;
    job.ctl.abort();
    memory.update({
      draft: job.q
    });
    refresh();
  }
  function change(fn) {
    keep308();
    if (pending) cancel();
    if (carried82) forget82();
    fn();
    const live = new Set(memory.list().map(c => c.id));
    for (const id of marks308.keys()) if (!live.has(id)) marks308.delete(id);
    refresh();
  }
  function refresh() {
    viewActions(v => v.restore());
  }
  function card(q, num) {
    const el = document.createElement('article');
    el.className = 'turn66';
    const title = document.createElement(q.length > 260 ? 'details' : 'div');
    title.className = 'question66';
    const label = document.createElement(q.length > 260 ? 'summary' : 'span');
    label.textContent = num + '. ' + (q.length > 260 ? q.slice(0, 136) + '…' : q);
    title.append(label);
    if (q.length > 260) {
      const rest = document.createElement('p');
      rest.textContent = q;
      title.append(rest);
    }
    el.append(title, document.createElement('div'));
    return el;
  }
  // This index is ephemeral. No drafts, tokens, URLs, uploads or other conversations.
  function search142(turns) {
    return turns.map(({
      question,
      data: d
    }, i) => {
      const sources = new Set();
      const list = x => Array.isArray(x) ? x : [];
      const keep = x => {
        if (typeof x === 'string' && x.trim()) sources.add(x.trim());
      };
      for (const r of list(d.records)) {
        keep(r?.title);
        keep(r?.project);
        keep(r?.accession);
        for (const m of list(r?.models)) keep(m?.project);
      }
      for (const r of list(d.result.evidence)) keep(r?.label);
      for (const r of list(d.literature?.items)) {
        keep(r?.title);
        keep(r?.doi);
        keep(r?.pmid);
      }
      for (const r of list(d.panel132?.rows)) {
        keep(r?.protein?.study);
        keep(r?.protein?.doi);
        keep(r?.spatial?.project);
      }
      const idx = list(d.select123?.columns).indexOf('project');
      if (idx >= 0) for (const row of list(d.select123.values)) keep(row?.[idx]);
      for (const r of d.classes140?.projects || []) keep(r.project);
      if (d.overlap147) {
        for (const value of Object.values(d.overlap147.scope || {})) keep(value);
        for (const g of d.overlap147.groups || []) for (const r of g.projects || []) keep(r.project);
      }
      for (const r of d.classes140?.classes || []) {
        keep(r.name);
        keep(r.label);
      }
      for (const r of d.models140?.rows || []) {
        keep(r.project);
        keep(r.tissue);
        keep(r.label);
      }
      const fields = [question, d.result.answer, ...sources];
      return {
        i,
        fields,
        keys: fields.map(norm142)
      };
    }).reverse();
  }
  const norm142 = x => x.normalize('NFKC').replace(/\s+/gu, ' ').trim().toLowerCase();
  function finder142(nav, feed, scroll) {
    function button(label = '') {
      const b = document.createElement('button');
      b.type = 'button';
      b.textContent = label;
      return b;
    }
    const start = button('Find');
    start.dataset.find142 = '';
    start.setAttribute('aria-label', 'Find in chat');
    start.title = 'Find in chat';
    nav.querySelector('[data-new]').after(start);
    const bar = document.createElement('div');
    bar.className = 'find142';
    bar.hidden = true;
    bar.setAttribute('role', 'search');
    const query = document.createElement('input');
    query.type = 'search';
    query.autocomplete = 'off';
    query.spellcheck = false;
    query.maxLength = 180;
    query.setAttribute('aria-label', 'Find in chat');
    const status = document.createElement('output');
    status.setAttribute('aria-live', 'polite');
    const back = button(),
      done = button();
    bar.append(back, query, status, done);
    scroll.before(bar);
    let state = null,
      drawCard = null;
    function close(focus = true) {
      if (!state) return;
      const {
        nodes,
        offset
      } = state;
      state = null;
      query.value = '';
      status.textContent = '';
      bar.hidden = true;
      nav.hidden = false;
      feed.replaceChildren(nodes);
      labelTurns82();
      scroll.scrollTop = offset;
      if (focus) start.focus({
        preventScroll: true
      });
    }
    function show(j, silent = false) {
      if (!state || pending || !drawCard) return;
      state.selected = j;
      state.where = scroll.scrollTop;
      query.hidden = true;
      back.hidden = false;
      status.textContent = '#' + (j + 1) + ' / ' + state.index.length;
      const article = drawCard(j);
      feed.replaceChildren(article);
      labelTurns82();
      scroll.scrollTop = 0;
      if (!silent) back.focus({
        preventScroll: true
      });
    }
    function matches(restore = false) {
      if (!state) return;
      const term = norm142(query.value);
      const direct = /^#\s*([0-9]{1,3})$/.exec(term);
      const results = document.createElement('div');
      results.className = 'hits142';
      query.hidden = false;
      back.hidden = true;
      const prev = state.selected;
      state.selected = null;
      for (const {
        i,
        fields,
        keys
      } of state.index) {
        if (direct && Number(direct[1]) !== i + 1) continue;
        const which = direct || !term ? 0 : keys.findIndex(x => x.includes(term));
        if (which < 0) continue;
        const row = button(),
          q = document.createElement('strong'),
          desc = document.createElement('span');
        row.dataset.hit142 = String(i + 1);
        // Keep the matched text visible even in long pasted questions and study titles.
        const excerpt = k => {
          const clean = fields[k].normalize('NFKC').replace(/\s+/gu, ' ').trim();
          const pos = Math.max(0, (which === k ? keys[k].indexOf(term) : 0) - 12);
          return (pos ? '…' : '') + clean.slice(pos, pos + 140) + (pos + 140 < clean.length ? '…' : '');
        };
        q.textContent = '#' + (i + 1) + '  ' + excerpt(0);
        desc.textContent = (which > 1 ? 'Source · ' : '') + excerpt(which || 1);
        row.append(q, desc);
        row.onclick = () => show(i);
        results.append(row);
      }
      const n = results.childElementCount;
      status.textContent = n + ' / ' + state.index.length;
      if (!n) results.textContent = 'No matches in this chat.';
      feed.replaceChildren(results);
      scroll.scrollTop = restore ? state.where : 0;
      if (restore) {
        const last = results.querySelector('[data-hit142="' + (prev + 1) + '"]');
        (last || query).focus({
          preventScroll: true
        });
      }
    }
    start.onclick = jump => {
      if (state || pending || !drawCard || !memory.active().turns.length) return;
      const turns = memory.active().turns;
      const nodes = document.createDocumentFragment();
      state = {
        index: search142(turns),
        nodes,
        offset: scroll.scrollTop
      };
      nodes.append(...feed.childNodes);
      query.placeholder = 'Question, gene, study or #turn';
      done.textContent = 'Back to chat';
      back.textContent = 'Results';
      nav.hidden = true;
      bar.hidden = false;
      if (Number.isInteger(jump)) {
        show(jump, true);
        return;
      }
      matches();
      query.focus();
    };
    back.onclick = () => matches(true);
    done.onclick = () => close();
    query.oninput = () => matches();
    query.onkeydown = e => {
      if (e.isComposing || e.keyCode === 229 || state?.selected != null) return;
      const first = feed.querySelector('[data-hit142]');
      if (!first) return;
      if (e.key === 'Enter') {
        e.preventDefault();
        first.click();
      }
      if (e.key === 'ArrowDown') {
        e.preventDefault();
        first.focus();
      }
    };
    scroll.parentElement.addEventListener('keydown', ev => {
      if (!state || ev.isComposing || ev.defaultPrevented) return;
      if (ev.key === 'Escape') {
        ev.preventDefault();
        ev.stopPropagation();
        if (state.selected != null) matches(true);else close();
      } else if (ev.target.matches('[data-hit142]') && ['ArrowDown', 'ArrowUp'].includes(ev.key)) {
        ev.preventDefault();
        if (ev.key === 'ArrowDown') ev.target.nextElementSibling?.focus();else (ev.target.previousElementSibling || query).focus();
      }
    });
    function sync() {
      start.hidden = !drawCard || !!pending || memory.active().turns.length < 2;
    }
    return {
      close,
      sync,
      resume: j => start.onclick(j),
      selected: () => state?.selected != null,
      bind(fn) {
        drawCard = fn;
        sync();
      }
    };
  }
  // Show only actions supported by this completed result. The server resolves
  // every prompt from its own public data and the conversation's questions.
  function quick198(node, d) {
    if (d.chart || d.compact || d.result.mode !== 'records' || d.literature?.status !== 'off') return;
    const reply = node.querySelector('.reply65'),
      rec = d.records?.[0];
    if (!reply || !rec) return;
    const tr = (en, zh) => d.scope.zh ? zh : en;
    const legacy = reply.querySelector('button[data-ask]');
    const options = [];
    const add = (key, label, prompt) => options.push({
      key,
      label,
      prompt
    });
    if (d.version === 'HiMOAgent 178' && rec.unit === 'profiles' && rec.measured > 0 && d.scope.diseases?.length === 1) {
      add('matched', 'Cases vs healthy', tr('Compare cases and healthy controls', '比较病例和健康对照'));
    } else if (rec.arm === 'matched' && rec.summary186?.ids?.length) {
      add('donor', 'Donor counts', tr('How many donors are involved?', '涉及多少位供者？'));
    } else if (rec.arm === 'matched' && rec.summary193?.projects?.length) {
      const s = rec.summary193;
      const groups = s.projects.flatMap(v => [v.case, v.healthy]);
      if (!groups.some(g => g?.qualified_donors >= 3)) legacy?.remove();
      if (!groups.some(g => g?.donors)) return;
      if (s.minimum === 1) {
        add('min20', '≥20 profiles per donor', tr('At least 20 profiles per donor?', '每位供者至少 20 条表达谱呢？'));
      } else {
        add('min1', '≥1 profile per donor', tr('At least 1 profile per donor?', '每位供者至少 1 条表达谱呢？'));
      }
    } else if (d.memory?.intent === 'partners' && rec.kind === 'Gene correlations' && d.records[1]?.partner) {
      const name = d.records[1].partner;
      add('robust', name + ' stability', tr('Is the first result robust?', '第一个结果稳健吗？'));
    } else if (d.version === 'HiMOAgent 182' && d.corr165?.groups?.length && d.scope.diseases?.length === 1) {
      add('rerank', 'Re-rank by source', tr('How does its ranking change after removing one source at a time?', '逐一剔除来源后排名如何？'));
    }
    if (!options.length) return;
    const area = document.createElement('div');
    area.className = 'actions82 ask68';
    area.dataset.quick198 = 'yes';
    if (legacy?.parentNode) {
      legacy.classList.remove('ask68');
      legacy.title = d.result.follow;
      if (rec.summary193) {
        legacy.textContent = 'Double-positive donors';
        area.append(legacy);
      }
    }
    for (const {
      key,
      label,
      prompt
    } of options) {
      const b = document.createElement('button');
      b.type = 'button';
      b.dataset.next198 = key;
      b.textContent = label;
      b.title = prompt;
      b.onclick = () => b.dispatchEvent(new CustomEvent('ask68', {
        bubbles: true,
        detail: prompt
      }));
      area.append(b);
    }
    if (legacy?.parentNode && !rec.summary193) area.append(legacy);
    reply.querySelector('.answer68').after(area);
  }
  // Bookmark the visible answer block, even when its line wrapping changes.
  function bookmark299(feed, scroll) {
    const y = scroll.scrollTop;
    if (!y || !scroll.clientHeight || feed.hidden) return () => {
      scroll.scrollTop = y;
    };
    const top = scroll.getBoundingClientRect().top;
    const visible = node => {
      const r = node.getBoundingClientRect();
      return r.height > 0 && r.bottom > top + 8;
    };
    let anchor = Array.from(feed.children).find(visible);
    if (!anchor) return () => {
      scroll.scrollTop = y;
    };
    // Stop before descending into large charts or tables.
    for (let i = 0; i < 6 && anchor.childElementCount <= 32; i++) {
      if (anchor.matches('details:not([open]),button,table,svg,canvas')) break;
      const child = Array.from(anchor.children).find(visible);
      if (!child) break;
      anchor = child;
    }
    const offset = anchor.getBoundingClientRect().top - top;
    return () => {
      if (anchor.isConnected) scroll.scrollTop += anchor.getBoundingClientRect().top - scroll.getBoundingClientRect().top - offset;
    };
  }
  function reveal299(feed, scroll) {
    // Only an explicit summary activation can move the reading pane. Keep focus
    // on the native control and leave the document, draft and chat state alone.
    feed.addEventListener('click', event => {
      const head = event.target.closest?.('.evidence68>summary,.rest82>summary');
      if (!head || event.defaultPrevented || head.parentElement.open) return;
      const details = head.parentElement;
      requestAnimationFrame(() => {
        if (!details.open || !feed.contains(details) || !scroll.clientHeight) return;
        const row = details.querySelector('.extra68,.facts68>div');
        if (!row) return;
        const frame = scroll.getBoundingClientRect();
        const space = head.getBoundingClientRect().top - frame.top - 6;
        const missing = row.getBoundingClientRect().bottom - frame.bottom + 8;
        if (space > 0 && missing > 0) scroll.scrollTop += Math.ceil(Math.min(space, missing));
      });
    });
  }
  function attach({
    form,
    q,
    mode,
    feed,
    scroll,
    legacy,
    suggest,
    run,
    seed
  }) {
    reveal299(feed, scroll);
    bind82(form, q, mode, seed);
    const update85 = bind85(form, mode, q);
    scroll.insertAdjacentHTML('beforebegin', toolbar);
    const nav = scroll.previousElementSibling,
      select = nav.querySelector('[data-chats]'),
      counter = nav.querySelector('[data-count]');
    const online = form.elements.online,
      menu = nav.querySelector('details');
    online.autocomplete = 'off';
    online.title = 'Search publications with public keywords for this chat';
    function setLiterature81(value) {
      memory.update({
        online: value,
        optIn81: value
      });
      online.checked = value;
      viewActions(other => {
        if (other !== v) other.mirror();
      });
    }
    if (form.id === 'rq') {
      const box = scroll.parentElement,
        grow = document.createElement('button');
      grow.type = 'button';
      grow.className = 'grow66';
      grow.title = 'Expand research workspace';
      grow.setAttribute('aria-label', grow.title);
      grow.setAttribute('aria-pressed', 'false');
      grow.innerHTML = '<svg width="18" height="18" viewBox="0 0 18 18" fill="none" stroke="currentColor" stroke-width="1.6" aria-hidden="true"><path d="M2 7V2H7M11 2H16V7M16 11V16H11M7 16H2V11"/></svg>';
      function expand(b) {
        const restore = bookmark299(feed, scroll);
        box.classList.toggle('full66', b);
        grow.setAttribute('aria-pressed', String(b));
        grow.title = b ? 'Restore workspace' : 'Expand research workspace';
        grow.setAttribute('aria-label', grow.title);
        count();
        restore();
      }
      grow.onclick = () => expand(!box.classList.contains('full66'));
      document.addEventListener('keydown', ev => {
        if (ev.key === 'Escape' && box.classList.contains('full66')) expand(false);
      });
      counter.before(grow);
    }
    q.setAttribute('aria-label', 'Research question');
    const stop = document.createElement('button');
    stop.type = 'button';
    stop.textContent = 'Stop';
    stop.hidden = true;
    stop.onclick = cancel;
    run.after(stop);
    const tools = document.createElement('details'),
      summary = document.createElement('summary');
    tools.className = 'mode68';
    summary.textContent = 'Tools';
    tools.append(summary);
    const wrap = document.createElement('div');
    tools.append(wrap);
    if (form.id === 'rq') {
      wrap.append(mode.parentElement);
      form.append(tools);
    } else {
      wrap.append(mode);
      form.append(tools);
      q.rows = 2;
      mode.options[3].textContent = 'Study evidence';
      mode.options[4].textContent = 'Evidence tables';
    }
    document.addEventListener('click', ev => {
      if (!tools.contains(ev.target)) tools.open = false;
    });
    tools.addEventListener('keydown', ev => {
      if (ev.key === 'Escape') {
        tools.open = false;
        summary.focus();
        ev.stopPropagation();
      }
    });
    feed.addEventListener('ask68', ev => {
      if (pending || !research()) return;
      const card = ev.target.closest?.('.turn66');
      if (ev.target.closest?.('[data-quick198],[data-ask]') && card !== feed.lastElementChild) return;
      if (q.value.trim() || memory.active().draft?.trim()) {
        q.focus();
        return;
      }
      if (!example('research', ev.detail)) return;
      form.requestSubmit();
    });
    const limit = document.createElement('span');
    limit.className = 'len66';
    q.before(limit);
    let current = mode.value,
      legacyDraft = mode.value === 'research' ? '' : q.value;
    const research = () => mode.value === 'research';
    function count() {
      const n = memory.active().turns.length,
        s = memory.status();
      counter.textContent = n + ' / 100 turns · ' + (s === 'session' ? 'This tab' : s === 'compact' ? 'Older replies shortened' : 'This page only');
      counter.title = 'Up to 10 chats in this tab. At the limit the oldest messages or chats expire. Use Clear to delete them.';
      counter.hidden = n < 90 && s === 'session';
      select.hidden = memory.list().length < 2;
      menu.hidden = !n && !q.value && select.hidden;
      const show = q.value.length >= Math.min(240, q.maxLength);
      limit.textContent = show ? q.value.length.toLocaleString() + ' / ' + q.maxLength.toLocaleString() : '';
      q.setCustomValidity(q.value.length > q.maxLength ? 'Shorten this question or select Ask HiMOAgent.' : '');
      if (q.clientWidth) {
        q.style.height = 'auto';
        q.style.height = q.scrollHeight + 3 + 'px';
      }
    }
    function controls() {
      finder.close(false);
      finder.sync();
      const active = memory.active(),
        is = research();
      nav.hidden = feed.hidden = !is;
      legacy.hidden = is;
      online.parentElement.hidden = !is;
      q.maxLength = is ? 12000 : 440;
      q.placeholder = is ? active.turns.length ? 'Ask a follow-up' : form.id === 'rq' && window.Entry346 ? window.Entry346.placeholder() : 'Ask about a gene, disease, program or study' : 'Enter a lookup question';
      stop.hidden = !is || !pending;
      run.hidden = !stop.hidden;
      if (is) run.disabled = !!pending;
      mode.disabled = !!pending;
      q.readOnly = !!pending && is;
      online.disabled = !!pending;
      if (suggest) suggest.hidden = !!pending || !is || !!active.turns.length;
      menu.open = false;
      tools.open = false;
      summary.textContent = is ? 'Tools' : mode.selectedOptions[0].text;
      if (form.id !== 'rq') document.getElementById('topic37').hidden = !!active.turns.length || !document.getElementById('topic37').textContent;
      select.replaceChildren(...memory.list().map(c => new Option(c.title, c.id, false, c.id === active.id)));
      count();
    }
    const finder = finder142(nav, feed, scroll);
    const panel149 = form.closest('#panel37');
    const reader = reader308(form, feed, scroll, finder, research);
    if (form.id === 'rq' && (seed?.draft != null || carried82)) marks308.delete(memory.active().id);
    let deferred149 = false;
    function render() {
      finder.close(false);
      finder.bind(null);
      const turns = memory.active().turns;
      feed.replaceChildren();
      // Mirror the draft and controls immediately, create result cards on first open.
      // A send owned by this view must keep its output node even while hidden.
      deferred149 = !!panel149?.hidden && research() && pending?.owner !== v;
      if (!research() || deferred149) return;
      let first = turns.length;
      const more = document.createElement('button');
      more.type = 'button';
      more.textContent = 'Show earlier messages';
      function drawCard(j) {
        const t = turns[j],
          a = card(t.question, j + 1);
        a.dataset.index308 = j;
        a.dataset.size308 = turns.length;
        try {
          HiMOResearch.render(a.lastChild, t.question, t.data, j !== turns.length - 1 || !!pending);
        } catch {
          a.lastChild.textContent = t.data.result.answer;
        }
        if (!pending && j === turns.length - 1) {
          quick198(a, t.data);
          if (form.id === 'rq') window.Entry346?.follow(a, t);
        }
        const stale84 = expired84(t.data);
        if (stale84) recovery84(turns, j, a);
        if (t.data.chart && !stale84) {
          a.dataset.turn82 = String(j);
          const old = document.createElement('span');
          old.className = 'earlier82';
          old.textContent = 'Earlier chart' + (t.data.view71?.label ? ' · ' + t.data.view71.label : '');
          a.querySelector('.question66 summary, .question66>span').prepend(old);
        }
        const foot = a.querySelector('.foot65');
        if (!stale84 && foot && (j !== turns.length - 1 || t.data.chart)) {
          const follow = document.createElement('button'),
            zh = t.data.scope.zh;
          follow.type = 'button';
          follow.textContent = 'Follow up on turn ' + (j + 1);
          follow.disabled = !!pending;
          follow.onclick = () => {
            finder.close(false);
            const prefix = zh ? '回到第 ' + (j + 1) + ' 轮，' : 'Back to turn ' + (j + 1) + ', ';
            q.value = prefix + q.value.replace(/^(回到第 \d+ 轮，|Back to turn \d+, )/, '');
            input();
            q.focus();
            q.setSelectionRange(q.value.length, q.value.length);
          };
          if (j === turns.length - 1) follow.dataset.follow82 = '';
          foot.prepend(follow);
        }
        return a;
      }
      finder.bind(drawCard);
      function draw() {
        const cursor = first,
          base = Math.max(0, cursor - 10),
          prior = scroll.scrollHeight;
        const list = document.createDocumentFragment();
        for (let j = base; j < cursor; j++) list.append(drawCard(j));
        more.remove();
        feed.prepend(list);
        first = base;
        labelTurns82();
        if (first) feed.prepend(more);
        if (cursor < turns.length) scroll.scrollTop += scroll.scrollHeight - prior;
      }
      more.onclick = draw;
      draw();
      if (pending) {
        const a = card(pending.q, turns.length + 1);
        feed.append(a);
        a.lastChild.textContent = 'Research in progress…';
        if (pending.owner === v) a.lastChild.replaceWith(pending.output);
      }
      atTurn(feed, scroll);
      reader.resume();
    }
    function restore() {
      if (research()) {
        online.checked = memory.active().online;
        q.value = memory.active().draft;
      }
      controls();
      render();
    }
    function sync() {
      if (current !== mode.value) {
        if (current !== 'research') legacyDraft = q.value;
        current = mode.value;
        q.value = research() ? memory.active().draft : legacyDraft;
        if (research()) render();
      }
      controls();
    }
    function input() {
      count();
      if (!research() || pending) return;
      memory.update({
        draft: q.value
      });
      viewActions(other => {
        if (other !== v) other.mirror();
      });
    }
    function mirror() {
      online.checked = memory.active().online;
      if (research()) {
        q.value = memory.active().draft;
        count();
      }
    }
    function example(value, text) {
      if (pending) return false;
      mode.value = value;
      sync();
      q.value = text;
      input();
      q.focus();
      return true;
    }
    async function send() {
      const question = q.value.trim();
      if (!question || pending || !research()) return;
      input();
      const clean = clean81(question),
        denied = deny81.test(clean);
      if (denied && memory.active().online) setLiterature81(false);
      const queryOnline = !denied && (request81.test(clean) || memory.active().online);
      const job = pending = {
        owner: v,
        q: question,
        ctl: new AbortController(),
        output: document.createElement('div')
      };
      // An explicit follow-up uses its original public selection, even after navigation.
      const previous = question.match(/^(?:回到第\s*(\d+)\s*轮，|Back to turn (\d+), )/i);
      const request85 = capture85(question, previous);
      const chart = previous ? memory.active().turns[Number(previous[1] || previous[2]) - 1]?.data?.chart : active82();
      const id = memory.active().id;
      // Keep conversation positions stable. Public view results only apply to their
      // identical selection, or to a deliberate follow-up at that turn.
      const exact82 = !previous && chartKey82(chart);
      const history = memory.history(question).map((row, i) => {
        if (exact82 && chartKey82(memory.active().turns[i]?.data?.chart) === exact82) return row;
        if (!memory.active().turns[i]?.data?.chart || previous && Number(previous[1] || previous[2]) === i + 1) return row;
        return {
          question: 'New topic',
          scope: {},
          reset: true
        };
      });
      refresh();
      try {
        const data = await HiMOResearch.run(job.output, question, queryOnline, job.ctl.signal, history, request265(chart, previous));
        if (job !== pending || memory.active().id !== id) return;
        pending = null;
        if (data.result.mode === 'scope') {
          memory.update({
            draft: ''
          });
          viewActions(other => {
            if (other !== v) other.restore();else {
              other.mirror();
              other.controls();
            }
          });
          atTurn(feed, scroll);
          return;
        }
        finish84(data, chart, previous);
        marks308.delete(id);
        memory.add(question, data);
        accept85(request85, data, previous);
        refresh();
        if (!form.closest('[hidden]') && innerWidth > 760) q.focus({
          preventScroll: true
        });
      } catch (err) {
        if (job !== pending) return;
        pending = null;
        viewActions(other => other === v ? other.controls() : other.restore());
        const status = job.output.querySelector('.state65') || job.output;
        status.textContent = err.message || 'Research request failed.';
      }
    }
    const v = {
      remember: reader.remember,
      restore,
      mirror,
      controls,
      sync,
      send,
      example,
      update85,
      show() {
        count();
        if (deferred149) render();else atTurn(feed, scroll);
      }
    };
    views.push(v);
    nav.querySelector('[data-new]').onclick = () => {
      if (memory.list().length >= 10 && !confirm('Starting a new chat will remove the oldest of 10 chats. Continue?')) return;
      change(() => memory.newChat());
      q.focus();
    };
    nav.querySelector('[data-remove]').onclick = () => {
      menu.open = false;
      if (confirm('Delete this conversation and its draft?')) change(() => memory.remove(memory.active().id));
    };
    nav.querySelector('[data-all]').onclick = () => {
      menu.open = false;
      if (confirm('Delete all HiMOAgent chats and drafts in this tab?')) change(() => memory.clearAll());
    };
    select.onchange = () => {
      const id = select.value;
      change(() => memory.open(id));
    };
    document.addEventListener('click', ev => {
      if (!menu.contains(ev.target)) menu.open = false;
    });
    q.addEventListener('keydown', ev => {
      if (ev.key === 'Enter' && !ev.shiftKey && !ev.isComposing && ev.keyCode !== 229) {
        ev.preventDefault();
        if (!pending) form.requestSubmit();
      }
    });
    mode.addEventListener('change', sync);
    online.addEventListener('change', () => setLiterature81(online.checked));
    q.addEventListener('input', input);
    if (seed && research()) {
      // A shared URL may supply a draft but cannot grant an online permission.
      memory.update({
        draft: seed.draft,
        ...(seed.online === false ? {
          online: false
        } : {})
      });
    }
    restore();
    if (seed && research()) input();
    return v;
  }
  window.addEventListener('pagehide', () => {
    keep308();
    save308();
    if (pending) {
      pending.ctl.abort();
      pending = null;
    }
  });
  window.addEventListener('pageshow', ev => {
    if (ev.persisted) {
      load308();
      refresh();
    }
  });
  return {
    attach
  };
})();
