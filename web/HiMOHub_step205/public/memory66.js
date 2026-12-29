'use strict';

// Tab-local completed research turns. The server receives only history(), never cached evidence cards.
window.Memory66 = (() => {
  const KEY = 'himohub.research66.chats',
    INPUT = 'himohub.research66.input';
  const CHATS = 10,
    TURNS = 100,
    MAX_WIRE = 256 * 1024,
    encoder = new TextEncoder();
  const size = x => encoder.encode(JSON.stringify(x)).length;
  const text = (x, n) => typeof x === 'string' ? x.slice(0, n).replace(/[\ud800-\udfff]/gu, '\ufffd') : '';
  const brief = (x, n) => x.length <= n ? x : text(x, Math.floor(n * .7)) + '…' + text(x.slice(-Math.floor(n * .29)), n);
  const title = q => text(q.trim().replace(/\s+/g, ' '), 52);
  const fresh = () => ({
    id: Date.now().toString(36) + '-' + Math.random().toString(36).slice(2),
    title: 'New chat',
    turns: [],
    draft: '',
    online: false
  });
  let chats = [],
    storage,
    state;
  const active = () => chats[0];
  const used = c => c.turns.length > 0 || !!c.draft.trim();
  const list = () => chats.map(c => ({
    id: c.id,
    title: c.turns.length ? c.title : title(c.draft) || c.title,
    count: c.turns.length
  }));
  function scopeOf(s) {
    const scope = {};
    for (const key of ['genes', 'probes', 'accessions', 'diseases', 'programs', 'populations']) if (Array.isArray(s[key])) scope[key] = s[key].slice(0, 3).map(v => text(v, 160)).filter(Boolean);
    for (const key of ['zh', 'overview', 'spatial', 'methyl', 'marker', 'design']) if (typeof s[key] === 'boolean') scope[key] = s[key];
    return scope;
  }
  function row({
    question,
    data
  }) {
    const a = data.result,
      d = a.design || {};
    return {
      question: text(question, 12000),
      answer: text(a.answer, 4096),
      scope: scopeOf(data.scope),
      hypothesis: text(d.hypothesis, 1024),
      test: text(d.test, 1024),
      validation: text(d.validation, 1024),
      reset: data.memory?.reset === true
    };
  }
  // Preserve the literal question. A tab-local key identifies the chosen turn
  // across shifts, chat switches, compact snapshots and reloads. Never send it.
  const prefix202 = /^\s*(?:回到第\s*(\d{1,3})\s*轮|Back to turn\s+(\d{1,3}))\s*[,，:：]\s*/i;
  function fields202(t) {
    const f = {};
    if (t.key202) f.key202 = t.key202;
    if (Object.hasOwn(t, 'link202')) f.link202 = t.link202;
    return f;
  }
  function bind202(turns, t, i, old = false) {
    const hit = prefix202.exec(t.question);
    if (!hit || Object.hasOwn(t, 'link202')) return;
    const raw = Number(hit[1] || hit[2]),
      m = t.data.memory;
    let target = raw;
    // Older clients already moved from_turn as the window shifted. For
    // unflagged branches require agreement with history length at creation.
    if (old) {
      target = m?.from_turn;
      const n = m?.available;
      if (!m?.branch151 && !(Number.isInteger(n) && n >= i && n <= TURNS && n - i === raw - target)) {
        t.link202 = null;
        return;
      }
    }
    if (!Number.isInteger(target) || target < 1 || target > raw || target > i || raw > TURNS) {
      t.link202 = null;
      return;
    }
    const parent = turns[target - 1];
    if (!parent.key202) {
      parent.key202 = fresh().id;
      // A previous lossless snapshot may predate this first reference.
      cached125.delete(parent);
    }
    t.link202 = {
      key: parent.key202,
      raw,
      distance: i + 1 - target
    };
  }
  function renumber202(rows) {
    const turns = active().turns,
      keys = new Map(),
      expired = new Set();
    turns.forEach((t, i) => {
      if (t.key202) keys.set(t.key202, keys.has(t.key202) ? null : i + 1);
    });
    turns.forEach((t, i) => {
      const hit = prefix202.exec(t.question),
        m = t.data.memory;
      const reset = () => {
        rows[i] = {
          question: 'New topic',
          reset: true,
          scope: {}
        };
        expired.add(i + 1);
      };
      if (!hit) {
        if (!m?.reset && expired.has(m?.from_turn)) reset();
        return;
      }
      const link = t.link202,
        target = keys.get(link?.key);
      if (!Number.isInteger(target) || target > i || target < 1 || expired.has(target) || !link || link.raw !== Number(hit[1] || hit[2]) || link.distance !== i + 1 - target) {
        reset();
        return;
      }
      rows[i].question = hit[0].replace(/[0-9]+/, String(target)) + rows[i].question.slice(hit[0].length);
    });
  }
  function summary(r) {
    if (r.reset && r.question === 'New topic' && r.answer === undefined) return {
      ...r,
      answer: '',
      hypothesis: '',
      test: '',
      validation: ''
    };
    return {
      ...r,
      question: brief(r.question, 180),
      answer: brief(r.answer, 120),
      hypothesis: brief(r.hypothesis, 80),
      test: '',
      validation: ''
    };
  }
  function history(query = '') {
    const rows = active().turns.map(row);
    renumber202(rows);
    if (size(rows) <= MAX_WIRE) return rows;
    // Preserve positions, early entities and topic boundaries even in a very long conversation.
    const out = rows.map(summary);
    for (let i = 0, bytes = size(out); bytes > MAX_WIRE && i < out.length; i++) {
      const r = out[i],
        before = size(r);
      r.scope = {};
      r.answer = r.hypothesis = '';
      r.question = brief(r.question, 80);
      bytes += size(r) - before;
    }
    let left = MAX_WIRE - size(out);
    // Reserve space for the turn explicitly chosen with "Follow up" even when
    // there are many later questions and the compressed timeline is already long.
    const match = query.match(/(?:第\s*(\d{1,3})\s*(?:轮|问|条)|\b(?:turn|question|message)\s*#?\s*(\d{1,3})\b)/i);
    const focus = match ? Number(match[1] || match[2]) - 1 : /第一轮|first (?:turn|question|message)/i.test(query) ? 0 : -1;
    const order = rows.map((_, i) => i).reverse();
    if (focus >= 0 && focus < rows.length) order.unshift(focus);
    for (const i of new Set(order)) {
      const extra = size(rows[i]) - size(out[i]);
      if (extra <= left) {
        out[i] = rows[i];
        left -= extra;
      }
    }
    return out;
  }

  // Discard heavy cards before shortening older answers. Never retain dead citation links.
  function pack(turn, short) {
    if (turn.data.compact && !short) return turn;
    const d = turn.data,
      r = short ? summary(row(turn)) : row(turn);
    const result = {
      answer: r.answer,
      mode: d.result.mode,
      ids: [],
      limit: d.result.limit
    };
    if (d.result.design && !short) result.design = {
      hypothesis: r.hypothesis,
      test: r.test,
      validation: r.validation,
      origin: d.result.design.origin,
      ids: []
    };
    return {
      ...fields202(turn),
      question: r.question,
      data: {
        compact: true,
        chart: d.chart,
        view71: d.view71,
        scope: r.scope,
        memory: d.memory,
        version: d.version,
        date: d.date,
        result,
        records: [],
        literature: {
          status: 'off',
          items: []
        },
        trace: []
      }
    };
  }
  // Session storage only. Deduplicate repeated model field names on quota pressure.
  // The compact flag inside the saved turn lets older clients show the answer alone.
  let pressure125 = false;
  const cached125 = new WeakMap();
  const link125 = m => typeof m.origin === 'string' && typeof m.model_url === 'string' ? m.model_url + '&from70=' + encodeURIComponent(m.origin) : null;
  function narrow125(turn) {
    const d = turn.data;
    if (!d || 'compact' in d || d.chart || d.workspace || d.upload || !(d.screen117 || d.strata104 || d.joint112) || !Array.isArray(d.records) || !d.records.length) return turn;
    if (cached125.has(turn)) return cached125.get(turn);
    const schemas = [],
      known = new Map();
    const records = d.records.map(row => {
      if (!Array.isArray(row.models)) return row;
      const models = row.models.map(model => {
        // Omit derived strings only after a byte-for-byte equality check.
        const keys = Object.keys(model);
        const link = typeof model.url === 'string' && link125(model) === model.url;
        const source = typeof model.source === 'string' && model.source === model.source_key;
        const schema = {
            keys,
            link,
            source
          },
          name = JSON.stringify(schema);
        if (!known.has(name)) known.set(name, schemas.push(schema) - 1);
        const values = keys.map(k => link && k === 'url' || source && k === 'source_key' ? null : model[k]);
        return [known.get(name), ...values];
      });
      return {
        ...row,
        models
      };
    });
    if (!schemas.length) return turn;
    const packed = {
      ...fields202(turn),
      question: turn.question,
      data: {
        ...d,
        records: [],
        compact: true
      },
      columns125: {
        schemas,
        records
      }
    };
    cached125.set(turn, packed);
    return packed;
  }
  function restore125(turn) {
    if (!turn.columns125) return turn;
    pressure125 = true;
    const {
      schemas,
      records
    } = turn.columns125;
    try {
      if (!turn.data.compact || !Array.isArray(schemas) || !Array.isArray(records) || !schemas.every(({
        keys,
        link,
        source
      }) => typeof link === 'boolean' && typeof source === 'boolean' && Array.isArray(keys) && keys.length <= 128 && new Set(keys).size === keys.length && keys.every(k => typeof k === 'string' && k.length < 128))) throw Error();
      const rows = records.map(row => {
        if (!Array.isArray(row.models)) return row;
        const models = row.models.map(values => {
          const {
            keys,
            link,
            source
          } = schemas[values[0]];
          if (!Array.isArray(values) || !Number.isInteger(values[0]) || keys.length + 1 !== values.length) throw Error();
          const model = Object.fromEntries(keys.map((k, j) => [k, values[j + 1]]));
          if (link) {
            if (model.url !== null || !link125(model)) throw Error();
            model.url = link125(model);
          }
          if (source) {
            if (model.source_key !== null || typeof model.source !== 'string') throw Error();
            model.source_key = model.source;
          }
          return model;
        });
        return {
          ...row,
          models
        };
      });
      const {
        compact,
        ...rest
      } = turn.data;
      const restored = {
        ...fields202(turn),
        question: turn.question,
        data: {
          ...rest,
          records: rows
        }
      };
      cached125.set(restored, turn);
      return restored;
    } catch {
      return pack({
        ...fields202(turn),
        question: turn.question,
        data: {
          ...turn.data,
          compact: false
        }
      }, false);
    }
  }
  function* snapshots() {
    if (!pressure125) yield chats;
    const smaller = chats.map(c => ({
      ...c,
      turns: c.turns.map(narrow125)
    }));
    yield smaller;
    // If lossless packing still does not fit, keep recent full replies in every conversation.
    if (smaller.some(c => c.turns.length >= 8)) {
      for (const keep of [.75, .5, .25]) {
        yield smaller.map((c, i) => ({
          ...c,
          turns: c.turns.map((t, j) => j < c.turns.length - Math.max(i ? 1 : 4, Math.ceil(c.turns.length * keep)) ? pack(chats[i].turns[j], false) : t)
        }));
      }
    }
    yield chats.map((c, i) => ({
      ...c,
      turns: c.turns.map((t, j) => !i && j >= c.turns.length - 4 ? t : pack(t, false))
    }));
    const lean = chats.map(c => ({
      ...c,
      turns: c.turns.map(t => pack(t, true))
    }));
    yield lean;
    if (lean.length > 1) yield [lean[0]];
    for (const n of [10, 1]) if (lean[0].turns.length > n) yield [{
      ...lean[0],
      turns: lean[0].turns.slice(-n)
    }];
  }
  // When only chat order changes, leave the complete transcript untouched.
  // Use the existing session-only composer entry. Inactive drafts are included
  // only if they changed since the last complete snapshot.
  const changed205 = new Set();
  let reordered205 = false;
  function clear205() {
    reordered205 = false;
    changed205.clear();
  }
  function header205(c) {
    return {
      id: c.id,
      draft: c.draft,
      online: c.online,
      optIn81: c.optIn81
    };
  }
  function write205() {
    const packet = header205(active());
    if (reordered205) packet.tabs205 = chats.map((c, i) => i && changed205.has(c.id) ? header205(c) : c.id);
    try {
      storage.setItem(INPUT, JSON.stringify(packet));
    } catch {
      save();
    }
  }
  function apply205(c, h) {
    const draft = text(h.draft, 12000),
      online = h.online === true && h.optIn81 === c.id;
    if (c.draft !== draft || c.online !== online) changed205.add(c.id);
    Object.assign(c, {
      draft,
      online,
      optIn81: online ? c.id : null
    });
  }
  function restore205(input, hasBase) {
    clear205();
    if (!input) return;
    function invalid() {
      // Keep completed answers, default to local retrieval for a broken input.
      for (const c of chats) {
        c.online = false;
        c.optIn81 = null;
        changed205.add(c.id);
      }
      reordered205 = !!hasBase;
    }
    if (typeof input.online !== 'boolean' || typeof input.draft !== 'string') return invalid();
    if (!Object.hasOwn(input, 'tabs205')) {
      if (input.id !== active().id) return invalid();
      apply205(active(), input);
      return;
    }
    const list = input.tabs205;
    // Reject stale or partial order information. Never match chats by array
    // position, infer a draft owner or carry an opt-in across chat IDs.
    if (!hasBase || !Array.isArray(list) || list.length !== chats.length || list[0] !== input.id) return invalid();
    const byId = new Map(chats.map(c => [c.id, c])),
      ordered = [];
    for (const h of list) {
      const id = typeof h === 'string' ? h : h?.id;
      if (!byId.has(id) || typeof h !== 'string' && (typeof h?.online !== 'boolean' || typeof h?.draft !== 'string')) return invalid();
      ordered.push(byId.get(id));
      byId.delete(id);
    }
    if (byId.size) return invalid();
    chats = ordered;
    reordered205 = true;
    list.forEach((h, i) => {
      if (typeof h === 'object') apply205(chats[i], h);
    });
    apply205(active(), input);
  }
  function forget() {
    clear205();
    pressure125 = false;
    for (const key of [KEY, INPUT]) try {
      storage?.removeItem(key);
    } catch {}
  }
  function save() {
    if (!storage) return;
    clear205();
    try {
      storage.removeItem(INPUT);
    } catch {}
    for (const snapshot of snapshots()) {
      try {
        const compact = snapshot.some(c => c.turns.some(t => t.data.compact && !t.columns125));
        storage.setItem(KEY, JSON.stringify({
          compact,
          chats: snapshot
        }));
        pressure125 = snapshot !== chats;
        state = compact ? 'compact' : 'session';
        return;
      } catch {}
    }
    // Do not let an older snapshot reappear after a failed save or deletion.
    forget();
    state = 'memory';
  }
  function valid(t) {
    const d = t?.data;
    return typeof t?.question === 'string' && !!t.question.trim() && d?.scope && typeof d.result?.answer === 'string' && d.result.mode !== 'scope';
  }
  function restore() {
    let s, input;
    try {
      storage = window.sessionStorage;
      // An opener can copy its entire sessionStorage into a new same-origin tab.
      const tabKey = 'himohub.research81.tab';
      let token = storage.getItem(tabKey);
      if (window.opener && window.opener !== window) {
        try {
          if (window.opener.sessionStorage.getItem(tabKey) === token) {
            forget();
            token = null;
          }
        } catch {}
      }
      if (!token) storage.setItem(tabKey, fresh().id);
      s = JSON.parse(storage.getItem(KEY));
      try {
        input = JSON.parse(storage.getItem(INPUT));
      } catch {
        input = {
          broken205: true
        };
      }
    } catch {
      if (storage) forget();
      if (!chats.length) chats = [fresh()];
      state = 'memory';
      return;
    }
    chats = Array.isArray(s?.chats) ? s.chats.slice(0, CHATS).filter(c => typeof c?.id === 'string' && typeof c.title === 'string' && Array.isArray(c.turns) && typeof c.online === 'boolean' && typeof c.draft === 'string').map(c => ({
      ...c,
      online: c.online && c.optIn81 === c.id,
      turns: c.turns.filter(valid).slice(-TURNS).map(restore125)
    })) : [];
    for (const c of chats) c.turns.forEach((t, i) => bind202(c.turns, t, i, true));
    if (!chats.length) {
      const c = fresh();
      if (!s && typeof input?.id === 'string') c.id = input.id;
      chats = [c];
    }
    restore205(input, !!s);
    state = s?.compact || chats.some(c => c.turns.some(t => t.data.compact)) ? 'compact' : 'session';
  }
  function update(fields) {
    const c = active();
    if (typeof fields.draft === 'string') c.draft = text(fields.draft, 12000);
    if (typeof fields.online === 'boolean') {
      c.online = fields.online && fields.optIn81 === true;
      c.optIn81 = c.online ? c.id : null;
    }
    // Updating the composer must not serialize a multi-megabyte transcript on every keystroke.
    // A draft stored by a previous chat switch must also be erased from the base snapshot.
    if (fields.draft === '' || fields.online === false) save();else if (storage && state !== 'memory') {
      changed205.add(c.id);
      write205();
    }
    return c;
  }
  function add(question, data) {
    const c = active();
    if (!valid({
      question,
      data
    })) return c;
    if (!c.turns.length) c.title = title(question);
    const entry = {
      question: text(question, 12000),
      data
    };
    bind202(c.turns, entry, c.turns.length);
    c.turns.push(entry);
    if (c.turns.length > TURNS) {
      c.turns.shift();
      // Display numbers always refer to the current window. Expired references
      // must never point at a different question after the oldest turn drops.
      c.title = title(c.turns[0].question);
      c.turns = c.turns.map(t => {
        const m = t.data.memory;
        if (!m?.from_turn) return t;
        const memory = {
          ...m,
          from_turn: m.from_turn > 1 ? m.from_turn - 1 : null,
          source_turns: (m.source_turns || []).filter(i => i > 1).map(i => i - 1)
        };
        return {
          ...t,
          data: {
            ...t.data,
            memory
          }
        };
      });
    }
    c.draft = '';
    save();
    return c;
  }
  function select(c) {
    chats = [c, ...chats.filter(x => x.id !== c.id && used(x))].slice(0, CHATS);
    save();
    return c;
  }
  function open(id) {
    const c = chats.find(x => x.id === id);
    if (!c || c === active()) return active();
    // A membership change or quota-limited snapshot needs the original full
    // save so that the newly selected chat keeps its recent evidence cards.
    if (!storage || state !== 'session' || chats.some(x => x !== c && !used(x))) return select(c);
    chats = [c, ...chats.filter(x => x !== c)];
    reordered205 = true;
    write205();
    return c;
  }
  function remove(id) {
    pressure125 = false;
    chats = chats.filter(c => c.id !== id);
    if (!chats.length) chats = [fresh()];
    save();
    return active();
  }
  function clearAll() {
    chats = [fresh()];
    forget();
    save();
    return active();
  }
  restore();
  window.addEventListener('pageshow', event => {
    if (event.persisted && state !== 'memory') restore();
  });
  return {
    active,
    list,
    newChat: () => select(fresh()),
    open,
    remove,
    clearAll,
    update,
    add,
    history,
    status: () => state
  };
})();
