// Read-only, client-side sensitivity of the evidence supplied in one turn.
// The original answer, study models, thresholds and representative choices stay fixed.
;
globalThis.HiMOSensitivity110 = (() => {
  'use strict';

  const rules = ['any', 'two', 'unanimous', 'conflict'];
  const flags = [...rules, 'empty'];
  const modes = ['all', ...flags, 'changed'];
  function baseline(raw) {
    if (!raw.strata104) return raw;
    if (raw.compact) throw Error('Full disease records required');
    const rows = raw.records.filter(r => r.kind === 'Disease evidence').map(r => ({
      ...r.summary,
      representatives: r.models
    }));
    if (raw.strata104.tested_diseases !== rows.length || rows.some(d => d.sources !== d.representatives.length)) throw Error('Incomplete disease records');
    return {
      ...raw.strata104,
      rows
    };
  }
  function criterion(base) {
    const cut = 'criterion108' in base ? base.criterion108 : {
      metric: 'q',
      op: '<',
      value: .05
    };
    if (!['p', 'q'].includes(cut.metric) || !['<', '≤'].includes(cut.op) || !Number.isFinite(cut.value) || cut.value <= 0 || cut.value > 1) throw Error('Invalid threshold');
    return cut;
  }
  function check(base) {
    const {
      metric
    } = criterion(base);
    if (!['higher', 'lower'].includes(base.direction)) throw Error('Unknown direction');
    const sources = new Set(),
      codes = new Set();
    for (const d of base.rows) {
      if (!d.dx || codes.has(d.dx)) throw Error('Missing or duplicate diagnosis');
      codes.add(d.dx);
      const seen = new Set();
      for (const r of d.representatives) {
        const key = r.source_key;
        if (!key || seen.has(key) || typeof key !== 'string') throw Error('Missing or duplicate source in a diagnosis');
        if ('dx' in r && r.dx !== d.dx) throw Error('Model outside the selected diagnosis');
        if (!Number.isFinite(r.effect) || r[metric] !== null && (!Number.isFinite(r[metric]) || r[metric] < 0 || r[metric] > 1)) throw Error('Invalid test result');
        seen.add(key);
        sources.add(key);
      }
      if (!seen.size) throw Error('A tested diagnosis needs a representative');
    }
    return sources;
  }
  function counts(reps, sign, {
    metric,
    op,
    value
  }) {
    let pos = 0,
      neg = 0,
      up = 0,
      down = 0,
      missing = 0;
    for (const r of reps) {
      const effect = r.effect * sign;
      pos += effect > 0;
      neg += effect < 0;
      if (r[metric] === null) missing++;else if (r[metric] < value || op === '≤' && r[metric] === value) {
        up += effect > 0;
        down += effect < 0;
      }
    }
    const n = reps.length;
    return {
      sources: n,
      requested_direction: pos,
      opposite_direction: neg,
      missing_metric: missing,
      requested_pass: up,
      opposite_pass: down,
      any: up >= 1,
      two: up >= 2,
      unanimous: n >= 2 && up === n,
      conflict: up > 0 && down > 0,
      single: n === 1,
      empty: n === 0
    };
  }
  function review(raw, {
    omit = '',
    mode = 'all'
  } = {}) {
    const base = baseline(raw);
    if (!modes.includes(mode)) throw Error('Unknown support rule');
    const sources = check(base);
    if (omit !== '' && !sources.has(omit)) throw Error('Source is outside these results');
    const cut = criterion(base);
    const sign = base.direction === 'higher' ? 1 : -1;
    const rows = base.rows.map(({
      dx,
      representatives: reps
    }) => {
      const before = counts(reps, sign, cut);
      const after = counts(reps.filter(r => r.source_key !== omit), sign, cut);
      const changed = flags.filter(k => before[k] !== after[k]);
      return {
        dx,
        before,
        after,
        changed,
        affected: before.sources !== after.sources
      };
    });
    const codes = list => list.map(d => d.dx);
    const view = {
      omit,
      mode,
      remaining_sources: sources.size - Number(!!omit),
      affected: codes(rows.filter(d => d.affected))
    };
    for (const k of [...flags, 'single']) view[k] = codes(rows.filter(d => d.after[k]));
    view.changed = codes(rows.filter(d => d.changed.length));
    view.selected = mode === 'all' ? codes(rows) : view[mode];
    view.rows = rows;
    return view;
  }
  // Attach after the original Step 104 list. Own controls and text only, no global IDs.
  function mount(root, raw, {
    zh = false,
    mode = 'all',
    omit = ''
  } = {}) {
    const base = baseline(raw);
    const first = review(base, {
      mode,
      omit
    });
    if (!first.rows.length) return;
    const t = (en, cn) => zh ? cn : en;
    function node(tag, content) {
      const el = document.createElement(tag);
      if (content != null) el.textContent = content;
      return el;
    }
    const section = node('details');
    section.className = 'sensitivity110';
    const direction = base.direction === 'higher' ? t('higher', '升高') : t('lower', '降低');
    section.append(node('summary', t('Support across sources', '多来源支持情况') + ' · ' + direction));
    const controls = node('div'),
      menu = node('select'),
      drop = node('select');
    function field(select, text) {
      const label = node('label', text);
      label.append(select);
      controls.append(label);
    }
    field(menu, t('Show', '筛选病种'));
    field(drop, t('Omit one source', '试排一个来源'));
    const names = {
      all: t('All tested', '全部受检'),
      any: t('≥1 supporting source', '至少 1 个来源支持'),
      two: t('≥2 supporting sources', '至少 2 个来源支持'),
      unanimous: t('All support (≥2)', '全部来源支持（至少 2 个）'),
      conflict: t('Both directions pass', '双向均达标'),
      empty: t('No sources left', '已无可用来源'),
      changed: t('Classification changed', '判定发生变化')
    };
    function option(parent, key, title) {
      const opt = node('option', title);
      opt.value = key;
      parent.append(opt);
      return opt;
    }
    const options = modes.map(k => option(menu, k, names[k]));
    menu.value = mode;
    option(drop, '', t('Keep all sources', '保留全部来源'));
    const sources = new Map(),
      sourceDx = new Map();
    for (const d of base.rows) for (const m of d.representatives) {
      if (!sources.has(m.source_key)) sources.set(m.source_key, new Set());
      sources.get(m.source_key).add(m.project);
      sourceDx.set(m.source_key, (sourceDx.get(m.source_key) || 0) + 1);
    }
    const short = project => project.replace(/^GEO\//, '').replace(/^((?:CELLxGENE|HCA)\/[\da-f]{8})-.+$/i, '$1');
    const choices = Array.from(sources, ([key, projects]) => [key, [...projects].map(short).join(' + ')]);
    choices.sort((a, b) => a[1].localeCompare(b[1]));
    for (const [key, title] of choices) {
      const repeated = choices.some(([k, n]) => k !== key && n === title);
      const dxCount = sourceDx.get(key);
      const n = dxCount > 1 ? t(' · ' + dxCount + ' diseases', ' · ' + dxCount + ' 个病种') : '';
      const opt = option(drop, key, (repeated ? title + ' · ' + key : title) + n);
      opt.title = [...sources.get(key)].join(' + ');
    }
    drop.value = omit;
    const cut = criterion(base);
    const metric = cut.metric === 'q' ? 'BH q' : t('Nominal P', '未校正 P');
    const cutoff = [metric, cut.op, cut.value].join(' ');
    const scope = [base.gene, base.category === 'healthy' ? t('Explicit healthy controls', '明确健康对照') : t('Study controls', '研究对照'), base.cell || t('All cells', '全部细胞'), base.sites?.join(', ') || t('All sites', '所有组织'), cutoff].join(' · ');
    const note = node('p', scope + t('. Each disease contributes one fixed model per source. Source groups need not be independent.', '。按模型内统计值判断，每个病种的每个来源固定一个模型。不同来源不等于独立队列。'));
    const status = node('p'),
      list = node('div');
    list.className = 'list110';
    status.setAttribute('role', 'status');
    section.append(controls, note, status, list);
    const num = value => value === null ? '—' : String(+value.toPrecision(4));
    const ratio = r => r.empty ? names.empty : r.requested_pass + '/' + r.sources;
    function paint() {
      const view = review(base, {
        mode: menu.value,
        omit: drop.value
      });
      options.forEach(opt => {
        const k = opt.value;
        opt.textContent = names[k] + ' (' + (k === 'all' ? view.rows.length : view[k].length) + ')';
        opt.disabled = !drop.value && (k === 'empty' || k === 'changed');
      });
      const numDx = view.selected.length;
      const change = drop.value ? t(' · Omission affects ' + view.affected.length + ', changes classification for ' + view.changed.length + '. Original answer and TSV unchanged.', ' · 试排影响 ' + view.affected.length + ' 个病种，其中 ' + view.changed.length + ' 个判定变化。原回答和 TSV 保持不变。') : '';
      status.textContent = t(numDx + ' diseases · supporting / tested sources', numDx + ' 个病种 · 支持来源数 / 受检来源数') + change;
      list.replaceChildren();
      for (const [i, row] of view.rows.entries()) {
        if (!view.selected.includes(row.dx)) continue;
        const d = base.rows[i],
          r = row.after,
          item = node('details');
        item.dataset.dx = row.dx;
        const top = node('summary');
        const label = zh ? d.disease : d.label;
        const count = (row.affected ? ratio(row.before) + ' → ' : '') + ratio(r);
        top.append(node('b', label + ' · ' + count));
        if (r.single) top.append(node('span', t('Single source', '单一来源')));
        if (r.conflict) top.append(node('strong', names.conflict));
        if (r.opposite_direction) top.append(node('span', t('Opposite estimates ' + r.opposite_direction + ' (' + r.opposite_pass + ' pass)', '反向估计 ' + r.opposite_direction + ' 个（' + r.opposite_pass + ' 个达标）')));
        if (r.missing_metric) top.append(node('span', t('Missing ', '缺少 ') + metric + ' ' + r.missing_metric));
        if (row.changed.includes('unanimous') && r.unanimous) {
          top.append(node('strong', t('Smaller denominator after omission', '试排后分母减少')));
        }
        if (row.changed.length) top.append(node('span', row.changed.map(k => (r[k] ? '+ ' : '− ') + names[k]).join(' · ')));
        item.append(top);
        item.addEventListener('toggle', () => {
          if (!item.open || item.querySelector('ul')) return;
          const group = node('ul');
          for (const m of d.representatives) {
            const li = node('li');
            const excluded = m.source_key === view.omit;
            if (excluded) li.append(node('b', t('Omitted · ', '本次排除 · ')));
            const url = m.url || m.model_url;
            const valid = typeof url === 'string' && /^\/study\?/.test(url);
            const link = node(valid ? 'a' : 'span', short(m.project) + ' · ' + m.site);
            if (valid) link.href = url;
            link.title = m.project + ' · ' + m.source_key;
            li.append(link, node('div', m.case + ' − ' + m.ref + ' · log₂FC ' + num(m.effect) + ' · P ' + num(m.p) + ' · BH q ' + num(m.q)));
            group.append(li);
          }
          item.append(group);
        });
        list.append(item);
      }
      return view;
    }
    drop.onchange = () => {
      if (!drop.value && ['empty', 'changed'].includes(menu.value)) menu.value = 'all';
      paint();
    };
    menu.onchange = paint;
    section.addEventListener('toggle', () => {
      if (section.open && !status.textContent) paint();
    });
    root.append(section);
    return {
      section,
      menu,
      drop,
      list,
      status,
      paint
    };
  }
  return Object.freeze({
    baseline,
    review,
    mount
  });
})();
;
'use strict';
window.HiMOResearch = (() => {
  const tag = 'research',
    esc = x => String(x ?? '').replace(/[&<>"']/g, c => ({
      '&': '&amp;',
      '<': '&lt;',
      '>': '&gt;',
      '"': '&quot;',
      "'": '&#39;'
    })[c]);
  const online = '<label class="web65"><input type="checkbox" name="online" title="Search publications using public keywords only"> Literature</label>';
  const link = (url, name) => {
    try {
      const u = new URL(url, location.origin);
      if (u.origin === location.origin || u.protocol === 'https:') return '<a target="_blank" rel="noopener noreferrer" href="' + esc(u.href) + '">' + esc(name) + '</a>';
    } catch {}
    return esc(name);
  };
  function sources(records, zh) {
    if (!records?.length) return '';
    return '<section class="sources65"><h3>' + (zh ? '平台证据' : 'HiMOHub evidence') + '</h3>' + records.map(r => {
      let extra = '';
      if (r.genes) extra = '<details><summary>' + r.genes.length + ' genes</summary><p>' + r.genes.map(g => link('/gene?gene=' + encodeURIComponent(g), g)).join(' · ') + '</p></details>';
      if (r.stats?.projects?.length) extra = '<details><summary>' + (zh ? '各来源比较' : 'All source contrasts') + ' (' + r.stats.projects.length + ')</summary>' + r.stats.projects.map(x => '<p>' + link(x.url, x.project) + ' · ' + esc((x.gene ? x.gene + ' · ' : '') + x.tissue + ' · ' + x.label + ' · ' + x.case + ' vs ' + x.ref) + ' · log₂FC ' + esc(x.effect.toFixed(2)) + ' · BH q = ' + esc(x.q == null ? '—' : Number(x.q.toPrecision(3))) + '</p>').join('') + '</details>';
      if (r.rows?.length && r.kind === 'Bulk RNA contexts') extra = '<details><summary>' + (zh ? '各组织与程序' : 'All tissue and program comparisons') + '</summary><div class="tbl65"><table><thead><tr><th>Program</th><th>Tissue</th><th>Direction</th><th>q</th></tr></thead><tbody>' + r.rows.map(x => '<tr><td>' + esc(x.name) + '</td><td>' + esc(x.site) + '</td><td>' + (x.q >= .05 ? '—' : x.direction === 1 ? 'Higher' : 'Lower') + '</td><td>' + esc(Number(x.q.toPrecision(3))) + '</td></tr>').join('') + '</tbody></table></div></details>';
      if (r.populations) extra = '<details><summary>' + (zh ? '按细胞群查看' : 'View cell populations') + '</summary><div class="tbl65"><table><thead><tr><th>Cell type</th><th>Projects</th><th>Ranked first</th><th>Median detection (%)</th></tr></thead><tbody>' + r.populations.map(t => '<tr><td>' + esc(t.population) + '</td><td>' + esc(t.projects) + '</td><td>' + esc(t.top_projects) + '</td><td>' + esc(t.median_detection_pct) + '</td></tr>').join('') + '</tbody></table></div></details>';
      if (r.kind === 'Population comparison' && r.studies?.length) {
        const cols = r.populations.map(x => x.population);
        extra += '<details><summary>' + (zh ? '逐项目均值与检出率' : 'Study means and detection rates') + '</summary><div class="tbl65"><table><thead><tr><th>Project</th>' + cols.map(v => '<th>' + esc(v) + '</th>').join('') + '</tr></thead><tbody>' + r.studies.map(t => '<tr><td>' + link('/study?id=' + t.id + '&tab=map&gene=' + encodeURIComponent(r.gene), shortid(t.project)) + '</td>' + cols.map(v => {
          const val = t.values[v];
          return '<td>' + esc(Number(val.mean.toPrecision(4))) + ' · ' + esc(Number(val.detection.toPrecision(3))) + '% · n = ' + esc(val.n) + '</td>';
        }).join('') + '</tr>').join('') + '</tbody></table></div></details>';
      }
      return '<div class="rec65" data-ref="' + esc(r.id) + '"><span class="key65">' + esc(r.id) + '</span> <b>' + esc(r.kind) + '</b> · ' + link(r.url, r.title) + '<p>' + esc(r.finding) + '</p>' + extra + '</div>';
    }).join('') + '</section>';
  }
  function papers(web, zh) {
    if (!web || web.status === 'off') return '';
    if (web.status === 'no_terms') return '';
    const message = web.status === 'empty' ? zh ? '没有匹配的论文。' : 'No matching papers.' : zh ? '联网检索未完成。' : 'Online search unavailable.';
    return '<section class="sources65"><h3>' + (zh ? '相关文献' : 'Related literature') + '</h3><div class="meta65">' + (web.url ? link(web.url, web.query) : esc(web.query)) + (web.source ? ' · ' + esc(web.source) : '') + (web.retrieved_at ? ' · ' + esc(web.retrieved_at.slice(0, 10)) : '') + (web.cached ? ' · ' + (zh ? '缓存' : 'Cached') : '') + '</div>' + (web.items?.length ? web.items.map(r => '<div class="rec65" data-ref="' + esc(r.id) + '"><span class="key65">' + esc(r.id) + '</span> ' + link(r.url, r.title) + '<div>' + esc([r.journal, r.year, r.pmid ? 'PMID ' + r.pmid : r.doi].filter(Boolean).join(' · ')) + '</div>' + (r.snippet ? '<details><summary>' + (zh ? '摘要节选' : 'Abstract excerpt') + '</summary><p lang="en">' + esc(r.snippet) + '</p></details>' : '') + '</div>').join('') : '<p>' + message + '</p>') + '</section>';
  }
  function href88(path) {
    try {
      const u = new URL(path, location.origin);
      if (u.origin === location.origin && ['/gene', '/study'].includes(u.pathname)) return u.href;
    } catch {}
    return '';
  }
  function trace88(d) {
    const panel = d.panel88;
    return panel ? panel.links.map(x => x.gene + ' · ' + x.tested + '/' + panel.eligible.length + ' · ' + href88(x.view)) : [];
  }
  // Panel 88 describes ONE disease and population. Never join by project or source alone.
  function coverage115(d) {
    const p = d?.panel88;
    if (!p || d.joint112 || d.compact || d.chart || d.workspace || d.upload || !Array.isArray(p.links) || ![2, 3].includes(p.links.length) || !Array.isArray(p.eligible) || !p.eligible.length || !Array.isArray(d.records) || !p.dx || !p.site || !p.population || !['control', 'healthy'].includes(p.reference)) return;
    const genes = p.links.map(l => l?.gene);
    if (new Set(genes).size !== genes.length || !genes.every(g => typeof g === 'string' && /^[a-z0-9_.-]{1,60}$/i.test(g))) return;
    const required = 'key project source case ref n_case n_ref n_donors paired tissue tier'.split(' ');
    const catalog = new Map(),
      tested = new Map(genes.map(g => [g, 0]));
    for (const m of p.eligible) {
      if (!m?.key || catalog.has(m.key) || !m.project || !m.case || !m.ref || !m.tissue || typeof m.ref !== 'string' || !Number.isSafeInteger(m.n_case) || !Number.isSafeInteger(m.n_ref) || Math.min(m.n_case, m.n_ref) < 1 || !Number.isSafeInteger(m.n_donors) || typeof m.paired !== 'boolean' || p.reference === 'healthy' && !['healthy', 'healthy controls', 'healthy control', 'healthy donor'].includes(m.ref.trim().toLowerCase())) return;
      catalog.set(m.key, {
        m,
        byGene: new Map()
      });
    }
    for (const r of d.records) {
      const s = r?.stats,
        bucket = catalog.get(s?.key);
      if (!bucket || r.kind !== 'Donor model' || !tested.has(r.gene) || s.gene !== r.gene || bucket.byGene.has(r.gene) || s.dx !== p.dx || s.level !== 'class' || s.label !== p.population || s.site !== p.site || s.category !== 'control' || !Number.isSafeInteger(s.id) || typeof s.small !== 'boolean' || !Number.isFinite(s.effect) || s.q !== null && (!Number.isFinite(s.q) || s.q < 0 || s.q > 1) || required.some(k => s[k] !== bucket.m[k])) return;
      const prev = bucket.byGene.values().next().value;
      if (prev && ['small', 'mode', 'id'].some(k => s[k] !== prev[k])) return;
      bucket.byGene.set(r.gene, s);
      tested.set(r.gene, tested.get(r.gene) + 1);
    }
    if (!p.links.every(l => tested.get(l.gene) === l.tested)) return;
    const groups = new Map();
    let common = 0;
    for (const row of catalog.values()) {
      const m = row.m,
        src = m.source || m.project;
      if (!groups.has(src)) groups.set(src, {
        src,
        items: []
      });
      row.complete = row.byGene.size === genes.length;
      if (row.complete) common++;
      groups.get(src).items.push(row);
    }
    // Equivalent to representative_key for a fixed class. Prioritize only jointly tested models.
    function priority(m) {
      const ref = m.ref.toLowerCase();
      return ref.includes('healthy') ? 0 : /control|normal/.test(ref) ? 1 : 2;
    }
    const other = m => +!['Primary', 'Step 9'].includes(m.tier);
    function compare(a, b) {
      if (a.complete !== b.complete) return a.complete ? -1 : 1;
      if (!a.complete) return 0;
      const x = a.m,
        y = b.m;
      return priority(x) - priority(y) || other(x) - other(y) || Number(a.byGene.get(genes[0]).small) - Number(b.byGene.get(genes[0]).small) || Math.min(y.n_case, y.n_ref) - Math.min(x.n_case, x.n_ref) || y.n_donors - x.n_donors || (x.key < y.key ? -1 : x.key > y.key ? 1 : 0);
    }
    let sources = 0,
      up = 0,
      down = 0,
      unknown = 0;
    const grouped = Array.from(groups.values());
    for (const group of grouped) {
      group.items.sort(compare);
      const first = group.items[0];
      if (!first.complete) continue;
      first.representative = true;
      sources++;
      const stats = Array.from(first.byGene.values());
      if (stats.some(s => s.q === null)) {
        unknown++;
        continue;
      }
      const pass = sign => stats.every(s => s.q < .05 && s.effect * sign > 0);
      if (pass(1)) up++;
      if (pass(-1)) down++;
    }
    grouped.sort((a, b) => Number(b.items[0].complete) - Number(a.items[0].complete));
    return {
      genes,
      total: catalog.size,
      common,
      sources,
      up,
      down,
      unknown,
      grouped
    };
  }
  function render115(root, d, zh) {
    const result = coverage115(d),
      anchor = root.querySelector('.panel88');
    if (!result || !anchor || root.querySelector('.common115')) return;
    const {
      genes,
      total,
      common,
      sources,
      up,
      down,
      unknown,
      grouped
    } = result;
    const t = (en, cn) => zh ? cn : en;
    const all = genes.length === 2 ? 'Both' : 'All three';
    const title = t(all + ' tested in ' + common + '/' + total + ' models', '共同受检 ' + common + '/' + total + ' 个模型');
    const count = t(sources + '/' + grouped.length + ' sources', sources + '/' + grouped.length + ' 个来源');
    const incomplete = t(total - common + ' incomplete', total - common + ' 个未同测');
    const parts = [title, count];
    if (total > common) parts.push(incomplete);
    const area = document.createElement('details');
    area.className = 'common115';
    const summary = document.createElement('summary');
    const titleLine = document.createElement('strong');
    titleLine.textContent = parts.join(' · ');
    summary.append(titleLine);
    if (sources && !unknown) {
      const line = document.createElement('span');
      line.textContent = t('Source representatives · ' + all.toLowerCase() + ' higher ' + up + '/' + sources + ' · ' + all.toLowerCase() + ' lower ' + down + '/' + sources + ' (BH q < 0.05)', '来源代表模型 · 均升高 ' + up + '/' + sources + ' · 均降低 ' + down + '/' + sources + '（BH q < 0.05）');
      summary.append(line);
    }
    area.append(summary);
    area.ontoggle = () => {
      if (!area.open || area.childElementCount !== 1) return;
      const view = document.createElement('div');
      view.className = 'groups115';
      const num = v => v == null ? '—' : String(Number(v.toPrecision(4)));
      const qval = v => v != null && v < .05 && num(v) === '0.05' ? '<0.05' : num(v);
      const text = (parent, tag, value) => {
        const el = document.createElement(tag);
        el.textContent = value;
        parent.append(el);
        return el;
      };
      if (common) text(view, 'div', t('One representative per source, selected from complete models by reference group, evidence tier, sample size and model ID.', '每个来源从共同受检模型中按参照组、证据等级、样本量和模型编号选一个代表。'));
      for (const [i, group] of grouped.entries()) {
        const section = document.createElement('section');
        const label = t('Source ' + (i + 1), '来源 ' + (i + 1));
        const heading = text(section, 'strong', label + (group.items.length > 1 ? ' · ' + group.items.length + t(' models', ' 个模型') : ''));
        heading.title = group.src;
        for (const {
          m,
          byGene,
          representative
        } of group.items) {
          const item = document.createElement('div');
          item.dataset.model115 = m.key;
          const name = String(m.project).replace(/^(CELLxGENE|HCA)\/([a-f0-9]{8})-[a-f0-9-]{27}$/i, '$1 $2');
          text(item, 'b', name + ' · ' + m.tissue + (representative ? t(' · Representative', ' · 代表模型') : '')).title = m.project;
          text(item, 'div', m.case + ' − ' + m.ref + ' · n = ' + m.n_case + ' vs ' + m.n_ref + (m.paired ? t(' · paired', ' · 配对') : ''));
          for (const gene of genes) {
            const s = byGene.get(gene);
            if (!s) {
              text(item, 'div', gene + t(' · Not tested', ' · 未检验'));
              continue;
            }
            const line = document.createElement('div');
            const a = text(line, 'a', gene + ' ↗');
            const from70 = '/gene?' + new URLSearchParams({
              view: 'donor',
              dx: s.dx,
              scope70: 'class',
              site70: s.site,
              category: d.panel88.reference,
              gene,
              cell84: s.label
            });
            a.href = '/study?' + new URLSearchParams({
              id: s.id,
              tab: 'genes',
              model: s.key,
              gene,
              from70
            });
            a.target = '_blank';
            a.rel = 'noopener noreferrer';
            line.append(' · log₂FC ' + num(s.effect) + ' · BH q ' + qval(s.q));
            item.append(line);
          }
          section.append(item);
        }
        view.append(section);
      }
      area.append(view);
    };
    anchor.before(area);
  }
  function panel88(d, zh) {
    const p = d.panel88;
    const rows = p.links.map(x => {
      const view = href88(x.view);
      const state = !p.eligible.length ? zh ? '无匹配模型' : 'No models' : !x.tested ? zh ? '未检验' : 'Not tested' : x.tested + '/' + p.eligible.length + (zh ? ' 已检验' : ' tested');
      const title = x.gene + ' · ' + state;
      return view ? link(view, title + ' ↗') : '';
    });
    return '<div class="panel88">' + rows.join('') + '<button type="button" data-panel88>' + (zh ? '下载模型 TSV' : 'Models TSV') + '</button></div>';
  }
  function bind88(root, d) {
    const p = d.panel88;
    const button = root.querySelector('[data-panel88]');
    if (!button) return;
    button.onclick = () => {
      const out = [];
      for (const x of p.links) {
        const tested = new Map(d.records.filter(r => r.gene === x.gene).map(r => [r.stats.key, r]));
        for (const model of p.eligible.length ? p.eligible : [{}]) {
          const r = tested.get(model.key),
            s = r?.stats;
          out.push({
            gene: x.gene,
            status: r ? 'tested' : model.key ? 'not_tested' : 'no_eligible_model',
            disease: p.dx,
            site: p.site,
            cell_type: p.population,
            reference_filter: p.reference,
            project: model.project ?? '',
            source: model.source ?? '',
            key: model.key ?? '',
            tissue: model.tissue ?? '',
            case: model.case ?? '',
            reference: model.ref ?? '',
            n_case: model.n_case ?? '',
            n_reference: model.n_ref ?? '',
            n_donors: model.n_donors ?? '',
            paired: model.paired ?? '',
            tier: model.tier ?? '',
            log2FC: s?.effect ?? '',
            CI_low: s?.lo ?? '',
            CI_high: s?.hi ?? '',
            P: s?.p ?? '',
            BH_q: s?.q ?? '',
            evidence_id: r?.id ?? '',
            view_url: href88(x.view),
            source_url: r ? href88(r.url) : ''
          });
        }
      }
      saveRows('HiMOHub_' + p.links.map(x => x.gene).join('_') + '_models', out);
    };
  }

  // Export actual per-source estimates, not displayed rounded text. Donor counts
  // apply to each individual model; no cross-project count is computed.
  function project92(data, record) {
    const m = record?.model || record?.stats,
      info = data.projects92?.[m?.project];
    if (!m?.project || !info || !href88(record.url)) return null;
    const u = new URL(record.url, location.origin);
    if (u.pathname !== '/study' || u.searchParams.get('id') !== info.study_id || u.searchParams.get('model') !== m.key) return null;
    return info;
  }
  function cite92(data, e) {
    if (!data.projects92) return e.label;
    const card = data.records.find(c => c.id === e.id && c.url === e.url);
    const info = project92(data, card);
    if (!info || !['HCA', 'CELLxGENE'].includes(info.repository) || e.label.includes(info.repository)) return e.label;
    const token = (card.model || card.stats).project.split('/')[1]?.slice(0, 8);
    if (!token || !e.label.includes(token)) return e.label;
    return e.label.replace(token, info.repository + ' ' + token);
  }
  function titles92(data, zh) {
    const rows = Object.entries(data.projects92 || {});
    if (!rows.length) return '';
    const label = zh ? '原始项目' : 'Repository records';
    const list = rows.map(([key, r]) => {
      const code = key.split('/')[1] || key;
      const short = ['HCA', 'CELLxGENE'].includes(r.repository) ? code.slice(0, 8) : code;
      const scope = r.scope === 'collection' ? zh ? ' · 合集' : ' · Collection' : '';
      return '<div class="repository93">' + link(r.url, r.repository + ' ' + short + scope + ' ↗') + ' ' + esc(r.title) + '</div>';
    }).join('');
    return '<details data-repo92><summary>' + label + ' (' + rows.length + ')</summary>' + list + '</details>';
  }
  function overviewRows90(d) {
    if (d.chart || d.view71 || d.panel88 || d.compact || !d.scope?.diseases?.length || d.scope.populations?.length && !d.focus106) return [];
    const cited = new Set(d.result.ids || []);
    const rows = new Map();
    for (const card of d.records || []) {
      const matched = card.kind === 'Matched controls';
      if (!matched && card.kind !== 'Donor model') continue;
      const m = matched ? card.stats : card.model;
      if (!m || !matched && m.level !== 'all' && (!d.focus106 || m.level !== d.focus106.level || d.focus106.cell !== m.label) || !m.key || !m.project || !Number.isFinite(m.effect)) continue;
      const gene = matched ? m.gene : card.gene,
        disease = matched ? m.disease : card.disease;
      const url = href88(card.url);
      if (!url || !gene || !disease || !card.id) continue;
      const target = new URL(url);
      if (target.pathname !== '/study' || target.searchParams.get('gene') !== gene || target.searchParams.get('model') !== m.key) continue;
      const identity = JSON.stringify([disease, gene, m.key]);
      const used = cited.has(card.id);
      if (rows.has(identity) && (!used || rows.get(identity).cited)) continue;
      rows.set(identity, {
        disease,
        gene,
        ...(d.focus106 ? {
          population_level: m.level,
          population: m.label,
          site: m.site,
          diagnosis: m.dx,
          category: d.focus106.category,
          display_criterion: d.focus106.criterion108?.label || 'All models'
        } : {}),
        source: m.source ?? '',
        project: m.project,
        study_id: target.searchParams.get('id') ?? '',
        model: m.key,
        tissue: m.tissue,
        case: m.case,
        reference: m.ref,
        paired: m.paired,
        n_case: m.n_case,
        n_reference: m.n_ref,
        n_donors_in_model: m.n_donors,
        log2FC: m.effect,
        CI_low: m.lo,
        CI_high: m.hi,
        P: m.p,
        BH_q: m.q,
        evidence_id: card.id,
        cited: used,
        source_url: url,
        repository_scope: project92(d, card)?.scope || '',
        repository: project92(d, card)?.repository || '',
        repository_url: project92(d, card)?.url || '',
        project_title: (project92(d, card)?.title || '').replace(/^[=+@-]/, "'$&")
      });
    }
    const list = [...rows.values()];
    // Some atlas replies also retrieve background donor rows. Offer this export
    // only for a donor-based answer, including an empty qualifying subset.
    if (list.some(x => x.cited) || !cited.size && list.length === d.records.length && (d.memory?.intent === 'donor' || d.focus106)) return list;
    return [];
  }
  // Draw only evidence already supplied by this turn. No pooled estimate or new tests.
  function askButton140(label, prompt, key) {
    const b = document.createElement('button');
    b.type = 'button';
    b.textContent = label;
    b.dataset.scope140 = key;
    b.onclick = () => ask112(b, prompt);
    return b;
  }
  // Both snapshots come from the current chat. Align by diagnosis, never by column.
  function compare155(box, d, zh) {
    const history = window.Memory66?.active()?.turns;
    if (!Array.isArray(history) || history.length < 2 || history.at(-1)?.data !== d) return;
    const now = d.overlap147,
      s = now.scope,
      t = (en, cn) => zh ? cn : en;
    const categories = {
      atlas: t('Atlas', '图谱目录'),
      control: t('Study controls', '研究对照'),
      healthy: t('Healthy controls', '健康对照')
    };
    const n = x => Number.isSafeInteger(x) && x >= 0;
    const keys = ['left', 'right', 'category', 'level', 'cell', 'site', 'gene'],
      sides = ['left', 'right'];
    const measured = a => a && n(a.sources) && (a.status === 'ok' ? a.sources > 0 && n(a.positive_q05) && n(a.negative_q05) && a.positive_q05 + a.negative_q05 <= a.sources : ['no_model', 'not_tested', 'all_excluded'].includes(a.status) && a.sources === 0);
    function eligible(data) {
      const r = data?.overlap147,
        p = r?.scope;
      if (data?.compact || !p || !keys.every(k => typeof p[k] === 'string') || !p.left || !p.right || p.left === p.right || !Object.hasOwn(categories, p.category) || !['all', 'class', 'subtype'].includes(p.level) || p.gene !== s.gene || !(p.left === s.left && p.right === s.right || p.left === s.right && p.right === s.left)) return false;
      if (![...sides, 'shared', 'union'].every(k => n(r.counts?.[k]?.sources) && n(r.counts[k].projects))) return false;
      if (!Array.isArray(r.groups) || r.groups.length !== r.counts.shared.sources || !r.groups.every(g => typeof g?.source === 'string' && g.source && Array.isArray(g.projects) && g.projects.length && g.projects.every(a => n(a?.id) && typeof a.project === 'string' && a.project)) || new Set(r.groups.map(g => g.source)).size !== r.groups.length) return false;
      const m = r.impact;
      return p.gene ? m && n(m.shared) && m.tested_shared === r.groups.length && sides.every(k => measured(m[k]?.before) && measured(m[k]?.after) && m[k].after.sources <= m[k].before.sources) : m === null;
    }
    if (!eligible(d)) return;
    const choices = [];
    for (let i = history.length - 2; i >= 0; i--) {
      if (eligible(history[i]?.data)) choices.push({
        turn: i + 1,
        r: history[i].data.overlap147
      });
    }
    if (!choices.length) return;
    const label = num => zh ? '第 ' + num + ' 轮' : 'Turn ' + num;
    const fields = p => [categories[p.category], p.level === 'all' ? p.category === 'atlas' ? t('All profiles', '全部表达谱') : t('All cells combined', '全部细胞合并') : (p.level === 'subtype' ? t('Subtype ', '亚群 ') : '') + p.cell, p.site ? p.site.replaceAll('_', ' ') : t('All tissues', '全部组织')];
    const topic = document.createElement('details');
    topic.className = 'compare155';
    topic.innerHTML = '<summary>' + t('Compare with an earlier turn', '与先前的来源核查对比') + '</summary>';
    box.append(topic);
    const direct = (p, i) => {
      const url = new URL('/analysis', location.origin);
      url.searchParams.set('tool', 'overlap');
      for (const k of keys) if (p[k]) url.searchParams.set(k, p[k]);
      return link(url.href, label(i) + ' ↗');
    };
    const status = a => a.status === 'no_model' ? t('No model', '无模型') : a.status === 'not_tested' ? t('Not tested', '未检验') : a.status === 'all_excluded' ? t('0 left', '全部排除') : String(a.sources);
    const alignment = (r, dx) => r.scope.left === dx ? 'left' : 'right';
    const both = r => sides.every(k => r.counts[k].sources > 0);
    function counts(r, k) {
      const c = r.counts[k];
      if (k === 'shared' && !both(r)) return '—';
      if (!c.sources) return r.scope.category === 'atlas' ? t('No project', '无项目') : t('No model', '无模型');
      return c.projects + ' / ' + c.sources;
    }
    function byGene(r, k, signs) {
      const {
        before,
        after
      } = r.impact[k];
      if (signs) return after.status === 'ok' ? after.positive_q05 + ' / ' + after.negative_q05 : '—';
      if (before.status !== 'ok') return status(before);
      return before.sources + ' → ' + status(after);
    }
    function uniqueGroups(r, other, title) {
      const seen = new Set(other.groups.map(g => g.source));
      const groups = r.groups.filter(g => !seen.has(g.source));
      if (!groups.length) return '';
      const project = ({
        project,
        id
      }) => {
        const [db, acc] = project.split('/');
        return link('/study?id=' + id, acc?.length > 19 ? db + ' #' + id : acc || project);
      };
      return '<div class="unique155"><b>' + esc(title) + ' (' + groups.length + ')</b> ' + groups.map(g => '<span>' + g.projects.map(project).join(' + ') + '</span>').join(' · ') + '</div>';
    }
    topic.addEventListener('toggle', () => {
      if (!topic.open || topic.querySelector('select')) return;
      const select = document.createElement('select'),
        report = document.createElement('div');
      select.setAttribute('aria-label', t('Earlier source check', '先前的来源核查'));
      report.setAttribute('aria-live', 'polite');
      const branch = /^(?:回到第\s*\d+\s*轮|Back to turn\s+\d+)/i.test(history.at(-1).question) ? d.memory?.from_turn : null;
      for (const {
        turn,
        r
      } of choices) select.add(new Option([label(turn), ...fields(r.scope)].join(' · '), turn, false, turn === branch));
      const show = () => {
        const {
          turn,
          r
        } = choices[select.selectedIndex];
        const prior = fields(r.scope),
          current = fields(s);
        const changes = prior.map((name, i) => name === current[i] ? '' : name + ' → ' + current[i]).filter(Boolean);
        const diff = changes.join(' · ') || t('Same filters', '筛选条件相同');
        const row = (name, prev, next) => '<tr><th scope="row">' + esc(name) + '</th><td>' + esc(prev) + '</td><td>' + esc(next) + '</td></tr>';
        const title = s.gene ? s.gene + ' · ' + t('Tested → retained source groups', '已检验 → 保留来源组') : t('Projects / sources', '项目 / 来源组');
        let rows = '';
        for (const dx of [s.left, s.right]) {
          const i = alignment(r, dx),
            j = alignment(now, dx);
          if (s.gene) {
            rows += row(dx, byGene(r, i, false), byGene(now, j, false));
            rows += row(dx + ' ↑ / ↓', byGene(r, i, true), byGene(now, j, true));
          } else rows += row(dx, counts(r, i), counts(now, j));
        }
        if (!s.gene) rows += row(t('Shared', '共同'), counts(r, 'shared'), counts(now, 'shared'));
        let tail = '';
        if (s.gene) {
          tail = '<div class="note155">' + t('↑ / ↓ retained groups with original BH q &lt; 0.05', '↑ / ↓ 保留来源组中原模型 BH q &lt; 0.05 的升 / 降数') + '</div>';
        } else if (both(r) && both(now)) {
          tail = uniqueGroups(r, now, t('Shared only in turn ' + turn, '仅第 ' + turn + ' 轮共同')) + uniqueGroups(now, r, t('Shared only in turn ' + history.length, '仅第 ' + history.length + ' 轮共同'));
          if (!tail) tail = '<div class="note155">' + (r.groups.length ? t('Same shared sources', '共同来源相同') : t('No shared sources in either turn', '两轮均无共同来源')) + '</div>';
        } else tail = '<div class="note155">' + t('Shared sources cannot be compared.', '缺少一方数据，无法比较共同来源。') + '</div>';
        report.innerHTML = '<div class="change155">' + esc(diff) + '</div><table><thead><tr><th scope="col">' + esc(title) + '</th>' + '<th scope="col">' + direct(r.scope, turn) + '</th><th scope="col">' + direct(s, history.length) + '</th></tr></thead><tbody>' + rows + '</tbody></table>' + tail;
      };
      topic.append(select, report);
      select.onchange = show;
      show();
    });
  }
  function draw147(root, d, zh, older) {
    const v = d.overlap147;
    if (!v || d.compact || !v.scope || !v.counts || !Array.isArray(v.groups)) return;
    const s = v.scope,
      t = (en, cn) => zh ? cn : en,
      m = v.impact;
    const main = root.querySelector('.answer68');
    const page = new URL('/analysis', location.origin);
    page.searchParams.set('tool', 'overlap');
    for (const k of ['left', 'right', 'category', 'level', 'cell', 'site', 'gene']) if (s[k]) page.searchParams.set(k, s[k]);
    const sides = ['left', 'right'],
      box = document.createElement('section');
    box.className = 'sources147';
    const table = document.createElement('table');
    const th = text => '<th scope="col">' + esc(text) + '</th>';
    const titles = m ? [t('Disease', '疾病'), t('Tested', '已检验'), t('Retained', '保留'), t('↑ / ↓', '升 / 降'), t('↑ / ↓ q < 0.05', '升 / 降 q < 0.05')] : [t('Disease', '疾病'), t('Projects', '项目'), t('Source groups', '来源组')];
    const rows = (m ? sides : [...sides, 'shared', 'union']).map(key => {
      const count = v.counts[key],
        a = m?.[key].after;
      const name = key === 'shared' ? t('Shared', '共同') : key === 'union' ? t('Total, deduplicated', '合并去重') : s[key];
      const numbers = m ? [m[key].before.sources, a.sources, a.sources ? a.positive + ' / ' + a.negative : '—', a.sources ? a.positive_q05 + ' / ' + a.negative_q05 : '—'] : [count.projects, count.sources];
      return '<tr><th scope="row">' + esc(name) + '</th>' + numbers.map(n => '<td>' + esc(n) + '</td>').join('') + '</tr>';
    });
    table.innerHTML = '<caption>' + esc(m ? t('Source groups before and after exclusion · original BH q', '排除前后的来源组数 · 原模型 BH q') : t('Study overlap', '研究来源重叠')) + '</caption><thead><tr>' + titles.map(th).join('') + '</tr></thead><tbody>' + rows.join('') + '</tbody>';
    if (m && sides.every(k => m[k].after.status === 'ok' && !m[k].after.zero)) {
      const ix = main.textContent.indexOf(t(' Tested sources ', '已检验来源数 '));
      if (ix > 0) main.textContent = main.textContent.slice(0, ix);
    }
    if (!m) {
      table.querySelector('caption').hidden = true;
      // Keep the complete project list in chat exports and in the source links below.
      const body = main.textContent,
        ix = body.indexOf(t('. ', '。涉及 '));
      if (v.groups.length && ix > 0) main.textContent = body.slice(0, ix + 1);
    }
    box.append(table);
    if (v.groups.length) {
      const roll = document.createElement('details');
      roll.innerHTML = '<summary>' + esc(m ? t('Shared sources testing this gene', '实测该基因的共同来源') : t('Shared sources', '共同来源')) + ' (' + v.groups.length + ')</summary>';
      const projects = [];
      const list = document.createElement('ol');
      for (const g of v.groups) {
        const row = document.createElement('li');
        row.innerHTML = g.projects.map(p => {
          const full = p.project.split('/'),
            short = full[1]?.length > 19 ? full[0] + ' #' + p.id : full[1] || p.project;
          const diseases = p.side === 'both' ? [s.left, s.right].join(' / ') : s[p.side];
          const url = '/study?id=' + encodeURIComponent(p.id);
          projects.push({
            ...s,
            source: g.source,
            project: p.project,
            project_id: p.id,
            project_side: p.side,
            diseases,
            study_url: url,
            analysis_url: page.pathname + page.search
          });
          return '<span>' + link(url, short + ' ↗') + ' · ' + esc(diseases) + '</span>';
        }).join(' ');
        list.append(row);
      }
      const download = document.createElement('button');
      download.type = 'button';
      download.textContent = t('Projects in shared sources TSV ↓', '共同来源项目 TSV ↓');
      download.onclick = () => saveRows('HiMOHub_' + s.left + '_' + s.right + '_overlap', projects);
      roll.append(list, download);
      box.append(roll);
    }
    const actions = document.createElement('div');
    actions.className = 'actions82';
    actions.innerHTML = link(page.href, t('Open comparison', '打开来源对比') + ' ↗');
    if (m) {
      const button = document.createElement('button');
      button.type = 'button';
      button.textContent = t('Source counts TSV ↓', '来源统计 TSV ↓');
      button.onclick = () => saveRows('HiMOHub_' + s.left + '_' + s.right + '_' + s.gene + '_retained', sides.flatMap(side => ['before', 'after'].map(stage => ({
        ...s,
        disease: s[side],
        stage,
        excluded_shared: m.shared,
        tested_shared: m.tested_shared,
        ...m[side][stage],
        analysis_url: page.pathname + page.search
      }))));
      actions.append(button);
    }
    if (!older) {
      const add = (k, title, ask) => actions.append(askButton140(title, ask, k));
      if (s.category === 'atlas') add('donor', t('Donor models', '供者模型'), t('Study controls', '研究对照'));else if (s.category === 'healthy') add('control', t('Study controls', '研究对照'), t('Study controls', '研究对照'));else add('healthy', t('Healthy controls', '健康对照'), t('Only healthy controls', '只看健康对照'));
      if (s.site) add('sites', t('All tissues', '全部组织'), t('All tissues', '所有组织'));
    }
    box.append(actions);
    if (!older) compare155(box, d, zh);
    main.after(box);
  }
  function drawRank185(root, d, zh) {
    const t = d.rerank185;
    if (!t || d.compact || !Array.isArray(t.groups) || !t.groups.length) return;
    const tr = (en, cn) => zh ? cn : en;
    const labels = {
      few_seed: tr('Seed n < 5', '查询基因不足 5 个项目'),
      few_pairs: tr('Pair n < 5', '基因对不足 5 个项目'),
      coverage: tr('Below 60%', '覆盖不足 60%'),
      variation: tr('Low variation', '变异不足'),
      direction: tr('Different sign', '方向不符'),
      outside: tr('Outside top 200', '未入前 200 项')
    };
    const place = x => x.rank ? x.low === x.high ? String(x.rank) : x.low + '–' + x.high + tr(' tied', ' 并列') : labels[x.status] || '—';
    const el = (tag, text) => {
      const v = document.createElement(tag);
      v.textContent = text ?? '';
      return v;
    };
    const box = el('details');
    box.className = 'source165';
    box.dataset.rerank185 = 'yes';
    box.append(el('summary', tr('Recalculated rankings', '逐来源重新排名') + ' · ' + t.groups.length + tr(' sources', ' 个来源')));
    root.querySelector('.answer68').after(box);
    box.addEventListener('toggle', () => {
      if (!box.open || box.dataset.ready) return;
      box.dataset.ready = 'yes';
      const btn = el('button', tr('Rankings by source', '逐来源排名') + ' TSV');
      btn.type = 'button';
      btn.dataset.rankfile185 = 'yes';
      btn.onclick = () => saveRows('HiMOHub_' + t.gene + '_' + t.partner + '_reranked', t.groups.map(x => ({
        seed: t.gene,
        partner: t.partner,
        disease_tag: t.dx,
        site_tag: t.site || 'All',
        cell_class: t.lineage || 'All profiles',
        direction: t.direction > 0 ? 'Positive' : t.direction < 0 ? 'Negative' : 'Both',
        original_rank: t.original.rank ?? '',
        original_rank_low: t.original.low ?? '',
        original_rank_high: t.original.high ?? '',
        original_r: t.original.r ?? '',
        original_measured_seed: t.original.projects,
        original_paired_projects: t.original.paired,
        original_url: href88(t.original.url),
        omitted_source: x.source,
        omitted_ids: x.excluded.join('|'),
        omitted_projects: x.projects_removed.join('|'),
        retained_measured_seed: x.projects,
        paired_projects: x.paired,
        status: x.status,
        position: x.rank ?? '',
        rank_low: x.low ?? '',
        rank_high: x.high ?? '',
        pearson_r: x.r ?? '',
        listed_genes: x.listed,
        leader: x.leader,
        leader_r: x.leader_r ?? '',
        first_place_count: x.leaders,
        ranking_url: href88(x.url),
        paired_means_url: href88(x.pair_url)
      })));
      const actions = el('div');
      actions.className = 'actions82';
      actions.append(btn);
      box.append(actions);
      box.append(el('p', tr('Open a source to see the ranking without it. Select a coefficient to inspect paired means.', '点击来源查看剔除该来源后的排名，点击系数核对项目均值。')));
      const area = el('div');
      area.className = 'rows165';
      area.tabIndex = 0;
      const header = [tr('Source omitted', '剔除来源'), t.gene + ' n', tr('Pair n', '配对项目'), t.partner + ' ' + tr('rank', '排名'), 'Pearson r', tr('First', '首位')];
      const item = (u, label) => href88(u) ? link(href88(u), label) : esc(label);
      area.innerHTML = '<table><thead><tr>' + header.map(k => '<th>' + esc(k) + '</th>').join('') + '</tr></thead><tbody>' + t.groups.map(x => {
        const labels = x.projects_removed.map((n, i) => n.startsWith('CELLxGENE/') ? 'CELLxGENE #' + x.excluded[i] : n.replace(/^GEO\//, '')).join(' + ');
        const lead = x.leaders > 1 ? tr(x.leaders + ' tied', x.leaders + ' 项并列') : x.leader || '—';
        const fields = [item(x.url, labels), esc(x.projects), esc(x.paired), esc(place(x)), item(x.pair_url, x.r == null ? '—' : x.r.toFixed(6)), esc(lead)];
        return '<tr>' + fields.map(f => '<td>' + f + '</td>').join('') + '</tr>';
      }).join('') + '</tbody></table>';
      box.append(area);
    });
  }
  function source165(root, d, zh) {
    const s = d.corr165;
    if (!s || d.compact || !Array.isArray(s.groups) || !s.groups.length) return;
    const frame = document.createElement('details'),
      t = (en, cn) => zh ? cn : en;
    const title = document.createElement('summary');
    frame.className = 'source165';
    title.textContent = t('Study influence', '研究来源的影响') + ' · ' + s.n + ' ' + t('projects', '个项目') + ' · ' + s.groups.length + ' ' + t('sources', '个来源');
    frame.append(title);
    const url = id => '/study?' + new URLSearchParams({
      id,
      tab: 'map',
      group: 'lineage',
      gene: s.genes.join(','),
      ...(s.lineage ? {
        focus: s.lineage
      } : {})
    });
    const label = (id, name) => name.startsWith('CELLxGENE/') ? 'CELLxGENE #' + id : name.replace(/^GEO\//, '');
    const score = r => r == null ? '—' : r.toFixed(6);
    frame.ontoggle = () => {
      if (!frame.open || frame.childElementCount > 1) return;
      const head = document.createElement('p');
      if (d.version !== 'HiMOAgent 165') head.textContent = s.summary;
      if (head.textContent) frame.append(head);
      const hint = document.createElement('p');
      hint.textContent = t('One point per project with both genes measured. Remove all projects from one source at a time. Pearson r requires at least five projects and variation in both genes.', '每个点代表同时测得两个基因的一个项目。每次移除同一来源的所有项目。至少保留 5 个项目且两个基因均有足够变异时计算 r。');
      frame.append(hint);
      const bar = document.createElement('div'),
        exportButton = document.createElement('button'),
        plot = document.createElement('a');
      bar.className = 'actions82';
      exportButton.type = 'button';
      exportButton.textContent = t('Project means & influence', '项目均值与来源影响') + ' TSV';
      exportButton.onclick = () => saveRows('HiMOHub_' + s.genes.join('_') + '_source_check', s.groups.flatMap(group => group.members.map(([id, name, x, y]) => ({
        project: name,
        project_id: id,
        source_group: group.source,
        scope: s.condition,
        cell_class: s.lineage || 'All profiles',
        gene_x: s.genes[0],
        gene_y: s.genes[1],
        mean_x: x,
        mean_y: y,
        total_projects: s.n,
        total_sources: s.groups.length,
        pearson_r: s.r,
        omitted_projects: group.members.map(v => v[1]).join('|'),
        retained_projects: group.n,
        pearson_without_source: group.r ?? '',
        change_in_r: group.r == null ? '' : Number((group.r - s.r).toFixed(6)),
        result: group.r != null ? 'Computed' : group.n < 5 ? 'Fewer than 5 projects' : 'Insufficient variation',
        study_url: new URL(url(id), location.origin).href,
        correlation_url: new URL(s.url, location.origin).href
      }))));
      plot.href = s.url;
      plot.target = '_blank';
      plot.rel = 'noopener noreferrer';
      plot.textContent = t('Project means', '项目均值') + ' ↗';
      bar.append(exportButton, plot);
      frame.append(bar);
      const list = document.createElement('div');
      list.className = 'rows165';
      list.tabIndex = 0;
      list.innerHTML = '<table><thead><tr><th>' + t('Omitted projects', '排除项目') + '</th><th>' + t('Remaining', '剩余项目') + '</th><th>' + t('Recalculated r', '重算 r') + '</th></tr></thead><tbody>' + s.groups.map(group => '<tr><td>' + group.members.map(([id, name]) => '<a target="_blank" rel="noopener noreferrer" title="' + esc(name) + '" href="' + esc(url(id)) + '">' + esc(label(id, name)) + '</a>').join(' · ') + '</td><td>' + group.n + '</td><td>' + score(group.r) + '</td></tr>').join('') + '</tbody></table>';
      frame.append(list);
    };
    root.querySelector('.answer68')?.after(frame);
  }
  function evidence140(root, d, zh, older) {
    const s = d.classes140 || d.models140;
    if (!s || d.compact) return;
    const t = (en, cn) => zh ? cn : en;
    const area = document.createElement('section'),
      items = document.createElement('div'),
      actions = document.createElement('div');
    area.className = 'joint112 evidence140';
    items.className = 'cases112';
    actions.className = 'actions82';
    const filename = (key, rows, label) => {
      const b = document.createElement('button');
      b.type = 'button';
      b.textContent = label + ' TSV ↓';
      b.dataset.download140 = key;
      b.onclick = () => saveRows('HiMOHub_' + (s.code || 'atlas') + '_' + key, rows());
      actions.append(b);
    };
    const short = p => p.replace(/^(HCA|CELLxGENE)\/([a-f0-9]{8})-[0-9a-f-]{27}$/i, '$1 $2');
    const entry = (head, rows) => {
      const panel = document.createElement('details');
      panel.innerHTML = '<summary>' + head + '</summary>';
      panel.ontoggle = () => {
        if (!panel.open || panel.querySelector('ul')) return;
        const list = document.createElement('ul');
        list.innerHTML = rows().map(row => '<li>' + row + '</li>').join('');
        panel.append(list);
      };
      items.append(panel);
    };
    const pct = v => v === 0 ? '0%' : v < .005 ? '&lt;0.005%' : Number(v).toFixed(2) + '%';
    if (d.classes140) {
      const fmt = n => Number(n).toLocaleString('en-US');
      const intro = document.createElement('div');
      intro.className = 'counts112';
      intro.innerHTML = '<strong>' + t('Cell type', '细胞大类') + '</strong><span>' + t('Positive / measured projects · median detection', '检出 / 可比项目 · 检出率中位数') + '</span>';
      area.append(intro);
      const keys = {
        disease_scope: s.code || 'All',
        tissue: s.site || 'All',
        gene: s.gene,
        reference_class: s.population,
        min_measured: s.minimum
      };
      const path = (p, r) => '/study?' + new URLSearchParams({
        id: p.id,
        tab: 'map',
        gene: s.gene,
        group: 'lineage',
        focus: r.name
      });
      for (const r of s.classes) {
        entry(esc(r.label) + ' <b>' + r.positive + ' / ' + r.eligible + '　' + pct(r.median) + '</b>', () => r.values.map(([i, k, n]) => {
          const p = s.projects[i];
          return link(path(p, r), short(p.project) + ' ↗') + ' · ' + fmt(k) + ' / ' + fmt(n) + ' · <b>' + pct(100 * k / n) + '</b>';
        }));
      }
      filename('classes', () => s.classes.map(r => ({
        ...keys,
        cell_class: r.name,
        positive_projects: r.positive,
        eligible_projects: r.eligible,
        median_detection_pct: r.median
      })), t('Cell types', '细胞大类'));
      filename('projects', () => s.classes.flatMap(r => r.values.map(([i, k, n]) => {
        const p = s.projects[i];
        return {
          ...keys,
          cell_class: r.name,
          project: p.project,
          source: p.source,
          detected: k,
          measured: n,
          detection_pct: 100 * k / n,
          reference_detected: p.detected,
          reference_measured: p.measured,
          url: path(p, r)
        };
      })), t('Project details', '项目明细'));
      if (!older) actions.append(askButton140(t('Back to specificity', '返回特异性比较'), t('Back to specificity', '返回特异性比较'), 'back'));
      const why = document.createElement('details');
      why.innerHTML = '<summary>' + t('Project selection', '项目范围') + '</summary>' + t('Each cell type and the reference must both meet the measurement cutoff in the same project and tissue selection. Rates include all study groups and measured zeros. Map links open the entire project.', '逐项目在所选组织范围内筛选，目标和比较大类均须达到测量数门槛。检出率包含项目内所有研究分组，已测但未检出的记录按零计。地图链接打开整个项目。');
      area.append(items, actions, why);
    } else {
      const sources = new Map();
      for (const r of s.rows) {
        if (!sources.has(r.source)) sources.set(r.source, []);
        sources.get(r.source).push(r);
      }
      let index = 0;
      for (const rows of sources.values()) {
        const names = [...new Set(rows.map(r => short(r.project)))];
        const value = names.length === 1 ? names[0] : names[0] + ' + ' + (names.length - 1);
        entry(t('Source ', '来源 ') + ++index + ' · ' + esc(value) + ' <b>' + rows.length + t(rows.length > 1 ? ' models' : ' model', ' 个模型') + '</b>', () => rows.map(r => {
          const url = href88(r.url);
          return '<strong>' + (url ? link(url, short(r.project) + ' · ' + r.tissue + ' ↗') : esc(r.project)) + '</strong><div>' + esc(r.case) + ' (' + r.n_case + ') − ' + esc(r.ref) + ' (' + r.n_ref + ')' + (r.paired ? t(' · paired', ' · 配对') : '') + '</div>';
        }));
      }
      filename('source_models', () => s.rows.map(r => ({
        disease: s.code,
        reference: s.category,
        ...r
      })), t('Source models', '来源与模型'));
      if (!older) actions.append(askButton140(t('Show genes', '查看基因'), t('Show genes', '查看基因'), 'genes'));
      area.append(items, actions);
    }
    root.querySelector('.answer68').after(area);
  }
  function screen117(root, d, zh, older) {
    const s = d.screen117;
    if (!s || d.compact) return;
    const t = (en, cn) => zh ? cn : en;
    const area = document.createElement('section');
    area.className = 'joint112 genes117';
    const rows = d.records.filter(r => r.kind === 'Directional gene' && Array.isArray(r.models));
    const desc = t(s.models + ' donor models · ' + s.sources + ' source groups', s.models + ' 个供者模型 · ' + s.sources + ' 个来源组');
    const count = s.passing > rows.length ? t('Showing ' + rows.length + ' of ' + s.passing.toLocaleString('en-US') + ' genes', '显示 ' + rows.length + ' / ' + s.passing.toLocaleString('en-US') + ' 个基因') : '';
    area.innerHTML = '<div class="counts112"><strong>' + esc(desc) + '</strong><span>' + esc(count) + '</span></div>';
    const items = document.createElement('div');
    items.className = 'cases112';
    const num = n => Number.isFinite(n) ? Number(n.toPrecision(4)) : '—';
    const support = m => Number.isFinite(m[s.metric]) && (s.op === '≤' ? m[s.metric] <= s.value : m[s.metric] < s.value);
    const sign = s.direction === 'higher' ? 1 : -1;
    const weight = m => support(m) && m.effect * sign > 0 ? 0 : support(m) && m.effect * sign < 0 ? 1 : 2;
    if (rows.length) area.append(items);
    for (const row of rows) {
      const entry = document.createElement('details');
      entry.dataset.gene = row.gene;
      const up = s.direction === 'higher' ? row.requested : row.opposite;
      const down = s.direction === 'higher' ? row.opposite : row.requested;
      entry.innerHTML = '<summary>' + esc(row.gene) + ' <b>↑ ' + up + '　↓ ' + down + '　' + esc(t('tested ' + row.measured, '受检 ' + row.measured)) + '</b></summary>';
      entry.ontoggle = () => {
        if (!entry.open || entry.querySelector('ul')) return;
        const models = [...row.models].sort((a, b) => weight(a) - weight(b));
        const html = models.map(m => {
          const name = m.project.replace(/^(HCA|CELLxGENE)\/([0-9a-f]{8})-[0-9a-f-]{27}$/i, '$1 $2');
          const state = support(m) ? m.effect > 0 ? '↑ ' : m.effect < 0 ? '↓ ' : '' : '';
          const url = href88(m.url);
          return '<li><strong>' + state + (url ? link(url, name + ' · ' + m.tissue + ' ↗') : esc(name)) + '</strong><div>' + esc(m.case + ' − ' + m.ref) + ' · n = ' + m.n_case + ' vs ' + m.n_ref + (m.paired ? t(' · paired', ' · 配对') : '') + '</div><b>log₂FC ' + num(m.effect) + '</b> [95% CI ' + num(m.lo) + ', ' + num(m.hi) + '] · P ' + num(m.p) + ' · BH q ' + num(m.q) + '</li>';
        }).join('');
        const url = href88(row.url);
        entry.insertAdjacentHTML('beforeend', '<ul>' + html + '</ul>' + (url ? link(url, t('All ' + row.gene + ' models', '全部 ' + row.gene + ' 模型') + ' ↗') : ''));
      };
      items.append(entry);
    }
    const methods = document.createElement('details');
    methods.innerHTML = '<summary>' + t('Source counts and ranking', '来源计数与排序') + '</summary>' + t('Each gene uses one tested model per source group, selected by comparator, tier, sample size and model ID. Arrows count sources meeting the cutoff in each direction. Genes are ranked by more supporting sources, fewer opposing sources, then the largest supporting P or q (ascending) and gene name. Adjustment is within each model.', '逐基因在每个来源组中按对照、证据层级、样本数和编号选一个已检验的模型。箭头表示在该方向达到阈值的来源数。先按支持来源多、相反来源少排序，再按支持模型中最大的 P 或 q 从小到大、最后按基因名排序。BH 校正在各模型内完成。');
    area.append(methods);
    const actions = document.createElement('div');
    actions.className = 'actions82';
    if (s.export && rows.length && s.export.startsWith('/api/genes117.tsv?')) {
      const a = document.createElement('a');
      a.href = s.export;
      a.download = 'HiMOHub_directional_genes.tsv';
      a.textContent = t('All ' + s.passing.toLocaleString('en-US') + ' genes', '全部 ' + s.passing.toLocaleString('en-US') + ' 个基因') + ' TSV ↓';
      actions.append(a);
    }
    if (!older) {
      const action = (key, q) => {
        const b = document.createElement('button');
        b.type = 'button';
        b.textContent = q;
        b.dataset.find117 = key;
        b.onclick = () => ask112(b, q);
        actions.append(b);
      };
      if (s.sources >= 2 || s.minimum === 2) action('min', s.minimum === 2 ? t('At least one source', '至少一个来源') : t('At least two sources', '至少两个来源'));
      action('metric', t('Use ', '改用 ') + (s.metric === 'p' ? 'BH q' : t('Nominal P', '未校正 P')) + ' ' + s.op + ' ' + s.value);
      action('sources', t('How many sources?', '有几个来源组？'));
      action('direction', s.direction === 'higher' ? t('Lower', '下调') : t('Higher', '上调'));
    }
    area.append(actions);
    root.querySelector('.answer68').after(area);
  }
  function select123(root, d, zh, older) {
    const s = d.select123;
    if (!s || d.compact || !Array.isArray(s.values)) return;
    const t = (en, cn) => zh ? cn : en;
    const area = document.createElement('section');
    area.className = 'joint112 select123';
    const matched = t(s.projects + ' of ' + s.matched + ' projects · ' + s.sources + ' source groups', s.matched + ' 个匹配项目中 ' + s.projects + ' 个可比 · ' + s.sources + ' 个来源组');
    const parts = t('Profiles per class', '每类已测数');
    const ratio = t('Higher than all others', '目标检出率更高');
    area.innerHTML = '<div class="counts112"><strong>' + esc(matched) + '</strong></div>';
    if (s.matched) {
      const choices = document.createElement('div');
      choices.className = 'limits123';
      choices.innerHTML = '<div>' + parts + '<br>' + ratio + '</div>';
      for (const v of s.sensitivity) {
        const b = document.createElement(older ? 'span' : 'button');
        b.dataset.minimum = v.minimum;
        b.innerHTML = '≥ ' + Number(v.minimum) + '<br><b>' + (v.projects ? v.higher + ' / ' + v.projects : '—') + '</b>';
        if (!older) {
          b.type = 'button';
          b.setAttribute('aria-pressed', String(s.minimum === v.minimum));
          b.onclick = () => {
            if (v.minimum !== s.minimum) ask112(b, t('At least ' + v.minimum + ' measured profiles per class', '每类至少 ' + v.minimum + ' 条已测表达谱'));
          };
        }
        if (v.minimum === s.minimum) b.className = 'now123';
        choices.append(b);
      }
      area.append(choices);
    }
    const why = document.createElement('details');
    const reasons = {
      absent: t('Target class absent', '无目标细胞大类'),
      unmeasured: t('Gene unmeasured in target', '目标大类未测'),
      few_target: t('Too few target measurements', '目标大类已测数不足'),
      no_comparator: t('No eligible comparator', '无合格的比较大类')
    };
    const omit = Object.entries(s.excluded).map(([k, v]) => esc(reasons[k]) + ' ' + Number(v)).join(' · ');
    why.innerHTML = '<summary>' + t('Denominators and exclusions', '分母及排除原因') + '</summary>' + t('Detected / measured profiles within each class. Each project is compared with its highest other eligible class. Ties count separately. Projects include all study groups and may share sources. Map links open the whole project.', '各大类检出率为检出数除以已测表达谱数。逐项目与检出率最高的其他合格大类比较，相同检出率单列。包含项目内全部分组，不同项目可能共享来源。地图打开整个项目。') + '<div>' + t('Equal, nonzero', '非零相同') + ' ' + (s.tied - s.absent_both) + ' · ' + t('All zero', '均未检出') + ' ' + Number(s.absent_both) + '</div><div>' + omit + '</div>';
    if (s.matched) area.append(why);
    if (s.projects) {
      const rows = s.values.map(r => Object.fromEntries(s.columns.map((key, i) => [key, r[i]])));
      const actions = document.createElement('div');
      actions.className = 'controls104';
      const select = document.createElement('select');
      select.setAttribute('aria-label', t('Order by detection gap', '按检出率差值排序'));
      select.innerHTML = '<option value="1">' + t('Largest gap first', '差值从高到低') + '</option><option value="-1">' + t('Smallest gap first', '差值从低到高') + '</option>';
      const save = document.createElement('button');
      save.textContent = t('All projects TSV', '全部可比项目 TSV');
      save.type = 'button';
      save.dataset.export = '123';
      const ordered = () => [...rows].sort((a, b) => Number(select.value) * (b.gap_pp - a.gap_pp));
      save.onclick = () => saveRows('HiMOHub_' + s.gene + '_detection_' + s.minimum, ordered().map(r => ({
        gene: s.gene,
        disease: s.code || 'All',
        site: s.site || 'All',
        population: s.population,
        minimum: s.minimum,
        ...r
      })));
      actions.append(select, save);
      if (!older) actions.append(askButton140(t('Other cell types', '其他细胞类型'), t('Which other cells express it?', '还有哪些细胞表达？'), 'others'));
      area.append(actions);
      const caption = document.createElement('div');
      caption.className = 'legend123';
      caption.innerHTML = '<b>● ' + esc(s.population) + '</b>　<b>◆ ' + t('Highest other class', '最高的其他大类') + '</b>';
      area.append(caption);
      const projects = document.createElement('div');
      projects.className = 'cases112';
      area.append(projects);
      const pct = v => Number(v).toFixed(2) + '%';
      const fmt = v => Number(v).toLocaleString('en-US');
      const panels129 = new Map();
      const paint = (start = 0, end) => {
        if (!start) projects.replaceChildren();
        const sorted = ordered().slice(start, end);
        const frag = document.createDocumentFragment();
        for (const r of sorted) {
          if (panels129.has(r.id)) {
            frag.append(panels129.get(r.id));
            continue;
          }
          const panel = document.createElement('details');
          panels129.set(r.id, panel);
          const path = href88(r.url);
          const name = r.project.replace(/^(HCA|CELLxGENE)\/([0-9a-f]{8})-[0-9a-f-]{27}$/i, '$1 $2');
          const head = document.createElement('summary');
          const diff = (r.gap_pp > 0 ? '+' : '') + Number(r.gap_pp).toFixed(2) + t(' pp', ' 个百分点');
          head.innerHTML = '<b>' + diff + '</b>' + esc(name) + '<div class="rank123"><em>' + pct(r.pct) + '</em><i></i><em>' + pct(r.other_pct) + '</em></div><span>' + esc(r.comparator) + (r.comparator_ties > 1 ? t(' · tie ×', ' · 并列 ×') + Number(r.comparator_ties) : '') + '</span>';
          head.style.setProperty('--a', Number(r.pct) + '%');
          head.style.setProperty('--b', Number(r.other_pct) + '%');
          panel.append(head);
          panel.ontoggle = () => {
            if (!panel.open || panel.querySelector('p')) return;
            const info = document.createElement('p');
            info.innerHTML = esc(s.population) + '　' + fmt(r.detected) + ' / ' + fmt(r.measured) + '<br>' + esc(r.comparator) + '　' + fmt(r.other_detected) + ' / ' + fmt(r.other_measured) + '<br>' + t('Other classes with detection', '检出的其他大类数') + '　' + Number(r.other_positive) + ' / ' + Number(r.others) + '<br>' + esc(r.source || r.project) + '　' + (path ? link(path, t('Full project map', '项目全图') + ' ↗') : '');
            panel.append(info);
            const group = document.createElement('button'),
              holder = document.createElement('div');
            group.type = 'button';
            group.dataset.group129 = String(r.id);
            group.textContent = t('Detection by study group', '按项目分组查看检出率');
            group.setAttribute('aria-expanded', 'false');
            group.onclick = async () => {
              if (holder.hasChildNodes()) {
                holder.hidden = !holder.hidden;
                group.setAttribute('aria-expanded', String(!holder.hidden));
                return;
              }
              group.disabled = true;
              try {
                const mod = await import('/v30/rates129.js');
                if (!panel.isConnected) return;
                mod.inspect(holder, {
                  id: r.id,
                  gene: s.gene,
                  population: s.population,
                  site: s.site,
                  minimum: s.minimum
                }, zh);
                group.setAttribute('aria-expanded', 'true');
              } catch {
                group.textContent = t('Retry group counts', '重新读取分组计数');
              } finally {
                group.disabled = false;
              }
            };
            panel.append(group, holder);
          };
          frag.append(panel);
        }
        projects.append(frag);
        if (!start) projects.scrollTop = 0;
      };
      // A previous answer needs only its first viewport until it comes into view.
      // Keep those nodes when appending the rest, including any open details.
      let observer;
      const stop = () => {
        observer?.disconnect();
        observer = null;
      };
      select.onchange = () => {
        stop();
        paint();
      };
      if (older && rows.length > 40 && typeof IntersectionObserver === 'function') {
        const first = 8;
        paint(0, first);
        const reveal = () => {
          if (observer) {
            stop();
            paint(first);
          }
        };
        observer = new IntersectionObserver(entries => {
          if (!projects.isConnected) stop();else if (entries.some(e => e.isIntersecting)) reveal();
        }, {
          rootMargin: '160px 0px'
        });
        observer.observe(projects);
        projects.addEventListener('focusin', reveal, {
          once: true
        });
        projects.addEventListener('scroll', reveal, {
          once: true
        });
      } else paint();
    }
    if (!older && (!s.matched || !s.projects)) {
      for (const q of [s.site ? t('All tissues', '全部组织') : '', s.code ? t('All diseases', '所有疾病') : ''].filter(Boolean)) {
        const b = document.createElement('button');
        b.type = 'button';
        b.textContent = q;
        b.onclick = () => ask112(b, q);
        area.append(b);
      }
    }
    root.querySelector('.answer68').after(area);
  }
  function draw126(root, d, zh, older) {
    const s = d.cross126;
    if (!s || d.compact || !s.rows?.length) return;
    const t = (en, cn) => zh ? cn : en;
    const area = document.createElement('section');
    area.className = 'joint112 organ126';
    const name = r => r.dx === 'PsO' ? t('Psoriatic skin', '银屑病皮肤') : t('Ulcerative colitis colon', '溃疡性结肠炎结肠');
    const num = v => Number(v).toPrecision(3);
    const list = document.createElement('div');
    list.className = 'cases112';
    for (const r of s.rows) {
      const a = r.spatial,
        b = r.protein;
      const item = document.createElement('details');
      const skin = r.dx === 'PsO';
      const sampling = skin ? t('Paired lesional and non-lesional biopsies averaged per participant', '每位受试者皮损与非皮损样本取平均') : t('Left colon at colectomy', '结肠切除术左侧结肠标本');
      const ref = skin ? t('Lesional vs healthy skin', '皮损与健康皮肤') : t('Untreated UC mucosa vs healthy colonic mucosa', '未治疗 UC 与健康结肠黏膜');
      const pass = skin ? t('HiMOHub screen', '平台复核条件') : t('Significant per source table', '原表标记显著');
      item.innerHTML = '<summary>' + esc(name(r)) + ' · ' + esc(r.gene) + '<b style="float:none;display:block;margin:3px 0">' + t('Protein', '蛋白') + ' ' + num(b.fc) + '×　RNA OR ' + num(a.odds_ratio) + '</b></summary>' + '<ul><li><strong>' + t('Tissue protein', '组织蛋白') + '</strong>　' + ref + ' · n = ' + Number(b.n_case) + ' vs ' + Number(b.n_ref) + '<br>' + esc(pass) + ' · ' + esc(b.screen) + '<br>' + link(b.url, b.study + ' ↗') + ' · ' + esc(b.sheet) + ' #' + Number(b.row) + '</li>' + '<li><strong>' + t('Spatial RNA', '空间 RNA') + '</strong>　' + esc(sampling) + ' · n = ' + Number(a.n) + ' · ' + Number(a.fields) + t(' analyzed fields', ' 个分析视野') + '<br>' + 'OR ' + num(a.odds_ratio) + ' (95% CI ' + num(a.odds_ratio_lo) + '–' + num(a.odds_ratio_hi) + ') · P ' + num(a.p) + ' · BH q ' + num(a.q) + '<br>' + link(a.source_url, a.project + ' ↗') + ' · ' + link(a.url, t('Compartment statistics', '区室统计') + ' ↗') + ' · ' + link(a.study_url, 'CD45 / PanCK ↗') + '</li></ul>';
      list.append(item);
    }
    area.append(list);
    const details = document.createElement('details');
    details.innerHTML = '<summary>' + t('What does the spatial OR measure?', '空间 OR 衡量什么？') + '</summary>' + t('Odds of the target RNA relative to nine other S100 program genes in PanCK-high CD45-low versus CD45-high PanCK-low cells. OR > 1 favors the first compartment. These are within-tissue comparisons. BH adjustment covers nine tests in three studies.', '比较 PanCK 高、CD45 低与 CD45 高、PanCK 低两类细胞中目标转录本相对于其余 9 个程序基因的比值。OR 大于 1 表示偏向前一类。比较在组织内完成，BH 校正覆盖 3 项研究的 9 次检验。') + '<div>' + esc(s.rows[0].spatial.reference_genes.join(' · ')) + '</div>';
    area.append(details);
    const actions = document.createElement('div');
    actions.className = 'actions82';
    const download = document.createElement('button');
    download.type = 'button';
    download.textContent = t('Matched evidence TSV', '分项证据 TSV');
    download.onclick = () => saveRows('HiMOHub_' + s.genes.join('_') + '_tissue_evidence', s.rows.map(r => {
      const row = {
        gene: r.gene,
        disease: r.disease,
        tissue: r.tissue,
        matching: r.matching
      };
      for (const k of ['protein', 'spatial']) for (const [name, value] of Object.entries(r[k])) {
        row[k + '_' + name] = Array.isArray(value) ? value.join(', ') : value ?? '';
      }
      return row;
    }));
    actions.append(download);
    if (!older) {
      if (s.mode === 'joint') {
        const b = document.createElement('button');
        b.type = 'button';
        b.dataset.browse132 = '';
        b.textContent = t('More genes', '更多基因');
        const dx = s.dx.length === 1 ? s.dx[0] + ' ' : '';
        b.onclick = () => ask112(b, t('Show ' + dx + 'extended panel for spatial RNA and tissue protein', '查看 ' + dx + '扩展面板的空间 RNA 和组织蛋白证据').replace(/  +/g, ' '));
        actions.append(b);
      }
      for (const q of [s.dx.length ? t('Both diseases', '两个病种') : '', s.genes.length === 1 ? t('Both genes', '两个基因') : '', s.mode === 'joint' ? t('Same donors?', '是同一批人吗？') : t('Tissue protein and spatial RNA', '组织蛋白与空间转录组')].filter(Boolean)) {
        const b = document.createElement('button');
        b.type = 'button';
        b.textContent = q;
        b.onclick = () => ask112(b, q);
        actions.append(b);
      }
    }
    area.append(actions);
    root.querySelector('.answer68').after(area);
  }
  function draw132(root, d, zh, older) {
    const s = d.panel132;
    if (!s?.rows?.length || d.compact) return;
    const t = (a, b) => zh ? b : a,
      num = v => Number(v).toPrecision(3);
    const area = document.createElement('section');
    area.className = 'joint112 panel132';
    const controls = document.createElement('div');
    controls.className = 'actions82';
    const menu = (name, label, opts) => {
      const select = document.createElement('select');
      select.dataset.pick132 = name;
      select.setAttribute('aria-label', label);
      select.style.maxWidth = '100%';
      for (const [value, caption] of opts) select.add(new Option(caption, value));
      select.onchange = paint;
      controls.append(select);
      return select;
    };
    const vals = k => [...new Set(s.rows.map(r => r[k]))].sort();
    const sites = {
      PsO: t('Psoriatic skin', '银屑病皮肤'),
      UC: t('UC colon', 'UC 结肠')
    };
    const dx = menu('dx', t('Disease', '疾病'), [['', t('All sites', '所有部位')], ...vals('dx').map(x => [x, sites[x]])]);
    const gene = menu('gene', t('Gene', '基因'), [['', t('All genes', '所有基因')], ...vals('gene').map(x => [x, x])]);
    const modes = [['', t('All matches', '全部匹配')], ['both', t('Pass both', '同时通过')], ['spatial', t('Spatial q < 0.05', '空间 q < 0.05')], ['protein', t('Pass protein screen', '通过蛋白筛选')]];
    const mode = menu('mode', t('Evidence', '证据'), modes);
    const list = document.createElement('div'),
      stats = document.createElement('div');
    stats.setAttribute('role', 'status');
    list.className = 'cases112';
    const download = document.createElement('button');
    download.type = 'button';
    controls.append(download);
    const reset = document.createElement('button');
    reset.type = 'button';
    reset.textContent = t('Reset', '重置');
    reset.onclick = () => {
      dx.value = gene.value = mode.value = '';
      paint();
    };
    controls.append(reset);
    const spatial = r => r.spatial.q < 0.05,
      protein = r => r.protein.passed,
      both = r => spatial(r) && protein(r);
    const html = document.createElement('button'),
      msg = document.createElement('span');
    html.type = 'button';
    html.dataset.report134 = '';
    html.textContent = 'Report HTML';
    msg.setAttribute('role', 'status');
    let version = 0;
    controls.append(html, msg);
    if (!older && !s.overlap && !s.genes?.length) {
      const shared = document.createElement('button');
      shared.textContent = t('Genes in both tissues', '皮肤与结肠交集');
      shared.type = 'button';
      shared.dataset.shared132 = '';
      shared.onclick = () => ask112(shared, t('Which genes have both spatial RNA and tissue protein evidence in both skin and colon?', '哪些基因在银屑病皮肤和 UC 结肠都有空间 RNA 和组织蛋白证据？'));
      controls.append(shared);
    }
    const methods = document.createElement('details');
    methods.innerHTML = '<summary>' + t('Reading the two assays', '两项检测如何解读') + '</summary>' + t('Protein ratios compare disease with healthy tissue. Each study uses its own screen. Spatial OR > 1 favors PanCK-high CD45-low cells over CD45-high PanCK-low cells for the target RNA relative to the other measured genes in its program. Each study adjusts across 67 gene–program tests. The assays used separate cohorts.', '蛋白倍数比较患病组织和健康组织，各研究分别筛选。空间 OR 大于 1 表示目标 RNA 相对于同程序其他实测基因，在 PanCK 高、CD45 低细胞中的占比高于 CD45 高、PanCK 低细胞。每项空间研究分别对 67 个基因与程序组合进行 BH 校正。两类检测来自不同队列。') + (s.rows.some(r => r.overlaps_main126) ? '<p>' + t('S100A8 and S100A9 reuse the original specimens. Here only the target is excluded from the reference. The primary analysis excludes both genes.', 'S100A8 和 S100A9 沿用主分析样本。扩展比较从参照集中仅去掉当前基因，主分析同时去掉这两个基因。') + '</p>' : '');
    area.append(controls, stats, list, methods);
    if (!older) {
      const follow = document.createElement('div');
      follow.className = 'actions82';
      for (const q of [t('Sample sizes?', '样本量是多少？'), t('Which studies?', '来自哪些研究？')]) {
        const b = document.createElement('button');
        b.type = 'button';
        b.textContent = q;
        b.onclick = () => ask112(b, q);
        follow.append(b);
      }
      // These follow-ups refer to the whole answer. Hide them on a narrowed display.
      const sync = () => {
        follow.hidden = !!(dx.value || gene.value || mode.value);
        follow.style.display = follow.hidden ? 'none' : '';
      };
      controls.addEventListener('change', sync);
      reset.addEventListener('click', sync);
      area.append(follow);
    }
    function paint() {
      const base = s.rows.filter(r => (!dx.value || r.dx === dx.value) && (!gene.value || r.gene === gene.value));
      const rows = base.filter({
        both,
        spatial,
        protein
      }[mode.value] || (() => true)).sort((a, b) => Number(both(b)) - Number(both(a)) || a.spatial.q - b.spatial.q || a.gene.localeCompare(b.gene) || a.dx.localeCompare(b.dx));
      const state = ++version;
      html.disabled = !rows.length;
      msg.textContent = '';
      html.onclick = async () => {
        if (html.disabled || !rows.length) return;
        html.disabled = true;
        msg.textContent = '';
        try {
          const {
            report134
          } = await import('/v30/report134.js');
          if (state !== version || !area.isConnected) return;
          const places = [...new Set(base.map(r => r.dx))],
            genes = [...new Set(base.map(r => r.gene))];
          const scope = [places.map(x => sites[x]).join(' / '), genes.length < 5 ? genes.join(', ') : genes.length + t(' genes', ' 个基因'), mode.selectedOptions[0].text].join(' · ');
          const page = report134(rows, base.length, scope, zh, s.overlap);
          dl('HiMOHub_' + (s.overlap ? 'shared' : 'panel') + '_' + (places.length === 1 ? places[0] : 'all') + '_' + (genes.length === 1 ? genes[0] : 'genes') + '_' + (mode.value || 'matches') + '.html', page, 'text/html;charset=utf-8');
        } catch (e) {
          if (state === version) msg.textContent = t('Unable to build report. Check the evidence or retry.', '未能生成报告。请核对证据或重试。');
        } finally {
          if (state === version) html.disabled = false;
        }
      };
      download.textContent = t('TSV', '下载 TSV') + ' (' + rows.length + ')';
      download.disabled = !rows.length;
      download.onclick = () => {
        if (rows.length) saveRows('HiMOHub_panel_' + (dx.value || 'all') + '_' + (gene.value || 'genes') + '_' + (mode.value || 'matches'), rows.map(r => {
          const flat = {
            analysis: r.analysis,
            disease: r.disease,
            tissue: r.tissue,
            gene: r.gene,
            program: r.program_name,
            matching: r.matching,
            overlaps_primary: r.overlaps_main126,
            passes_both: both(r),
            filter: mode.value || 'all'
          };
          for (const k of ['protein', 'spatial']) for (const [name, v] of Object.entries(r[k])) flat[k + '_' + name] = Array.isArray(v) ? v.join(', ') : v ?? '';
          return flat;
        }));
      };
      const counts = base.length ? [t('Matches ', '匹配 ') + base.length, t('Protein screen ', '蛋白通过 ') + base.filter(protein).length, t('Spatial q < 0.05 ', '空间 q < 0.05 ') + base.filter(spatial).length, t('Both ', '同时通过 ') + base.filter(both).length] : [t('No matching study pair for this selection.', '所选条件没有匹配的两项研究。')];
      stats.style.cssText = 'display:flex;flex-wrap:wrap;gap:2px 12px;margin-block:6px';
      stats.replaceChildren(...counts.map(text => {
        const span = document.createElement('span');
        span.textContent = text;
        return span;
      }));
      list.replaceChildren();
      list.style.maxHeight = rows.length === 1 ? 'none' : 'min(64vh,520px)';
      if (base.length && !rows.length) list.textContent = t('No matches pass this filter.', '没有记录通过当前筛选。');
      for (const r of rows) {
        const a = r.spatial,
          b = r.protein,
          skin = r.dx === 'PsO';
        const item = document.createElement('details');
        const measured = b.n_quantified == null ? t('Per-protein counts unavailable, imputation used', '未报告各蛋白实测人数，原研究有插补') : t('Quantified ', '实测 ') + b.n_quantified + '/' + (b.n_case + b.n_ref);
        const pLabel = skin ? t('Lesional vs healthy skin', '皮损与健康皮肤') : t('Untreated UC vs healthy mucosa', '未治疗 UC 与健康黏膜');
        const sample = skin ? t('Paired lesional and non-lesional samples averaged per individual', '皮损与非皮损样本按人取平均') : t('UC colectomy specimens', 'UC 结肠切除标本');
        item.innerHTML = '<summary>' + esc(r.gene) + ' · ' + esc(sites[r.dx]) + ' · ' + esc(r.program) + '<b style="float:none;display:block;margin:3px 0">' + t('Protein ', '蛋白 ') + num(b.fc) + '× ' + (b.passed ? t('(pass)', '（通过）') : t('(below screen)', '（未通过）')) + '　<span style="display:inline-block">RNA OR ' + num(a.odds_ratio) + ' · q ' + num(a.q) + '</span>' + '</b></summary>' + '<ul><li>' + esc(pLabel) + ' · ' + t('Cohorts ', '队列 ') + Number(b.n_case) + ' vs ' + Number(b.n_ref) + ' · ' + esc(measured) + '<br>' + esc(t(b.screen, skin ? 'S2 收录且报告 T < 0.05，倍数 ≥ 1.5 或 ≤ 1/1.5' : '原表标记 Significant UC_K')) + '<br>' + link(b.url, b.study + ' ↗') + ' · ' + link(b.source_url, b.sheet + ' #' + Number(b.row) + ' ↗') + '</li>' + '<li>' + sample + ' · ' + Number(a.n) + t(' participants', ' 人') + ' · ' + Number(a.fields) + t(' fields', ' 个视野') + '<br>OR ' + num(a.odds_ratio) + ' (95% CI ' + num(a.odds_ratio_lo) + '–' + num(a.odds_ratio_hi) + ') · P ' + num(a.p) + ' · BH q ' + num(a.q) + '<br>' + esc(r.program_name) + ' · ' + t('Reference genes ', '参照基因 ') + esc(a.reference_genes.join(', ')) + '<br>' + link(a.source_url, a.project + ' ↗') + ' · ' + link(a.study_url, 'CD45 / PanCK ↗') + '</li></ul>';
        list.append(item);
      }
    }
    paint();
    root.querySelector('.answer68').after(area);
  }
  function ask112(button, question) {
    const draft = document.querySelector(button.closest('#hist37') ? '#q37' : '#rq textarea');
    if (!draft || draft.readOnly) return;
    if (draft.value.trim()) {
      draft.focus();
      return;
    }
    button.dispatchEvent(new CustomEvent('ask68', {
      bubbles: true,
      detail: question
    }));
  }
  function second112(area, report, zh) {
    const t = (en, cn) => zh ? cn : en;
    const panel = document.createElement('details');
    panel.className = 'second112';
    panel.innerHTML = '<summary>' + t('Test a second gene in the same models', '在同一模型中增加一个基因') + '</summary>' + '<div><label>' + esc(report.gene) + ' + <input type="text" maxlength="24" autocomplete="off" placeholder="' + t('Gene symbol', '基因符号') + '"></label>' + '<button type="button">' + t('Compare', '共同筛查') + '</button></div>';
    const button = panel.querySelector('button'),
      input = panel.querySelector('input');
    input.oninput = () => input.setCustomValidity('');
    button.onclick = () => {
      const gene = input.value.trim().toUpperCase();
      if (!/^[A-Z0-9-]{2,24}$/.test(gene) || gene === report.gene) {
        input.setCustomValidity(t('Enter a different gene symbol.', '请填写另一个基因符号。'));
        input.reportValidity();
        return;
      }
      ask112(button, t('Add ' + gene + ' in the same models', '加上 ' + gene + ' 一起看'));
    };
    input.onkeydown = e => {
      if (e.key === 'Enter' && !e.isComposing) {
        e.preventDefault();
        e.stopPropagation();
        button.click();
      }
    };
    area.querySelector('.method104').before(panel);
  }
  function render112(root, d, zh, older) {
    const info = d.joint112,
      rows = d.records?.filter(x => x.kind === 'Joint model' && x.summary && Array.isArray(x.models));
    if (!info || d.compact || !rows || rows.length !== info.tested_diseases) return;
    const t = (en, cn) => zh ? cn : en;
    const area = document.createElement('section');
    area.className = 'joint112';
    const labels = info.genes.map((g, i) => g + ' ' + info.individual_models[i]).join(' · ');
    const together = t('Models testing both', '共同受检模型') + ' ' + info.tested_models + '/' + info.eligible_models;
    const sub = t('Source groups', '来源组') + ' ' + info.distinct_sources;
    const rowTitle = t('Within-model comparisons', '同一模型内比较');
    area.setAttribute('aria-label', rowTitle);
    area.innerHTML = '<div class="counts112"><strong>' + esc(together) + '</strong><span>' + esc(labels) + '</span><span>' + esc(sub) + '</span></div>';
    root.querySelector('.answer68').after(area);
    if (!rows.length) return;
    const up = info.direction === 'higher';
    const actions = document.createElement('div');
    actions.className = 'controls104';
    const options = [['joint', t('Both ' + (up ? 'higher' : 'lower'), up ? '共同升高' : '共同降低'), x => x.requested], ['replicated', t('At least two sources', '至少两个来源支持'), x => x.requested >= 2], ['reverse', t('Both ' + (up ? 'lower' : 'higher'), up ? '共同降低' : '共同升高'), x => x.opposite], ['opposed', t('Genes move in opposite directions', '两基因方向相反'), x => x.discordant], ['all', t('All tested diseases', '全部受检疾病'), () => true]];
    actions.innerHTML = '<select aria-label="' + rowTitle + '">' + options.map(([k, title, filter]) => '<option value="' + k + '">' + title + ' (' + rows.filter(r => filter(r.summary)).length + ')</option>').join('') + '</select><button type="button">' + t('Model results', '同模型结果') + ' TSV ↓</button>';
    const menu = actions.firstElementChild,
      save = actions.lastElementChild;
    const list = document.createElement('div');
    list.className = 'cases112';
    area.append(actions, list);
    const chosen = () => rows.filter(r => options.find(x => x[0] === menu.value)[2](r.summary));
    const num = x => Number.isFinite(x) ? Number(x.toPrecision(4)) : '—';
    function comparison(m) {
      const names = info.genes.map(g => {
        const v = m.stats[g],
          url = href88(v.url);
        const ci = Number.isFinite(v.lo) && Number.isFinite(v.hi) ? ' [' + num(v.lo) + ', ' + num(v.hi) + ']' : '';
        return '<div>' + (url ? link(url, g + ' ↗') : esc(g)) + ' · log₂FC <b>' + num(v.effect) + '</b>' + ci + ' · P ' + num(v.p) + ' · BH q ' + num(v.q) + '</div>';
      });
      const status = m.requested || m.opposite ? m.requested === up ? '↑ ↑' : '↓ ↓' : m.discordant ? m.stats[info.genes[0]].effect > 0 ? '↑ ↓' : '↓ ↑' : '';
      const proj = m.project.replace(/^(CELLxGENE|HCA)\/([a-f0-9]{8})-[a-f0-9-]{27}$/i, '$1 $2');
      return '<li><strong>' + esc(proj + ' · ' + m.tissue) + '</strong> ' + esc(status) + '<div>' + esc(m.case + ' − ' + m.ref) + ' · n = ' + m.n_case + ' vs ' + m.n_ref + (m.paired ? t(' · paired', ' · 配对') : '') + '</div>' + names.join('') + '</li>';
    }
    function paint() {
      const visible = chosen();
      list.replaceChildren();
      save.disabled = !visible.length;
      if (!visible.length) {
        list.textContent = t('No matching diseases.', '没有符合筛选条件的病种。');
        return;
      }
      for (const row of visible) {
        const item = document.createElement('details'),
          r = row.summary;
        item.dataset.dx = r.dx;
        const text = zh ? r.disease : r.label;
        const field = menu.value === 'opposed' ? 'discordant' : menu.value === 'reverse' ? 'opposite' : 'requested';
        const sign = field === 'discordant' ? '↕' : field === 'requested' === up ? '↑ ↑' : '↓ ↓';
        item.innerHTML = '<summary>' + esc(text) + ' <b>' + sign + ' ' + r[field] + '/' + r.sources + '</b></summary>';
        item.ontoggle = () => {
          if (!item.open || item.querySelector('ul')) return;
          const order = m => m[field] ? 0 : m.requested ? 1 : 2;
          const models = [...row.models].sort((a, b) => order(a) - order(b));
          item.insertAdjacentHTML('beforeend', '<ul>' + models.map(comparison).join('') + '</ul>');
        };
        list.append(item);
        if (info.focus || info.show_sources) item.open = true;
      }
    }
    save.onclick = () => {
      const out = chosen().flatMap(row => row.models.map(m => {
        const {
          stats,
          ...base
        } = m;
        const fields = {
          ...base,
          disease: row.summary.label,
          reference: info.category,
          criterion: info.criterion,
          direction: info.direction
        };
        info.genes.forEach((g, i) => {
          fields['gene_' + (i + 1)] = g;
          for (const field of ['effect', 'lo', 'hi', 'p', 'q', 'url']) fields[field + '_' + (i + 1)] = field === 'url' ? href88(stats[g].url) : stats[g][field];
        });
        return fields;
      }));
      if (out.length) saveRows('HiMOHub_' + info.genes.join('_') + '_' + menu.value + '_matched_models', out);
    };
    menu.value = rows.some(x => x.summary.requested) ? 'joint' : 'all';
    menu.onchange = paint;
    paint();
    const method = document.createElement('details');
    method.innerHTML = '<summary>' + t('Model selection', '模型选择') + '</summary>' + t('Both genes must pass the specified cutoff in the same representative model. One commonly tested model per disease and source was chosen by reference, tier, sample size and model ID. Brackets show 95% CIs. Counts describe models, not co-expression in individual cells.', '仅计入两个基因在同一模型内均达阈值的结果。先取共同受检模型，再按对照、证据层级、样本数和编号为每个病种的每个来源选一个代表。方括号为 95% 置信区间。该结果不能推断单个细胞内的共表达。');
    area.append(method);
    if (!older) {
      const bar = document.createElement('div');
      bar.className = 'actions82';
      const change = q => {
        const b = document.createElement('button');
        b.type = 'button';
        b.textContent = q;
        b.onclick = () => ask112(b, q);
        bar.append(b);
      };
      change(t('Use ', '改用 ') + (info.metric === 'p' ? 'BH q' : t('Nominal P', '未校正 P')) + ' ' + info.op + ' ' + info.value);
      if (info.focus) change(t('All diseases', '全部病种'));
      area.append(bar);
    }
  }
  function strata104(root, d, zh, older) {
    const report = d.strata104;
    if (!report || !d.records?.length || d.compact) return;
    const records = d.records.filter(x => x.kind === 'Disease evidence' && x.summary && Array.isArray(x.models));
    if (!records.length) return;
    const t = (en, cn) => zh ? cn : en;
    const labels = x => zh ? x.summary.disease : x.summary.label;
    const upper = report.direction === 'higher';
    const metric = report.criterion108 || {
      metric: 'q',
      op: '<',
      value: 0.05,
      label: 'BH q < 0.05'
    };
    const display = row => row.display108 || {
      positive: row.summary.positive_q05,
      negative: row.summary.negative_q05,
      requested: row.summary.requested_q05,
      opposite: row.summary.opposite_q05
    };
    const short108 = (metric.metric === 'p' ? 'P' : 'q') + ' ' + metric.op + ' ' + metric.value;
    const controls = [['requested', t(upper ? 'Higher' : 'Lower', upper ? '升高' : '降低'), x => display(x).requested > 0], ['all', t('All tested', '全部受检'), () => true], ['opposite', t(upper ? 'Lower' : 'Higher', upper ? '降低' : '升高'), x => display(x).opposite > 0], ['both', t('Both directions', '双向均有'), x => display(x).positive > 0 && display(x).negative > 0]];
    const area = document.createElement('section');
    area.className = 'strata104';
    const label = t('Diseases by ', '按模型查看病种 · ') + metric.label;
    area.setAttribute('aria-label', label);
    const note = t('One tested model per source and disease. BH q applies within each model. A source can contribute to several diseases.', '每种疾病的每个来源取一个代表模型，BH 校正在模型内完成。同一来源可覆盖多个病种。');
    area.innerHTML = '<div class="controls104"><select aria-label="' + esc(label) + '">' + controls.map(([id, text, fn]) => '<option value="' + id + '">' + text + ' (' + records.filter(fn).length + ')</option>').join('') + '</select><button type="button">' + t('Models', '模型') + ' TSV ↓</button></div>' + '<div class="header104"><b>' + t('Disease', '疾病') + '</b><b>' + t('Sources', '来源') + '</b><b>↑ ' + esc(short108) + '</b><b>↓ ' + esc(short108) + '</b></div><div class="list104"></div><details class="method104"><summary>' + t('How sources were counted', '来源如何计数') + '</summary>' + note + ' ' + t('Selection used the comparator, evidence tier and sample size before the model ID. Effect and P values did not determine selection.', '按参照组、证据等级和样本量等信息选择，平局按模型编号区分。选择不依赖效应或 P 值。') + '<br>' + t('Tested disease–source pairs', '疾病与来源组合') + ' ' + report.source_disease_pairs + ' · ' + t('Unique sources', '去重来源') + ' ' + report.distinct_sources + ' · ' + t('Models without a disease code excluded', '排除未分配病种的模型') + ' ' + report.unassigned_tested + '</details>';
    const menu = area.querySelector('select'),
      list = area.querySelector('.list104'),
      save = area.querySelector('button');
    const num = v => Number.isFinite(v) ? String(+v.toPrecision(3)) : '—';
    const full = () => records.filter(controls.find(r => r[0] === menu.value)[2]);
    const model = r => {
      const p = r.project.replace(/^GEO\//, '').replace(/^(HCA|CELLxGENE)\/([a-z0-9]{8})-[0-9a-f-]{27}$/i, '$1 $2');
      const ci = Number.isFinite(r.lo) && Number.isFinite(r.hi) ? ' [95% CI ' + num(r.lo) + ', ' + num(r.hi) + ']' : '';
      return '<li>' + link(r.url, p + ' · ' + r.tissue + ' ↗') + '<div>' + esc(r.case + ' − ' + r.ref) + ' · n = ' + r.n_case + ' vs ' + r.n_ref + (r.paired ? t(' · paired', ' · 配对') : '') + '</div><b>log₂FC ' + (r.effect > 0 ? '+' : '') + num(r.effect) + '</b>' + ci + ' · P = ' + num(r.p) + ' · BH q = ' + num(r.q) + '</li>';
    };
    function paint() {
      const items = full();
      list.replaceChildren();
      save.disabled = items.length === 0;
      if (!items.length) {
        list.textContent = t('No source meets this criterion.', '没有来源符合当前条件。');
        return;
      }
      for (const row of items) {
        const r = row.summary,
          node = document.createElement('details');
        node.className = 'row104';
        node.dataset.dx = r.dx;
        node.innerHTML = '<summary><span>' + esc(labels(row)) + '</span><b>' + r.sources + '</b><b' + (display(row).positive ? ' class="up104"' : '') + '>' + display(row).positive + '</b><b' + (display(row).negative ? ' class="dn104"' : '') + '>' + display(row).negative + '</b></summary>';
        node.addEventListener('toggle', () => {
          if (!node.open || node.querySelector('ol')) return;
          const html = '<div class="sub104">' + link(row.url, t('Open donor comparisons', '查看供者比较') + ' ↗') + ' · ' + t('All directions', '全部来源方向') + ' ↑ ' + r.positive + ' ↓ ' + r.negative + (r.zero ? ' = ' + r.zero : '') + '</div><ol>' + row.models.map(model).join('') + '</ol>';
          node.insertAdjacentHTML('beforeend', html);
          if (!older) {
            const button = document.createElement('button');
            button.type = 'button';
            button.dataset.focus106 = r.dx;
            button.textContent = t('Ask about this disease', '追问该疾病');
            button.onclick = () => {
              const input = document.querySelector(root.closest('#hist37') ? '#q37' : '#rq textarea');
              if (!input || input.readOnly) return;
              if (input.value.trim()) {
                input.focus();
                return;
              }
              const text = zh ? '查看' + r.disease + '的模型' : 'Show models for ' + r.label;
              button.dispatchEvent(new CustomEvent('ask68', {
                bubbles: true,
                detail: text
              }));
            };
            const actions = document.createElement('div');
            actions.className = 'actions82';
            actions.append(button);
            node.querySelector('.sub104').after(actions);
          }
        });
        list.append(node);
      }
    }
    save.onclick = () => {
      const rows = full().flatMap(r => r.models.map(m => ({
        ...m,
        url: new URL(m.url, location.origin).href,
        model_url: new URL(m.model_url, location.origin).href,
        origin: new URL(m.origin, location.origin).href,
        source_count: r.summary.sources,
        display_criterion: metric.label,
        display_higher: display(r).positive,
        display_lower: display(r).negative,
        higher_q05: r.summary.positive_q05,
        lower_q05: r.summary.negative_q05
      })));
      if (rows.length) saveRows('HiMOHub_' + report.gene + '_' + report.category + '_' + report.direction + '_' + menu.value + '_diseases', rows);
    };
    menu.value = records.some(x => display(x).requested > 0) ? 'requested' : 'all';
    if (!older) {
      const bar = document.createElement('div');
      bar.className = 'actions82';
      const button = document.createElement('button');
      button.type = 'button';
      button.dataset.metric108 = metric.metric === 'q' ? 'p' : 'q';
      const key = metric.metric === 'q' ? t('Nominal P', '未校正 P') : 'BH q';
      const query = t('Use ', '改用 ') + key + ' ' + metric.op + ' ' + metric.value;
      button.textContent = query;
      button.onclick = () => {
        const input = document.querySelector(root.closest('#hist37') ? '#q37' : '#rq textarea');
        if (!input || input.readOnly) return;
        if (input.value.trim()) {
          input.focus();
          return;
        }
        button.dispatchEvent(new CustomEvent('ask68', {
          bubbles: true,
          detail: query
        }));
      };
      bar.append(button);
      area.querySelector('.method104').before(bar);
    }
    menu.onchange = paint;
    paint();
    root.querySelector('.answer68').after(area);
    if (!d.compact && records.length && records.length === report.tested_diseases) {
      const box110 = document.createElement('div');
      area.after(box110);
      HiMOSensitivity110.mount(box110, d, {
        zh
      });
      if (!older) second112(area, report, zh);
    }
  }
  function forest101(root, rows, zh) {
    if (rows.length < 2) return;
    const evidence = root.querySelector('.evidence68');
    if (!evidence) return;
    const tr = (en, cn) => zh ? cn : en;
    const count = rows.filter(r => r.cited).length;
    const pass = (r, k) => Number.isFinite(r[k]) && r[k] >= 0 && r[k] < .05;
    const valid = r => Number.isFinite(r.CI_low) && Number.isFinite(r.CI_high) && r.CI_low <= r.log2FC && r.log2FC <= r.CI_high;
    const display = x => Number.isFinite(x) ? String(+x.toPrecision(3)) : '—';
    const signed = x => (x > 0 ? '+' : '') + display(x);
    const box = document.createElement('details');
    box.className = 'forest101';
    box.innerHTML = '<summary>' + tr('Compare effects by study', '按研究比较效应') + ' · ' + tr(rows.length + ' models', rows.length + ' 个模型') + '</summary>';
    evidence.before(box);
    box.addEventListener('toggle', () => {
      if (!box.open || box.dataset.drawn) return;
      const scale = Math.max(...rows.map(r => valid(r) ? Math.max(Math.abs(r.CI_low), Math.abs(r.CI_high)) : Math.abs(r.log2FC)));
      const span = scale ? Number((scale * 1.09).toPrecision(2)) : 1;
      if (!Number.isFinite(span) || !span) {
        box.remove();
        return;
      }
      const pos = x => 50 + 50 * (x / span);
      const groups = new Map();
      for (const r of rows) {
        const key = JSON.stringify([r.gene, r.disease]);
        if (!groups.has(key)) groups.set(key, []);
        groups.get(key).push(r);
      }
      const sets = [...(count < rows.length ? [['cited', tr('Cited in answer', '回答引用'), r => r.cited]] : []), ['all', tr('All models', '全部模型'), () => true], ['adj', 'BH q < 0.05', r => pass(r, 'BH_q')], ['raw', tr('Nominal P < 0.05', '未校正 P < 0.05'), r => pass(r, 'P')]];
      box.insertAdjacentHTML('beforeend', '<div class="strip101"><select aria-label="' + tr('Model filter', '筛选模型') + '">' + sets.map(([key, title, test]) => '<option value="' + key + '">' + esc(title) + ' (' + rows.filter(test).length + ')</option>').join('') + '</select><button type="button">' + tr('Selected models', '当前模型') + ' TSV ↓</button></div><div class="key101">log₂FC · 95% CI <span>● BH q &lt; 0.05</span></div><div class="body101"></div>');
      const area = box.querySelector('.body101'),
        choose = box.querySelector('select'),
        download = box.querySelector('button');
      let selected = [];
      const draw = () => {
        const test = sets.find(x => x[0] === choose.value)[2];
        selected = [];
        const blocks = [];
        for (const list of groups.values()) {
          const models = list.filter(test);
          if (!models.length) continue;
          selected.push(...models);
          const head = esc(models[0].gene + ' · ' + models[0].disease);
          const axis = '<div class="axis101"><span>−' + display(span) + '</span><span>0</span><span>+' + display(span) + '</span></div>';
          blocks.push('<div class="head101"><b>' + head + '</b>' + axis + '</div>' + models.map(r => {
            const effect = r.log2FC;
            const color = effect > 0 ? '#bf4125' : effect < 0 ? '#09679a' : '#343b47';
            const marker = '<i class="pt101" style="left:' + pos(effect) + '%;background:' + (pass(r, 'BH_q') ? 'currentColor' : 'white') + '"></i>';
            const ci = valid(r) ? '<i class="ci101" style="left:' + pos(r.CI_low) + '%;right:' + (100 - pos(r.CI_high)) + '%"></i>' : '';
            const label = esc((r.project || '').replace(/^GEO\//i, '').replace(/^(HCA|CELLxGENE)\/([a-z0-9]{8})-[0-9a-f-]{27}$/i, '$1 $2') + ' · ' + r.tissue);
            const nums = signed(effect) + (valid(r) ? ' [' + display(r.CI_low) + ', ' + display(r.CI_high) + ']' : ' · ' + tr('CI unavailable', '无区间'));
            const contrast = esc(r.case + ' − ' + r.reference);
            const n = esc('n = ' + r.n_case + ' vs ' + r.n_reference + (r.paired ? tr(' · paired', ' · 配对') : ''));
            return '<div class="line101" data-eid="' + esc(r.evidence_id) + '"><div class="id101">' + link(r.source_url, label + ' ↗') + '<div>' + contrast + '</div><div>' + n + '</div></div>' + '<div class="bar101" aria-hidden="true" style="color:' + color + '">' + ci + marker + '</div>' + '<div class="value101"><b>' + nums + '</b><div>P = ' + display(r.P) + ' · BH q = ' + display(r.BH_q) + '</div></div></div>';
          }).join(''));
        }
        area.innerHTML = blocks.join('') || '<p role="status">' + tr('No models in this selection.', '该范围内没有模型。') + '</p>';
        download.disabled = !selected.length;
      };
      download.onclick = () => {
        if (selected.length) saveRows('HiMOHub_' + [...new Set(selected.map(r => r.gene))].join('_') + '_' + choose.value + '_models', selected);
      };
      choose.onchange = draw;
      draw();
      box.dataset.drawn = '1';
    });
  }
  function bindOverview90(root, d, zh) {
    const box = root.querySelector('.extra68');
    if (!box || box.querySelector('[data-overview90]')) return;
    const rows = overviewRows90(d);
    if (!rows.length) return;
    const button = document.createElement('button');
    button.type = 'button';
    button.dataset.overview90 = '';
    button.textContent = zh ? '来源模型 TSV' : 'Source models TSV';
    button.title = zh ? '每行一项比较，供者数仅适用于该模型' : 'One comparison per row. Donor counts apply to each model.';
    button.onclick = () => saveRows('HiMOHub_' + [...new Set(rows.map(r => r.gene))].join('_') + '_sources', rows);
    box.prepend(button);
    forest101(root, rows, zh);
  }

  // This renderer receives one answer only. Do not pass the chat, question, form or DOM contents.
  function bindReview109(root, d) {
    if (!d?.result || d.compact || d.panel88 || d.strata104 || d.upload || d.workspace || d.chart?.kind && !['gene', 'tissue'].includes(d.chart.kind)) return;
    const ids = d.result.ids;
    if (!Array.isArray(ids) || !ids.length || new Set(ids).size !== ids.length || !Array.isArray(d.records)) return;
    const zh = d.scope?.zh,
      t = (en, cn) => zh ? cn : en;
    const count = n => Number.isSafeInteger(n) && n >= 0;
    const pct = n => Number.isFinite(n) && n >= 0 && n <= 100;
    const prob = n => Number.isFinite(n) && n >= 0 && n <= 1;
    const text = s => typeof s === 'string' && s.trim().length > 0;
    const selected = [];
    for (const id of ids) {
      const found = d.records.filter(r => r.id === id);
      if (found.length !== 1 || !/^([A-Z]+)[0-9]+$/.test(id)) return;
      const r = found[0];
      if (!d.result.evidence?.some(e => e.id === id && e.url === r.url)) return;
      selected.push(r);
    }
    const tissue = selected.every(r => r.kind === 'Tissue summary');
    if (!tissue && !selected.every(r => ['Donor model', 'Matched controls'].includes(r.kind))) return;
    const local = (raw, path, query) => {
      if (!text(raw)) return;
      let url;
      try {
        url = new URL(raw, location.origin);
      } catch {
        return;
      }
      if (!['https:', 'http:'].includes(url.protocol) || url.origin !== location.origin || url.username || url.password || url.hash || url.pathname !== path) return;
      const keys = Object.keys(query);
      if (Array.from(url.searchParams).length !== keys.length || !keys.every(k => url.searchParams.get(k) === String(query[k]))) return;
      return url.href;
    };
    const tissueLink = (url, m, sites) => local(url, '/analysis', {
      tool: 'tissue',
      gene: m.gene,
      population: m.population,
      sites,
      level: m.level,
      filter: m.labels
    });
    const rows = [];
    for (const r of selected) {
      const m = tissue ? r.stats : r.model || r.stats;
      if (!m || !text(m.gene)) return;
      if (tissue) {
        if (!['lineage', 'subtype'].includes(m.level) || !['all', 'inflamed', 'lesional', 'mucosa', 'inflamed_mucosa'].includes(m.labels) || !text(m.population) || !text(m.site) || ![m.measured_projects, m.measured_sources, m.measured, m.detected, m.projects_ge20].every(count) || m.detected > m.measured || m.measured_sources > m.measured_projects || m.projects_ge20 > m.measured_projects || (m.measured ? !m.measured_sources || !pct(m.pooled_pct) || !pct(m.median_project_pct) || Math.abs(m.pooled_pct - 100 * m.detected / m.measured) > 1e-6 : m.pooled_pct != null || m.median_project_pct != null || m.measured_projects) || (m.projects_ge20 ? !pct(m.median_pct_ge20) : m.median_pct_ge20 != null)) return;
        const url = tissueLink(r.url, m, m.site);
        if (!url) return;
        rows.push({
          id: r.id,
          m,
          url
        });
      } else {
        if (m.unit !== 'donor' || ![m.key, m.project, m.tissue, m.case, m.ref, m.label, m.source].every(text) || ![m.n_case, m.n_ref].every(n => count(n) && n > 0) || !count(m.id) || typeof m.paired !== 'boolean' || ![m.effect, m.lo, m.hi].every(Number.isFinite) || m.lo > m.hi || !prob(m.p) || !prob(m.q)) return;
        const url = local(r.url, '/study', {
          id: m.id,
          tab: 'genes',
          model: m.key,
          gene: m.gene
        });
        if (!url) return;
        rows.push({
          id: r.id,
          m,
          url
        });
      }
    }
    const first = rows[0].m;
    if (!rows.every(({
      m
    }) => m.gene === first.gene && (!tissue || m.population === first.population && m.level === first.level))) return;
    const joined = tissue && rows.length > 1 && rows.every(({
      m
    }) => m.labels === first.labels) && tissueLink(d.view71?.url, first, rows.map(r => r.m.site).join(','));
    const name = tissue ? t('Tissue detection', '组织检出率') : t('Donor models', '供者模型');
    const title = [first.gene, tissue ? first.population : '', name].filter(Boolean).join(' · ');
    const n = x => x.toLocaleString('en-US');
    const num = x => String(Number(x.toPrecision(5)));
    const rate = x => x == null ? '—' : x > 0 && x < .01 ? '<0.01%' : x > 99.99 && x < 100 ? '>99.99%' : x.toFixed(2) + '%';
    const cell = (label, a, b) => '<div><dt>' + esc(label) + '</dt><dd>' + esc(a) + (b ? '<small>' + esc(b) + '</small>' : '') + '</dd></div>';
    const go = (url, label) => '<a href="' + esc(url) + '" rel="noopener noreferrer" target="_blank" referrerpolicy="no-referrer">' + esc(label) + ' ↗<span>' + esc(url) + '</span></a>';
    const panel = ({
      id,
      m,
      url
    }) => {
      const head = tissue ? m.site + ' · ' + m.labels : m.project + ' · ' + m.tissue;
      const group = tissue ? '' : m.case + ' − ' + m.ref + ' · ' + m.label + ' · ' + (m.paired ? t('Paired', '配对') : t('Unpaired', '非配对'));
      const values = tissue ? cell(t('Projects / sources', '项目 / 来源'), n(m.measured_projects) + ' / ' + n(m.measured_sources)) + cell(t('Project median', '项目中位数'), rate(m.median_project_pct)) + cell(t('Pooled detection', '合并检出率'), rate(m.pooled_pct), m.measured ? n(m.detected) + ' / ' + n(m.measured) : t('Not measured', '未测量')) + cell(t('Median, n ≥ 20', '中位数，n ≥ 20'), rate(m.median_pct_ge20), n(m.projects_ge20) + t(' projects', ' 个项目')) : cell(t('Donors by group', '两组供者数'), n(m.n_case) + ' / ' + n(m.n_ref), count(m.n_donors) ? t('In model ', '模型供者数 ') + n(m.n_donors) : '') + cell('log₂FC', num(m.effect), '95% CI [' + num(m.lo) + ', ' + num(m.hi) + ']') + cell('P', num(m.p)) + cell('BH q', num(m.q));
      return '<section><h2><b>' + esc(id) + '</b>' + esc(head) + '</h2>' + (group ? '<p>' + esc(group) + '</p>' : '') + '<dl class="' + (tissue ? 'tissue' : 'model') + '">' + values + '</dl>' + (tissue ? '' : '<p class="key">' + esc(t('Source group ', '来源组 ') + m.source) + '</p>') + go(url, tissue ? t('Open tissue', '查看组织') : t('Open donor model', '查看供者模型')) + '</section>';
    };
    const note = tissue ? t('Each measured project has equal weight in the median. Pooled detection uses detected / measured profiles. The last median uses projects with at least 20 measured profiles.', '项目中位数赋予每个有测量值的项目相同权重。合并检出率为检出表达谱数除以已测表达谱数。最后一列仅纳入至少有 20 条已测表达谱的项目。') : t('Estimates follow the displayed group order. Each model has its own donor counts. BH q is adjusted for multiple testing.', '效应方向按上方两组顺序计算。供者数按模型分别列出。BH q 为多重检验校正后的结果。');
    const stamp = [d.version, d.date].filter(Boolean).join(' · ');
    function document109(downloaded = false) {
      const localHint = downloaded && ['127.0.0.1', 'localhost', '[::1]'].includes(location.hostname) ? '<p>' + esc(t('To reopen a local result from disk, paste its address into the browser on the computer running HiMOHub.', '从离线文件重开本机结果时，请在运行 HiMOHub 的电脑上将核验地址粘贴到浏览器地址栏。')) + '</p>' : '';
      return '<!doctype html><html lang="' + (zh ? 'zh-CN' : 'en') + '"><head><meta charset="utf-8">' + '<meta http-equiv="Content-Security-Policy" content="default-src \'none\'; style-src \'unsafe-inline\'; base-uri \'none\'; form-action \'none\'">' + '<meta name="referrer" content="no-referrer"><meta name="viewport" content="width=device-width,initial-scale=1">' + '<title>HiMOHub · ' + esc(title) + '</title><style>' + "*{box-sizing:border-box}\nbody{margin:0;font:16px/1.5 Arial,sans-serif;color:#112544;background:#f4f8fb;font-variant-numeric:tabular-nums}\nmain{max-width:960px;margin:24px auto;background:white;padding:32px 40px}\nheader{display:flex;justify-content:space-between;gap:12px;align-items:center;flex-wrap:wrap;border-bottom:3px solid #144f83;padding-bottom:12px;font-size:.9em}\nheader strong{font-size:1.35em}header span{color:#006f78}\nh1{font-size:1.55em;line-height:1.25;margin:18px 0 12px}\np{margin:.5em 0}\n.lead{background:#eff6fb;border-left:4px solid #17689e;padding:12px 16px;margin:0 0 16px;font-size:1.1em}\nsection{margin:18px 0;break-inside:avoid}\nh2{font-size:1.08em;line-height:1.35;margin:.35em 0;overflow-wrap:anywhere}\nh2 b{display:inline-block;margin-right:.6em;color:#00666c}\n.key{font-size:.91em}\ndl{display:grid;grid-template-columns:repeat(2,minmax(0,1fr)) minmax(0,.66fr) minmax(0,.66fr);border:1px solid #b8cfe2;margin:8px 0}\ndl.tissue{grid-template-columns:1.1fr 1fr 1.4fr 1fr}\ndl div{padding:8px;border-right:1px solid #b8cfe2}\ndl div:last-child{border-right:0}\ndt{font-size:.9em}\ndd{margin:0;font-weight:bold}\ndd small{display:block;font-weight:400;font-size:.89em}\na{color:#075694;text-underline-offset:2px}\na span{display:block;color:#16273d;font-size:13px;overflow-wrap:anywhere}\nfooter{border-top:1px solid #9db9d0;padding:10px 0 0;margin-top:15px;font-size:.9em}\n@media screen and (max-width:780px){\n body{font-size:15px}\n main{padding:14px;margin:0}\n main dl,main dl.tissue{grid-template-columns:1fr 1fr}\n dl div:nth-child(2){border-right:0}\n dl div:nth-child(-n+2){border-bottom:1px solid #b8cfe2}\n}\n@media print{\n @page{size:A4;margin:14mm}\n body{background:white;color:#000;font-size:10pt}\n main{margin:0;padding:0}\n .lead{background:white;border:1px solid #8ca8be}\n section{margin:14px 0}\n dl div{padding:5px 7px}\n a span{font-size:9pt;color:#000}\n footer{break-inside:avoid}\n}\n" + '</style></head><body><main>' + '<header><strong>HiMO<span>Hub</span></strong>' + esc(stamp) + '</header><h1>' + esc(title) + '</h1>' + '<p class="lead">' + esc(d.result.answer) + '</p>' + (joined ? go(joined, t('Reopen tissue comparison', '重开组织比较')) : '') + rows.map(panel).join('') + '<footer>' + esc(note) + localHint + '</footer></main></body></html>';
    }
    const button = document.createElement('button');
    button.type = 'button';
    button.dataset.print109 = '';
    button.textContent = 'Report HTML';
    button.title = 'Download this answer and its cited evidence';
    button.onclick = () => dl('HiMOHub_' + first.gene.replace(/[^a-zA-Z0-9_.-]/g, '_') + '_' + (tissue ? 'tissue' : 'donors') + '.html', document109(true), 'text/html;charset=utf-8');
    const preview = document.createElement('button');
    preview.type = 'button';
    preview.dataset.preview109 = '';
    preview.textContent = 'Print view';
    preview.title = 'Open the report with links to the cited results';
    preview.onclick = () => {
      const blob = new Blob([document109()], {
        type: 'text/html;charset=utf-8'
      });
      const a = document.createElement('a');
      a.href = URL.createObjectURL(blob);
      a.target = '_blank';
      a.rel = 'noopener noreferrer';
      a.click();
      setTimeout(() => URL.revokeObjectURL(a.href), 60000);
    };
    root.querySelector('[data-md]').before(preview, button);
  }

  // Reconstruct a scoped research question from the public result only. Never read
  // a prompt, draft, memory, transcript or upload. Existing downloads are retained.
  // Missing comparisons are never promoted to result records.
  function question354(d) {
    const z = d.missing354;
    const sel = [z.summary.map(r => r.gene).join(', '), z.disease, z.site, z.control, z.assay === 'all' ? '' : z.assay, z.donors_only ? 'donors' : '', z.only.join(', '), z.exclude.length ? 'exclude ' + z.exclude.join(', ') : ''].filter(Boolean);
    return {
      task: 'rna_coverage',
      public_question: [...sel, d.scope.zh ? '哪些 RNA 比较缺少检验？' : 'Which RNA comparisons lack a test?'].join(' · '),
      direction_rule: 'case minus reference on each reported scale',
      test_basis: 'counts within the selected RNA catalogue subset'
    };
  }
  function reason354(r, zh) {
    const label = {
      not_listed: ['Gene absent from the donor result table. Filtering reason unavailable.', '供者结果表未列该基因，未记录筛选原因。'],
      no_exact_mapping: ['No exact symbol mapping in this matrix.', '矩阵中无精确基因映射。'],
      zero_within_arm_variance: ['Zero variance within both groups.', '两组的组内方差均为零。'],
      no_finite_arm: ['No finite measurements in at least one group.', '至少一组没有有效测量。'],
      unresolved: ['No test result. Reason unavailable.', '未提供检验结果及原因。']
    };
    return (label[r.reason] || label.unresolved)[zh ? 1 : 0];
  }
  function summary354(d) {
    const z = d.missing354,
      zh = d.scope.zh,
      parts = [];
    for (const v of z.summary) {
      parts.push([v.gene, v.eligible ? v.tested + '/' + v.eligible + ' comparisons tested' : 'No eligible comparison', v.tested_sources + '/' + v.registered_sources + ' registered sources with tests', v.q_available + ' with q'].join(' · '));
      for (const r of z.rows.filter(r => r.gene === v.gene)) {
        parts.push([r.project, r.case + ' vs ' + r.ref, r.design_n1 + ' vs ' + r.design_n2 + ' ' + r.test_unit + ' (design)', reason354(r, zh)].join(' · ') + '\n' + new URL(r.url, location.origin).href);
      }
    }
    return parts;
  }
  function coverage354(root, details, d, tr) {
    const z = d.missing354;
    if (!z.rows.length) return;
    const el = (holder, tag, text, style) => {
      const node = document.createElement(tag);
      if (text != null) node.textContent = text;
      if (style) node.style.cssText = style;
      holder.append(node);
      return node;
    };
    const box = document.createElement('details');
    box.dataset.missing354 = '';
    box.style.cssText = 'display:block;max-width:100%;margin:6px 0;overflow-wrap:anywhere;font:14px/1.45 Arial,sans-serif';
    const title = z.summary.map(v => v.gene + ' ' + (v.eligible ? v.tested + '/' + v.eligible : tr('no eligible comparison', '无符合条件的比较'))).join(' · ');
    el(box, 'summary', tr('Tests available', '可用检验') + ' · ' + title, 'cursor:pointer;color:#104f83;font-weight:bold;padding:6px 0');
    const list = el(box, 'div', null, 'display:grid;gap:6px;grid-template-columns:repeat(auto-fit,minmax(min(255px,100%),1fr))');
    for (const r of z.rows) {
      const card = el(list, 'div', null, 'padding:8px;border:1px solid #b8ccde;border-radius:5px;min-width:0;color:#142f4e');
      const provider = r.study.split('/')[0];
      const text = ['HCA', 'CELLxGENE'].includes(provider) ? provider + ' ' + r.project.slice(0, 8) : r.project;
      const link = el(card, 'a', r.gene + ' · ' + text, 'font-weight:bold');
      if (/^\/(study|assay)\?/.test(r.url)) link.href = r.url;
      link.title = r.project + ' · ' + r.key;
      el(card, 'div', r.case + ' vs ' + r.ref);
      const design = r.design_n1 + ' vs ' + r.design_n2 + (r.test_unit === 'donors' ? tr(' donors', ' 位供者') : tr(' measurements', ' 份测量'));
      el(card, 'div', tr('Design ', '设计分组 ') + design);
      el(card, 'div', reason354(r, false));
    }
    const save = el(box, 'button', tr('Missing comparisons TSV', '缺失检验清单 TSV'), 'margin:7px 0');
    save.type = 'button';
    save.className = 'btn';
    save.dataset.missingSave354 = '';
    save.onclick = () => {
      const meta = recipe351(d);
      saveRows('HiMOHub_RNA_' + z.disease + '_missing_tests', z.rows.map(r => {
        const count = z.summary.find(v => v.gene === r.gene);
        return {
          ...r,
          reason_text: reason354(r, false),
          eligible_comparisons: count.eligible,
          tested_comparisons: count.tested,
          missing_comparisons: count.missing,
          q_available: count.q_available,
          registered_sources: count.registered_sources,
          tested_sources: count.tested_sources,
          requested_control: z.control,
          requested_assay: z.assay,
          donors_only: z.donors_only,
          only: z.only.join('|'),
          exclude: z.exclude.join('|'),
          review_url: new URL(r.url, location.origin).href,
          ...meta
        };
      }));
    };
    if (z.explicit || !d.records.length) box.open = true;
    details.before(box);
  }
  // Use only links attached to this response. A later question may have changed
  // the selected study, disease, metric or marker order.
  function links369(d) {
    if (!d || d.compact || !Array.isArray(d.combined369) || !Array.isArray(d.records)) return [];
    const scope = d.version === 'HiMOAgent 336' ? d.space336 : d.version === 'HiMOAgent 340' ? d.space340 : null;
    if (!scope || scope.needs || scope.genes?.length !== 2 || !Array.isArray(scope.projects)) return [];
    const dx = {
      'Psoriasis': 'pso',
      'Psoriatic arthritis': 'psa',
      'Atopic dermatitis': 'atd',
      'Lichen planus': 'lp'
    }[scope.disease];
    const level = scope.level === 'default' ? 'paired' : scope.level;
    const metric = scope.metrics?.length === 1 && scope.metrics[0] === 'moran' ? 'moran' : 'detection';
    const result = [],
      seen = new Set();
    for (const item of d.combined369) {
      if (!item || typeof item.url !== 'string' || !['GSE206391', 'GSE202011'].includes(item.project) || !scope.projects.includes(item.project) || seen.has(item.project) || !Array.isArray(item.ids) || item.ids.length !== 2) continue;
      const m = /^\/spatial\?id=(S206391-[0-9]{2}|GSM[0-9]+)#panel366=[0-9a-f]{16}\.(pso|psa|atd|lp)\.(paired|sections|donors)\.(detection|moran)\.1\.([1-9][0-9]{0,4}),([1-9][0-9]{0,4})$/.exec(item.url);
      if (!m || m[2] !== dx || m[3] !== level || m[4] !== metric || m[5] === m[6]) continue;
      const entries = d.records.filter(r => r.stats?.project === item.project);
      if (entries.length !== 2 || !entries.every((r, i) => r.id === item.ids[i] && /^D[1-4]$/.test(r.id) && r.stats.section === m[1] && r.stats.disease === scope.disease && r.stats.n_detection > 0 && r.stats.gene?.toUpperCase() === scope.genes[i]?.toUpperCase())) continue;
      result.push({
        project: item.project,
        ids: entries.map(r => r.id),
        url: item.url
      });
      seen.add(item.project);
    }
    return result;
  }
  function open369(d, zh) {
    const list = links369(d);
    if (!list.length) return '';
    const caption = zh ? '打开完整比较' : 'Open both markers';
    const genes = d.records.filter(r => list[0].ids.includes(r.id)).map(r => r.stats.gene).join(' + ');
    const buttons = list.map(item => {
      const label = item.project + ' · ' + genes;
      return '<a href="' + esc(location.origin + item.url) + '" target="_blank" rel="noopener noreferrer" aria-label="' + esc(caption + ' · ' + label) + '" style="display:inline-flex;align-items:center;min-height:34px">' + esc(item.project) + ' ↗</a>';
    });
    return '<div class="viewlink71" style="gap:0 12px" data-combined369><strong>' + caption + ' · ' + esc(genes) + '</strong>' + '<span style="display:flex;flex-wrap:wrap;gap:0 14px">' + buttons.join('') + '</span></div>';
  }
  function recipe351(d) {
    const rna = /^HiMOAgent (300|307)$/.test(d.version) && (d.transcript300?.checks334 || d.missing354);
    const skin = d.version === 'HiMOAgent 342' && d.skin342;
    const spatial = /^HiMOAgent (336|340)$/.test(d.version) && (d.space340 || d.space336);
    const opposed = d.version === 'HiMOAgent 356' && d.opposite356;
    const shared = opposed || d.version === 'HiMOAgent 348' && d.shared348;
    if (!rna && !skin && !spatial && !shared && !d.donors358 && !d.paired363 && !d.pieces368 && !d.cross379 && !d.harmonize383 && !d.joint391 && !d.split398 && !d.spot403 && !d.donor409) return;
    const fields = {
      export_schema: 'HiMOHub-351',
      agent_version: d.version,
      answered_at: d.date
    };
    const rows = d.records.map(r => r.stats);
    const list = k => [...new Set(rows.map(s => s[k]).filter(Boolean))].join(', ');
    const tr = (en, zh) => d.scope?.zh ? zh : en;
    if (d.donor409) {
      const r = d.donor409;
      const public_question = d.records[0]?.title || r.x + ' + ' + r.y + ' · spatial donor records';
      if (!rows.length) return {
        ...fields,
        task: 'unavailable',
        public_question,
        model_status: r.issue || 'no_records'
      };
      return {
        ...fields,
        task: 'spatial_donor_records',
        mode: r.mode,
        public_question,
        direction_rule: rows[0].choices.length ? 'Lesional median minus nonlesional median across all records of this donor.' : 'Same-donor record values only.',
        test_basis: 'Record choices describe one donor. A spot can contain multiple cells. No paired test across sections.'
      };
    }
    if (d.spot403) {
      const r = d.spot403;
      const public_question = r.x + ' + ' + r.y + ' · ' + r.mode + ' · ' + d.records.map(v => v.title).join(' / ');
      if (!rows.length) return {
        ...fields,
        task: 'unavailable',
        public_question,
        model_status: r.issue || 'no_records'
      };
      const point = rows[0].point;
      return {
        ...fields,
        task: 'spatial_codetection',
        mode: r.mode,
        public_question: public_question + (point ? ' · spot ' + point.spot_row : ''),
        direction_rule: rows[0].section ? r.rules.joint_pct : [rows.some(s => s.design === 'paired') ? r.rules.paired : '', rows.some(s => s.design === 'independent') ? r.rules.independent : ''].filter(Boolean).join(' | '),
        test_basis: r.method
      };
    }
    if (d.split398) {
      const r = d.split398;
      return {
        ...fields,
        task: 'ileal_codetection_split',
        mode: r.mode,
        threshold: r.cutoff,
        public_question: r.x + ' + ' + r.y + ' · ' + r.label + ' · ' + r.cutoff + ' · ' + r.mode,
        direction_rule: 'Inflamed minus adjacent | Involved minus uninvolved. Percentage points of overall co-detection, equal weight per donor.',
        test_basis: 'Components are descriptive. Only overall P values are reported here. Holm correction covers ' + r.holm_tests + ' eligible contrasts across both studies and all populations.',
        full_table: new URL(r.details, location.origin).href,
        donor_table: new URL(r.pairs, location.origin).href,
        summary_table: new URL(r.summary, location.origin).href
      };
    }
    if (d.joint391) {
      const r = d.joint391;
      return {
        ...fields,
        task: 'ileal_codetection',
        mode: r.mode,
        public_question: r.x + ' + ' + r.y + ' · ' + r.label + ' · ' + r.mode,
        direction_rule: 'Inflamed minus adjacent | Involved minus uninvolved · mean of donor differences in percentage points',
        test_basis: r.method.test + '. ' + r.method.adjustment + ' (' + r.holm_tests + ' tests).',
        full_table: new URL(r.pairs, location.origin).href,
        summary_table: new URL(r.all_studies, location.origin).href
      };
    }
    if (d.harmonize383) {
      const r = d.harmonize383;
      return {
        ...fields,
        task: 'ileum_gene_counts',
        mode: r.criterion,
        public_question: 'GSE134809 · GSE266616 · ' + r.scope + ' · ' + r.label,
        direction_rule: 'Ileal resections, involved minus uninvolved | GSE266616, inflamed minus adjacent',
        test_basis: 'Descriptive comparison, BH per model. Sensitivity fits reuse GSE134809.',
        full_table: new URL(d.records[0].stats.download, location.origin).href
      };
    }
    if (d.cross379) {
      const r = d.cross379;
      return {
        ...fields,
        task: 'ileum_studies',
        mode: r.task,
        public_question: 'GSE134809 · ' + (r.gene || 'sample matching') + (['compare', 'scope'].includes(r.task) ? ' · GSE266616' : ''),
        direction_rule: 'Ileal resections, involved minus uninvolved | GSE266616, inflamed minus adjacent',
        test_basis: '95% CI and BH within each paired model. Two sensitivity fits reuse the resection study.'
      };
    }
    if (d.pieces368) {
      const r = d.pieces368;
      if (r.task === 'omit') return {
        ...fields,
        task: 'ileum_omit_pair',
        model_status: r.status,
        public_question: 'GSE266616 · ' + r.gene + ' · ' + r.lineage + ' · ' + (r.pair || 'all omissions'),
        direction_rule: 'Inflamed minus adjacent terminal ileum, 11 paired donors',
        test_basis: 'Mean change per 10,000 per cell, retaining 10 pairs. Descriptive sensitivity, no model refit.'
      };
      return {
        ...fields,
        task: 'ileum_components',
        model_status: r.status,
        public_question: 'GSE266616 · ' + (r.gene || 'Composition') + (r.task === 'neut' ? ' · Neutrophils' : '') + ' · inflamed vs adjacent terminal ileum',
        direction_rule: 'Inflamed minus adjacent tissue, 11 paired donors',
        test_basis: 'Holm, 19 observed proportions or six selected components. Separate BH family for pseudobulk.'
      };
    }
    if (d.paired363) {
      const r = d.paired363;
      return {
        ...fields,
        task: 'ileum_regions',
        model_status: r.status,
        public_question: 'GSE266616 · ' + (r.gene ? r.gene + ' · Inflamed vs adjacent terminal ileum' : 'Inflamed vs non-inflamed terminal ileum · pair coverage'),
        direction_rule: r.gene ? 'Inflamed minus adjacent tissue | CD minus healthy donors' : 'No inflamed/non-inflamed pair',
        test_basis: r.gene ? 'Two donor models with 11 shared cases · BH per model' : 'Pair counts only'
      };
    }
    if (d.donors358) {
      const t = d.donors358;
      return {
        ...fields,
        task: 'donor_tissue_RNA',
        model_status: t.status,
        public_question: [t.gene, t.context, t.project, tr('Donor RNA', '供者 RNA'), t.control].filter(Boolean).join(' · '),
        direction_rule: 'Cases minus controls, per study',
        test_basis: 'Original pseudobulk model and within-model BH adjustment',
        selected_control: t.control,
        selected_models: t.models,
        tested_models: t.tested
      };
    }
    if (d.missing354 && (!rows.length || d.missing354.explicit)) return {
      ...fields,
      ...question354(d)
    };
    if (!rows.length) return {
      ...fields,
      task: 'unavailable',
      model_status: (spatial || skin)?.needs || 'no_records',
      public_question: tr('No matching public comparison', '无匹配的公开比较')
    };
    if (shared) {
      const rule = {
        opposite: tr('All opposite signs', '方向相反，不限阈值'),
        same: tr('Same direction', '同向'),
        q: tr('Both BH q < 0.05', '两项 BH q < 0.05'),
        p: tr('Both raw P < 0.05', '两项原始 P < 0.05'),
        p_only: tr('Additional genes by raw P', '改用原始 P 新增的基因')
      }[shared.criterion];
      return {
        ...fields,
        task: opposed ? 'opposite_signs' : 'shared_genes',
        public_question: [shared.disease, shared.population, opposed ? tr('Opposite signs', '方向相反') : tr('Same sign', '同向'), rule].join(' · '),
        direction_rule: list('case') + ' − ' + list('ref'),
        test_basis: opposed ? 'Opposite nonzero effects in the same comparison direction. Each model keeps its own BH family. Raw P is exploratory. No heterogeneity test.' : 'Both nonzero estimates have the same sign. Each model keeps its own BH family. Raw P is exploratory.',
        criterion: shared.criterion,
        matched: shared.matches,
        tested_in_both: shared.common,
        union_url: new URL(shared.download, location.origin).href
      };
    }
    const genes = d.missing354?.summary.map(r => r.gene).join(', ') || list('gene'),
      disease = list('disease');
    if (spatial) {
      const level = genes ? spatial.level : 'donors';
      const metrics = level === 'donors' ? [] : spatial.metrics;
      const measures = metrics.map(m => m === 'moran' ? 'Moran’s I' : tr('detection', '检出率')).join(' / ');
      const name = [list('project'), disease, genes].filter(Boolean).join(' · ');
      const question = level === 'donors' ? tr('How many donors had both lesional and nonlesional skin?', '有多少位供者同时有皮损和非皮损切片？') : level === 'sections' ? tr('How does ' + measures + ' differ between lesional and nonlesional skin sections?', '皮损和非皮损切片的' + measures + '有何差异？') : tr('How does ' + measures + ' differ in lesional vs nonlesional skin within donors?', '同一供者皮损与非皮损的' + measures + '有何差异？');
      return {
        ...fields,
        task: 'spatial_skin',
        public_question: name + ' · ' + question,
        requested_level: level,
        requested_metrics: metrics.join('|') || 'donor_counts',
        direction_rule: 'lesional minus nonlesional',
        test_basis: level === 'donors' ? 'within-study donor counts' : 'descriptive, no group significance test'
      };
    }
    const direction_rule = 'case minus reference on each reported scale';
    if (skin) {
      const title = [disease, 'skin', list('population'), genes, list('control'), list('project')].join(' · ');
      return {
        ...fields,
        task: 'donor_models',
        public_question: title + ' · ' + tr('Do the donor estimates agree within each cell population?', '各细胞群的供者模型方向是否一致？'),
        direction_rule,
        test_basis: 'original P and BH q within each donor model'
      };
    }
    const scope = d.transcript300;
    const title = [genes, disease, list('site'), list('control'), list('test_unit')].join(' · ');
    const action = d.review338?.explicit ? 'leave_one_source_out' : scope.intent === 'reuse' ? 'overlap' : 'rna_comparisons';
    const question = action === 'leave_one_source_out' ? tr('Is the RNA direction consistent after omitting each source?', '逐一排除登记来源后，RNA 变化方向是否一致？') : action === 'overlap' ? tr('Which RNA comparisons share measurements or donors?', '哪些 RNA 比较共用测量或供者？') : tr('How does RNA differ by comparison and source?', '各来源的 RNA 比较结果如何？');
    return {
      ...fields,
      task: action,
      public_question: title + ' · ' + question,
      direction_rule,
      test_basis: 'per-comparison estimates, original P and BH q, no effect pooling',
      included_projects: (scope.only || []).join('|'),
      excluded_projects: (scope.exclude || []).join('|'),
      test_selection: scope.kind || '',
      answer_metric: scope.metric || '',
      answer_threshold: scope.threshold ?? ''
    };
  }
  function space351(s) {
    const absent = s.measured === false || !s.n_detection_lesional && !s.n_detection_nonlesional;
    const status = k => !s.gene ? 'not_requested' : absent ? 'not_measured' : s['n_' + k] > 0 ? 'available' : 'no_complete_pairs';
    return {
      detection_pair_status: status('detection'),
      moran_pair_status: status('moran'),
      section_detection_unit: 'percent of measured spots',
      moran_unit: 'Moran I (dimensionless)'
    };
  }
  function omitted351(d, report, control, unit, row) {
    // Each omission is the source inventory for that stratum. Keep every URL,
    // including multiple contrasts of one matrix with the same matrix key.
    const removed = row.source ? d.records.filter(({
      stats: s
    }) => s.gene === report.gene && s.disease === report.disease && s.site === report.site && s.source === row.source && s.effect_status === 'tested' && (control === 'all' || control === s.control) && (unit === 'all' || unit === s.test_unit)) : [];
    const vals = fn => removed.map(r => fn(r) ?? 'NA').join(' | ');
    return {
      omitted_source_id: row.source || '',
      omitted_record_ids: vals(r => r.id),
      omitted_comparison_urls: vals(r => new URL(r.url, location.origin).href),
      omitted_groups: vals(r => r.stats.case + ' vs ' + r.stats.ref),
      omitted_units: vals(r => r.stats.test_unit),
      omitted_scales: vals(r => r.stats.scale),
      omitted_effects: JSON.stringify(removed.map(r => r.stats.effect)),
      omitted_q: JSON.stringify(removed.map(r => r.stats.q))
    };
  }
  function save351(d, kind, name, rows) {
    const info = recipe351(d);
    if (!info) return saveRows(name, rows);
    saveRows(name, rows.map((r, i) => {
      const meta = kind === 'space' ? space351(d.records[i].stats) : kind === 'overlap' ? {
        overlap_basis: r.unit === 'donors' ? 'within-source donor codes' : 'within-source measurement IDs',
        overlap_status: r.shared_total ? 'overlap' : 'disjoint_within_source'
      } : kind === 'leave' ? {
        count_unit: 'tested comparisons, grouped by registered source'
      } : {
        record_id: d.records[i].id
      };
      return {
        ...r,
        ...info,
        ...meta
      };
    }));
  }
  function evidenceReplay426(root, data) {
    const snapshot = data.replay426,
      actions = root.querySelector('.extra68');
    if (!actions || !snapshot?.plan?.length || snapshot.router !== 'evidence426') return;
    const check = document.createElement('button'),
      state = document.createElement('span');
    check.type = 'button';
    check.dataset.replay426 = '';
    check.textContent = 'Recalculate';
    state.setAttribute('role', 'status');
    actions.style.flexWrap = 'wrap';
    actions.prepend(check);
    actions.after(state);
    // Compare all outputs and their source version without sending any chat text.
    const same = (a, b) => a === b || a !== null && b !== null && typeof a === 'object' && typeof b === 'object' && Array.isArray(a) === Array.isArray(b) && Object.keys(a).length === Object.keys(b).length && Object.keys(a).every(k => Object.hasOwn(b, k) && same(a[k], b[k]));
    check.onclick = async () => {
      check.disabled = true;
      state.textContent = 'Recalculating…';
      const ctl = new AbortController(),
        timeout = setTimeout(() => ctl.abort(), 25000);
      try {
        const response = await fetch('/api/replay29', {
          method: 'POST',
          headers: {
            'Content-Type': 'application/json'
          },
          body: JSON.stringify({
            plan: snapshot.plan
          }),
          signal: ctl.signal
        });
        if (!response.ok) throw Error();
        const now = await response.json();
        if (now.error || !now.results?.length) throw Error();
        if (now.version !== snapshot.version) state.textContent = 'The data version changed. Run the question again for updated results.';else if (!same(now.plan, snapshot.plan) || !same(now.results, snapshot.results) || !same(now.sources, snapshot.sources)) state.textContent = 'The recalculated result differs. Run the question again to inspect it.';else state.textContent = 'All values match the recalculation.';
      } catch {
        state.textContent = 'Recalculation unavailable. Try again.';
      } finally {
        clearTimeout(timeout);
        check.disabled = false;
      }
    };
  }
  function evidence351(d) {
    if (d.replay426?.router === 'evidence426') return {
      version: d.version,
      records: d.records,
      result: {
        mode: d.result.mode,
        answer: d.result.answer
      },
      replay426: d.replay426
    };
    const info = recipe351(d);
    if (!info) return d;
    // Public answer only. history, literature.query and memory are not inputs.
    const {
      mode,
      answer,
      ids,
      evidence,
      next
    } = d.result;
    const {
      zh,
      genes,
      diseases,
      populations,
      accessions
    } = d.scope || {};
    if (info.task === 'unavailable') return {
      version: d.version,
      date: d.date,
      records: [],
      result: {
        mode,
        answer
      },
      reproduce351: info
    };
    const body = {
      version: d.version,
      date: d.date,
      records: d.records,
      result: {
        mode,
        answer,
        ids,
        evidence,
        next
      },
      scope: {
        zh,
        genes,
        diseases,
        populations,
        accessions
      },
      reproduce351: info
    };
    for (const k of ['transcript300', 'review338', 'space336', 'space340', 'skin342', 'shared348', 'missing354', 'opposite356', 'donors358', 'paired363', 'pieces368', 'cross379', 'harmonize383', 'joint391', 'split398', 'spot403', 'donor409']) if (d[k]) body[k] = d[k];
    const full = links369(d);
    if (full.length) body.combined369 = full;
    if (info.task === 'spatial_skin') body.spatial_status351 = d.records.map(r => ({
      id: r.id,
      ...space351(r.stats)
    }));
    return body;
  }
  function report351(d, info) {
    const lines = [d.version + ' · ' + d.date, info.public_question, d.result.answer];
    if (d.missing354) lines.push(...summary354(d));
    if (!d.records.length) return [...lines, info.model_status].filter(Boolean).join('\n\n');
    const zh = d.scope.zh;
    const num = v => Number.isFinite(v) ? String(+v.toPrecision(6)) : 'NA';
    lines.push([info.direction_rule, info.test_basis].filter(Boolean).join(' · '));
    for (const c of d.transcript300?.checks334 || []) {
      lines.push(c.gene + ' · ' + c.comparisons + ' comparisons · ' + c.sources + ' registered sources' + c.edges.map(e => '\n' + e.label + ' [' + d.records[e.left].id + ' / ' + d.records[e.right].id + '] · ' + e.unit + ' · shared ' + e.shared + ' (case ' + e.case + ', reference ' + e.ref + ') · distinct ' + e.union).join(''));
    }
    if (info.task === 'spatial_donor_records') {
      const z = d.records[0].stats;
      lines.push(z.source_url, new URL(z.tables.sections, location.origin).href);
      for (const s of z.sections) lines.push([s.id, s.source, s.condition, s.both === null ? 'Not measured' : s.both + '/' + s.jointly_measured + ' (' + num(s.joint_pct) + '%)', new URL(s.url, location.origin).href, new URL(s.spots_url, location.origin).href].join(' · '));
      for (const pair of z.choices) lines.push([pair.case, pair.ref, num(pair.delta_pp) + ' pp', new URL(pair.url, location.origin).href].join(' · '));
      return lines.join('\n\n');
    }
    if (info.task === 'spatial_codetection') {
      const r = d.spot403;
      lines.push(r.rules.marginal_product_pct, r.rules.excess_pp);
      if (!d.records[0].stats.section) lines.push(r.mode.startsWith('blocks') ? r.rules.blocks : r.rules.records);
      if (r.mode.endsWith('leave')) lines.push(r.rules.omissions);
      for (const v of d.records) {
        const urls = Object.values(v.stats.tables).map(link => new URL(link, location.origin).href);
        lines.push([...new Set([v.title, v.finding, new URL(v.url, location.origin).href, v.stats.source_url, ...urls])].join('\n'));
      }
      return lines.join('\n\n');
    }
    if (info.task === 'ileal_codetection_split') {
      const r = d.split398,
        m = r.method;
      lines.push(r.strict ? m.sensitivity : m.support, m.averaging, m.missing);
      if (r.mode === 'leave') lines.push('Omit one donor pair at a time. Each average uses n − 1 remaining donors.');
      lines.push(info.full_table, info.donor_table, info.summary_table);
      for (const v of d.records) lines.push([v.title, v.finding, new URL(v.url, location.origin).href, v.stats.source_url].join('\n'));
      return lines.join('\n\n');
    }
    if (info.task === 'ileal_codetection') {
      lines.push(d.joint391.method.inclusion, info.full_table, info.summary_table);
      for (const r of d.records) lines.push([r.title, r.finding, new URL(r.url, location.origin).href, r.stats.source_url].join('\n'));
      return lines.join('\n\n');
    }
    if (info.task === 'ileum_gene_counts') {
      const r = d.records[0];
      return [...lines, r.finding, d.harmonize383.preview, new URL(r.url, location.origin).href, info.full_table, r.stats.source_url, r.stats.other_source_url].filter(Boolean).join('\n\n');
    }
    if (info.task === 'ileum_regions' || info.task === 'ileum_components' || info.task === 'ileum_omit_pair' || info.task === 'ileum_studies') {
      for (const r of d.records) lines.push([r.title, r.finding, new URL(r.url, location.origin).href, r.stats.source_url].join('\n'));
      return lines.join('\n\n');
    }
    if (info.task === 'donor_tissue_RNA') {
      for (const r of d.records) {
        const s = r.stats;
        lines.push([r.title, r.finding, s.adjustment, s.exposure, s.caveat, new URL(r.url, location.origin).href, s.source_url].join('\n'));
      }
      return lines.join('\n\n');
    }
    if (info.task === 'shared_genes' || info.task === 'opposite_signs') {
      lines.push('All tested genes · ' + info.union_url);
      for (const r of d.records) {
        lines.push(r.title + ' · ' + r.finding + ' · ' + r.stats.adjustment + ' · ' + new URL(r.url, location.origin).href);
      }
      return lines.join('\n\n');
    }
    if (d.review338?.explicit) for (const r of d.review338.reports) {
      const summary = v => v.comparisons + ' comparisons, ↑ ' + v.up + ' / ↓ ' + v.down + ' / = ' + v.ties + ', BH q < 0.05 ' + v.bh + '/' + v.q_available;
      lines.push([r.gene + ' · ' + (zh ? '逐一排除来源' : 'Leave one source out') + ' · ' + r.untested + ' untested', 'Baseline · ' + summary(r.baseline), ...r.omissions.map(o => o.label + ' (−' + o.removed + ') · ' + summary(o.remaining))].join('\n'));
    }
    for (const r of d.records) {
      const s = r.stats;
      const row = ['[' + r.id + '] ' + r.title];
      if (info.task === 'spatial_skin') {
        const status = space351(s);
        row.push(s.n_donors + ' donors · ' + s.n_pairs + ' pairs · ' + s.n_lesional_records + ' vs ' + s.n_nonlesional_records + ' spatial records');
        if (s.gene && info.requested_level !== 'sections') {
          row.push('Median within-donor difference after donor-condition medians');
          if (info.requested_metrics.includes('detection')) row.push('Detection · ' + status.detection_pair_status + ' · ' + s.n_detection + ' pairs · ' + num(s.median_delta_pp) + ' percentage points');
          if (info.requested_metrics.includes('moran')) row.push('Moran’s I · ' + status.moran_pair_status + ' · ' + s.n_moran + ' pairs · ' + num(s.median_delta_I));
        }
      } else {
        row.push(s.case + ' vs ' + s.ref + ' · ' + s.scale + ' · ' + s.effect_status);
        row.push(r.finding);
        if (s.design) row.push(s.design + ' · ' + s.method + ' · ' + s.adjustment);
      }
      row.push(new URL(r.url, location.origin).href);
      lines.push(row.join('\n'));
    }
    for (const item of links369(d)) {
      const name = zh ? '打开完整比较' : 'Open both markers';
      lines.push(name + ' · ' + item.project + ' [' + item.ids.join(' / ') + ']\n' + new URL(item.url, location.origin).href);
    }
    return lines.join('\n\n');
  }
  function report(d, q) {
    const info = recipe351(d);
    if (info) return report351(d, info);
    const a = d.result,
      z = a.design,
      w = d.literature;
    return ['HiMOAgent', q, d.date, d.memory?.topic, ...trace88(d), d.view71 && new URL(d.view71.url, location.origin).href, 'Answer', a.answer + ' ' + a.ids.join(' '), a.context ? a.context + ' ' + a.papers.join(' ') : '', a.next || '', ...(a.more || []), ...(z ? ['Hypothesis', z.hypothesis + ' ' + z.ids.join(' '), 'Secondary analysis', z.test, 'Validation', z.validation] : []), 'HiMOHub', ...d.records.map(r => '[' + esc(r.id) + '] ' + r.title + '\n' + r.finding + '\n' + new URL(r.url, location.origin).href), 'Literature', [w.status, w.source, w.query, w.retrieved_at].filter(Boolean).join(' · '), ...w.items.map(r => '[' + esc(r.id) + '] ' + r.title + '\n' + r.journal + ' ' + r.year + '\n' + r.url)].filter(Boolean).join('\n\n');
  }
  // Earlier replies can contain the full tissue table but only describe the
  // intersection. Use its actual rows for a two-disease difference question.
  function focusAnswer(q, data, history) {
    const {
      result: a,
      scope: s,
      records = []
    } = data;
    if (!a || !s) return;
    const zh = s.zh,
      t = (cn, en) => zh ? cn : en;
    if (a.follow && data.memory?.from_turn) {
      const intent = data.memory.intent;
      const prev = intent === 'donor' ? /平均表达量排名|highest mean/i : intent === 'cells' ? /通过 BH 校正|adjusted threshold|对照相比|control group/i : null;
      if (prev && history.slice(-4).some(h => ['diseases', 'genes'].every(k => JSON.stringify(h.scope?.[k]) === JSON.stringify(s[k])) && prev.test(h.answer))) a.follow = '';
    }
    if (s.diseases?.length !== 2 || s.programs?.length || !a.evidence?.length || !/区别|不同|差别|差异|相反|differ|opposite/i.test(q) || !/各病种.*升高|shared increase|elevated relative to controls in each/i.test(a.answer) || /方向相反|相反方向|opposite/i.test(a.answer)) return;
    const ctx = records.filter(r => r.kind === 'Bulk RNA contexts' && r.rows?.length);
    if (ctx.length !== 2 || !ctx.every(r => a.ids.includes(r.id))) return;
    const passing = r => r.rows.filter(x => Number.isFinite(x.q) && x.q < .05 && Math.abs(x.direction) === 1);
    const second = passing(ctx[1]),
      pairs = [];
    for (const x of passing(ctx[0])) for (const y of second) {
      if (x.name === y.name && x.direction === -y.direction) pairs.push([x, y]);
    }
    if (!pairs.length) {
      a.answer = t('两病中未发现方向相反且均通过校正的程序。', 'No program passed correction in opposite directions in the two diseases. ') + a.answer;
      return;
    }
    const same = ([x, y]) => +(x.site === y.site),
      score = ([x, y]) => Math.max(x.q, y.q);
    pairs.sort((x, y) => same(y) - same(x) || score(x) - score(y) || x[0].name.localeCompare(y[0].name));
    const [x, y] = pairs[0],
      names = [...new Set(pairs.map(pair => pair[0].name))];
    const change = r => r.direction === 1 ? t('升高', 'higher') : t('降低', 'lower');
    const title = x.name.replace(/ and (.+) expression$/, t(' 和 $1 表达程序', ' and $1 expression'));
    const place = (r, i) => zh ? ctx[i].title + ' · ' + ({
      Skin: '皮肤',
      Colon: '结肠',
      Blood: '血液',
      Lung: '肺',
      Ileum: '回肠',
      Synovium: '滑膜'
    }[r.site] || r.site.replaceAll('_', ' ')) : r.setting;
    a.answer = t('与各自对照相比，' + title + '在' + place(x, 0).replace(' · ', '') + '中' + change(x) + '，在' + place(y, 1).replace(' · ', '') + '中' + change(y) + '。', 'Relative to the respective controls, ' + title + ' was ' + change(x) + ' in ' + x.setting + ' and ' + change(y) + ' in ' + y.setting + '.');
    if (names.length > 1) a.answer += t('共有 ' + names.length + ' 个程序在至少一对组织中变化方向相反（两组各自与对照比较，q 均 < 0.05）。', ' In total, ' + names.length + ' programs showed opposite changes in at least one tissue pair (both q < 0.05).');
    const url = '/replication?tab=catalog&program=' + encodeURIComponent(x.name);
    a.more = names.length > 1 ? names : [];
    a.evidence = pairs[0].map((r, i) => ({
      id: ctx[i].id,
      label: place(r, i),
      text: title + ' · ' + change(r) + ' · q = ' + Number(r.q.toPrecision(3)),
      url
    }));
    a.next = t('在相同组织和细胞类型中复查，区分疾病差异与取材部位的影响。', 'Compare matched tissues and cell types to separate disease and sampling effects.');
  }
  // Only an explicit time-point follow-up can reuse a gene on the same public selection.
  // No history text, calculated values or user files are added to the question.
  function mapQuestion(q, chart) {
    if (chart?.kind !== 'map' || !chart.index || !/^\s*(?:那|那在|那么|what about |how about )?(?:D28|M3|治疗后|治疗前后|after treatment)(?:时|的结果|呢|怎么样|显著吗)?[\s?.？。]*$/i.test(q)) return q;
    const prev = window.Memory66?.active()?.turns.at(-1)?.data;
    if (!prev?.chart || !['kind', 'id', 'level', 'index'].every(k => chart[k] === prev.chart[k])) return q;
    const genes = prev.scope?.genes;
    if (genes?.length !== 1 || !/^[-A-Z0-9.]{2,24}$/.test(genes[0])) return q;
    return genes[0] + ' ' + q;
  }
  async function run(out, q, web, signal, history = [], chart) {
    const tr = en => en;
    out.innerHTML = '<div class="result65"><div class="state65" role="status" aria-live="polite"></div><div class="reply65"></div><div class="grid65"><div class="db65"></div><div class="lit65"></div></div><div class="foot65"></div></div>';
    const root = out.firstChild,
      find = k => root.querySelector('.' + k + '65'),
      status = find('state');
    status.textContent = tr('Reading HiMOHub…', '正在查询平台数据…');
    const r = await fetch('/api/research65', {
      method: 'POST',
      headers: {
        'Content-Type': 'application/json',
        Accept: 'application/x-ndjson'
      },
      body: JSON.stringify({
        question: mapQuestion(q, chart),
        online: web,
        history,
        chart
      }),
      signal
    });
    if (!r.ok) throw Error(r.status === 429 ? tr('The research team is busy. Retry shortly.', '当前任务较多，请稍后重试。') : tr('Research request failed.', '查询未完成。'));
    const reader = r.body.getReader(),
      dec = new TextDecoder();
    let buf = '',
      data;
    while (true) {
      const {
        value,
        done
      } = await reader.read();
      buf += dec.decode(value, {
        stream: !done
      });
      let end;
      while ((end = buf.indexOf('\n')) !== -1) {
        const msg = JSON.parse(buf.slice(0, end));
        buf = buf.slice(end + 1);
        if (msg.phase === 'database') {
          find('reply').textContent = msg.preview || '';
          status.textContent = web && msg.scope.keywords ? tr('Looking up papers…', '正在查找论文…') : tr('Preparing answer…', '正在整理结果…');
        } else if (msg.phase === 'review') {
          status.textContent = tr('Preparing study design…', '正在整理研究设计…');
        } else if (msg.phase === 'final') data = msg.data;
      }
      if (done) break;
    }
    if (!data) throw Error(tr('Response interrupted.', '回答中断。'));
    focusAnswer(q, data, history);
    render(out, q, data);
    return data;
  }
  function concise(d) {
    const a = d.result,
      z = a.design;
    return [a.answer, ...trace88(d), d.view71 && new URL(d.view71.url, location.origin).href, ...(a.evidence || []).map(x => [x.label, x.text, new URL(x.url, location.origin).href].join(' · ')), a.next, z?.hypothesis, z?.test, z?.validation, ...(d.literature?.items || []).slice(0, 2).map(x => x.title + ' ' + x.url)].filter(Boolean).join('\n\n');
  }
  // Render the answer once, retain study links and the complete evidence/download panel.
  const tidy82 = s => (s || '').normalize('NFKC').replace(/[\s.,。·:：;；，()]/gu, '').toLowerCase();
  function trim82(root, d, q, older, zh) {
    const t = (en, cn) => zh ? cn : en;
    const result = d.result,
      lead = tidy82(result.answer),
      chart = d.chart;
    const facts = root.querySelector('.facts68'),
      view = root.querySelector('.viewlink71 a');
    if (view && chart) {
      const shorter = {
        expression: ['Expression map', '表达图'],
        pair: ['Co-detection', '共同检出'],
        map: ['Cell map', '细胞图谱'],
        tissue: ['Tissue data', '分组织数据'],
        bulk: ['Program data', '程序数据'],
        comparison: ['Comparison', '组间比较'],
        correlation: ['Correlation', '相关性'],
        study: ['Donor model', '供者模型']
      };
      const label = shorter[chart.kind] || ['Open view', '打开结果'];
      view.title = d.view71.label;
      view.setAttribute('aria-label', view.textContent);
      view.textContent = t(...label) + ' ↗';
    }
    if (facts) {
      const rows = Array.from(facts.children);
      for (const row of rows) {
        const item = row.querySelector('a'),
          desc = row.querySelector('span');
        const match = tidy82(desc?.textContent);
        if (!item || !match || !lead.includes(match)) continue;
        desc.remove();
        if (item.href === view?.href) {
          // One visible, falsifiable source even when its text repeats the lead.
          row.remove();
          if (rows.length === 1) facts.classList.add('single82');
        } else row.classList.add('link82');
      }
      if (!facts.childElementCount) facts.remove();
      if (facts.childElementCount > 2) {
        const extra = document.createElement('details');
        extra.className = 'rest82';
        const more = document.createElement('summary');
        const count = facts.childElementCount - 2;
        more.textContent = zh ? '另 ' + count + ' 条证据' : count + ' more ' + (count > 1 ? 'sources' : 'source');
        extra.append(more);
        const box = document.createElement('div');
        box.className = 'facts68';
        box.append(...Array.from(facts.children).slice(2));
        extra.append(box);
        facts.after(extra);
      }
    }
    const tip = root.querySelector('.tip68');
    if (chart?.kind === 'tissue' && tip && /^(?:Open the tissue summary for project counts|打开分组织结果，核对)/i.test(result.next)) tip.remove();
    if (!older) {
      const follow = root.querySelector('[data-ask]');
      if (follow) {
        const key = tidy82(result.follow);
        if (!d.colon310 && d.source199?.kind !== 'summary' && key && [q, ...(window.Memory66?.active()?.turns || []).slice(-3).map(x => x.question)].some(x => tidy82(x) === key)) follow.remove();
      }
    }
    if (older || !chart || d.compact || root.querySelector('.ask68')) return;
    const picks = [];
    const option = (label, prompt) => {
      if (tidy82(prompt) !== tidy82(q)) picks.push({
        label,
        prompt
      });
    };
    if (chart.kind === 'tissue') {
      if (chart.level === 'lineage') {
        if (!d.records.some(r => r.kind === 'Tissue subtype')) option(t('Top subtypes', '高检出亚群'), t('Which subtypes have the highest median detection?', '哪些亚群的检出率中位数最高？'));
        if (!d.records.some(r => r.kind === 'Donor model')) option(t('Healthy controls', '健康对照'), t('Which donor models compare with healthy controls?', '有哪些与健康对照比较的供者模型？'));
      }
      option(t('Pooled counts', '合并检出数'), t('How many profiles were detected in total per tissue?', '各组织合并检出多少条？'));
    } else if (chart.kind === 'expression' && chart.gene && !chart.program) {
      option(t('Highest detection', '最高检出率'), t('Which population has the highest detection rate?', '哪个细胞群的检出率最高？'));
      option(t('Measured zeros', '未检出数'), t('How many measured profiles had zero expression?', '有多少条已测表达谱未检出？'));
    }
    if (!picks.length) return;
    const area = document.createElement('div');
    area.className = 'actions82 ask68';
    for (const {
      label,
      prompt
    } of picks.slice(0, 2)) {
      const b = document.createElement('button');
      b.type = 'button';
      b.title = prompt;
      b.textContent = label;
      b.onclick = () => {
        const pane = root.closest('#hist37') ? '#q37' : '#rq textarea';
        const input = document.querySelector(pane);
        if (!input || input.readOnly) return;
        if (input.value.trim()) {
          input.focus();
          return;
        }
        b.dispatchEvent(new CustomEvent('ask68', {
          bubbles: true,
          detail: prompt
        }));
      };
      area.append(b);
    }
    const parent = root.querySelector('.reply65');
    parent.insertBefore(area, parent.querySelector('.evidence68'));
  }

  // Verify the visible S215 rows against the study catalog before adding shortcuts.
  // Raw answers, clipboard, exports and the existing citations keep their original text.
  const targets219 = {
    "x068_068_TX02010": [68, "GEO/GSE282122", "Crohn disease post-treatment", "Crohn disease baseline", "Ascending Colon", {
      "Total": "+ZNF275 +C4orf33 +PRKD2 -IL2 -PILRA -ACSL1",
      "Endothelial": "-TMSB10 -CAVIN3 +LEPR -IL32",
      "MonoMac": "-LILRB4 +PLD4 +TMEM273 -S100A9 -THBS1 +CD1E",
      "Plasma": "+C4orf33 -LTC4S -IGHV3-64D -NDUFC1 +SLC26A2 +BCAS2",
      "T": "-CSF2 -IL2 -RELB +HSPA2 +SLC26A3 +CD24",
      "Fibroblast": "+A2M",
      "Epithelial": "",
      "B": "+LGALS4 +FABP1 +C15orf48 -IGLC2",
      "T.01": "-RELB +SLC26A2",
      "Plasma.01_Plasma.02_Plasma.04_Plasma.06_Plasma.13_Plasma.14": "-LTC4S -CDK11A -IGHV3-64D +EIF3L +SLC26A2 +PCK1",
      "Endothelial.02": "+INHBB -TMSB10 -ANXA2 +PLAT -SERPINE1 +TSC22D3",
      "Fibroblast.05_Fibroblast.11": "+JCHAIN +IGHA1 +A2M",
      "T.02": "",
      "T.08": "+PIGR -ATF3 -JUN +ISG15 +MT-CO3 -SPRY1",
      "T.09": "+MT-CO3",
      "T.05": "",
      "B.03_B.16": "+FABP1 +PHGR1 +PIGR -IGLC2",
      "Epithelial.09": "",
      "Plasma.08_Plasma.09": "+PHGR1 +FABP1 -CCL4L2",
      "MonoMac.04_MonoMac.15": "-S100A9 +SLC40A1 +CXCL2 +TNF -ATF3",
      "B.06": ""
    }],
    "x068_068_TX02011": [68, "GEO/GSE282122", "Crohn disease post-treatment", "Crohn disease baseline", "Descending Colon", {
      "Total": "-CXCL9 -CHI3L2 -PLA2G7 +CHODL +SLC26A2 +MMP11",
      "Epithelial": "-SOCS1 -IFI6 -ZFP36 +AKR1B1",
      "Plasma": "+SLC26A2 +CKB +DSG2 -OTUD1 -FAM27C -RALGPS2",
      "T": "-CENPM -TP53INP1 -GZMB +CD9 +CBX4 +MKNK2",
      "Endothelial": "-CCL2 -IL32 +FABP1 +CKB",
      "Fibroblast": "-MT2A -G0S2 +CA2 -TCIM +TSPAN1 +FABP1",
      "MonoMac": "-PSME2 +CCND2 -ATOX1 -TXN +HLA-DOA +PLCB2",
      "B": "-RGS1",
      "Mural": "-NNMT -GBP1 -IL32 +SERPINI1 +TESC",
      "T.01": "-GZMB -ATF3 -DUSP4 +MT-CO3 +CBX4 +ZNF703",
      "Plasma.01_Plasma.02_Plasma.04_Plasma.06_Plasma.13_Plasma.14": "+SLC26A2 +CKB +HIGD1A -MALAT1 -KLF13 -TRIB1",
      "Epithelial.09": "-JUN -IER2 -ZFP36 +RBM3 +LSM5 +TOMM22",
      "Endothelial.02": "+FABP1 +PHGR1 -IL32 +LGALS4",
      "T.08": "+PHGR1 +MT-CYB +KRT8 -ARRDC3 -TAP1 -CRTAM",
      "Fibroblast.05_Fibroblast.11": "-MT2A -NCOA7 +TNC -TCIM +SLC26A2",
      "T.02": "",
      "T.05": "+FOSB +TUBB4B -DUSP4 -KLF6 +UBE2S -CXCR4",
      "B.03_B.16": "",
      "Plasma.03_Plasma.10": "",
      "Plasma.08_Plasma.09": ""
    }],
    "x068_068_TX02012": [68, "GEO/GSE282122", "Crohn disease post-treatment", "Crohn disease baseline", "Rectum", {
      "Total": "",
      "Endothelial": "",
      "Epithelial": "-SH2D6 -PLCG2 -MAFB",
      "Plasma": "+EPCAM +LGALS4 +PHGR1 -ANKRD36B -ATM -RBM41",
      "T": "-RGS1 +KRT19 +LGALS4 -ATF3 +TFF3",
      "Fibroblast": "+TSPAN8 -CXCL9 +SFN +CLDN3 -CNN1 -NNMT",
      "MonoMac": "",
      "B": "",
      "Mural": "-CEBPD -COL4A1 -CYTOR",
      "Endothelial.02": "-CXCL2 +PIGR +PHGR1 -IRF1",
      "T.01": "-RGS1 +KRT19 +LGALS4 -SKIL +CD24 -ATF3",
      "T.02": "",
      "Plasma.01_Plasma.02_Plasma.04_Plasma.06_Plasma.13_Plasma.14": "+LGALS4 +EPCAM +PHGR1 -RBM41 -FAM27C -ATM",
      "Epithelial.09": "-PLCG2 -IER5L -SOCS1 +RPN2 +DDOST",
      "T.08": "+LGALS4 -KLF6 +LGALS3",
      "Epithelial.10": "-PLCG2 +CHGA",
      "Fibroblast.05_Fibroblast.11": "",
      "B.03_B.16": "",
      "T.09": "",
      "T.05": "",
      "Fibroblast.01_Fibroblast.02_Fibroblast.06_Fibroblast.10": "-CCL19 -CEBPD -NNMT",
      "Fibroblast.12": ""
    }],
    "x068_068_TX02014": [68, "GEO/GSE282122", "Crohn disease post-treatment", "Crohn disease baseline", "Terminal Ileum", {
      "Total": "+TMEM139 +CCL25 +AKR1B10 -RGS1 -LAX1 -ARRDC3",
      "Endothelial": "+FABP6 +ALDOB",
      "MonoMac": "",
      "Plasma": "+ADIRF +PRAP1 +VIL1 -OTUD1",
      "T": "+LGALS4 +GSTA1 +FCGRT -ARRDC3 -TP53INP1 -EFCAB2",
      "B": "+PIGR +FABP6 -RGS2",
      "DC": "",
      "Epithelial": "+AKR1B10 +NAPRT +MGAT4B -TAC1 -EGR3 -ARMCX3",
      "Fibroblast": "",
      "Mural": "+IGHA1 +JCHAIN",
      "NK": "",
      "Endothelial.02": "",
      "T.01": "+LGALS4 +IER3 +FABP6 -ARRDC3 -EFCAB2 -TP53INP1",
      "T.02": "+UBE2S -CSK +DUSP2 +MT-ND4",
      "T.05": "+NFKBIA +P4HB +IER3 -VMP1 -ARRDC3 -RGS1",
      "Plasma.01_Plasma.02_Plasma.04_Plasma.06_Plasma.13_Plasma.14": "+SELENOP +PHGR1 +PRAP1 -IER5 -HSPA6 -OTUD1",
      "MonoMac.05": "",
      "B.03_B.16": "-RGS2",
      "Plasma.08_Plasma.09": "",
      "T.08": "+KRT19 +KRT8 +LGALS4 -ARRDC3 -KLF6 -VMP1",
      "T.09": "-ARRDC3 -RGS1 +IGHA1 +JCHAIN",
      "MonoMac.04_MonoMac.15": "+IL23A",
      "Plasma.03_Plasma.10": "",
      "Endothelial.09": "",
      "Epithelial.09": "-TAC1",
      "DC.02_DC.05": "",
      "B.06": "",
      "Fibroblast.05_Fibroblast.11": "-GADD45G -BHLHE40",
      "NK.02_NK.10": "+PLCG2",
      "Epithelial.11": "-REG1B -LCN2",
      "MonoMac.03": "-APOE -HSPA6",
      "Endothelial.08": "",
      "T.03_T.06": ""
    }],
    "x068_068_TX02021": [68, "GEO/GSE282122", "Ulcerative colitis post-treatment", "Ulcerative colitis baseline", "Descending Colon", {
      "Total": "",
      "Endothelial": "",
      "Plasma": "",
      "T": "",
      "B": "",
      "Epithelial": "",
      "MonoMac": "",
      "Fibroblast": "",
      "Mural": "",
      "DC": "",
      "NK": "",
      "T.01": "",
      "Plasma.01_Plasma.02_Plasma.04_Plasma.06_Plasma.13_Plasma.14": "",
      "Endothelial.02": "",
      "T.02": "",
      "T.05": "",
      "B.03_B.16": "",
      "Plasma.03_Plasma.10": "",
      "Plasma.08_Plasma.09": "",
      "T.08": "",
      "Fibroblast.05_Fibroblast.11": "",
      "T.09": "",
      "Epithelial.09": "",
      "MonoMac.05": "",
      "B.06": "",
      "T.03_T.06": ""
    }],
    "x068_068_TX02022": [68, "GEO/GSE282122", "Ulcerative colitis post-treatment", "Ulcerative colitis baseline", "Rectum", {
      "Total": "",
      "B": "",
      "Endothelial": "-RGS3",
      "Plasma": "+ATP1A1 -CD70 +BAIAP2 +MAFA -SLC39A10 -SQLE",
      "T": "",
      "Fibroblast": "",
      "MonoMac": "-ATOX1 +F13A1",
      "Mural": "+INTS6 +HEXIM1 +AGR2 -LGALS1 -S100A11 -CENPP",
      "Epithelial": "",
      "DC": "",
      "T.01": "",
      "T.02": "",
      "Plasma.01_Plasma.02_Plasma.04_Plasma.06_Plasma.13_Plasma.14": "-BHLHE41 +ATP1A1 -SLC39A10 +BAIAP2 -GPR183",
      "Plasma.03_Plasma.10": "-G0S2",
      "Endothelial.02": "-RGS3 -CXCL9 +S1PR1 -RFLNB +INTS6 +ATOH8",
      "B.03_B.16": "",
      "T.09": "",
      "Plasma.08_Plasma.09": "+INTS6 +KDM6B +PRPF38B -FCGR2B -ATP5PF -COX8A",
      "Fibroblast.05_Fibroblast.11": "+ACP5",
      "T.05": "",
      "B.06": "",
      "MonoMac.05": "",
      "Endothelial.08": "",
      "Epithelial.09": "",
      "T.08": "",
      "MonoMac.09": "",
      "Endothelial.09": "-VAMP5",
      "Mural.01_Mural.13": "",
      "Epithelial.10": "-REG3A -PLCG2",
      "Mural.02_Mural.06_Mural.07": "+ZBTB16",
      "DC.02_DC.05": "",
      "T.03_T.06": ""
    }],
    "x068_068_TX02023": [68, "GEO/GSE282122", "Ulcerative colitis post-treatment", "Ulcerative colitis baseline", "Sigmoid", {
      "Total": "",
      "Endothelial": "",
      "Fibroblast": "",
      "Plasma": "",
      "T": "",
      "Epithelial": "",
      "MonoMac": "",
      "B": "",
      "Mural": "",
      "Endothelial.02": "",
      "T.01": "",
      "Plasma.01_Plasma.02_Plasma.04_Plasma.06_Plasma.13_Plasma.14": "",
      "T.02": "",
      "Plasma.03_Plasma.10": "",
      "Fibroblast.05_Fibroblast.11": "",
      "Epithelial.09": "",
      "T.08": "",
      "B.03_B.16": "",
      "T.05": "",
      "Plasma.08_Plasma.09": "",
      "T.09": "",
      "Fibroblast.01_Fibroblast.02_Fibroblast.06_Fibroblast.10": ""
    }],
    "c46_72_1": [72, "GEO/GSE278330", "Lesional · Month 7 after risankizumab", "Lesional · Baseline", "skin", {
      "Total": "+SPINK5 +SFN +COBL -SRGN -CSF1R -ASAH1",
      "Epithelial": "-VEGFA -RAC2 -ALDOA +AQP9 +SPINK5 +ITPR1",
      "T": "-SPRR2A -IFI27 -SPRR2D +RGCC +PLP2",
      "DC": "-LTB +FARP1 +DSP -FTH1 +PDLIM3 -VAMP5",
      "Melanocyte": "+SPINK5 +POF1B -IFI27 -B2M +SERPINB7 -CYBA",
      "Epithelial.20": "+SPINK5 -RAC2 -GPI -VEGFA +AQP9 +PACSIN2",
      "Epithelial.09": "-AP5Z1 -S100A8 -KLK6 +TSC22D1 +FOSL1 +SFN",
      "DC.02_DC.05": "-FTH1 +DSP +FARP1 +PDLIM3 -VAMP5 -S100A4"
    }],
    "c46_74_0": [74, "GEO/GSE209635", "PBO · Week 6", "PBO · Baseline", "skin", {
      "Total": "",
      "Endothelial": "",
      "Epithelial": "",
      "Fibroblast": "",
      "Mural": "",
      "T": "",
      "Epithelial.02": "",
      "Fibroblast.01_Fibroblast.02_Fibroblast.06_Fibroblast.10": ""
    }],
    "c46_74_1": [74, "GEO/GSE209635", "TOFA · Week 6", "TOFA · Baseline", "skin", {
      "Total": "+PLVAP -PSME2 +SOX18 +C1orf115 -PSMB8 -GBP2",
      "Epithelial": "+IL6 -CCL2 +LRRC26 +FZD1 -IFITM1 -PSMB8",
      "Fibroblast": "",
      "MonoMac": "-LAP3",
      "Mural": "-NNMT",
      "T": "",
      "Endothelial": "",
      "Epithelial.02": "-S100A7 -S100A9 -S100A8 +SPARCL1 +NDRG4 +IGFBP7",
      "Epithelial.03": "-CCL2 -IFITM1 +RBP1 -POU2F2 +FST +ZNF750",
      "Fibroblast.01_Fibroblast.02_Fibroblast.06_Fibroblast.10": "",
      "Epithelial.09": "",
      "Mural.02_Mural.06": "",
      "Epithelial.14": "+LGALS1 +SPON2 -IFI27",
      "T.01": "",
      "MonoMac.03": "",
      "Fibroblast.03": "",
      "Mural.01": ""
    }],
    "c46_248_1": [248, "GEO/GSE228421", "Lesional · Day 14", "Lesional · Baseline", "skin", {
      "Total": "",
      "DC": "",
      "Endothelial": "-CXCL8",
      "Epithelial": "",
      "Fibroblast": "",
      "Mast": "-CCL21",
      "Melanocyte": "",
      "MonoMac": "",
      "Mural": "",
      "T": "",
      "Endothelial.07": "-CXCL8",
      "T.01": "+GADD45G",
      "DC.01_DC.04": "",
      "Mast.01": "-CCL21",
      "MonoMac.04": "",
      "Melanocyte.01_Melanocyte.02": "",
      "MonoMac.03": "",
      "Mural.03": "",
      "Fibroblast.03": "",
      "Mural.01": "",
      "Epithelial.03": "",
      "Epithelial.14": "",
      "Mural.02_Mural.06": "",
      "Fibroblast.01_Fibroblast.02_Fibroblast.06_Fibroblast.10": ""
    }],
    "c46_248_2": [248, "GEO/GSE228421", "Lesional · Day 3", "Lesional · Baseline", "skin", {
      "Total": "+SCGB1D2",
      "DC": "",
      "Endothelial": "",
      "Epithelial": "+SCGB1D2 +PIP +SCGB2A2",
      "Fibroblast": "-C1QB -C1QC -SCARA5",
      "Mast": "",
      "Melanocyte": "",
      "MonoMac": "",
      "Mural": "",
      "T": "",
      "Endothelial.07": "+CRIP1 -CXCL1",
      "T.01": "-GZMA",
      "DC.02_DC.05": "",
      "DC.01_DC.04": "",
      "Mast.01": "",
      "MonoMac.04": "",
      "Melanocyte.01_Melanocyte.02": "-NFKBIA",
      "MonoMac.03": "",
      "Endothelial.08": "",
      "Mural.03": "",
      "MonoMac.09": "+RNASE1 +SELENOP +APOE",
      "Fibroblast.03": "+IL24 +TBX3 +MT-ND4L -TIMP3 -MEDAG -ITM2A",
      "Mural.01": "",
      "Epithelial.03": "",
      "Epithelial.14": "",
      "Mural.02_Mural.06": "-INHBA",
      "Fibroblast.01_Fibroblast.02_Fibroblast.06_Fibroblast.10": "-MEDAG -PRG4 -SCARA5"
    }],
    "c46_254_0": [254, "GEO/GSE296117", "Adalimumab · post", "Adalimumab · baseline", "synovial fluid", {
      "Total": "",
      "MonoMac": ""
    }]
  };
  function choice219(root, d, zh) {
    const h = d.leaders215,
      a = d.result,
      rows = d.records,
      para = root.querySelector('.answer68');
    if (!h || d.compact || d.version !== 'HiMOAgent 215' || a.mode !== 'records' || !Array.isArray(rows) || !rows.length || rows.length !== h.models || a.evidence?.length !== rows.length || a.ids?.length !== rows.length || para?.textContent !== a.answer || !['both', 'higher', 'lower'].includes(h.direction)) return;
    const lines = a.answer.split('\n'),
      start = lines.length - rows.length;
    if (start < 1 || start > 3) return;
    const short = rows.length > 1 && new Set(rows.map(r => r?.stats?.project)).size === 1;
    const frag = document.createDocumentFragment(),
      seen = new Set();
    frag.append(lines.slice(0, start).join('\n'));
    function add(label, model, href, gene) {
      const el = document.createElement('a');
      el.className = gene ? 'gene219' : 'model219';
      el.href = href + (gene ? '&gene=' + encodeURIComponent(gene) : '');
      el.textContent = label;
      el.target = '_blank';
      el.rel = 'noopener noreferrer';
      el.title = (gene ? gene + ' · ' : '') + model;
      el.setAttribute('aria-label', el.title + (zh ? ' · 查看原模型' : ' · Open model'));
      el.style.textDecoration = 'underline';
      el.style.textUnderlineOffset = '0.15em';
      el.style.overflowWrap = 'anywhere';
      frag.append(el);
    }
    for (const [i, r] of rows.entries()) {
      const s = r?.stats,
        v = r?.leaders215,
        e = a.evidence[i],
        line = lines[start + i];
      if (r?.kind !== 'Clinical contrast' || r.id !== 'T' + (i + 1) || !s?.paired || !v || s.key !== v.key || e?.id !== r.id || e.label !== r.title || e.url !== r.url || e.text !== r.finding || r.id !== a.ids[i] || typeof r.title !== 'string' || typeof s.key !== 'string' || seen.has(s.key)) return;
      seen.add(s.key);
      const ref = targets219[s.cid];
      if (!Array.isArray(ref) || s.project !== ref[1] || s.case !== ref[2] || s.ref !== ref[3] || s.tissue !== ref[4] || !s.key.startsWith(s.cid + '__')) return;
      const order = ref[5][s.key.slice(s.cid.length + 2)];
      if (typeof order !== 'string') return;
      const url = '/study?id=' + ref[0] + '&tab=genes&model=' + s.key + '&reverse71=0';
      const prefix = ref[1].split('/').pop() + ' · ',
        title = short ? r.title.slice(prefix.length) : r.title;
      if (url !== r.url || !title || !r.title.startsWith(prefix) || !line.startsWith(title + ' · ')) return;
      const expected = order.split(' ').filter(x => x && (h.direction === 'both' || x[0] === (h.direction === 'higher' ? '+' : '-'))).slice(0, 3);
      if (!Array.isArray(v.leaders) || v.leaders.length !== expected.length || !Number.isInteger(v.shown_hits) || Math.min(v.shown_hits, 3) !== expected.length) return;
      frag.append('\n');
      add(title, r.title, url);
      let at = title.length;
      if (expected.length) {
        const tail = line.lastIndexOf(' · ') + 3;
        const hits = line.slice(tail).split('), ');
        if (tail <= at || hits.length !== expected.length || !line.endsWith(')')) return;
        let pos = tail;
        for (const [j, hit] of hits.entries()) {
          const x = v.leaders[j],
            gene = expected[j].slice(1);
          if (x?.gene !== gene || !hit.startsWith(gene + ' (') || !Number.isFinite(x.effect) || (x.effect > 0 ? '+' : '-') !== expected[j][0] || !Number.isFinite(x.q) || x.q < 0 || x.q >= .05) return;
          const nums = hit.slice(gene.length + 2).replace(/\)$/, '').split(', ');
          if (nums.length !== 2 || Number(nums[0]) !== Number(x.effect.toPrecision(3)) || ![3, 5, 8, 12, 17].some(n => Number(nums[1]) === Number(x.q.toPrecision(n)))) return;
          frag.append(line.slice(at, pos));
          add(gene, r.title, url, gene);
          at = pos + gene.length;
          pos += hit.length + 3;
        }
      }
      frag.append(line.slice(at));
    }
    if (frag.textContent !== a.answer) return;
    para.replaceChildren(frag);
    para.style.whiteSpace = 'pre-line';
    para.style.overflowWrap = 'anywhere';
  }

  // Active treatment menus reuse chat controls and a fixed question vocabulary.
  function pick238(root, d, zh, older) {
    const para = root.querySelector('.answer68'),
      v = d.pick238;
    if (!v || d.version !== 'HiMOAgent 238' || para?.textContent !== d.result.answer) return;
    para.style.whiteSpace = 'pre-line';
    para.style.overflowWrap = 'anywhere';
    if (older || d.compact || d.result.mode !== 'records' || d.literature?.status !== 'off') return;
    const lines = d.result.answer.split('\n');
    if (!Array.isArray(v.choices) || !v.choices.length || v.choices.length > 33 || lines.length !== 1 + v.choices.length || !['class', 'subtype'].includes(v.level) || !/^GSE\d+$/.test(v.accession) || !lines[0].startsWith(v.accession + ' · ')) return;
    // Only populated model suffixes from the local S219 index may trigger a choice.
    const project = Object.values(targets219).filter(r => r[1] === 'GEO/' + v.accession);
    if (!project.length) return;
    const codes = new Set(project.flatMap(r => Object.keys(r[5])).filter(k => k.includes('.')));
    const classes = new Set(['B cells', 'Dendritic cells', 'Endothelial cells', 'Epithelial cells', 'Fibroblasts', 'Mast cells', 'Melanocytes', 'Monocytes / macrophages', 'Mural cells', 'Natural killer cells', 'Plasma cells / plasmablasts', 'T cells']);
    const frag = document.createDocumentFragment(),
      seen = new Set();
    const intro = document.createElement('span');
    intro.style.display = 'block';
    intro.textContent = lines[0];
    frag.append(intro);
    if (v.level === 'class') para.style.whiteSpace = 'normal';
    for (const [i, x] of v.choices.entries()) {
      const line = lines[i + 1],
        byCell = v.level === 'class';
      if (!x || typeof x.text !== 'string' || typeof x.value !== 'string' || seen.has(x.value) || !/^(?:\d+\/)?[1-9]\d*$/.test(x.count) || line !== x.text + '  (' + x.count + ')') return;
      if (byCell) {
        if (x.value !== x.text || !classes.has(x.value)) return;
      } else {
        const key = x.text.split(' · ')[0].split(' + ');
        if (x.value !== key[0] || !codes.has(key.join('_'))) return;
      }
      seen.add(x.value);
      const b = document.createElement('button');
      const prompt = (zh ? '只看 ' : 'Only ') + x.value;
      b.type = 'button';
      b.dataset.pick238 = x.value;
      b.dataset.quick198 = 'yes';
      b.textContent = line;
      b.title = prompt;
      b.style.cssText = 'display:inline-block;vertical-align:middle;max-width:100%;min-height:30px;padding:3px 5px;margin:2px 2px 0 0;height:auto;white-space:normal;text-align:left;overflow-wrap:anywhere;font:inherit;line-height:1.35;color:#115b96;background:#f4f9ff;border:1px solid #c6d9ea;border-radius:4px';
      b.onclick = () => ask112(b, prompt);
      frag.append('\n', b);
    }
    if (frag.textContent === d.result.answer) para.replaceChildren(frag);
  }
  const catalog250 = {
      "x068_068_TX02010": [[68, "GEO/GSE282122", "Crohn disease post-treatment", "Crohn disease baseline", "Ascending Colon"], [["CD", "Ascending Colon"], ["CD", "升结肠"]], {
        "T.01": ["CCR6+ memory-like CD4 T cells", 11],
        "Plasma.01_Plasma.02_Plasma.04_Plasma.06_Plasma.13_Plasma.14": ["IGHA2+ IgA plasma cells", 11],
        "Endothelial.02": ["CA4+ capillary endothelial cells", 10],
        "Fibroblast.05_Fibroblast.11": ["WNT2B+ intestinal niche fibroblasts", 10],
        "T.02": ["CCR7+ naive-like T cells", 9],
        "T.08": ["TRDC+ gamma delta T cells", 9],
        "T.09": ["FOXP3+ regulatory CD4 T cells", 8],
        "T.05": ["GZMK+ effector memory-like CD8 T cells", 8],
        "B.03_B.16": ["CD83+ activated B cells", 7],
        "Epithelial.09": ["TPH1+ enterochromaffin cells", 7],
        "Plasma.08_Plasma.09": ["IGHG3+ IgG plasma cells", 6],
        "MonoMac.04_MonoMac.15": ["CXCL8+ inflammatory monocytes", 5],
        "B.06": ["FCER2+ naive-like B cells", 5]
      }],
      "x068_068_TX02011": [[68, "GEO/GSE282122", "Crohn disease post-treatment", "Crohn disease baseline", "Descending Colon"], [["CD", "Descending Colon"], ["CD", "降结肠"]], {
        "T.01": ["CCR6+ memory-like CD4 T cells", 11],
        "Plasma.01_Plasma.02_Plasma.04_Plasma.06_Plasma.13_Plasma.14": ["IGHA2+ IgA plasma cells", 11],
        "Epithelial.09": ["TPH1+ enterochromaffin cells", 11],
        "Endothelial.02": ["CA4+ capillary endothelial cells", 10],
        "T.08": ["TRDC+ gamma delta T cells", 10],
        "Fibroblast.05_Fibroblast.11": ["WNT2B+ intestinal niche fibroblasts", 10],
        "T.02": ["CCR7+ naive-like T cells", 8],
        "T.05": ["GZMK+ effector memory-like CD8 T cells", 8],
        "B.03_B.16": ["CD83+ activated B cells", 7],
        "Plasma.03_Plasma.10": ["IGHG2+ IgG plasma cells", 7],
        "Plasma.08_Plasma.09": ["IGHG3+ IgG plasma cells", 7]
      }],
      "x068_068_TX02012": [[68, "GEO/GSE282122", "Crohn disease post-treatment", "Crohn disease baseline", "Rectum"], [["CD", "Rectum"], ["CD", "直肠"]], {
        "Endothelial.02": ["CA4+ capillary endothelial cells", 8],
        "T.01": ["CCR6+ memory-like CD4 T cells", 8],
        "T.02": ["CCR7+ naive-like T cells", 8],
        "Plasma.01_Plasma.02_Plasma.04_Plasma.06_Plasma.13_Plasma.14": ["IGHA2+ IgA plasma cells", 8],
        "Epithelial.09": ["TPH1+ enterochromaffin cells", 8],
        "T.08": ["TRDC+ gamma delta T cells", 8],
        "Epithelial.10": ["MUC2+ intestinal goblet cells", 7],
        "Fibroblast.05_Fibroblast.11": ["WNT2B+ intestinal niche fibroblasts", 7],
        "B.03_B.16": ["CD83+ activated B cells", 6],
        "T.09": ["FOXP3+ regulatory CD4 T cells", 6],
        "T.05": ["GZMK+ effector memory-like CD8 T cells", 6],
        "Fibroblast.01_Fibroblast.02_Fibroblast.06_Fibroblast.10": ["PI16+ adventitial-like fibroblasts", 6],
        "Fibroblast.12": ["HLA-DRA+ MHC class II-rich fibroblasts", 5]
      }],
      "x068_068_TX02014": [[68, "GEO/GSE282122", "Crohn disease post-treatment", "Crohn disease baseline", "Terminal Ileum"], [["CD", "Terminal Ileum"], ["CD", "回肠末端"]], {
        "Endothelial.02": ["CA4+ capillary endothelial cells", 14],
        "T.01": ["CCR6+ memory-like CD4 T cells", 14],
        "T.02": ["CCR7+ naive-like T cells", 14],
        "T.05": ["GZMK+ effector memory-like CD8 T cells", 14],
        "Plasma.01_Plasma.02_Plasma.04_Plasma.06_Plasma.13_Plasma.14": ["IGHA2+ IgA plasma cells", 14],
        "MonoMac.05": ["C1QA+ complement-rich macrophages", 13],
        "B.03_B.16": ["CD83+ activated B cells", 13],
        "Plasma.08_Plasma.09": ["IGHG3+ IgG plasma cells", 13],
        "T.08": ["TRDC+ gamma delta T cells", 13],
        "T.09": ["FOXP3+ regulatory CD4 T cells", 12],
        "MonoMac.04_MonoMac.15": ["CXCL8+ inflammatory monocytes", 10],
        "Plasma.03_Plasma.10": ["IGHG2+ IgG plasma cells", 10],
        "Endothelial.09": ["SELP+ venous endothelial cells", 10],
        "Epithelial.09": ["TPH1+ enterochromaffin cells", 10],
        "DC.02_DC.05": ["CCR7+ migratory dendritic cells", 9],
        "B.06": ["FCER2+ naive-like B cells", 8],
        "Fibroblast.05_Fibroblast.11": ["WNT2B+ intestinal niche fibroblasts", 8],
        "NK.02_NK.10": ["CXCR6+ resident-like NK cells", 7],
        "Epithelial.11": ["FABP2+ absorptive enterocytes", 6],
        "MonoMac.03": ["FOLR2+ perivascular-like macrophages", 6],
        "Endothelial.08": ["GJA5+ arterial endothelial cells", 5],
        "T.03_T.06": ["LEF1+ naive-like T cells", 5]
      }],
      "x068_068_TX02021": [[68, "GEO/GSE282122", "Ulcerative colitis post-treatment", "Ulcerative colitis baseline", "Descending Colon"], [["UC", "Descending Colon"], ["UC", "降结肠"]], {
        "T.01": ["CCR6+ memory-like CD4 T cells", 12],
        "Plasma.01_Plasma.02_Plasma.04_Plasma.06_Plasma.13_Plasma.14": ["IGHA2+ IgA plasma cells", 12],
        "Endothelial.02": ["CA4+ capillary endothelial cells", 11],
        "T.02": ["CCR7+ naive-like T cells", 11],
        "T.05": ["GZMK+ effector memory-like CD8 T cells", 11],
        "B.03_B.16": ["CD83+ activated B cells", 10],
        "Plasma.03_Plasma.10": ["IGHG2+ IgG plasma cells", 10],
        "Plasma.08_Plasma.09": ["IGHG3+ IgG plasma cells", 10],
        "T.08": ["TRDC+ gamma delta T cells", 9],
        "Fibroblast.05_Fibroblast.11": ["WNT2B+ intestinal niche fibroblasts", 9],
        "T.09": ["FOXP3+ regulatory CD4 T cells", 8],
        "Epithelial.09": ["TPH1+ enterochromaffin cells", 7],
        "MonoMac.05": ["C1QA+ complement-rich macrophages", 6],
        "B.06": ["FCER2+ naive-like B cells", 6],
        "T.03_T.06": ["LEF1+ naive-like T cells", 5]
      }],
      "x068_068_TX02022": [[68, "GEO/GSE282122", "Ulcerative colitis post-treatment", "Ulcerative colitis baseline", "Rectum"], [["UC", "Rectum"], ["UC", "直肠"]], {
        "T.01": ["CCR6+ memory-like CD4 T cells", 13],
        "T.02": ["CCR7+ naive-like T cells", 13],
        "Plasma.01_Plasma.02_Plasma.04_Plasma.06_Plasma.13_Plasma.14": ["IGHA2+ IgA plasma cells", 13],
        "Plasma.03_Plasma.10": ["IGHG2+ IgG plasma cells", 13],
        "Endothelial.02": ["CA4+ capillary endothelial cells", 12],
        "B.03_B.16": ["CD83+ activated B cells", 12],
        "T.09": ["FOXP3+ regulatory CD4 T cells", 12],
        "Plasma.08_Plasma.09": ["IGHG3+ IgG plasma cells", 12],
        "Fibroblast.05_Fibroblast.11": ["WNT2B+ intestinal niche fibroblasts", 12],
        "T.05": ["GZMK+ effector memory-like CD8 T cells", 11],
        "B.06": ["FCER2+ naive-like B cells", 10],
        "MonoMac.05": ["C1QA+ complement-rich macrophages", 9],
        "Endothelial.08": ["GJA5+ arterial endothelial cells", 8],
        "Epithelial.09": ["TPH1+ enterochromaffin cells", 8],
        "T.08": ["TRDC+ gamma delta T cells", 8],
        "MonoMac.09": ["IL1B+ inflammatory monocytes", 7],
        "Endothelial.09": ["SELP+ venous endothelial cells", 7],
        "Mural.01_Mural.13": ["KCNJ8+ pericytes", 6],
        "Epithelial.10": ["MUC2+ intestinal goblet cells", 6],
        "Mural.02_Mural.06_Mural.07": ["MYH11+ smooth muscle cells", 6],
        "DC.02_DC.05": ["CCR7+ migratory dendritic cells", 5],
        "T.03_T.06": ["LEF1+ naive-like T cells", 5]
      }],
      "x068_068_TX02023": [[68, "GEO/GSE282122", "Ulcerative colitis post-treatment", "Ulcerative colitis baseline", "Sigmoid"], [["UC", "Sigmoid"], ["UC", "乙状结肠"]], {
        "Endothelial.02": ["CA4+ capillary endothelial cells", 10],
        "T.01": ["CCR6+ memory-like CD4 T cells", 10],
        "Plasma.01_Plasma.02_Plasma.04_Plasma.06_Plasma.13_Plasma.14": ["IGHA2+ IgA plasma cells", 10],
        "T.02": ["CCR7+ naive-like T cells", 9],
        "Plasma.03_Plasma.10": ["IGHG2+ IgG plasma cells", 9],
        "Fibroblast.05_Fibroblast.11": ["WNT2B+ intestinal niche fibroblasts", 9],
        "Epithelial.09": ["TPH1+ enterochromaffin cells", 8],
        "T.08": ["TRDC+ gamma delta T cells", 8],
        "B.03_B.16": ["CD83+ activated B cells", 7],
        "T.05": ["GZMK+ effector memory-like CD8 T cells", 7],
        "Plasma.08_Plasma.09": ["IGHG3+ IgG plasma cells", 7],
        "T.09": ["FOXP3+ regulatory CD4 T cells", 6],
        "Fibroblast.01_Fibroblast.02_Fibroblast.06_Fibroblast.10": ["PI16+ adventitial-like fibroblasts", 6]
      }],
      "c46_74_0": [[74, "GEO/GSE209635", "PBO · Week 6", "PBO · Baseline", "skin"], [["Placebo", "Week 6"], ["安慰剂", "第6周"]], {
        "Epithelial.02": ["KRT1+ spinous keratinocytes", 5],
        "Fibroblast.01_Fibroblast.02_Fibroblast.06_Fibroblast.10": ["PI16+ adventitial-like fibroblasts", 5]
      }],
      "c46_74_1": [[74, "GEO/GSE209635", "TOFA · Week 6", "TOFA · Baseline", "skin"], [["Tofacitinib", "Week 6"], ["托法替布", "第6周"]], {
        "Epithelial.02": ["KRT1+ spinous keratinocytes", 10],
        "Epithelial.03": ["KRT6A+ keratin-rich reactive epithelial cells", 10],
        "Fibroblast.01_Fibroblast.02_Fibroblast.06_Fibroblast.10": ["PI16+ adventitial-like fibroblasts", 10],
        "Epithelial.09": ["TPH1+ enterochromaffin cells", 10],
        "Mural.02_Mural.06": ["MYH11+ smooth muscle cells", 9],
        "Epithelial.14": ["MKI67+ cycling keratin-rich reactive epithelial cells", 8],
        "T.01": ["CCR6+ memory-like CD4 T cells", 7],
        "MonoMac.03": ["FOLR2+ perivascular-like macrophages", 7],
        "Fibroblast.03": ["IL6+ inflammatory fibroblasts", 6],
        "Mural.01": ["KCNJ8+ pericytes", 5]
      }],
      "c46_248_1": [[248, "GEO/GSE228421", "Lesional · Day 14", "Lesional · Baseline", "skin"], [["Risankizumab", "Day 14"], ["利生奇珠单抗", "第14天"]], {
        "Endothelial.07": ["CCL21+ lymphatic endothelial cells", 5],
        "T.01": ["CCR6+ memory-like CD4 T cells", 5],
        "DC.01_DC.04": ["CLEC10A+ type 2 conventional dendritic cells", 5],
        "Mast.01": ["CTSG+ mast cells", 5],
        "MonoMac.04": ["CXCL8+ inflammatory monocytes", 5],
        "Melanocyte.01_Melanocyte.02": ["DCT+ pigment-producing melanocytes", 5],
        "MonoMac.03": ["FOLR2+ perivascular-like macrophages", 5],
        "Mural.03": ["IFIT3+ interferon-high pericytes", 5],
        "Fibroblast.03": ["IL6+ inflammatory fibroblasts", 5],
        "Mural.01": ["KCNJ8+ pericytes", 5],
        "Epithelial.03": ["KRT6A+ keratin-rich reactive epithelial cells", 5],
        "Epithelial.14": ["MKI67+ cycling keratin-rich reactive epithelial cells", 5],
        "Mural.02_Mural.06": ["MYH11+ smooth muscle cells", 5],
        "Fibroblast.01_Fibroblast.02_Fibroblast.06_Fibroblast.10": ["PI16+ adventitial-like fibroblasts", 5]
      }],
      "c46_248_2": [[248, "GEO/GSE228421", "Lesional · Day 3", "Lesional · Baseline", "skin"], [["Risankizumab", "Day 3"], ["利生奇珠单抗", "第3天"]], {
        "Endothelial.07": ["CCL21+ lymphatic endothelial cells", 5],
        "T.01": ["CCR6+ memory-like CD4 T cells", 5],
        "DC.02_DC.05": ["CCR7+ migratory dendritic cells", 5],
        "DC.01_DC.04": ["CLEC10A+ type 2 conventional dendritic cells", 5],
        "Mast.01": ["CTSG+ mast cells", 5],
        "MonoMac.04": ["CXCL8+ inflammatory monocytes", 5],
        "Melanocyte.01_Melanocyte.02": ["DCT+ pigment-producing melanocytes", 5],
        "MonoMac.03": ["FOLR2+ perivascular-like macrophages", 5],
        "Endothelial.08": ["GJA5+ arterial endothelial cells", 5],
        "Mural.03": ["IFIT3+ interferon-high pericytes", 5],
        "MonoMac.09": ["IL1B+ inflammatory monocytes", 5],
        "Fibroblast.03": ["IL6+ inflammatory fibroblasts", 5],
        "Mural.01": ["KCNJ8+ pericytes", 5],
        "Epithelial.03": ["KRT6A+ keratin-rich reactive epithelial cells", 5],
        "Epithelial.14": ["MKI67+ cycling keratin-rich reactive epithelial cells", 5],
        "Mural.02_Mural.06": ["MYH11+ smooth muscle cells", 5],
        "Fibroblast.01_Fibroblast.02_Fibroblast.06_Fibroblast.10": ["PI16+ adventitial-like fibroblasts", 5]
      }]
    },
    ui250 = [{
      "site": ["Disease", "Site"],
      "visit": ["Treatment", "Visit"],
      "counts": ["Paired donors", "Tested"],
      "tested": ["No", "Yes"],
      "intro": "Choose one comparison. Donors may overlap.",
      "prefix": "Only "
    }, {
      "site": ["疾病", "部位"],
      "visit": ["药物", "时间"],
      "counts": ["配对供者", "已检验"],
      "tested": ["否", "是"],
      "intro": "选择一项比较。各行供者可能重复。",
      "prefix": "只看 "
    }];
  function scope250(root, d, zh, older) {
    const para = root.querySelector('.answer68'),
      v = d.within245,
      m = d.scope250;
    if (!m || d.version !== 'HiMOAgent 245' || para?.textContent !== d.result.answer) return;
    para.style.whiteSpace = 'pre-line';
    para.style.overflowWrap = 'anywhere';
    if (older || d.compact || d.chart || d.records?.length || d.literature?.status !== 'off' || !v || typeof zh !== 'boolean' || !Array.isArray(v.choices) || !Array.isArray(m.rows) || v.choices.length !== m.rows.length || m.rows.length < 2 || m.rows.length > 12 || typeof v.reference !== 'string' || typeof m.cluster !== 'string' || d.scope.accessions?.length !== 1 || d.scope.accessions[0] !== v.accession || d.scope.genes?.length !== 1 || d.scope.genes[0] !== v.gene || typeof v.gene !== 'string' || !Number.isInteger(m.distance) || m.distance < 1 || m.distance > 99) return;
    const context = () => {
      const chat = window.Memory66?.active(),
        turns = chat?.turns;
      if (!turns || chat.online || turns.at(-1)?.data !== d) return false;
      const anchor = turns.at(-1 - m.distance);
      return !!anchor && !anchor.data?.compact && typeof anchor.question === 'string' && anchor.question.toUpperCase().match(/GSE[0-9]+/g)?.includes(v.accession);
    };
    if (!context()) return;
    const ui = ui250[+zh],
      site = v.accession === 'GSE282122';
    const cols = [...(site ? ui.site : ui.visit), ...ui.counts];
    const lines = [[v.accession, v.gene, v.reference].join(' · '), ui.intro, cols.join(' · ')];
    const rows = [],
      ids = new Set(),
      prompts = new Set();
    for (const [i, r] of m.rows.entries()) {
      if (!r || typeof r.cid !== 'string' || r.cid !== v.choices[i] || ids.has(r.cid) || typeof r.tested !== 'boolean' || !Object.hasOwn(catalog250, r.cid)) return;
      const [origin, labels, models] = catalog250[r.cid],
        existing = targets219[r.cid];
      if (!existing || !origin.every((value, k) => existing[k] === value) || origin[1] !== 'GEO/' + v.accession || !Object.hasOwn(existing[5], m.cluster) || !Object.hasOwn(models, m.cluster) || models[m.cluster][0] !== v.reference || models[m.cluster][1] !== r.donors) return;
      const fields = labels[+zh],
        prompt = ui.prefix + fields.join(' ');
      if (prompts.has(prompt)) return;
      const values = [...fields, String(r.donors), ui.tested[+r.tested]];
      rows.push({
        cid: r.cid,
        values,
        prompt
      });
      ids.add(r.cid);
      prompts.add(prompt);
      lines.push(values.join(' · '));
    }
    // Never take a follow-up string, URL or event handler from the session.
    if (lines.join('\n') !== d.result.answer) return;
    const intro = document.createElement('span'),
      group = document.createElement('span');
    intro.style.cssText = 'display:block;margin:0 0 6px';
    const title = document.createElement('span'),
      name = document.createElement('span'),
      instruction = document.createElement('span');
    title.style.cssText = 'display:flex;flex-wrap:wrap;column-gap:12px';
    const sep = document.createElement('span');
    sep.hidden = true;
    sep.textContent = ' · ';
    name.textContent = v.reference;
    name.style.cssText = 'max-width:100%;font-weight:normal';
    title.append(v.accession + ' · ' + v.gene, sep, name);
    instruction.textContent = lines[1] + '\n';
    instruction.style.cssText = 'font-size:14px;font-weight:normal';
    const newline = document.createElement('span');
    newline.hidden = true;
    newline.textContent = '\n';
    intro.append(title, newline, instruction);
    group.setAttribute('role', 'group');
    group.setAttribute('aria-label', lines[0]);
    group.style.cssText = 'display:block;max-width:620px;background:white;border:1px solid #bccfe1;border-radius:4px;overflow:hidden;white-space:normal';
    const grid = site ? '1fr 1.65fr 1fr 1fr' : '1.75fr 1fr 1fr 1fr';
    const row = (values, entry) => {
      const el = document.createElement(entry ? 'button' : 'span');
      el.style.cssText = 'display:grid;align-items:center;grid-template-columns:' + grid + ';font:inherit;font-size:14px;line-height:1.25;text-align:left;white-space:normal;overflow-wrap:anywhere;gap:4px;width:100%;padding:7px 8px;box-sizing:border-box;min-width:0;height:auto;border:0;border-radius:0';
      if (entry) {
        el.type = 'button';
        el.style.cssText += ';min-height:44px;background:white;color:#0f548e;border-top:1px solid #d7e3ee;cursor:pointer;outline-offset:-3px;font-weight:normal;position:relative';
        el.dataset.scope250 = entry.cid;
        el.dataset.quick198 = 'yes';
        el.title = entry.prompt;
        el.setAttribute('aria-label', cols.map((k, i) => k + ' ' + values[i]).join(' · '));
        const highlight = () => {
          el.style.background = el.matches(':hover,:focus-visible') ? '#eaf4fe' : 'white';
        };
        el.onmouseenter = el.onmouseleave = el.onfocus = el.onblur = highlight;
        el.onclick = () => {
          if (el.isConnected && context()) ask112(el, entry.prompt);
        };
      } else {
        el.style.cssText += ';font-weight:bold;background:#ecf4fb;color:#162f4c';
        el.setAttribute('aria-hidden', 'true');
      }
      for (const [i, value] of values.entries()) {
        if (i) {
          const sep = document.createElement('span');
          sep.hidden = true;
          sep.textContent = ' · ';
          el.append(sep);
        }
        const cell = document.createElement('span');
        cell.textContent = value;
        if (i >= 2) cell.style.textAlign = 'center';
        if (entry && i < 2) cell.style.fontWeight = 'bold';
        if (entry && i === 3) {
          const mark = document.createElement('span');
          mark.setAttribute('aria-hidden', 'true');
          mark.style.cssText = 'position:absolute;right:8px;top:50%;height:6px;width:6px;border:solid #23619a;border-width:1.5px 1.5px 0 0;transform:translateY(-50%) rotate(45deg)';
          cell.append(mark);
        }
        el.append(cell);
      }
      return el;
    };
    group.append(row(cols, null));
    for (const entry of rows) group.append('\n', row(entry.values, entry));
    if (intro.textContent + group.textContent === d.result.answer) para.replaceChildren(intro, group);
  }
  // Only four static study pairs. No question, draft, filter, user file or chat ID is cached.
  const publicTables355 = new Map();
  function publicRows355(disease, cell, opposed) {
    const id = disease + '_' + cell;
    const pair = id + (opposed ? '_opposite' : '_same');
    if (!['PsO_T', 'PsO_DC', 'SSc_Fibroblast', 'SSc_PI16'].includes(id)) throw Error();
    if (!publicTables355.has(pair)) {
      const url = (opposed ? '/api/opposing356.json?' : '/api/concordant355.json?') + new URLSearchParams({
        disease,
        cell
      });
      const task = fetch(url, {
        mode: 'same-origin',
        redirect: 'error'
      }).then(async response => {
        if (!response.ok) throw Error();
        const {
          keys,
          fields,
          fixed,
          rows,
          common,
          format,
          disease: dx,
          cell: pop
        } = await response.json();
        if (format !== 1 || dx !== disease || pop !== cell || !rows.length || !(common >= rows.length)) throw Error();
        const names = [...fields, ...Object.keys(fixed)];
        const idx = Object.fromEntries(names.map((k, i) => [k, i]));
        if (new Set(names).size !== keys.length || !keys.every(k => k in idx) || !['gene', 'cell', 'disease', 'common', 'concordant', 'direction', 'passes_q', 'passes_p', 'p_only', 'url_1', 'url_2'].every(k => k in idx)) throw Error();
        const constants = Object.values(fixed);
        for (const r of rows) {
          if (r.length !== fields.length) throw Error();
          r.push(...constants);
          if (r[idx.common] !== '1' || r[idx.concordant] !== String(+!opposed) || opposed && (r[idx.direction] !== 'opposite' || r[idx.opposite] !== '1') || r[idx.disease] !== dx || r[idx.cell] !== pop || !/^\/study\?/.test(r[idx.url_1]) || !/^\/study\?/.test(r[idx.url_2])) throw Error();
        }
        const expand = r => Object.fromEntries(keys.map(k => {
          const v = r[idx[k]];
          return [k, /^(effect|lo|hi|p|q)_[12]$/.test(k) && v !== '' && Number.isFinite(+v) ? +v : v];
        }));
        return {
          keys,
          idx,
          all: rows,
          common,
          expand
        };
      }).catch(e => {
        publicTables355.delete(pair);
        throw e;
      });
      publicTables355.set(pair, task);
    }
    return publicTables355.get(pair);
  }
  function batch386(root, data, tr) {
    if (typeof Memory66 === 'undefined' || !Memory66.active) return;
    const host = root.querySelector('details.evidence68'),
      anchor = root.querySelector('[data-json]');
    if (!host || !anchor) return;
    const eligible = d => {
      if (!d || d.chart || d.view71 || d.workspace || d.upload || d.compact || !d.records?.length || !/^HiMOAgent (300|307|336|340|342|348|356|358|363|368|373|379|383|391|398|403|409)$/.test(d.version)) return;
      try {
        const meta = recipe351(d);
        if (meta?.task && meta.task !== 'unavailable' && meta.public_question) return meta;
      } catch {}
    };
    const add = (parent, tag, text) => {
      const el = document.createElement(tag);
      if (tag === 'button') el.type = 'button';
      if (text) el.textContent = text;
      parent.append(el);
      return el;
    };
    host.addEventListener('toggle', () => {
      host.querySelector('[data-batch386]')?.remove();
      if (!host.open) return;
      const chat = Memory66.active();
      if (chat?.turns?.at(-1)?.data !== data) return;
      const rows = [];
      for (const [i, t] of chat.turns.entries()) {
        const recipe = eligible(t.data);
        if (recipe) rows.push({
          i,
          data: t.data,
          title: recipe.public_question
        });
      }
      if (rows.length < 2) return;
      const pane = document.createElement('details');
      pane.dataset.batch386 = '';
      pane.style.cssText = 'margin:.5rem 0;padding:.4rem .55rem;background:#f0f7fc;color:#102d47;overflow-wrap:anywhere;line-height:1.45';
      anchor.parentElement.after(pane);
      add(pane, 'summary', tr('Export multiple results', '合并导出结果') + ' (' + rows.length + ')');
      const actions = add(pane, 'div');
      actions.style.cssText = 'display:flex;flex-wrap:wrap;gap:.5rem;align-items:center;padding:.5rem 0';
      const all = add(actions, 'button', tr('Select all', '全选'));
      const clear = add(actions, 'button', tr('Clear', '清空'));
      const save = add(actions, 'button');
      save.dataset.save386 = '';
      const list = add(pane, 'div');
      list.style.cssText = 'max-height:17rem;overflow:auto';
      const note = add(pane, 'div', tr('Public evidence only. Questions and drafts stay out.', '仅含公开证据，不含提问和草稿。'));
      note.setAttribute('role', 'status');
      const selected = () => rows.filter(r => r.pick.checked);
      function sync() {
        const n = selected().length;
        save.textContent = tr('Download JSON', '下载 JSON') + ' (' + n + ')';
        save.disabled = clear.disabled = !n;
        all.disabled = n === rows.length;
      }
      for (const item of [...rows].reverse()) {
        const label = add(list, 'label');
        label.style.cssText = 'display:grid;grid-template-columns:auto minmax(0,1fr);gap:.45em;align-items:start;border-top:1px solid #ccdeec;padding:.35em 0;cursor:pointer';
        const pick = item.pick = add(label, 'input');
        pick.type = 'checkbox';
        pick.checked = item.data === data;
        pick.dataset.index386 = String(item.i + 1);
        pick.style.cssText = 'width:1rem;height:1rem;margin:.2rem 0';
        pick.onchange = sync;
        add(label, 'span', item.i + 1 + ' · ' + item.title);
      }
      sync();
      all.onclick = () => {
        rows.forEach(r => r.pick.checked = true);
        sync();
      };
      clear.onclick = () => {
        rows.forEach(r => r.pick.checked = false);
        sync();
      };
      save.onclick = () => {
        const group = selected();
        if (!group.length) return;
        if (!pane.isConnected || chat !== Memory66.active() || chat.turns.at(-1)?.data !== data || group.some(r => chat.turns[r.i]?.data !== r.data || !eligible(r.data))) {
          note.textContent = tr('The conversation changed. Reopen the latest result.', '对话已更新，请从最新结果重新打开。');
          save.disabled = true;
          return;
        }
        const evidence = group.map(r => ({
          turn: r.i + 1,
          public_evidence: evidence351(r.data)
        }));
        const json = JSON.stringify({
          schema: 'HiMOHub-386',
          exported_at: new Date().toISOString(),
          count: evidence.length,
          evidence
        }, null, 2);
        dl('HiMOHub_evidence_' + evidence.length + '.json', json, 'application/json');
      };
    });
  }
  function render(out, q, data, older = false) {
    // Chrome stays English. Answer content and the user's follow-ups retain their own language.
    const zh = false,
      tr = en => en,
      a = data.result,
      z = a.design;
    const promptText = (en, cn) => data.scope.zh ? cn : en;
    const entries = a.evidence || [],
      web = data.literature,
      papersFound = web?.items || [];
    let body = '<p class="answer68" lang="' + (data.scope.zh ? 'zh' : 'en') + '">' + esc(a.answer) + '</p>';
    body = open369(data, zh) + body;
    if (data.panel88) body += panel88(data, zh);
    if (data.view71) body += '<div class="viewlink71">' + link(data.view71.url, (zh ? '返回结果 · ' : 'Open view · ') + data.view71.label) + '</div>';
    if (entries.length) body += '<div class="facts68">' + entries.map(x => '<div>' + link(x.url, cite92(data, x)) + '<span>' + esc(x.text) + '</span></div>').join('') + '</div>';
    if (a.more?.length) {
      const programs = data.records.some(x => x.bulk || x.kind === 'Bulk RNA contexts');
      body += '<details class="members68"><summary>' + tr('All ', '全部 ') + a.more.length + (programs ? tr(' programs', ' 个程序') : tr(' genes', ' 个基因')) + '</summary><div>' + a.more.map(g => link((programs ? '/replication?tab=catalog&program=' : '/gene?gene=') + encodeURIComponent(g), g)).join(' · ') + '</div></details>';
    }
    if (papersFound.length) {
      body += '<details class="papers68"' + (older ? '' : ' open') + '><summary>' + tr('Related papers', '相关文献') + ' (' + papersFound.length + ')</summary>' + papersFound.slice(0, 2).map(x => '<p>' + link(x.url, x.title) + ' · ' + esc([x.journal, x.year].filter(Boolean).join(' ')) + '</p>').join('') + '</details>';
    } else if (web?.status && web.status !== 'off') {
      body += '<p>' + esc(web.status === 'no_terms' ? tr('Include a gene or disease to search the literature.', '请指定基因或疾病来检索文献。') : web.status === 'empty' ? tr('No matching papers.', '没有匹配的论文。') : tr('Literature search unavailable.', '本次文献检索未完成。')) + '</p>';
    }
    if (z) body += '<div class="plan68">' + [[tr('Hypothesis', '假说'), z.hypothesis], [tr('Analysis', '分析'), z.test], [tr('Validation', '验证'), z.validation]].map(([k, s]) => '<p><b>' + k + '</b> ' + esc(s) + '</p>').join('') + '</div>';
    if (a.next) body += '<p class="tip68"><b>' + tr('Next step', '建议') + '</b> ' + esc(a.next) + '</p>';
    if (a.follow && !older) body += '<button type="button" class="ask68" data-ask>' + esc(a.follow) + ' ↗</button>';
    if (!data.compact && (data.panel88 || data.records?.length || papersFound.length || data.missing354)) {
      body += '<details class="evidence68"><summary>' + tr('View sources & download', '查看来源和下载') + '</summary><div class="extra68">' + '<button type="button" data-md>' + tr('Report', '报告') + ' TXT</button><button type="button" data-json>' + tr('Evidence', '证据') + ' JSON</button></div><div class="db65"></div><div class="lit65"></div></details>';
    }
    out.innerHTML = '<div class="result65"><div class="reply65">' + body + '</div><div class="foot65"><button type="button" data-copy>' + tr('Copy', '复制') + '</button></div></div>';
    const root = out.firstChild;
    trim82(root, data, q, older, zh);
    choice219(root, data, zh);
    pick238(root, data, zh, older);
    scope250(root, data, zh, older);
    strata104(root, data, zh, older);
    render112(root, data, zh, older);
    evidence140(root, data, zh, older);
    source165(root, data, zh);
    drawRank185(root, data, zh);
    draw147(root, data, zh, older);
    screen117(root, data, zh, older);
    select123(root, data, zh, older);
    draw132(root, data, zh, older);
    draw126(root, data, zh, older);
    if (data.focus106 && !data.compact) {
      const url = href88(data.focus106.origin);
      if (url) root.querySelector('.answer68').insertAdjacentHTML('afterend', '<div class="viewlink71">' + link(url, tr('Open donor comparisons', '查看供者比较') + ' ↗') + '</div>');
    }
    if (data.panel88) bind88(root, data);
    if (data.panel88) render115(root, data, zh);
    if (!older && Array.isArray(a.options102) && a.options102.length) {
      const area = document.createElement('div');
      area.className = 'actions82 ask68';
      for (const item of a.options102) {
        if (typeof item?.label !== 'string' || typeof item.prompt !== 'string') continue;
        const button = document.createElement('button');
        button.type = 'button';
        button.dataset.cell102 = item.population;
        button.title = item.prompt;
        button.textContent = item.label;
        button.onclick = () => {
          const input = document.querySelector(root.closest('#hist37') ? '#q37' : '#rq textarea');
          if (!input || input.readOnly) return;
          if (input.value.trim()) {
            input.focus();
            return;
          }
          button.dispatchEvent(new CustomEvent('ask68', {
            bubbles: true,
            detail: item.prompt
          }));
        };
        area.append(button);
      }
      root.querySelector('.answer68').after(area);
    }
    const details = root.querySelector('.evidence68');
    if (details) {
      details.addEventListener('toggle', () => {
        if (details.open && !details.dataset.ready) {
          root.querySelector('.db65').innerHTML = titles92(data, zh) + sources(data.records, zh);
          if (papersFound.length) root.querySelector('.lit65').innerHTML = papers(web, zh);
          details.dataset.ready = '1';
        }
      });
      if (data.version === 'HiMOAgent 292' && data.records?.length && data.records.every(r => r.stats?.assay === 'Tissue proteomics' && Number.isFinite(r.stats.fc))) {
        const save = document.createElement('button');
        save.type = 'button';
        save.className = 'btn';
        save.dataset.proteins292 = '';
        save.textContent = tr('Protein ratios TSV', '蛋白丰度比 TSV');
        save.onclick = () => saveRows('HiMOHub_tissue_proteins', data.records.map(r => ({
          ...r.stats,
          skin_S2_rows: (r.stats.skin_S2_rows || []).join('|')
        })));
        details.querySelector('.extra68').prepend(save);
      }
      if (data.version === 'HiMOAgent 293' && data.regions293 && data.records?.length && data.records.every(r => r.stats?.dataset)) {
        const save = document.createElement('button');
        save.type = 'button';
        save.className = 'btn';
        save.dataset.region293 = '';
        save.textContent = tr('Methylation regions TSV', '甲基化区域 TSV');
        save.onclick = () => {
          const z = data.regions293;
          const rows = data.records.map(({
            stats: v
          }) => ({
            symbol: z.gene,
            disease: z.disease,
            specimen_filter: z.tissue,
            assembly: 'GRCh37',
            dataset: v.dataset,
            project: v.project,
            platform: v.platform,
            tissue: v.tissue,
            group1: v.group1,
            group2: v.group2,
            unit: v.unit,
            n1: v.n1,
            n2: v.n2,
            scale: v.scale,
            adjustment: v.adjustment,
            tested_in_contrast: v.regions,
            region: v.region || '',
            genes: v.genes?.join('|') || '',
            probes: v.probes?.join('|') || '',
            cpgs: v.cpgs,
            direction: v.direction,
            median_difference: v.effect,
            P: v.p,
            BH_q: v.q,
            annotated_region: v.region ? 'yes' : 'no',
            result_url: new URL(v.url, location.origin).href,
            study_url: v.source
          }));
          saveRows('HiMOHub_methylation_' + z.gene, rows);
        };
        details.querySelector('.extra68').prepend(save);
      }
      if (data.version === 'HiMOAgent 295' && data.fluids295?.status === 'tested' && data.records?.length && data.records.every(r => r.stats?.key && r.stats.feature && Number.isFinite(r.stats.effect))) {
        const save = document.createElement('button');
        save.type = 'button';
        save.className = 'btn';
        save.dataset.fluid295 = '';
        save.textContent = tr('Protein tests TSV', '蛋白比较 TSV');
        save.onclick = () => saveRows('HiMOHub_protein_' + data.fluids295.gene, data.records.map(r => ({
          ...r.stats,
          result_url: new URL(r.url, location.origin).href
        })));
        details.querySelector('.extra68').prepend(save);
      }
      function agreementTable348(disease, cell, metric, label, opposed = false) {
        const box = document.createElement('details');
        box.dataset[opposed ? 'opposite356' : 'shared348'] = cell;
        box.style.cssText = 'margin:10px 0;min-width:0;max-width:100%;padding:8px 10px;border:1px solid #b8ccde;border-radius:5px;font:14px/1.5 Arial,sans-serif;color:#152643';
        function el(parent, tag, txt, styles) {
          const n = document.createElement(tag);
          n.textContent = txt;
          if (styles) n.style.cssText = styles;
          if (tag === 'button') {
            n.type = 'button';
            n.className = 'btn';
          }
          parent.append(n);
          return n;
        }
        const summary = el(box, 'summary', (opposed ? tr('Review opposite effects', '复核方向相反的基因') : tr('Review concordant genes', '复核同向基因')) + ' · ' + label, 'font-weight:bold;color:#094f89;cursor:pointer');
        const content = el(box, 'div', '', 'padding-top:8px');
        const path = '/api/agreement348.tsv?' + new URLSearchParams({
          disease,
          cell
        });
        let loaded = false;
        box.ontoggle = async () => {
          if (!box.open || loaded) return;
          loaded = true;
          content.textContent = tr('Loading…', '读取中…');
          try {
            const {
              keys,
              idx,
              all,
              common,
              expand
            } = await publicRows355(disease, cell, opposed);
            if (!box.isConnected) return;
            content.replaceChildren();
            const source = all[0];
            const full = el(content, 'a', tr('All tested genes ↓', '全部受检基因 ↓'), 'display:block;margin:2px 0');
            full.href = path;
            full.download = '';
            const num = n => n.toLocaleString('en-US');
            el(content, 'div', tr('Tested in both ', '共同检验 ') + num(common) + ' · ' + (opposed ? tr('Opposite signs ', '方向相反 ') : tr('Same direction ', '同向 ')) + num(all.length));
            el(content, 'div', source[idx.group_1] + ' − ' + source[idx.group_2] + ' · ' + source[idx.effect_unit]);
            const rowStyle = 'display:flex;flex-wrap:wrap;gap:6px;align-items:center;margin:8px 0;clear:both';
            const tools = el(content, 'div', '', rowStyle);
            function menu(name, options) {
              const s = el(tools, 'select', '', 'max-width:100%;height:34px');
              s.setAttribute('aria-label', name);
              for (const [v, t] of Object.entries(options)) s.add(new Option(t, v));
              return s;
            }
            const crit = menu(tr('Evidence', '筛选依据'), {
              q: tr('Both BH q < 0.05', '两项 BH q < 0.05'),
              p: tr('Both raw P < 0.05 · exploratory', '两项原始 P < 0.05 · 探索'),
              p_only: tr('Raw P only · additional hits', '原始 P < 0.05 新增 · 探索'),
              [opposed ? 'opposite' : 'same']: tr('Direction only', '仅看方向')
            });
            crit.value = metric;
            const dir = menu(tr('Direction', '方向'), {
              both: tr('Both directions', '全部方向'),
              up: opposed ? source[idx.project_1] + ' ↑ · ' + source[idx.project_2] + ' ↓' : tr('Both higher', '均升高'),
              down: opposed ? source[idx.project_1] + ' ↓ · ' + source[idx.project_2] + ' ↑' : tr('Both lower', '均降低')
            });
            const input = el(tools, 'input', '', 'width:120px;max-width:100%;height:34px');
            input.type = 'search';
            input.placeholder = tr('Find gene', '筛选基因');
            input.setAttribute('aria-label', input.placeholder);
            const reset = el(tools, 'button', tr('Reset', '重置'));
            const status = el(content, 'div', '', 'font-weight:bold');
            status.setAttribute('role', 'status');
            const report = el(content, 'div', '', 'width:100%;overflow-x:auto');
            const nav = el(content, 'div', '', rowStyle);
            const prev = el(nav, 'button', tr('Previous', '上一页')),
              page = el(nav, 'span', ''),
              next = el(nav, 'button', tr('Next', '下一页'));
            const dl = el(nav, 'button', tr('Filtered TSV', '筛选结果 TSV'));
            const size = 10;
            let offset = 0,
              hits = [],
              ordered = [];
            function draw() {
              const data = hits.slice(offset, offset + size);
              const n = hits.length;
              status.textContent = tr('Matches ', '符合 ') + num(n) + tr(' of ', ' / ') + num(common);
              page.textContent = n ? num(offset + 1) + '–' + num(offset + data.length) + ' / ' + num(n) : '';
              prev.disabled = !offset;
              next.disabled = offset + size >= n;
              dl.disabled = !n;
              prev.hidden = next.hidden = n <= size;
              report.replaceChildren();
              if (!n) {
                el(report, 'p', tr('No genes meet these filters.', '当前筛选无符合基因。'));
                return;
              }
              const table = el(report, 'table', '', 'border-collapse:collapse;width:100%;font:13px/1.45 Arial,sans-serif;font-variant-numeric:tabular-nums');
              const compact = report.clientWidth < 560;
              if (opposed) el(table, 'caption', tr('log₂FC [95% CI]', 'log₂FC [95% 置信区间]'), 'text-align:left;font-size:13px;padding:4px 0');
              const style = 'text-align:right;border:1px solid #d1dfea;padding:4px 6px;white-space:nowrap';
              const header = el(table, 'thead', '', 'background:#eef5fa');
              const group = el(header, 'tr', ''),
                labels = el(header, 'tr', '');
              if (compact) {
                labels.remove();
                for (const k of [tr('Study', '研究'), 'log₂FC', 'P / BH q']) el(group, 'th', k, style + ';padding:4px 2px');
              } else {
                el(group, 'th', tr('Gene', '基因'), style + ';text-align:left').rowSpan = 2;
                for (const i of [1, 2]) {
                  el(group, 'th', source[idx['project_' + i]], style + ';text-align:center').colSpan = 3;
                  for (const k of ['log₂FC', 'P', 'BH q']) el(labels, 'th', k, style);
                }
              }
              const body = el(table, 'tbody', '');
              for (const r of data) {
                let line = el(body, 'tr', '');
                const geneHeader = el(line, 'th', r[idx.gene], style + ';text-align:left');
                if (compact) {
                  geneHeader.colSpan = 3;
                  geneHeader.style.background = '#eef5fa';
                }
                for (const i of [1, 2]) {
                  if (compact) {
                    line = el(body, 'tr', '');
                    el(line, 'td', r[idx['project_' + i]], style + ';text-align:left;padding:4px 2px');
                  }
                  for (const k of ['effect', 'p', 'q']) {
                    const value = r[idx[k + '_' + i]],
                      x = Number(value);
                    const txt = x < .05 && x > 0 && +x.toPrecision(3) >= .05 ? '<0.05' : String(+x.toPrecision(3));
                    if (compact && k === 'q') {
                      const entry = el(line.lastElementChild, 'div', 'q ' + txt, 'font-size:12px');
                      entry.title = 'BH q ' + value;
                      continue;
                    }
                    const td = el(line, 'td', k === 'effect' ? '' : (compact ? 'P ' : '') + txt, style + (compact ? ';padding:4px 2px;font-size:12px' : ''));
                    td.title = value;
                    if (k === 'effect') {
                      const link = el(td, 'a', txt, 'font-weight:bold;color:' + (x > 0 ? '#a83a26' : '#14578f'));
                      const route = r[idx['url_' + i]];
                      if (!/^\/study\?/.test(route)) throw Error();
                      link.href = route;
                      link.setAttribute('aria-label', [r[idx.gene], r[idx['project_' + i]], 'log₂FC', value].join(' '));
                      const ci = '95% CI [' + r[idx['lo_' + i]] + ', ' + r[idx['hi_' + i]] + ']';
                      link.title = ci;
                      link.setAttribute('aria-description', ci);
                      if (opposed) {
                        const bounds = ['lo', 'hi'].map(b => String(+(+r[idx[b + '_' + i]]).toPrecision(3)));
                        el(td, 'div', '[' + bounds.join(', ') + ']', 'font-size:12px;color:#172c47');
                      }
                    }
                  }
                }
              }
            }
            function filter() {
              offset = 0;
              const token = input.value.trim().toUpperCase();
              hits = ordered.filter(r => (dir.value === 'both' || dir.value === r[opposed ? idx.first_direction : idx.direction]) && r[idx.gene].toUpperCase().includes(token));
              draw();
            }
            function sort() {
              const c = crit.value,
                k = c === 'q' ? 'q' : 'p',
                field = opposed ? {
                  q: 'opposite_q',
                  p: 'opposite_p',
                  p_only: 'opposite_p_only',
                  opposite: 'opposite'
                }[c] : {
                  q: 'passes_q',
                  p: 'passes_p',
                  p_only: 'p_only',
                  same: 'concordant'
                }[c];
              ordered = all.filter(r => r[idx[field]] === '1');
              if (c !== 'same' && c !== 'opposite') {
                const worst = r => Math.max(+r[idx[k + '_1']], +r[idx[k + '_2']]);
                ordered.sort((a, b) => worst(a) - worst(b));
              }
              filter();
            }
            next.onclick = () => {
              offset += size;
              draw();
            };
            prev.onclick = () => {
              offset -= size;
              draw();
            };
            reset.onclick = () => {
              input.value = '';
              dir.value = 'both';
              crit.value = metric;
              sort();
            };
            dl.onclick = () => saveRows('HiMOHub_' + [disease, cell, crit.value, dir.value, opposed ? 'opposite' : 'concordance'].join('_'), hits.map(r => ({
              ...expand(r),
              filter: crit.value,
              filter_direction: dir.value,
              signs: opposed ? 'opposite' : 'same',
              tested_in_both: common,
              criterion_matches: ordered.length,
              exported_rows: hits.length,
              answered_at: data.date,
              agent_version: data.version,
              export_schema: 'HiMOHub-351',
              union_url: new URL(path, location.origin).href
            })));
            crit.onchange = sort;
            dir.onchange = input.oninput = filter;
            sort();
          } catch (e) {
            loaded = false;
            content.textContent = tr('Could not load both studies. Close and reopen to retry.', '读取失败，请收起后重新展开。');
          }
        };
        return box;
      }
      if (!older && data.visits420?.project === 'GSE112366' && data.visits420.url?.startsWith('/assay?idx=837&')) {
        const wrap = document.createElement('div');
        wrap.dataset.switch421 = '';
        wrap.style.cssText = 'display:flex;align-items:center;flex-wrap:wrap;gap:.4rem .75rem;margin:.55rem 0';
        const entry = document.createElement('input');
        entry.type = 'text';
        entry.maxLength = 63;
        entry.autocomplete = 'off';
        entry.placeholder = tr('Gene symbol', '基因符号');
        entry.setAttribute('aria-label', entry.placeholder);
        entry.style.cssText = 'width:min(100%,10rem);padding:.4rem;font-size:1rem';
        const button = document.createElement('button');
        button.type = 'button';
        button.className = 'inline391';
        button.textContent = tr('Change gene', '换基因');
        const open = document.createElement('a');
        open.href = data.visits420.url;
        open.target = '_blank';
        open.rel = 'noopener';
        open.textContent = tr('Visit series ↗', '查看访视记录 ↗');
        const prepare = () => {
          const q = document.querySelector(root.closest('#hist37') ? '#q37' : '#rq textarea');
          if (!q || q.readOnly) return;
          if (q.value.trim()) {
            q.focus();
            return;
          }
          const gene = entry.value.trim();
          if (!/^[a-z0-9][a-z0-9_.-]{0,62}$/i.test(gene)) {
            entry.focus();
            return;
          }
          q.value = promptText('Gene: ', '基因：') + gene;
          q.dispatchEvent(new Event('input', {
            bubbles: true
          }));
          q.focus();
        };
        button.onclick = prepare;
        entry.onkeydown = e => {
          if (e.key === 'Enter' && !e.isComposing) {
            e.preventDefault();
            e.stopPropagation();
            prepare();
          }
        };
        wrap.append(entry, button, open);
        root.querySelector('.answer68').after(wrap);
      }
      if (data.donor409 && data.records?.length) {
        const z = data.records[0].stats,
          nav = document.createElement('div');
        nav.dataset.donor409 = '';
        const add = (host, tag, text) => {
          const el = document.createElement(tag);
          el.textContent = text || '';
          host.append(el);
          return el;
        };
        const link = (host, href, txt) => {
          const a = add(host, 'a', txt);
          a.href = href;
          a.target = '_blank';
          a.rel = 'noreferrer noopener';
          a.style.cssText = 'display:inline-flex;align-items:center;min-height:34px;overflow-wrap:anywhere';
          return a;
        };
        if (z.limits414?.metrics) {
          const limits = z.limits414;
          const metrics = [['joint_pct', tr('Double detection', '同点双检出')], ['marginal_product_pct', tr('Marginal product', '边际乘积')], ['excess_pp', tr('Observed − product', '实测减乘积')]];
          const fmt = v => v === 0 ? '0' : (v > 0 ? '+' : '') + (Math.abs(v) < .001 ? v.toPrecision(3) : Number(v.toFixed(3)));
          const range = w => w.low_pp === w.high_pp ? fmt(w.low_pp) : fmt(w.low_pp) + tr(' to ', ' 至 ') + fmt(w.high_pp);
          const verify = (m, key) => {
            if (!m || limits.target !== z.donor || limits.project !== z.project || limits.name !== z.disease || !Array.isArray(m.donors) || m.donors.length !== limits.n || new Set(m.donors.map(x => x.donor)).size !== limits.n || !m.donors.some(x => x.donor === z.donor) || ![m.full_pp, m.one?.low_pp, m.one?.high_pp, m.all?.low_pp, m.all?.high_pp].every(Number.isFinite)) return false;
            return m.donors.every(s => Number.isFinite(s.full_pp) && [s.low, s.high].every(t => Number.isFinite(t?.delta_pp) && [t.case, t.ref].every(id => /^(S206391-\d{2}|GSM\d+)$/.test(id)) && t.url === '/spatial?' + new URLSearchParams({
              id: t.case,
              view: 'expression',
              gene: z.x,
              other394: z.y
            }) + '#pair402=' + t.ref + (key === 'joint_pct' ? '.both.0.0' : '.all.0.0')));
          };
          if (metrics.every(([key]) => verify(limits.metrics[key], key))) {
            const panel = add(nav, 'div');
            panel.dataset.actions417 = '';
            panel.style.cssText = 'margin:.5rem 0 .85rem;border-block:1px solid #bdcede;padding:.55rem 0;max-width:100%';
            const top = add(panel, 'div');
            top.style.cssText = 'display:flex;align-items:center;gap:.4rem .75rem;flex-wrap:wrap';
            add(top, 'strong', tr('Paired donors', '配对供者') + ' · ' + limits.n);
            const pick = add(top, 'select');
            pick.style.cssText = 'margin:0;max-width:100%;min-height:36px;width:auto';
            pick.setAttribute('aria-label', tr('Spatial measure', '空间指标'));
            for (const [key, txt] of metrics) add(pick, 'option', txt).value = key;
            pick.value = 'excess_pp';
            const download = add(top, 'button', tr('Bounds TSV ↓', '选片范围 TSV ↓'));
            download.type = 'button';
            download.className = 'inline391';
            const area = add(panel, 'div');
            area.setAttribute('aria-live', 'polite');
            const heads = [tr('Donor', '供者'), tr('Full', '完整'), tr('Lowest', '最低'), tr('Highest', '最高')];
            function draw() {
              const m = limits.metrics[pick.value];
              area.replaceChildren();
              area.dataset.measure417 = pick.value;
              const summary = add(area, 'div');
              summary.style.cssText = 'display:flex;flex-wrap:wrap;gap:.2rem 1.1rem;margin:.45rem 0';
              const items = [[tr('Group median', '组中位数'), fmt(m.full_pp)], [tr('Vary only ', '只换 ') + z.donor, range(m.one)], [tr('Vary all donors', '全组各自选片'), range(m.all)]];
              for (const [i, [k, v]] of items.entries()) {
                const holder = add(summary, 'span');
                holder.dataset.bound417 = ['full', 'one', 'all'][i];
                add(holder, 'span', k + ' ');
                add(holder, 'b', v + ' pp');
              }
              const tbl = add(area, 'div');
              tbl.style.cssText = 'display:grid;grid-template-columns:repeat(4,minmax(0,1fr));align-items:stretch;max-width:32rem';
              const style = (el, i, active = false) => {
                el.style.cssText = 'display:flex;align-items:center;justify-content:' + (i ? 'flex-end' : 'start') + ';min-height:34px;border-bottom:1px solid #d2e1ef;font-variant-numeric:tabular-nums;overflow-wrap:anywhere;min-width:0' + (active ? ';background:#eaf4ff;font-weight:700' : '');
              };
              heads.forEach((v, i) => style(add(tbl, 'strong', v), i));
              for (const donor of m.donors) {
                const active = donor.donor === z.donor;
                style(add(tbl, 'span', donor.donor), 0, active);
                style(add(tbl, 'span', fmt(donor.full_pp)), 1, active);
                for (const k of ['low', 'high']) {
                  const r = donor[k],
                    a = link(tbl, r.url, fmt(r.delta_pp) + ' ↗');
                  a.title = donor.donor + ' · ' + r.case + ' − ' + r.ref + ' · ' + fmt(r.delta_pp) + ' pp';
                  a.dataset.witness417 = donor.donor + '-' + k;
                  a.setAttribute('aria-label', a.title);
                  style(a, 2, active);
                }
              }
            }
            pick.onchange = draw;
            draw();
            download.onclick = () => {
              const k = pick.value,
                m = limits.metrics[k];
              const head = ['project', 'disease', 'x', 'y', 'metric', 'target', 'n', 'group_full_pp', 'one_low_pp', 'one_high_pp', 'all_low_pp', 'all_high_pp', 'donor', 'full_pp', 'low_pp', 'low_case', 'low_ref', 'low_url', 'high_pp', 'high_case', 'high_ref', 'high_url'];
              const rows = m.donors.map(d => [z.project, z.disease, z.x, z.y, k, z.donor, limits.n, m.full_pp, m.one.low_pp, m.one.high_pp, m.all.low_pp, m.all.high_pp, d.donor, d.full_pp, ...[d.low, d.high].flatMap(r => [r.delta_pp, r.case, r.ref, new URL(r.url, location.origin).href])]);
              const text = [head, ...rows].map(row => row.join('\t')).join('\n') + '\n';
              const href = URL.createObjectURL(new Blob([text], {
                type: 'text/tab-separated-values;charset=utf-8'
              }));
              const el = document.createElement('a');
              el.href = href;
              el.download = 'spatial_' + z.project.replaceAll('/', '_') + '_' + z.donor + '_' + k + '.tsv';
              el.click();
              setTimeout(() => URL.revokeObjectURL(href), 30000);
            };
            add(nav, 'strong', z.donor + ' · ' + tr('Double detection by record', '原记录双检出率'));
          }
        }
        const grid = add(nav, 'div');
        grid.style.cssText = 'display:grid;grid-template-columns:repeat(auto-fit,minmax(min(100%,275px),1fr));gap:.2rem 1rem';
        for (const side of [...new Set(z.sections.map(v => v.condition))].sort()) {
          const col = add(grid, 'div');
          const group = z.sections.filter(s => s.condition === side);
          add(col, 'strong', side.endsWith(' · nonlesional') ? tr('Nonlesional', '非皮损') : side.endsWith(' · lesional') ? tr('Lesional', '皮损') : side);
          for (const s of group) {
            const row = add(col, 'div');
            row.style.cssText = 'display:flex;align-items:center;justify-content:space-between;gap:.2rem .55rem;flex-wrap:wrap;border-bottom:1px solid #d6e0ec';
            link(row, s.url, s.id + (s.both === null ? ' ↓' : ' ↗')).title = s.source;
            const num = s.both === null ? tr('Not measured', '未测量') : s.both + '/' + s.jointly_measured + ' (' + +s.joint_pct.toPrecision(4) + '%)';
            add(row, 'span', num);
          }
        }
        const foot = add(nav, 'div');
        foot.style.cssText = 'display:flex;align-items:center;gap:.2rem .85rem;flex-wrap:wrap;margin:.25rem 0';
        if (z.choices.length) {
          if (z.selected) link(foot, z.selected.url, tr('Selected pair', '选中组合') + ' ↗').dataset.pair409 = z.selected.case + ';' + z.selected.ref;
          const multi = z.choices.length > 1;
          const unique = z.low.delta_pp === z.high.delta_pp;
          for (const [p, txt] of unique ? [[z.low, tr(multi ? 'Example pair' : 'Paired records', multi ? '示例组合' : '配对记录')]] : [[z.low, tr('Minimum', '最低差值')], [z.high, tr('Maximum', '最高差值')]]) {
            const a = link(foot, p.url, txt + ' ↗');
            a.title = p.case + ' / ' + p.ref + ' · ' + Number(p.delta_pp.toPrecision(5)) + ' pp';
            a.dataset.pair409 = p.case + ';' + p.ref;
          }
        }
        const dl = add(foot, 'button', tr('Donor TSV ↓', '供者 TSV ↓'));
        dl.type = 'button';
        dl.className = 'inline391';
        if (!older && z.paired_study && z.choices?.length && !z.limits414) {
          const prompts = document.createElement('div');
          prompts.style.marginBlock = '0.4rem';
          root.querySelector('.answer68').after(prompts);
          const next418 = add(prompts, 'button', z.limits413 ? tr('Check background', '扣除检出背景') : tr('Check study direction', '核对全组方向'));
          next418.dataset.next418 = z.limits413 ? 'background' : 'study';
          next418.type = 'button';
          next418.className = 'inline391';
          next418.title = z.limits413 ? promptText('What if we subtract the background per section?', '扣除各切片的背景呢？') : promptText('Could this change the direction of the entire study?', '会改变整项研究的方向吗？');
          next418.onclick = () => {
            const form = document.querySelector(root.closest('#hist37') ? '#q37' : '#rq textarea');
            if (!form || form.readOnly) return;
            if (!form.value.trim()) {
              form.value = next418.title;
              form.dispatchEvent(new Event('input', {
                bubbles: true
              }));
            }
            form.focus();
          };
        }
        dl.onclick = () => {
          const fields = ['id', 'source', 'condition', 'status', 'arm', 'sample', 'both', 'x_only', 'y_only', 'neither', 'jointly_measured', 'n_spots', 'joint_pct', 'marginal_product_pct', 'excess_pp'];
          const head = ['project', 'donor', 'x', 'y', 'unmeasured', ...fields, 'case_median_pct', 'ref_median_pct', 'donor_delta_pp', 'minimum_pp', 'maximum_pp', 'record_url', 'spots_url'];
          const records = z.sections.map(s => [z.project, z.donor, z.x, z.y, z.unmeasured.join(','), ...fields.map(f => s[f]), z.case_median, z.ref_median, z.observed, z.low?.delta_pp, z.high?.delta_pp, new URL(s.url, location.origin).href, new URL(s.spots_url, location.origin).href]);
          const body = [head, ...records].map(row => row.join('\t')).join('\n') + '\n';
          const href = URL.createObjectURL(new Blob([body], {
            type: 'text/tab-separated-values;charset=utf-8'
          }));
          const el = document.createElement('a');
          el.href = href;
          el.download = 'spatial_' + z.project.replaceAll('/', '_') + '_' + z.donor + '.tsv';
          el.click();
          setTimeout(() => URL.revokeObjectURL(href), 30000);
        };
        details.before(nav);
      }
      if (data.spot403 && data.records?.length) {
        const nav = document.createElement('div'),
          done = new Set();
        nav.dataset.spot403 = '';
        const labels = {
          donors: tr('Donors', '供者'),
          blocks: tr('Blocks', '组织块'),
          sections: tr('Records', '记录'),
          spots: tr('Spots', '位点')
        };
        for (const r of data.records) {
          const s = r.stats;
          if (done.has(s.project)) continue;
          done.add(s.project);
          const row = document.createElement('div');
          row.style.cssText = 'display:flex;flex-wrap:wrap;gap:0 .85rem;line-height:1.5;margin:.35rem 0';
          const link = (href, title, download = false) => {
            const a = document.createElement('a');
            a.href = href;
            if (download) a.download = '';else {
              a.target = '_blank';
              a.rel = 'noopener noreferrer';
            }
            a.style.cssText = 'display:inline-flex;align-items:center;min-height:34px';
            a.textContent = title;
            row.append(a);
          };
          const name = s.project.startsWith('HCA/') ? 'HCA' : s.project.slice(4);
          if (!s.unmeasured.length) {
            const local = data.records.filter(item => item.stats.project === s.project);
            for (const item of local) {
              const x = item.stats;
              const text = x.point ? x.anchor + ' #' + x.point.spot_row : x.section ? x.anchor : name + ' · ' + x.anchor;
              link(item.url, text + ' ↗');
              row.lastChild.title = item.title;
            }
          } else {
            const text = document.createElement('span');
            text.textContent = name;
            text.style.alignSelf = 'center';
            row.append(text);
          }
          for (const file of s.section ? ['spots', 'sections'] : s.weighting === 'blocks' ? ['blocks', 'donors'] : ['donors', 'sections']) {
            link(s.tables[file], labels[file] + ' TSV ↓', true);
          }
          nav.append(row);
        }
        details.before(nav);
      }
      if (data.split398 && data.records?.length) {
        const v = data.split398;
        const nav = document.createElement('div');
        nav.dataset.split398 = '';
        nav.style.cssText = 'display:flex;gap:.45rem .85rem;flex-wrap:wrap;line-height:1.55;margin:.5rem 0';
        const file = v.lineage === 'all' ? v.pairs : v.details;
        for (const [href, title, download] of [[data.records[0].url, tr('Review contributions', '核对分解') + ' ↗'], [file, tr('Donors', '供者') + ' TSV ↓', 1], [v.summary, tr('Lineages', '谱系') + ' TSV ↓', 1]]) {
          const a = document.createElement('a');
          a.href = href;
          if (download) a.download = '';else {
            a.target = '_blank';
            a.rel = 'noopener noreferrer';
          }
          a.textContent = title;
          nav.append(a);
        }
        details.before(nav);
      }
      if (data.joint391 && data.records?.length) {
        const v = data.joint391;
        const nav = document.createElement('div');
        nav.dataset.joint391 = '';
        nav.style.cssText = 'display:flex;gap:.5rem 1rem;flex-wrap:wrap;line-height:1.55;margin:.5rem 0';
        for (const [href, title, download] of [[data.records[0].url, tr('Review donors', '逐人核对') + ' ↗'], [v.pairs, tr('Pairs', '供者配对') + ' TSV ↓', 1], [v.all_studies, tr('Cell types', '细胞类型') + ' TSV ↓', 1]]) {
          const a = document.createElement('a');
          a.href = href;
          if (download) a.download = '';
          a.textContent = title;
          nav.append(a);
        }
        details.before(nav);
      }
      if (data.harmonize383 && data.records?.length) {
        const panel = document.createElement('section'),
          r = data.records[0],
          s = data.harmonize383;
        panel.dataset.harmonize383 = '';
        panel.style.cssText = 'line-height:1.55;font-size:14px;color:#132c46;border-top:2px solid #185682;margin:.6rem 0;padding:.4rem 0;overflow-wrap:anywhere';
        const desc = document.createElement('div');
        desc.textContent = r.finding;
        panel.append(desc);
        if (s.preview) {
          const gene = document.createElement('strong');
          gene.style.display = 'block';
          gene.textContent = s.preview + (s.matches > 6 ? ' …' : '');
          panel.append(gene);
        }
        const a = document.createElement('a');
        a.href = r.url;
        a.textContent = tr('Review table', '核对结果表') + ' (' + s.matches.toLocaleString('en-US') + ') ↗';
        panel.append(a);
        if (s.matches) {
          const t = document.createElement('a');
          t.download = '';
          t.style.marginLeft = '.9rem';
          t.href = r.stats.download;
          t.textContent = tr('All matches TSV ↓', '全部匹配 TSV ↓');
          panel.append(t);
        }
        details.before(panel);
      }
      if (data.cross379 && data.records?.length) {
        const panel = document.createElement('section');
        panel.dataset.cross379 = '';
        panel.style.cssText = 'line-height:1.5;font-size:14px;color:#132c46;border-top:2px solid #185682;margin:.6rem 0;padding:.4rem 0';
        for (const r of data.records) {
          const a = document.createElement('a');
          a.href = r.url;
          a.style.cssText = 'display:block;font-weight:bold;padding:.25rem 0';
          a.textContent = r.title + ' · ' + r.stats.donors + tr(' pairs', ' 对') + ' ↗';
          panel.append(a);
          if (r.stats.gene) {
            const line = document.createElement('div');
            line.textContent = r.finding;
            panel.append(line);
          }
        }
        const btn = document.createElement('button');
        btn.type = 'button';
        btn.className = 'b30';
        btn.textContent = tr('Evidence TSV ↓', '证据 TSV ↓');
        btn.onclick = () => {
          const keys = [...new Set(data.records.flatMap(r => Object.keys(r.stats)))];
          saveRows('HiMOHub_' + (data.cross379.gene || 'ileum') + '_' + data.cross379.task, data.records.map(r => ({
            ...Object.fromEntries(keys.map(k => [k, r.stats[k] ?? ''])),
            ...recipe351(data),
            review_url: new URL(r.url, location.origin).href
          })));
        };
        panel.append(btn);
        if (data.cross379.task === 'library') {
          const a = document.createElement('a');
          a.href = '/api/paired376/audit.tsv';
          a.download = '';
          a.textContent = tr('22 libraries TSV ↓', '22 个文库 TSV ↓');
          a.style.marginLeft = '0.5rem';
          panel.append(a);
        }
        details.before(panel);
      }
      if (data.pieces368 && data.records?.length) {
        const panel = document.createElement('section');
        panel.dataset.components368 = '';
        panel.style.cssText = 'line-height:1.5;font-size:14px;color:#132c46;border-top:2px solid #185682;margin:.6rem 0;padding:.4rem 0';
        for (const r of data.records) {
          const link = document.createElement('a');
          link.href = r.url;
          link.style.cssText = 'display:block;font-weight:bold;padding:.24rem 0';
          link.textContent = r.title + ' ↗';
          panel.append(link);
          if (data.pieces368.task === 'omit') {
            const v = document.createElement('div');
            v.textContent = r.finding;
            panel.append(v);
          } else if (r.stats.lineage || r.stats.method) {
            const v = document.createElement('div');
            v.textContent = r.stats.lineage ? 'P ' + r.stats.p.toPrecision(3) + ' · Holm ' + r.stats.holm.toPrecision(3) : r.finding;
            panel.append(v);
          }
        }
        const btn = document.createElement('button');
        btn.type = 'button';
        btn.className = 'b30';
        btn.textContent = tr('Evidence TSV ↓', '证据 TSV ↓');
        btn.onclick = () => {
          const keys = [...new Set(data.records.flatMap(r => Object.keys(r.stats)))];
          saveRows('GSE266616_' + (data.pieces368.gene || 'proportions') + '_evidence', data.records.map(r => ({
            ...Object.fromEntries(keys.map(k => [k, r.stats[k] ?? ''])),
            ...recipe351(data),
            review_url: new URL(r.url, location.origin).href
          })));
        };
        panel.append(btn);
        details.before(panel);
      }
      if (data.paired363 && data.records?.length) {
        const host = document.createElement('section');
        host.style.cssText = 'margin:10px 0;border-top:2px solid #195681;padding:8px 0;font:14px/1.6 Arial,sans-serif;color:#142c42';
        host.dataset.regional363 = '';
        for (const r of data.records) {
          const link = document.createElement('a');
          link.textContent = r.title + ' ↗';
          link.href = r.url;
          link.style.fontWeight = 'bold';
          host.append(link);
          const line = document.createElement('div');
          line.style.marginBottom = '.5rem';
          line.textContent = data.paired363.gene ? r.finding : '11 ' + tr('inflamed', '炎症区') + ' · 8 ' + tr('non-inflamed', '非炎症区') + ' · 0 ' + tr('pairs', '配对');
          host.append(line);
        }
        const btn = document.createElement('button');
        btn.type = 'button';
        btn.className = 'btn';
        btn.textContent = tr('Download comparison TSV', '下载比较表 TSV');
        btn.onclick = () => {
          const fields = [...new Set(data.records.flatMap(r => Object.keys(r.stats)))];
          saveRows('GSE266616_' + (data.paired363.gene || 'coverage') + '_ileum', data.records.map(r => ({
            ...Object.fromEntries(fields.map(k => [k, r.stats[k] ?? ''])),
            ...recipe351(data),
            review_url: new URL(r.url, location.origin).href
          })));
        };
        host.append(btn);
        details.before(host);
      }
      if (data.donors358 && data.records?.length) {
        const scope = data.donors358,
          rows = data.records.map(r => r.stats);
        const node = (parent, tag, text, style) => {
          const n = document.createElement(tag);
          n.textContent = text;
          if (style) n.style.cssText = style;
          if (parent) parent.append(n);
          return n;
        };
        const host = node(null, 'section', '', 'margin:8px 0 14px;font:14px/1.5 Arial,sans-serif;font-variant-numeric:tabular-nums;color:#0d1d34;min-width:0');
        host.dataset.donors358 = '';
        const fmt = v => v > 0 && v < .05 && Number(v.toPrecision(3)) >= .05 ? '<0.05' : String(+v.toPrecision(3));
        const value = (r, k) => r[zh ? k + '_zh' : k];
        const bar = 'display:flex;gap:6px 14px;align-items:center;justify-content:space-between;flex-wrap:wrap';
        const top = node(host, 'div', '', bar + ';border-bottom:2px solid #1d568d;padding:6px 0');
        node(top, 'strong', scope.gene + ' · ' + tr('Donor models', '供者模型'));
        const save = node(top, 'button', tr('All models TSV', '本次模型 TSV'));
        save.type = 'button';
        save.className = 'btn';
        save.dataset.donorExport358 = '';
        save.onclick = () => saveRows('HiMOHub_' + [scope.disease, scope.site.replaceAll(' ', '_'), scope.gene, scope.control, 'donors'].join('_'), data.records.map(r => ({
          ...Object.fromEntries(Object.entries(r.stats).map(([k, v]) => [k, v ?? ''])),
          ...recipe351(data),
          review_url: new URL(r.url, location.origin).href
        })));
        const tested = rows.filter(s => s.effect_status === 'tested');
        const limit = Math.max(.1, Math.ceil(Math.max(...tested.flatMap(s => [Math.abs(s.lo), Math.abs(s.hi)])) * 10) / 10);
        const pct = x => 50 + 50 * x / limit;
        for (const r of rows) {
          const unit = node(host, 'div', '', 'padding:10px 0;border-bottom:1px solid #b9cadf');
          unit.dataset.fit358 = r.project;
          const title = node(unit, 'div', '', bar);
          const link = node(title, 'a', r.project, 'font-weight:bold');
          link.href = r.url;
          node(title, 'strong', r.n1 + ' vs ' + r.n2 + tr(' donors', ' 位供者'));
          node(unit, 'div', value(r, 'case_definition') + ' − ' + value(r, 'control_definition'));
          node(unit, 'div', value(r, 'preparation'));
          if (r.effect_status === 'tested') {
            const line = node(unit, 'div', '', bar + ';margin:4px 0');
            const stat = 'log₂FC ' + fmt(r.effect) + ' [95% CI ' + fmt(r.lo) + ', ' + fmt(r.hi) + ']';
            node(line, 'b', stat).title = [r.effect, r.lo, r.hi].join(' ');
            node(line, 'span', 'P ' + fmt(r.p) + ' · BH q ' + fmt(r.q)).title = [r.p, r.q].join(' ');
            if (tested.length > 1) {
              const color = r.effect > 0 ? '#b33625' : r.effect < 0 ? '#125889' : '#293958';
              const track = node(unit, 'div', '', 'position:relative;border:1px solid #b5cadc;height:20px;margin:6px 5px 0;background:#f9fbff');
              track.setAttribute('aria-label', r.project + ' · ' + stat);
              track.setAttribute('role', 'img');
              node(track, 'div', '', 'position:absolute;left:50%;height:100%;border-left:1px dashed #193e67');
              node(track, 'div', '', 'position:absolute;top:5px;height:8px;box-sizing:border-box;border-inline:2px solid ' + color + ';background:linear-gradient(' + color + ',' + color + ') center / 100% 2px no-repeat;left:' + pct(r.lo) + '%;width:' + (pct(r.hi) - pct(r.lo)) + '%');
              node(track, 'div', '', 'position:absolute;top:4px;width:10px;height:10px;left:' + pct(r.effect) + '%;transform:translateX(-50%);border-radius:50%;background:' + color);
              const axis = node(unit, 'div', '', 'display:grid;grid-template-columns:1fr 1fr 1fr;font-size:12px');
              node(axis, 'span', '−' + limit);
              node(axis, 'span', '0', 'text-align:center');
              node(axis, 'span', '+' + limit, 'text-align:right');
            }
          } else node(unit, 'b', tr('Not listed in the original model', '原模型未列该基因'));
          const more = node(unit, 'details', '', 'margin-top:4px');
          node(more, 'summary', tr('Sampling and adjustment', '取材与校正'), 'cursor:pointer;color:#085b91');
          node(more, 'div', value(r, 'exposure') + ' · ' + value(r, 'caveat'));
          node(more, 'div', r.adjustment + ' · ' + r.genes.toLocaleString('en-US') + tr(' tests in the BH family', ' 项模型内 BH 检验'));
          const original = node(more, 'a', tr('GEO study', '原研究 GEO'));
          original.href = r.source_url;
        }
        details.before(host);
      }
      if (data.opposite356?.criterion) {
        const t = data.opposite356;
        details.before(agreementTable348(t.disease, t.cell, t.criterion, t.population, true));
        details.before(agreementTable348(t.disease, t.cell, t.criterion === 'opposite' ? 'same' : t.criterion, t.population));
      }
      if (data.shared348?.criterion) {
        const t = data.shared348;
        details.before(agreementTable348(t.disease, t.cell, t.criterion, t.population));
        details.before(agreementTable348(t.disease, t.cell, t.criterion === 'same' ? 'opposite' : t.criterion, t.population, true));
      }
      if (data.skin342?.gene && data.records?.length && data.records.every(r => r.stats?.kind === 'donor' && r.stats.gene === data.skin342.gene && /^\/study\?/.test(r.url))) {
        const rows = data.records,
          scope = data.skin342;
        const save = document.createElement('button');
        save.type = 'button';
        save.className = 'btn';
        save.dataset.skinExport342 = '';
        save.textContent = tr('Donor models TSV', '供者模型 TSV');
        save.onclick = () => save351(data, 'skin', 'HiMOHub_' + scope.disease + '_' + scope.gene + '_donor_models', rows.map(r => ({
          ...Object.fromEntries(Object.entries(r.stats).map(([k, v]) => [k, v ?? ''])),
          result_url: new URL(r.url, location.origin).href
        })));
        details.querySelector('.extra68').prepend(save);
        const facts = root.querySelector('.facts68');
        if (facts) {
          const list = document.createElement('div');
          list.dataset.skin342 = '';
          list.style.cssText = 'display:block;grid-column:1/-1;width:100%;font:14px/1.45 Arial,sans-serif;font-variant-numeric:tabular-nums';
          const el = (node, tag, txt, css) => {
            const e = document.createElement(tag);
            e.textContent = txt;
            if (css) e.style.cssText = css;
            node.append(e);
            return e;
          };
          const num = v => v > 0 && v < .05 && Number(v.toPrecision(3)) >= .05 ? String(v) : String(+v.toPrecision(3));
          for (const cell of new Set(rows.map(r => r.stats.cell))) {
            const part = rows.filter(r => r.stats.cell === cell);
            el(list, 'strong', part[0].title.split(' · ').slice(1).join(' · '), 'display:block;padding:8px 0 4px');
            if (part.length === 2 && new Set(part.map(r => r.stats.source)).size === 2) {
              details.before(agreementTable348(scope.disease, cell, 'q', part[0].title.split(' · ').slice(1).join(' · ')));
              const url = '/api/agreement348.tsv?' + new URLSearchParams({
                disease: scope.disease,
                cell
              });
              const all = el(list.lastElementChild, 'a', tr('All genes in either model ↓', '两项研究全部受检基因 ↓'), 'font-weight:400;display:inline-block;margin-left:12px');
              all.href = url;
              all.download = '';
              all.dataset.union347 = cell;
            }
            const grid = el(list, 'section', '', 'display:grid;grid-template-columns:repeat(auto-fit,minmax(min(265px,100%),1fr));gap:8px');
            for (const r of part) {
              const s = r.stats;
              const card = el(grid, 'div', '', 'padding:10px;border:1px solid #b8ccde;border-radius:5px');
              const link = el(card, 'a', s.project, 'font-weight:bold;display:inline');
              link.href = r.url;
              const n = s.paired ? s.donors + tr(' pairs', ' 对') : s.n1 + ' vs ' + s.n2;
              el(card, 'span', ' · ' + tr('Model donors ', '模型供者 ') + n);
              if (s.status === 'tested') {
                el(card, 'div', 'log₂FC ' + (s.effect > 0 ? '+' : '') + num(s.effect) + '  (95% CI ' + num(s.lo) + ', ' + num(s.hi) + ')');
                el(card, 'div', 'P ' + num(s.p) + ' · BH q ' + num(s.q), s.q < .05 ? 'font-weight:bold;color:#075e61' : '');
              } else el(card, 'div', scope.gene + tr(' · Not tested', ' · 未检验'));
            }
          }
          facts.replaceChildren(list);
        }
      }
      if ((data.space336 || data.space340) && data.records?.length && data.records.every(r => r.stats?.project && r.stats.disease && r.stats.n_pairs > 0 && /^\/spatial\?/.test(r.url))) {
        const reports = data.records;
        const extra369 = links369(data);
        const combinedURL369 = project => {
          const row = extra369.find(x => x.project === project);
          return row ? new URL(row.url, location.origin).href : '';
        };
        const cols = [...new Set(['project', 'disease', 'gene', 'n_pairs', 'n_donors', 'n_detection', 'median_delta_pp', 'n_moran', 'median_delta_I', ...reports.flatMap(r => Object.keys(r.stats))])];
        const save = document.createElement('button');
        save.type = 'button';
        save.className = 'btn';
        save.dataset.paired336 = '';
        save.textContent = tr('Spatial comparison TSV', '空间比较 TSV');
        save.onclick = () => save351(data, 'space', 'HiMOHub_spatial_' + reports[0].stats.project, reports.map(r => ({
          ...Object.fromEntries(cols.map(k => [k, r.stats[k] ?? ''])),
          paired_difference: 'lesional minus nonlesional',
          detection_unit: 'percentage points',
          paired_statistic: 'median of within-donor differences after taking donor-condition medians',
          section_statistic: 'median across spatial records within condition',
          comparison_url: new URL(r.url, location.origin).href,
          ...(extra369.length ? {
            panel_url: combinedURL369(r.stats.project)
          } : {})
        })));
        details.querySelector('.extra68').prepend(save);
      }
      if (data.version === 'HiMOAgent 297' && data.rna297 && data.records?.length && data.records.every(r => r.stats?.key && r.stats.project && r.stats.gene && r.url?.startsWith('/'))) {
        const save = document.createElement('button');
        save.type = 'button';
        save.className = 'btn';
        save.dataset.rna297 = '';
        save.textContent = tr('RNA comparisons TSV', 'RNA 比较 TSV');
        save.onclick = () => {
          const keys = [...new Set(data.records.flatMap(r => Object.keys(r.stats)))].sort();
          const rows = data.records.map(r => ({
            ...Object.fromEntries(keys.map(k => [k, r.stats[k] ?? ''])),
            comparison_url: new URL(r.url, location.origin).href
          }));
          saveRows('HiMOHub_RNA_' + data.rna297.disease + '_' + data.rna297.control, rows);
        };
        details.querySelector('.extra68').prepend(save);
      }
      if (['HiMOAgent 300', 'HiMOAgent 307', 'HiMOAgent 310', 'HiMOAgent 316', 'HiMOAgent 321'].includes(data.version) && data.transcript300 && data.records?.length && data.records.every(r => r.stats?.key && r.stats.project && r.stats.gene && (r.stats.effect_status === 'tested' || data.version === 'HiMOAgent 321' && r.stats.effect_status === 'untestable') && /^\/(?:assay|study)\?/.test(r.url))) {
        const rows = data.records,
          scope = data.transcript300;
        const pairs334 = (scope.checks334 || []).flatMap(c => c.edges.map(e => {
          const left = rows[e.left]?.stats,
            right = rows[e.right]?.stats;
          if (!left || !right || left.gene !== c.gene || right.gene !== c.gene) return null;
          const item = (r, k) => ({
            [k + '_comparison']: r.key,
            [k + '_tissue']: r.tissue,
            [k + '_field']: r.field,
            [k + '_case']: r.case,
            [k + '_reference']: r.ref,
            [k + '_n1']: r.test_n1,
            [k + '_n2']: r.test_n2,
            [k + '_url']: new URL(r.url, location.origin).href
          });
          return {
            gene: c.gene,
            study: left.study,
            unit: e.unit,
            shared_case: e.case,
            shared_reference: e.ref,
            shared_total: e.shared,
            distinct_total: e.union,
            comparisons: c.comparisons,
            registered_sources: c.sources,
            ...item(left, 'left'),
            ...item(right, 'right'),
            source: left.source,
            left_record: rows[e.left].id,
            right_record: rows[e.right].id
          };
        }).filter(Boolean));
        if (pairs334.length) {
          const export334 = document.createElement('button');
          export334.type = 'button';
          export334.className = 'btn';
          export334.dataset.reuse334 = '';
          export334.textContent = tr('Sample overlap TSV', '样本重叠 TSV');
          export334.onclick = () => save351(data, 'overlap', 'HiMOHub_RNA_' + scope.disease + '_overlap', pairs334);
          details.querySelector('.extra68').prepend(export334);
        }
        const fields = [...new Set(rows.flatMap(r => Object.keys(r.stats)))].sort();
        const columns = ['gene', 'project', 'kind', 'case', 'ref', 'test_unit', 'test_n1', 'test_n2', 'effect', 'scale', 'lo', 'hi', 'p', 'q', 'bh_tests'];
        const keys = [...new Set([...columns, ...fields])];
        const save = document.createElement('button');
        save.type = 'button';
        save.className = 'btn';
        save.dataset.rna300 = '';
        save.textContent = tr('RNA results TSV', 'RNA 结果 TSV');
        save.onclick = () => save351(data, 'rna', 'HiMOHub_RNA_' + scope.disease + '_' + scope.control, rows.map(r => ({
          ...Object.fromEntries(keys.map(k => [k, r.stats[k] ?? ''])),
          comparison_url: new URL(r.url, location.origin).href
        })));
        details.querySelector('.extra68').prepend(save);
        const facts = root.querySelector('.facts68');
        if (facts) {
          const num = x => !Number.isFinite(x) ? '—' : x < .05 && Number(x.toPrecision(3)) >= .05 ? String(x) : String(+x.toPrecision(3));
          const list = document.createElement('div');
          list.dataset.tests300 = '';
          list.style.cssText = 'margin:.3rem 0 .45rem;font:14px/1.42 Arial,sans-serif;overflow-wrap:anywhere;font-variant-numeric:tabular-nums';
          const tags = new Set(rows.map(r => r.stats.gene));
          function add(node, text, bold = false) {
            const e = document.createElement(bold ? 'strong' : 'span');
            e.textContent = text;
            node.append(e);
            return e;
          }
          if (data.version === 'HiMOAgent 321' && data.donors321 && rows.length <= 3 && rows.every(r => r.stats.key === 'm1073_700da58c89f0' && r.stats.project === 'GSE20881' && r.url.startsWith('/assay?') && ['all', 'colon', 'ileum'].includes(r.stats.site))) {
            list.dataset.donors321 = '';
            const names = {
              all: tr('All sites', '全范围'),
              colon: tr('Colon', '结肠'),
              ileum: tr('Terminal ileum', '回肠末端')
            };
            const table = document.createElement('table');
            table.style.cssText = 'width:100%;min-width:0;table-layout:fixed;border-collapse:collapse;white-space:normal;font:inherit;margin:.4rem 0;color:#142f4e';
            const head = table.createTHead(),
              body = table.createTBody();
            function cell(row, value) {
              const heading = row.parentElement === head,
                left = !row.children.length;
              const c = document.createElement(heading || left ? 'th' : 'td');
              c.style.cssText = 'font:inherit;font-size:13px;line-height:1.35;color:#142f4e;padding:4px 3px;border:1px solid #c5d6e5;overflow-wrap:anywhere;white-space:normal';
              c.style.textAlign = left ? 'left' : 'center';
              if (heading || left) {
                c.scope = left ? 'row' : 'col';
                c.style.background = '#eff6fb';
              }
              if (typeof value === 'string') c.textContent = value;else c.append(value);
              row.append(c);
              return c;
            }
            const labels = head.insertRow();
            cell(labels, tr('Site', '取材')).style.width = '25%';
            for (const r of rows) {
              const link = document.createElement('a');
              link.href = r.url;
              link.textContent = names[r.stats.site];
              link.title = r.stats.field + ' · ' + r.stats.gene;
              link.style.cssText = 'display:inline;color:#085b96;font-weight:bold;text-decoration:underline';
              cell(labels, link);
            }
            function row(label, make, requireTest = false) {
              const line = body.insertRow();
              cell(line, label);
              for (const r of rows) cell(line, requireTest && r.stats.effect_status !== 'tested' ? '—' : make(r.stats));
            }
            row(tr('Eligible', '分组人数'), v => v.design_n1 + ' vs ' + v.design_n2);
            row(tr('Observed', '有值人数'), v => v.observed_n1 + ' vs ' + v.observed_n2);
            row('Δ', v => (v.effect > 0 ? '+' : '') + num(v.effect), true);
            row('95% CI', v => num(v.lo) + ' – ' + num(v.hi), true);
            row('P', v => num(v.p), true);
            row('BH q', v => num(v.q), true);
            row(tr('Tested genes', '检验基因'), v => String(v.bh_tests));
            list.append(table);
            add(list, tr('Counts use donor codes. Δ uses deposited Agilent ratios. BH by comparison.', '人数按供者编码统计。Δ 使用 Agilent 原始存储的比值尺度，各项比较分别校正。'));
          } else if (data.version === 'HiMOAgent 316' && data.paired316 && [2, 4].includes(rows.length) && rows.every((r, i) => r.stats.project === 'GSE179285' && r.stats.batches === (i % 2 ? 'shared' : 'all') && r.stats.key === 'm1028_e9b6e8552663' && r.url.startsWith('/assay?') && [r.stats.effect, r.stats.lo, r.stats.hi, r.stats.p, r.stats.q].every(Number.isFinite))) {
            list.dataset.paired316 = '';
            const precise = x => String(x !== .05 && Number(x.toPrecision(4)) === .05 ? x : +x.toPrecision(4));
            const delta = x => (x > 0 ? '+' : '') + precise(x);
            for (let i = 0; i < rows.length; i += 2) {
              const pair = rows.slice(i, i + 2),
                v = pair[0].stats;
              const table = document.createElement('table');
              table.style.cssText = 'width:100%;min-width:0;table-layout:fixed;border-collapse:collapse;margin:.45rem 0;white-space:normal;font:inherit;color:#142f4e';
              const title = table.createCaption();
              title.style.cssText = 'text-align:left;font-weight:bold;padding:5px 0;line-height:1.4';
              title.textContent = v.case + ' − ' + v.ref;
              const header = table.createTHead(),
                body = table.createTBody();
              function cell(parent, value, tag = 'td') {
                const c = document.createElement(tag);
                c.style.cssText = 'border:1px solid #c5d6e5;padding:4px 5px;text-align:right;font:inherit;font-size:13px;color:#142f4e;white-space:normal;overflow-wrap:anywhere;line-height:1.38';
                if (!parent.children.length) c.style.textAlign = 'left';
                if (tag === 'th') {
                  c.scope = parent.parentElement === header ? 'col' : 'row';
                  c.style.background = '#eff6fb';
                }
                if (typeof value === 'string') c.textContent = value;else c.append(value);
                parent.append(c);
                return c;
              }
              const heading = header.insertRow();
              cell(heading, tr('Scope', '范围'), 'th').style.width = '29%';
              pair.forEach((r, j) => {
                const link = document.createElement('a');
                link.href = r.url;
                link.textContent = j ? tr('Shared batches', '共同批次') : tr('All batches', '所有批次');
                link.title = r.stats.field + ' · ' + r.stats.gene;
                link.style.cssText = 'display:inline;color:#085b96;text-decoration:underline;font-weight:bold;line-height:1.4';
                cell(heading, link, 'th');
              });
              function row(label, text) {
                const line = body.insertRow();
                cell(line, label, 'th');
                for (const r of pair) cell(line, text(r.stats));
              }
              row(tr('n', '测量数'), v => v.test_n1 + ' vs ' + v.test_n2);
              row('Δ', v => delta(v.effect));
              row('95% CI', v => precise(v.lo) + ' – ' + precise(v.hi));
              row('P', v => precise(v.p));
              row('BH q', v => precise(v.q));
              list.append(table);
            }
            add(list, tr('n = measurements. Δ in original units. BH across 19,185 genes per comparison.', 'Δ 为原始单位。每项比较按 19,185 个基因校正。'));
          } else for (const r of rows) {
            const v = r.stats,
              item = document.createElement('div'),
              head = document.createElement('div');
            item.style.cssText = 'padding:6px 0;border-top:1px solid #c7d7e4';
            const a = document.createElement('a');
            a.textContent = (tags.size > 1 ? v.gene + ' · ' : '') + (v.project.length > 28 && /^(HCA|CELLxGENE)\//.test(v.study) ? v.study.split('/')[0] + ' ' + v.project.slice(0, 8) : v.project);
            a.href = r.url;
            a.title = v.project;
            a.style.fontWeight = 'bold';
            head.append(a);
            add(head, ' · ' + v.case + ' vs ' + v.ref);
            item.append(head);
            const unit = v.test_unit === 'donors' ? tr('donors', '供者') : tr('measurements', '测量');
            const scale = v.scale.includes('original units') ? tr('original units', '原始单位') : v.scale;
            const effect = (v.kind === 'donor' ? 'log₂FC ' : 'Δ ') + (v.effect > 0 ? '+' : '') + num(v.effect) + (v.kind === 'donor' ? '' : ' ' + scale);
            const line = document.createElement('div');
            add(line, v.test_n1 + ' vs ' + v.test_n2 + ' ' + unit + (v.units_averaged ? ' (' + v.n1 + ' vs ' + v.n2 + ' ' + tr('measurements', '测量') + ')' : '') + ' · ');
            add(line, effect, true);
            add(line, ' · P = ' + num(v.p) + ' · ');
            add(line, 'BH q = ' + num(v.q), Number.isFinite(v.q) && v.q < .05);
            item.append(line);
            list.append(item);
          }
          list.style.display = 'block';
          list.style.width = '100%';
          list.style.minWidth = '0';
          if (data.review338?.reports?.length) {
            const box = document.createElement('details');
            box.dataset.review338 = '';
            const reports = data.review338.reports;
            const node = (p, k, v) => {
              const x = document.createElement(k);
              p.append(x);
              if (v != null) x.textContent = v;
              return x;
            };
            box.style.cssText = 'margin:.45rem 0;border-block:1px solid #b1cce0;padding:8px 0;color:#102c47;font:14px/1.5 Arial,sans-serif';
            const head = node(box, 'summary', tr('Leave one source out', '逐一排除研究来源'));
            head.style.cssText = 'font-weight:bold;cursor:pointer;color:#104f83';
            const tools = node(box, 'div');
            tools.style.cssText = 'display:flex;flex-wrap:wrap;gap:6px;align-items:center;padding:8px 0';
            const choose = node(tools, 'select');
            choose.style.cssText = 'max-width:100%;min-width:0;width:auto;font:inherit';
            choose.setAttribute('aria-label', tr('Gene and comparison group', '基因与比较分层'));
            const save = node(tools, 'button', tr('Sensitivity TSV', '稳健性 TSV'));
            save.type = 'button';
            save.className = 'btn';
            save.dataset.save338 = '';
            const print = node(box, 'div');
            print.setAttribute('aria-live', 'polite');
            const all = [];
            for (const report of reports) {
              const group = (s, unit, control) => {
                const names = {
                  all: tr('All comparisons', '全部比较'),
                  study: tr('Study controls', '原研究对照'),
                  healthy: tr('Healthy controls', '健康对照'),
                  OA: tr('OA controls', '骨关节炎对照')
                };
                const label = report.gene + ' · ' + (names[control] || control) + (unit === 'all' ? '' : ' · ' + (unit === 'donors' ? tr('donors', '供者') : tr('measurements', '测量')));
                node(choose, 'option', label).value = String(all.length);
                const entries = [{
                  label: '',
                  removed: 0,
                  remaining: s.baseline
                }, ...s.omissions];
                all.push({
                  report,
                  unit,
                  control,
                  entries,
                  s,
                  label
                });
              };
              group(report, 'all', 'all');
              for (const v of report.strata) group(v, v.test_unit, v.control);
            }
            function draw() {
              print.replaceChildren();
              const {
                entries,
                s
              } = all[+choose.value];
              const count = s.baseline.sources;
              node(print, 'strong', tr(count + ' sources · ' + s.baseline.comparisons + ' tests', count + ' 个来源 · ' + s.baseline.comparisons + ' 组比较') + (s.untested ? tr(' · ' + s.untested + ' not tested', ' · ' + s.untested + ' 组未检验') : ''));
              if (count < 2) {
                node(print, 'p', tr('At least two tested sources are needed.', '至少需要两个有可用检验的来源。'));
                return;
              }
              const table = node(print, 'table');
              table.style.cssText = 'width:100%;max-width:100%;min-width:0;table-layout:fixed;border-collapse:collapse;white-space:normal;font:inherit;margin:6px 0;color:inherit;font-variant-numeric:tabular-nums';
              function cell(tr, k, text) {
                const el = node(tr, k, text);
                el.style.cssText = 'text-align:center;vertical-align:middle;white-space:normal;overflow-wrap:anywhere;border:1px solid #c8d8e6;padding:5px 2px;font:inherit;background:inherit;color:inherit';
                return el;
              }
              const header = table.createTHead().insertRow();
              header.style.cssText = 'font-weight:bold;background:#edf5fb';
              const titles = [tr('Source omitted', '排除来源'), tr('Sources left', '剩余来源'), tr('↑ / ↓ / =', '高 / 低 / 平'), tr('q < 0.05', 'q < 0.05')];
              titles.forEach((v, i) => {
                const c = cell(header, 'th', v);
                c.style.width = [36, 19, 25, 20][i] + '%';
                c.scope = 'col';
              });
              const tbody = table.createTBody();
              for (const row of entries) {
                const c = row.remaining,
                  line = tbody.insertRow();
                if (!row.label) line.style.cssText = 'font-weight:bold;background:#f3faf9';
                const left = cell(line, 'th', row.label || tr('None', '不排除'));
                left.scope = 'row';
                left.style.textAlign = 'left';
                cell(line, 'td', c.sources);
                cell(line, 'td', [c.up, c.down, c.ties].join(' / '));
                const right = cell(line, 'td', c.q_available ? c.bh + ' / ' + c.q_available : '—');
                if (s.baseline.bh && c.q_available && !c.bh) right.style.cssText += ';font-weight:bold;color:#9e3d1e';
              }
              node(print, 'div', tr('Arrows count comparisons. The last column counts tests meeting the original BH threshold. Each omission removes every comparison from one source.', '高、低、平为比较数。末列为原 BH 校正达标数与有 q 值的检验数。每次移除一个来源的全部比较。'));
            }
            choose.onchange = draw;
            box.ontoggle = () => {
              if (box.open && !print.children.length) draw();
            };
            save.onclick = () => {
              const fields = [];
              for (const {
                report,
                unit,
                control,
                entries,
                s
              } of all) for (const row of entries) {
                fields.push({
                  gene: report.gene,
                  disease: report.disease,
                  site: report.site,
                  reference: control,
                  test_unit: unit,
                  prefilter_untested: s.untested,
                  omitted_source: row.label,
                  omitted_comparisons: row.removed,
                  ...row.remaining,
                  reference_scope: scope.control,
                  threshold: 'original BH q < 0.05',
                  ...omitted351(data, report, control, unit, row)
                });
              }
              save351(data, 'leave', 'HiMOHub_' + scope.disease + '_all_strata_leave_one_source_out', fields);
            };
            list.prepend(box);
            if (data.review338.explicit) {
              box.open = true;
              draw();
            }
          }
          facts.replaceChildren(list);
        }
      }
      if (data.missing354) coverage354(root, details, data, tr);
      bindOverview90(root, data, zh);
      const peak159 = data.records?.find(r => r.projects159?.length && r.projects159.length === r.comparable);
      function projectScope174(x) {
        const meta = data.scope174;
        if (!meta || !x?.codes) return {};
        return {
          requested_disease_tag: meta.disease,
          requested_site: meta.site || 'All',
          study_groups: 'Pooled across groups',
          single_label_filters: meta.filters.join(' | ') || 'None',
          project_disease_codes: x.codes.join(' | '),
          project_diseases: x.diseases.join(' | '),
          project_site_labels: x.tissues.join(' | '),
          matched_site_labels: x.matched.join(' | '),
          site_matched_profiles: x.site_profiles,
          whole_project_profiles: x.project_profiles,
          complete_project_link: 'All project sites'
        };
      }
      if (data.scope174 && !data.compact) {
        const meta = data.scope174,
          kept = peak159?.projects159 || [],
          removed = meta.excluded || [],
          all = kept.concat(removed);
        if (all.length === meta.total && all.every(x => Array.isArray(x.matched) && href88(x.url))) {
          const box = document.createElement('details');
          box.className = 'members68';
          box.dataset.scope174 = 'yes';
          box.style.overflowWrap = 'anywhere';
          const summary = document.createElement('summary');
          summary.textContent = tr('Project tags & sites', '项目病种和部位') + ' · ' + kept.length + (removed.length ? ' / ' + all.length : '');
          box.append(summary);
          details.before(box);
          box.addEventListener('toggle', () => {
            if (!box.open || box.dataset.drawn) return;
            box.dataset.drawn = '1';
            const rule = tr('Disease tags select projects. Site counts include all study groups. Links open complete projects.', '疾病标签用于筛选项目。部位计数包括各研究组，链接打开完整项目。');
            const title = tr('Matched profiles / project total', '部位匹配表达谱 / 项目总数');
            const reason = {
              disease: tr('disease', '病种'),
              site: tr('site', '部位')
            };
            const fmt = n => n.toLocaleString('en-US');
            const view = x => {
              const more = x.tissues.filter(k => !x.matched.includes(k));
              const short = x.project.split('/').map(s => s.length > 20 ? s.slice(0, 8) + '…' : s).join('/');
              const who = x.excluded ? tr('Excluded by label count', '按标签数量剔除') + ' · ' + esc(x.excluded.map(t => reason[t]).join(' + ')) : esc(x.leader || tr('No unique positive maximum', '无唯一正值最高项'));
              return '<div class="rec65" data-study174="' + esc(x.id) + '">' + link(href88(x.url), short) + ' · <b>' + who + '</b>' + '<div>' + esc(x.diseases.join(' · ')) + '</div>' + '<div title="' + title + '">' + fmt(x.site_profiles) + ' / ' + fmt(x.project_profiles) + ' · ' + esc(x.matched.join(', ')) + '</div>' + (more.length ? '<details><summary>' + tr('Other site labels', '其他部位标签') + ' (' + more.length + ')</summary>' + esc(more.join(', ')) + '</details>' : '') + '</div>';
            };
            const note = document.createElement('p');
            note.textContent = rule;
            box.append(note);
            const download = document.createElement('button');
            download.type = 'button';
            download.dataset.scopefile174 = 'yes';
            download.textContent = tr('Project selection', '项目筛选明细') + ' TSV';
            download.onclick = () => saveRows('HiMOHub_' + meta.gene + '_project_selection', all.map(x => ({
              gene: meta.gene,
              study_id: x.id,
              project: x.project,
              selection: x.excluded ? 'Excluded' : 'Retained',
              excluded_by_label_count: (x.excluded || []).join(' | '),
              ...projectScope174(x),
              measured_classes: x.classes,
              original_project_leader: x.leader,
              study_url: href88(x.url)
            })));
            box.append(download);
            box.insertAdjacentHTML('beforeend', '<p><b>' + title + '</b></p>' + kept.map(view).join('') + removed.map(view).join(''));
          });
        }
      }
      if (peak159) {
        const tsv = document.createElement('button');
        tsv.type = 'button';
        tsv.dataset.rank159 = 'yes';
        tsv.textContent = tr('All comparable projects', '全部可比项目') + ' TSV';
        tsv.onclick = () => saveRows('HiMOHub_' + data.scope.genes[0] + '_atlas_rank', peak159.projects159.map(x => ({
          gene: data.scope.genes[0],
          condition: peak159.title,
          project: x.project,
          study_id: x.id,
          measured_classes: x.classes,
          highest_mean_expression: x.leader,
          ...projectScope174(x),
          ranking: x.leader ? 'Unique positive maximum' : 'No unique positive maximum',
          study_url: new URL(x.url, location.origin).href
        })));
        root.querySelector('.extra68').prepend(tsv);
      }
      if (data.clinical158 && data.records?.length && data.records.every(r => r.stats?.cid && r.url)) {
        const entry = data.clinical158;
        const tsv = document.createElement('button');
        tsv.type = 'button';
        tsv.dataset.paired158 = 'yes';
        tsv.textContent = tr('Baseline comparisons', '与基线比较') + ' TSV';
        tsv.onclick = () => {
          const fields = Object.fromEntries(data.records.flatMap(v => Object.keys(v.stats)).map(k => [k, '']));
          const rows = data.records.map(r => ({
            accession: entry.accession,
            comparison: 'Follow-up vs baseline',
            measure: r.kind,
            ...fields,
            ...r.stats,
            source_url: new URL(r.url, location.origin).href
          }));
          saveRows('HiMOHub_' + entry.accession + '_paired_visits', rows);
        };
        root.querySelector('.extra68').prepend(tsv);
      }
      if (data.view71 && data.records.length && data.records.every(r => r.stats)) {
        const chart79 = data.chart || (data.scope?.programs?.length ? {
          kind: 'bulk',
          program: new URL(data.view71.url, location.origin).searchParams.get('program')
        } : {
          kind: new URL(data.view71.url, location.origin).searchParams.get('view') === 'donor' ? 'gene' : 'study',
          gene: data.scope?.genes?.join('_')
        });
        const tsv = document.createElement('button');
        tsv.type = 'button';
        tsv.textContent = (chart79.kind === 'bulk' ? tr('Source studies', '研究来源') : chart79.kind === 'tissue' || chart79.kind === 'pair' || chart79.kind === 'study' || chart79.kind === 'expression' ? tr('Expression', '表达结果') : chart79.kind === 'map' ? tr('Population', '细胞群') : chart79.kind === 'comparison' ? tr('Comparison', '比较结果') : tr('Models & sources', '模型与来源')) + ' TSV';
        const fields72 = Object.fromEntries(data.records.flatMap(v => Object.keys(v.stats)).map(k => [k, '']));
        tsv.onclick = () => saveRows('HiMOHub_' + (chart79.gene || chart79.program || [chart79.x, chart79.y].filter(Boolean).join('_') || (chart79.kind === 'map' ? 'study_' + chart79.id + '_' + chart79.level : 'comparison')) + '_view', data.records.map(r => ({
          ...fields72,
          ...r.stats,
          view: data.view71.url,
          source_url: r.url
        })));
        if (chart79.kind === 'profile284' && data.version === 'HiMOAgent 284' && Array.isArray(data.records[0].stats.arms)) {
          const s = data.records[0].stats;
          tsv.textContent = s.leave288 ? tr('Original correlations TSV', '原始相关 TSV') : tr('Correlations TSV', '组内相关 TSV');
          tsv.onclick = () => saveRows('HiMOHub_correlations', s.arms.map(r => ({
            project: s.project,
            x: s.labels[0],
            y: s.labels[1],
            grouping: s.grouping,
            group: r.arm,
            unit: r.unit,
            n: r.n,
            spearman_rho: r.rho,
            P: r.p,
            Holm_P: r.holm,
            exact: r.exact,
            permutations: r.trials,
            omitted: r.omitted,
            reason: r.reason281,
            paired_groups: s.paired,
            view: data.view71.url
          })));
        }
        root.querySelector('.extra68').prepend(tsv);
      }
      root.querySelector('[data-md]').onclick = () => dl('HiMOAgent.txt', report(data, q), 'text/plain');
      bindReview109(root, data);
      if (!older) batch386(root, data, tr);
      root.querySelector('[data-json]').onclick = () => dl('HiMOAgent.json', JSON.stringify(evidence351(data), null, 2), 'application/json');
    }
    evidenceReplay426(root, data);
    const copy = root.querySelector('[data-copy]');
    copy.onclick = async () => {
      const txt = concise(data);
      try {
        await navigator.clipboard.writeText(txt);
        copy.textContent = tr('Copied', '已复制');
      } catch {
        const field = document.createElement('textarea');
        field.value = txt;
        field.readOnly = true;
        copy.after(field);
        field.select();
        if (document.execCommand('copy')) {
          field.remove();
          copy.textContent = tr('Copied', '已复制');
        } else {
          copy.textContent = tr('Select & copy', '选中并复制');
          field.onblur = () => field.remove();
        }
      }
      setTimeout(() => copy.textContent = tr('Copy', '复制'), 2000);
    };
    const ask = root.querySelector('[data-ask]');
    if (ask) ask.onclick = () => ask.dispatchEvent(new CustomEvent('ask68', {
      bubbles: true,
      detail: a.follow
    }));
  }
  function connect(form, scope) {
    const toggle = form.querySelector('.web65');
    const sync = () => toggle.hidden = scope.value !== tag;
    sync();
    scope.addEventListener('change', sync);
    return sync;
  }
  return {
    tag,
    online,
    run,
    connect,
    render
  };
})();
