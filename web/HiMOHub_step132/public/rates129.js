// Public, project-level group counts. Fetch the additional analysis only after explicit selection.
export function inspect(root, s, zh = false, saved = '', onLink = null) {
  const t = (en, cn) => zh ? cn : en;
  const node = (type, text = '', cls = '') => {
    const el = document.createElement(type);
    if (text) el.textContent = text;
    if (cls) el.className = cls;
    return el;
  };
  const fmt = n => n == null ? '—' : Number(n).toLocaleString('en-US');
  const pct = n => n == null ? '—' : Number(n).toFixed(2) + '%';
  const strings = {
    ok: '',
    empty: t('No matching profiles', '无匹配的表达谱'),
    absent: t('Target absent', '无目标细胞'),
    unmeasured: t('Gene unmeasured', '未测该基因'),
    few_target: t('Below minimum', '未达到最低已测数'),
    no_comparator: t('No eligible comparison class', '无可比大类')
  };
  let filter = null;
  if (saved) {
    const input = new URLSearchParams(saved);
    const allowed = ['id', 'gene', 'population', 'minimum', 'site', 'by'];
    if (saved.length > 3200 || input.get('id') !== String(s.id) || input.get('gene') !== s.gene || input.get('population') !== s.population || !['1', '20', '50'].includes(input.get('minimum')) || [...input.keys()].some(k => input.getAll(k).length !== 1 || !allowed.includes(k) && !/^f\.[a-z0-9_]+$/.test(k))) {
      root.textContent = t('Invalid saved selection.', '保存的筛选条件无效。');
      return;
    }
    s = {
      ...s,
      site: input.get('site') || '',
      minimum: Number(input.get('minimum'))
    };
    filter = input;
  }
  const headline = node('strong', [s.gene, s.population, s.site].filter(Boolean).join(' · '));
  const panel = node('section', '', 'groups129');
  const top = node('div', '', 'gcontrols129'),
    controls = node('div', '', 'gcontrols129'),
    result = node('div', '', 'results129');
  result.setAttribute('aria-live', 'polite');
  const style = node('style');
  style.textContent = '.groups129{padding:11px;margin:8px 0;background:#fff;border:1px solid #aac5db;color:#122847;overflow-wrap:anywhere;min-width:0;text-align:left;font-variant-numeric:tabular-nums;line-height:1.55}.groups129 .gcontrols129{display:grid;grid-template-columns:repeat(auto-fit,minmax(min(100%,166px),1fr));gap:7px 14px;margin-block:7px}.groups129 .gcontrols129 label{display:block;min-width:0;font-size:14px;font-weight:600}.groups129 select{display:block;width:100%;padding:5px 7px;min-height:35px;background:white;color:#122847;border:1px solid #9fbbd5;font-size:14px;box-sizing:border-box}.groups129 .counts129{display:grid;grid-template-columns:minmax(100px,1fr) auto;gap:4px 10px;padding:8px 0;border-top:1px solid #d1deeb;align-items:center;font-size:14px}.groups129 .measure129{grid-column:1/-1;display:flex;align-items:center;gap:5px 11px;flex-wrap:wrap}.groups129 .bar129{background:#f4f7fa;border:1px solid #7092b1;height:10px;min-width:62px;flex:1}.groups129 .bar129 i{display:block;height:100%;background:#1269a5}.groups129 .measure129 em{font-style:normal;text-align:right}.groups129 .compare129{grid-column:1/-1}.groups129 .results129>div:first-child{margin:9px 0}.groups129 button{font-size:14px;margin:4px 9px 3px 0}.groups129 summary{font-weight:500}.groups129 div[role=status]{font-size:14px}';
  panel.append(style, headline, top, controls, result);
  root.replaceChildren(panel);
  let version = 0,
    by = null,
    criteria = {},
    active = null,
    metadata = {},
    minimum = s.minimum;
  if (filter) {
    by = filter.get('by') || null;
    criteria = Object.fromEntries([...filter].filter(([k]) => k.startsWith('f.')).map(([k, v]) => [k.slice(2), v]));
  }
  let mounted = false,
    removed = '';
  const cancel = () => active?.abort();
  const button = (label, fn) => {
    const b = node('button', label);
    b.type = 'button';
    b.onclick = fn;
    return b;
  };
  const chooser = (host, title, key, options, current, onchange) => {
    const wrap = node('label', title);
    const sel = node('select');
    sel.dataset.key = key;
    for (const [key, title] of options) sel.add(new Option(title, key));
    sel.value = current;
    if (sel.value !== String(current)) throw Error('Invalid group');
    sel.onchange = () => onchange(sel.value);
    wrap.append(sel);
    host.append(wrap);
  };
  const renderControls = () => {
    top.replaceChildren();
    controls.replaceChildren();
    const fields = Object.entries(metadata);
    if (fields.length) {
      chooser(top, t('Group by', '分组依据'), 'by', fields.map(([k, f]) => [k, f.title]), by, key => {
        removed = criteria[key] || '';
        by = key;
        delete criteria[by];
        renderControls();
        update();
      });
      for (const [key, f] of fields) {
        if (key === by) continue;
        chooser(controls, f.title, key, [['', t('All', '全部')], ...f.labels.map(v => [v, v])], criteria[key] || '', value => {
          removed = '';
          if (value) criteria[key] = value;else delete criteria[key];
          update();
        });
      }
    }
    chooser(top, t('Measured per class', '每类最低已测数'), 'minimum', [1, 20, 50].map(n => [n, '≥ ' + n]), minimum, v => {
      minimum = Number(v);
      update();
    });
  };
  function save(d) {
    const rows = [];
    for (const r of d.by ? d.groups : [d.total]) {
      const meta = {
        selection: d.link,
        project: r.project,
        id: r.id,
        source: r.source,
        gene: s.gene,
        target: s.population,
        site: d.site || 'All',
        by: d.by,
        by_title: metadata[d.by]?.title || '',
        by_source: metadata[d.by]?.source || '',
        group: r.label || 'All',
        filter: JSON.stringify(d.filters),
        minimum: d.minimum,
        status: r.status,
        project_profiles: r.project_profiles,
        selected_profiles: r.selected_profiles,
        unlabeled_in_scope: d.unlabeled,
        excluded_other_site: r.excluded.outside_site,
        excluded_unlabeled: r.excluded.missing,
        excluded_other: r.excluded.other,
        comparator: r.comparator || '',
        comparator_ties: r.comparator_ties,
        gap_pp: r.gap_pp ?? ''
      };
      for (const c of r.classes.length ? r.classes : [{}]) rows.push({
        ...meta,
        population: c.population || '',
        profiles: c.profiles ?? 0,
        measured: c.measured ?? 0,
        detected: c.detected ?? 0,
        pct: c.pct ?? '',
        eligible: c.eligible ?? false
      });
    }
    const cols = Object.keys(rows[0]);
    const clean = v => {
      const x = String(v).replace(/[\t\r\n]/g, ' ');
      return typeof v === 'string' && /^\s*[=+@-]/.test(x) ? "'" + x : x;
    };
    const lines = [cols.join('\t'), ...rows.map(r => cols.map(k => clean(r[k])).join('\t'))].join('\n') + '\n';
    const url = URL.createObjectURL(new Blob([lines], {
      type: 'text/tab-separated-values;charset=utf-8'
    }));
    const fieldNames = Object.keys(d.fields);
    const filters = Object.entries(d.filters).sort(([a], [b]) => a.localeCompare(b));
    const suffix = filters.map(([k, v]) => 'f' + (fieldNames.indexOf(k) + 1) + 'v' + (d.fields[k].labels.indexOf(v) + 1)).join('-');
    const safe = x => String(x).replace(/[^a-zA-Z0-9_.-]+/g, '-').replace(/^-+|-+$/g, '');
    const parts = [d.total.project, s.gene, d.population, d.site || 'All', 'by-' + (d.by || 'class'), 'min' + d.minimum, ...filters.map(([k, v]) => v)];
    const a = node('a');
    a.href = url;
    a.download = 'HiMOHub_' + d.study + '_' + parts.map(safe).join('_').slice(0, 156) + (suffix ? '_' + suffix : '') + '.tsv';
    a.click();
    setTimeout(() => URL.revokeObjectURL(url), 2000);
  }
  function draw(d) {
    const z = d.total;
    headline.textContent = [s.gene, s.population, s.site, z.project.replace(/^GEO\//, '')].filter(Boolean).join(' · ');
    const count = node('div', fmt(z.selected_profiles) + ' / ' + fmt(z.project_profiles) + t(' profiles · ', ' 条表达谱 · ') + t('Missing group label ', '缺少分组标签 ') + fmt(d.unlabeled));
    result.replaceChildren(count);
    if (removed) result.append(node('div', t('Removed the ' + removed + ' filter to compare all groups in ' + metadata[by].title + '.', '已移除 ' + removed + ' 条件，按 ' + metadata[by].title + ' 比较各组。'), 'scope129'));
    const scope = Object.entries(criteria).map(([k, v]) => metadata[k].title + ' = ' + v);
    if (d.site) scope.unshift(t('Atlas site', '图谱部位') + ' = ' + d.site);
    if (scope.length) result.append(node('div', scope.join(' · ')));
    if (!by) result.append(node('div', t('This project has no published grouping field.', '该项目没有已公开的可用分组字段。')));
    const summary = node('details');
    summary.append(node('summary', t('Scope and denominators', '范围与分母')));
    const notes = [by ? metadata[by].source : '', ...Object.keys(criteria).map(k => metadata[k].source)];
    summary.append(node('div', notes.filter(Boolean).join(' · ')), node('div', t('Excluded by tissue, missing annotation, other groups', '排除的其他部位、注释缺失、其他组') + '　' + [z.excluded.outside_site, z.excluded.missing, z.excluded.other].map(fmt).join(' / ')), node('div', t('Detection uses measured profiles. The minimum applies to comparisons with other classes in each group. The full project map stays unchanged.', '检出率的分母为已测表达谱。最低已测数用于组内大类比较。项目全图保持原范围。')));
    result.append(summary);
    for (const r of by ? d.groups : [z]) {
      const line = node('div', '', 'counts129');
      line.dataset.status = r.status;
      line.append(node('strong', r.label || t('All', '全部')), node('span', fmt(r.selected_profiles) + t(' profiles', ' 条表达谱')));
      const bar = node('div', '', 'bar129'),
        v = node('i');
      v.style.width = (r.pct ?? 0) + '%';
      bar.append(v);
      const rate = node('div', '', 'measure129');
      if (r.status === 'few_target') rate.append(node('span', fmt(r.detected) + ' / ' + fmt(r.measured)), node('span', t('Minimum measured ', '最低已测数 ') + d.minimum));else rate.append(node('b', pct(r.pct)), bar, node('em', fmt(r.detected) + ' / ' + fmt(r.measured)));
      line.append(rate);
      if (r.measured < r.profiles) line.append(node('div', t('Not measured ', '未测 ') + fmt(r.profiles - r.measured), 'compare129'));
      if (r.status === 'ok') {
        const note = node('details', '', 'compare129');
        const delta = (r.gap_pp > 0 ? '+' : '') + r.gap_pp.toFixed(2) + t(' pp', ' 个百分点');
        note.append(node('summary', t('vs ', '对比 ') + r.comparator + ' ' + pct(r.other_pct) + '　' + delta));
        const classes = [...r.classes].filter(c => c.population !== s.population).sort((a, b) => (b.pct ?? -1) - (a.pct ?? -1));
        for (const c of classes) note.append(node('div', c.population + '　' + pct(c.pct) + ' · ' + fmt(c.detected) + ' / ' + fmt(c.measured) + (c.eligible ? '' : t(' · excluded', ' · 未纳入比较'))));
        line.append(note);
      } else line.append(node('div', strings[r.status], 'compare129'));
      result.append(line);
    }
    result.append(button(t('All cell classes TSV', '全部大类 TSV'), () => save(d)));
    const open = node('a', t('Link to this selection', '当前筛选链接') + ' ↗');
    open.href = d.link;
    open.target = '_blank';
    open.rel = 'noopener noreferrer';
    open.dataset.link129 = '1';
    result.append(open);
    if (Object.keys(criteria).length) result.append(button(t('Clear filters', '清除筛选'), () => {
      criteria = {};
      removed = '';
      renderControls();
      update();
    }));
  }
  async function update() {
    const k = ++version;
    cancel();
    active = new AbortController();
    const params = new URLSearchParams({
      id: s.id,
      gene: s.gene,
      population: s.population,
      site: s.site || '',
      minimum
    });
    if (by) params.set('by', by);
    for (const [key, value] of Object.entries(criteria)) params.set('f.' + key, value);
    result.replaceChildren(node('div', t('Loading…', '正在读取…')));
    try {
      const r = await fetch('/api/group129?' + params, {
        referrerPolicy: 'no-referrer',
        signal: active.signal
      });
      if (!r.ok) throw Error('Unavailable');
      const d = await r.json();
      if (k !== version || !panel.isConnected) return;
      if (d.study !== Number(s.id) || d.population !== s.population || d.gene !== s.gene || d.minimum !== minimum || d.site !== (s.site || '') || by !== null && by !== d.by) throw Error('Selection changed');
      metadata = d.fields;
      if (!mounted) {
        by = d.by;
        renderControls();
        mounted = true;
      }
      const link = new URL('/study', location.origin);
      link.search = new URLSearchParams({
        id: s.id,
        tab: 'map',
        group: 'lineage',
        gene: s.gene,
        focus: s.population
      });
      link.hash = new URLSearchParams({
        group129: params.toString()
      }).toString();
      d.link = link.pathname + link.search + link.hash;
      draw(d);
      onLink?.(link.hash);
    } catch (err) {
      if (k === version && err.name !== 'AbortError') result.replaceChildren(node('div', t('Group counts unavailable.', '当前无法读取分组计数。')), button(t('Retry', '重试'), update));
    }
  }
  update();
  return cancel;
}
