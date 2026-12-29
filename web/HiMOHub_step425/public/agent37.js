'use strict';

(() => {
  const node = id => document.getElementById(id + '37'),
    panel = node('panel'),
    toggle = node('open'),
    feed = node('hist'),
    hist = el('div'),
    q = node('q'),
    mode = node('mode'),
    scroll = node('read'),
    form = node('form');
  let busy = false,
    origin = null;
  const esc = e,
    link = (url, title) => {
      try {
        const u = new URL(url, location.origin);
        return u.origin === location.origin || u.protocol === 'https:' ? '<a href="' + esc(u.href) + '">' + esc(title) + '</a>' : '';
      } catch {
        return '';
      }
    };
  mode.insertBefore(new Option('Ask HiMOAgent', 'research', true, true), mode.firstChild);
  mode.value = 'research';
  q.insertAdjacentHTML('afterend', HiMOResearch.online);
  hist.id = 'tools37';
  feed.after(hist);
  node('clear').remove();
  node('run').textContent = 'Send';
  const chat = Chat66.attach({
    form,
    mode,
    q,
    feed,
    scroll,
    legacy: hist,
    suggest: node('suggest'),
    run: node('run')
  });
  // Scope derives from a returned row, never from a search term or a query string.
  const scopes356 = (() => {
    const models = {
      "63|new63_synovium__Total": ["RA", "Total"],
      "82|x082_085_group0__Total": ["RA", "Total"],
      "72|c46_72_0__DC": ["PsO", "DC"],
      "72|c46_72_0__T": ["PsO", "T"],
      "248|c46_248_0__DC": ["PsO", "DC"],
      "248|c46_248_0__T": ["PsO", "T"],
      "75|x075_075_case__Fibroblast": ["SSc", "Fibroblast"],
      "75|x075_075_case__Fibroblast.01_Fibroblast.02_Fibroblast.06_Fibroblast.10": ["SSc", "PI16"],
      "250|x250_100_dx0105__Fibroblast": ["SSc", "Fibroblast"],
      "250|x250_100_dx0105__Fibroblast.01_Fibroblast.02_Fibroblast.06_Fibroblast.10": ["SSc", "PI16"]
    };
    const dx = {
      PsO: ['psoriasis', '银屑病'],
      SSc: ['systemic sclerosis', '系统性硬化症']
    };
    const cells = {
      T: ['T cells', 'T 细胞'],
      DC: ['dendritic cells', '树突状细胞'],
      Fibroblast: ['fibroblasts', '成纤维细胞'],
      PI16: ['PI16+ fibroblasts', 'PI16⁺ 外膜样成纤维细胞']
    };
    const sites = {
      "GSE206391|Psoriasis": {
        "zh": "银屑病",
        "genes": ["S100A8", "S100A9", "CXCL9", "IL7R", "PTPRC", "MZB1", "KRTDAP", "STAT1", "IL17A", "KRT14", "CXCL10", "CCL20", "IL36G", "IFNG", "CD3D", "AARS1", "TNF", "C1ORF159", "IL22RA1", "AC000093.1", "HLA-DRA", "KRT10", "IL13", "PIGS", "GSE1"]
      },
      "GSE206391|Lichen planus": {
        "zh": "扁平苔藓",
        "genes": ["S100A8", "S100A9", "CXCL9", "IL7R", "PTPRC", "MZB1", "KRTDAP", "STAT1", "IL17A", "KRT14", "CXCL10", "CCL20", "IL36G", "IFNG", "CD3D", "AARS1", "TNF", "C1ORF159", "IL22RA1", "AC000093.1", "HLA-DRA", "KRT10", "IL13", "PIGS", "GSE1"]
      },
      "GSE206391|Atopic dermatitis": {
        "zh": "特应性皮炎",
        "genes": ["S100A8", "S100A9", "CXCL9", "IL7R", "PTPRC", "MZB1", "KRTDAP", "STAT1", "IL17A", "KRT14", "CXCL10", "CCL20", "IL36G", "IFNG", "CD3D", "AARS1", "TNF", "C1ORF159", "IL22RA1", "AC000093.1", "HLA-DRA", "KRT10", "IL13", "PIGS", "GSE1"]
      },
      "GSE202011|Psoriatic arthritis": {
        "zh": "银屑病关节炎",
        "genes": ["S100A8", "S100A9", "CXCL9", "IL7R", "PTPRC", "MZB1", "KRTDAP", "STAT1", "IL17A", "KRT14", "CXCL10", "CCL20", "IL36G", "IFNG", "CD3D", "MALAT1", "IL4", "TNF", "C1ORF159", "IL22RA1", "HLA-DRA", "KRT10", "IL13", "PIGS", "GSE1"]
      },
      "GSE202011|Psoriasis": {
        "zh": "银屑病",
        "genes": ["S100A8", "S100A9", "CXCL9", "IL7R", "PTPRC", "MZB1", "KRTDAP", "STAT1", "IL17A", "KRT14", "CXCL10", "CCL20", "IL36G", "IFNG", "CD3D", "MALAT1", "IL4", "TNF", "C1ORF159", "IL22RA1", "HLA-DRA", "KRT10", "IL13", "PIGS", "GSE1"]
      }
    };
    const terms = new Set('ISG15 IFIT1 IFIT3 IFI27 STAT1 MX1 OAS1 IRF7 IFNG IL17A IL17F IL6 IL1B IL1RN IL7R IL32 TNF CD3D CD74 CD9 PTPRC CXCL9 CXCL10 CCL20 HLA-DRA KRT14 S100A8 S100A9 ICAM1 POSTN DCN COL1A1 COL1A2 COL3A1 COL6A1 TGFB1 ACTA2 MMP1 MMP3 VIM CCL2'.split(' '));
    function donor(id, model, flip, symbol, zh) {
      if (flip || typeof symbol !== 'string' || symbol && !terms.has(symbol)) return;
      const scope = models[id + '|' + model];
      if (!scope) return;
      const [d, p] = scope,
        x = zh ? 1 : 0;
      if (d === 'RA') {
        if (!symbol) return;
        return zh ? '类风湿关节炎滑膜中，' + symbol + ' 的 RNA 在各研究中是否一致？' : 'Does ' + symbol + ' RNA change consistently across RA synovium studies?';
      }
      if (['CD3D', 'CD74', 'CD9'].includes(symbol)) return;
      const pop = cells[p][x],
        disease = dx[d][x];
      if (!symbol) return zh ? disease + '皮肤 ' + pop + '中，哪些基因跨研究同向且两项研究都达到 BH q < 0.05？' : 'Which genes in ' + disease + ' skin ' + pop + ' agree across both studies at BH q < 0.05?';
      if (d === 'PsO') return zh ? '两项银屑病研究中，' + pop + ' ' + symbol + ' 在基线皮损与非皮损皮肤的供者配对差异是否同向？' : 'Across both studies of psoriasis skin, do donor estimates of ' + symbol + ' in ' + pop + ' agree for baseline lesional vs nonlesional skin?';
      return zh ? '两项系统性硬化症研究中，' + pop + '的 ' + symbol + ' 在患者与健康皮肤的供者级差异是否同向？' : 'Do donor estimates of ' + symbol + ' in ' + pop + ' agree across studies of systemic sclerosis skin vs healthy skin?';
    }
    function paired(project, disease, symbol, metric, zh) {
      const site = sites[project + '|' + disease];
      if (!site || !site.genes.includes(symbol) || !['detection', 'moran'].includes(metric)) return;
      const value = metric === 'moran' ? 'Moran’s I' : zh ? '检出率' : 'detection';
      return zh ? project + ' ' + site.zh + '皮肤中，基因 ' + symbol + ' 的 ' + value + ' 在皮损和非皮损之间的供者配对差异是多少？' : 'In ' + project + ' ' + disease.toLowerCase() + ' skin, how does gene ' + symbol + ' ' + value + ' differ between lesional and nonlesional skin in paired donors?';
    }
    return {
      donor,
      paired,
      models,
      sites,
      terms
    };
  })();

  // A chart explanation and a question spanning two studies have distinct scopes.
  // Transfer an editable draft through the existing tab store. A plain /research
  // navigation leaves the source chart available on the originating page.
  window.Workflow356 = (() => {
    const button = (where, kind, label, question, current) => {
      if (!question) return;
      const btn = document.createElement('button');
      btn.type = 'button';
      btn.className = 'b30 workflow356';
      btn.dataset.flow356 = kind;
      btn.textContent = 'HiMOAgent · ' + label + ' ↗';
      btn.title = question;
      btn.setAttribute('aria-label', 'HiMOAgent · ' + question);
      btn.onclick = () => {
        if (!btn.isConnected || !current()) return;
        const memory = window.Memory66;
        if (!memory || q.readOnly || mode.disabled || busy) return;
        if (q.value || memory.active().draft) {
          if (panel.hidden) show(true);else q.focus();
          return;
        }
        // RNA questions otherwise inherit exclusions or a single-study filter.
        const reset = ['rna', 'lung', 'estimate'].includes(kind) && memory.active().turns.length;
        const text = (reset ? 'New question. ' : '') + question;
        if (!chat.example('research', text)) return;
        if (memory.status() === 'memory') {
          // Blocked session storage cannot take an edit across pages.
          window.View71?.detach82();
          if (panel.hidden) show(true);else q.focus();
          return;
        }
        location.assign('/research');
      };
      where.append(btn);
    };
    function study(bar, panel225, term, id, model, flip, hit) {
      bar.querySelector('.workflow356')?.remove();
      panel225.querySelector('.workflow356')?.remove();
      if (term.value && !hit) return;
      const symbol = hit?.gene || '',
        gene = symbol.toUpperCase();
      const target = {
        "42|x042_016_group0__Total": "COPD",
        "80|c46_80_0__Total": "COPD",
        "233|c46_233_0__Total": "COPD",
        "51|new51_ileum__Total": "GSE266616",
        "125|c46_125_0__Total": "GSE268626",
        "249|x249_099_dx0801__Total": "GSE171213",
        "179|c46_179_1__Total": "GSE249793",
        "253|x253_102_dx0901__Total": "GSE175453"
      }[id + '|' + model];
      if (target && !flip && hit && /^[A-Z0-9][A-Z0-9_.-]{0,59}$/.test(gene)) {
        const lung = target === 'COPD';
        const prompt = lung ? 'Compare ' + gene + ' across COPD lung donor studies.' : 'What is the donor estimate for ' + gene + ' in ' + target + '?';
        const caption = lung ? 'Compare 3 lung studies' : 'Check donor estimate';
        return button(panel225, lung ? 'lung' : 'estimate', caption, prompt, () => term.value === symbol);
      }
      const question = scopes356.donor(id, model, flip, gene, false);
      if (!question) return;
      const kind = scopes356.models[id + '|' + model][0] === 'RA' ? 'rna' : 'donor';
      const label = gene ? 'Compare ' + symbol + ' across studies' : 'Concordant genes · BH q < 0.05';
      button(hit ? panel225 : bar, kind, label, question, () => term.value === symbol);
    }
    function spatial(part, project, disease, gene, metric, current) {
      const question = scopes356.paired(project, disease, gene.toUpperCase(), metric, false);
      const value = metric === 'moran' ? 'Moran’s I' : 'detection';
      button(part.querySelector('.tools335'), 'spatial', 'Paired ' + value, question, current);
    }
    return {
      study,
      spatial
    };
  })();
  window.View71?.attach(mode, q, chat, form);
  function sync() {
    window.View71?.sync();
    node('full').href = ur('/research', {
      mode: mode.value
    });
  }
  const expand = el('button', 'Expand');
  expand.type = 'button';
  expand.id = 'expand66';
  node('full').after(expand);
  expand.setAttribute('aria-pressed', 'false');
  expand.onclick = () => {
    const b = panel.classList.toggle('wide66');
    expand.setAttribute('aria-pressed', String(b));
    expand.textContent = b ? 'Restore' : 'Expand';
    chat.show();
  };
  function context() {
    const id = par.get('id'),
      idx = par.get('idx'),
      r = path === '/study' && cat?.studies?.[id || 137] ? srow(id || 137) : idx != null ? cat?.byId?.[idx] : null;
    const raw = (document.querySelector('main input[name="gene"]')?.value || par.get('gene') || '').split(/[ ,;]/)[0];
    const gene = /^[A-Za-z][A-Za-z0-9.-]{1,22}$/.test(raw) ? raw : '';
    const key = r && shortid(r.project),
      dx0 = dx?.[par.get('dx')]?.label || (r?.codes?.length === 1 ? dx?.[r.codes[0]]?.label : null);
    const box = node('suggest');
    box.replaceChildren();
    const topic = node('topic');
    topic.textContent = [key, dx0, gene].filter(Boolean).join(' · ') || '';
    topic.hidden = !topic.textContent;
    const old = form.querySelector('.ref68');
    if (old) old.remove();
    const ref = key || gene || dx0;
    if (ref) {
      const pick = document.createElement('button');
      pick.type = 'button';
      pick.className = 'ref68';
      pick.title = 'Insert into question';
      pick.textContent = '+ ' + ref;
      pick.onclick = () => {
        if (q.readOnly) return;
        q.setRangeText(' ' + ref + ' ', q.selectionStart, q.selectionEnd, 'end');
        q.dispatchEvent(new Event('input'));
        q.focus();
      };
      form.append(pick);
    }
    const examples = [];
    if (path === '/program-compare' && window.selectedProgram69) examples.push('Which genes define ' + window.selectedProgram69 + '?');
    if (key) {
      examples.push('What can I analyze in ' + key + '?');
      if (r.sc != null) {
        const type = window.population68;
        if (type) examples.push('Which markers identify ' + type + ' in ' + key + '?');
        examples.push('Which cells express ' + (gene || 'S100A8') + ' in ' + key + '?');
      } else if (r.assay === 'Microarray') examples.push('How many genes are mapped in ' + key + '?');
    } else if (path.includes('spatial')) {
      examples.push('How does S100A8/A9 spatial localization differ in psoriasis and ulcerative colitis?', 'What spatial datasets are available?');
    } else if (gene) {
      const scope = dx0 ? ' in ' + dx0 : '';
      examples.push('Which cells express ' + gene + scope + '?', 'Is ' + gene + ' elevated' + scope + ' versus controls?');
    } else if (path.includes('program') || path.includes('replication')) {
      examples.push('Which programs are shared across diseases?', 'Which genes define the interferon response program?');
    }
    if (dx0) examples.push('Which datasets are available for ' + dx0 + '?');
    if (!examples.length) examples.push('Which cells express S100A8 in psoriasis?', 'Which programs are shared across diseases?', 'What can I analyze in GSE207502?');
    for (const s of examples.slice(0, 3)) {
      const b = document.createElement('button');
      b.textContent = s;
      b.type = 'button';
      b.onclick = () => {
        if (!chat.example('research', s)) return;
        sync();
        form.requestSubmit();
      };
      box.append(b);
    }
  }
  function show(b) {
    if (b) {
      origin = document.activeElement;
      context();
      sync();
    }
    panel.hidden = !b;
    toggle.setAttribute('aria-expanded', String(b));
    if (b) {
      q.focus();
      chat.show();
    } else (origin?.isConnected ? origin : toggle).focus();
  }
  toggle.onclick = () => show(panel.hidden);
  node('close').onclick = () => show(false);
  document.addEventListener('keydown', ev => {
    if (ev.key === 'Escape' && !panel.hidden) show(false);
  });
  mode.onchange = sync;
  function value(x) {
    if (x == null) return '—';
    if (typeof x !== 'object') return /^https:\/\//.test(String(x)) ? link(x, 'Open source') : esc(disp(x));
    if (Array.isArray(x) && x.every(y => typeof y !== 'object')) return x.map(value).join(' · ');
    return '<dl>' + Object.entries(x).map(([k, v]) => '<dt>' + esc(k.replaceAll('_', ' ')) + '</dt><dd>' + value(v) + '</dd>').join('') + '</dl>';
  }
  function rows(data) {
    if (!data.length) return '';
    if (data[0].project && data[0].population && data[0].mean != null) {
      const g = new Map();
      for (const r of data) {
        if (!g.has(r.project)) g.set(r.project, []);
        g.get(r.project).push(r);
      }
      return [...g].map(([k, items]) => {
        const study = cat.rows.find(x => x.project === k && x.sc != null);
        return '<div class="unit37">' + (study ? link(studyURL(study.sc, {
          gene: items[0].gene
        }), shortid(k)) : esc(shortid(k))) + ' · ' + esc(items[0].gene) + '<table><thead><tr><th>Population</th><th>Mean</th></tr></thead><tbody>' + items.map(t => '<tr><td>' + esc(t.population) + '</td><td>' + value(t.mean) + '</td></tr>').join('') + '</tbody></table></div>';
      }).join('');
    }
    const keys = Object.keys(data[0]);
    return '<div class="scroll37"><table><thead><tr>' + keys.map(k => '<th>' + esc(k.replaceAll('_', ' ')) + '</th>').join('') + '</tr></thead><tbody>' + data.slice(0, 12).map(t => '<tr>' + keys.map(k => '<td>' + value(t[k]) + '</td>').join('') + '</tr>').join('') + '</tbody></table></div>';
  }
  async function run(question, scope, plan) {
    if (busy || !question) return;
    busy = true;
    node('run').disabled = mode.disabled = true;
    const card = el('article', '<strong>' + esc(question) + '</strong><div role="status">Querying HiMOHub…</div>'),
      o = card.lastChild;
    hist.append(card);
    if (hist.children.length > 10) hist.firstElementChild.remove();
    scroll.scrollTop = scroll.scrollHeight;
    let data;
    try {
      await catalog69();
      if (scope === 'study') {
        if (!cat || !products31) throw Error('Loading the study catalogue. Please retry in a moment.');
        await ask31(o, question, () => true, ans => {
          o.innerHTML = ans.slice(0, 8).map(t => {
            const r = cat.byId[t.idx];
            const links = [link(t.url, 'Open study')];
            if (r.sc != null) links.push(link(studyURL(r.sc, {
              tab: 'markerplots'
            }), 'Markers'), link(studyURL(r.sc, {
              tab: 'networks'
            }), 'Networks'));
            return '<div class="unit37"><h3>' + esc(shortid(t.project)) + ' · ' + esc(t.assay) + '</h3><b>' + esc(t.scope) + '</b><p>' + esc(t.details) + '</p>' + links.join('') + '</div>';
          }).join('') + (ans.length > 8 ? link(ur('/research', {
            mode: 'study',
            q: question
          }), 'See all ' + fmt(ans.length) + ' projects') : '');
        });
        // Keep previous answers independent of page-wide selectors.
        o.querySelectorAll('[id]').forEach(n => n.removeAttribute('id'));
      } else if (scope === 'atlas') {
        data = await api('intent', {
          q: query37(question)
        });
        o.innerHTML = '<h3>' + esc(data.title) + '</h3>' + rows(data.rows || []) + link(data.url, 'Open analysis');
      } else {
        const r = await fetch(plan ? '/api/replay29' : '/api/agent29', {
          method: 'POST',
          headers: {
            'Content-Type': 'application/json'
          },
          body: JSON.stringify(plan ? {
            plan
          } : {
            question,
            mode: scope
          })
        });
        if (!r.ok) throw Error('Research service returned HTTP ' + r.status + '. Try a study or atlas lookup.');
        data = await r.json();
        if (data.error || !data.results?.length) {
          o.textContent = 'No verified result for this question. Try a gene symbol or a study accession.';
        } else {
          o.innerHTML = '<p>' + esc(data.trace?.map(t => t.role).join(' → ') || data.mode) + '</p>' + data.results.map((t, j) => '<h4>' + esc(data.plan?.[j]?.tool) + ' · ' + esc(data.sources?.[j]) + '</h4>' + value(t)).join('');
          if (data.plan?.length) {
            const b = el('button', 'Recalculate');
            b.onclick = () => run(question, scope, data.plan);
            o.append(b);
          }
        }
      }
      if (data) {
        const b = el('button', 'Download JSON');
        b.onclick = () => dl('HiMOAgent.json', JSON.stringify(data, null, 2), 'application/json');
        o.append(b);
      }
    } catch (err) {
      (o.querySelector('.state65') || o).textContent = err.message || 'The query did not finish.';
    } finally {
      busy = false;
      node('run').disabled = mode.disabled = false;
      scroll.scrollTop += card.getBoundingClientRect().top - scroll.getBoundingClientRect().top - 12;
    }
  }
  form.onsubmit = ev => {
    ev.preventDefault();
    sync();
    if (mode.value === 'research') chat.send();else run(q.value.trim(), mode.value);
  };
})();
;
(() => {
  const head = document.querySelector('header.hd'),
    panel = document.getElementById('panel37'),
    agent = document.getElementById('open37');
  const dock = agent.cloneNode(true);
  dock.id = 'dock37';
  dock.hidden = true;
  document.body.append(dock);
  let onScreen = true;
  const update = () => {
    dock.hidden = onScreen || !panel.hidden;
  };
  new IntersectionObserver(([v]) => {
    onScreen = v.isIntersecting;
    update();
  }).observe(head);
  new MutationObserver(update).observe(panel, {
    attributes: true,
    attributeFilter: ['hidden']
  });
  dock.onclick = () => agent.click();
})();
