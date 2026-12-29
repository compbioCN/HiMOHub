(function () {
  'use strict';

  const enc = encodeURIComponent;
  const esc = x => String(x ?? '').replace(/[&<>"']/g, c => ({
    '&': '&amp;',
    '<': '&lt;',
    '>': '&gt;',
    '"': '&quot;',
    "'": '&#39;'
  })[c]);
  const fmt = (x, n = 3) => x == null ? '—' : x === 0 ? '0' : Math.abs(x) < .001 || Math.abs(x) > 1e4 ? x.toExponential(2) : x.toFixed(n);
  const count = n => Number(n).toLocaleString('en-US');
  const option = (v, t, chosen) => '<option value="' + esc(v) + '"' + (String(v) === String(chosen) ? ' selected' : '') + '>' + esc(t) + '</option>';
  const label = (name, title, opt, wide = false) => '<label' + (wide ? ' class="ex-wide"' : '') + '>' + esc(title) + '<select name="' + name + '">' + opt + '</select></label>';
  const input = (name, title, value, placeholder, list = '') => '<label>' + esc(title) + '<input name="' + name + '" type="text" maxlength="120" value="' + esc(value) + '" placeholder="' + esc(placeholder) + '" ' + list + '></label>';
  const short = (t, k = 22) => String(t).length > k ? String(t).slice(0, k - 1) + '…' : String(t);
  const title = t => String(t).replace(/^(HALLMARK|GOBP|GOCC|GOMF|KEGG)_/, '').replace(/_/g, ' ');
  const geneLink = g => '<a href="/gene?gene=' + enc(g) + '">' + esc(g) + '</a>';
  const small = (r, k) => r.groups.find(g => g.index === r[k]);
  const form = body => '<form class="ex-filter">' + body + '<button type="submit" class="ex-go">Apply</button><button type="button" data-reset="1">Reset</button></form>';
  const stat = (name, v) => '<div class="ex-stat"><span>' + esc(name) + '</span><b>' + esc(v) + '</b></div>';
  const more = text => '<details><summary>Methods and sources</summary><p>' + text + '</p></details>';
  const svg = (w, h, text, body) => '<svg role="img" aria-label="' + esc(text) + '" xmlns="http://www.w3.org/2000/svg" viewBox="0 0 ' + w + ' ' + h + '" font-family="Arial" font-size="13" fill="#000">' + body + '</svg>';
  const txt = (x, y, t, align = 'start', attrs = '') => '<text x="' + x + '" y="' + y + '" text-anchor="' + align + '" ' + attrs + '>' + esc(t) + '</text>';
  const line = (x, y, X, Y, stroke = '#22374c', width = 1) => '<line x1="' + x + '" y1="' + y + '" x2="' + X + '" y2="' + Y + '" stroke="' + stroke + '" stroke-width="' + width + '"/>';
  const path = (d, c, w = 1.8) => '<path d="' + d + '" fill="none" stroke="' + c + '" stroke-width="' + w + '"/>';
  const panel = (name, chart) => '<div><div class="ex-toolbar"><h3>' + esc(name) + '</h3><button class="ex-svg" type="button" data-svg="' + esc(name) + '">SVG</button></div><div class="ex-plot">' + chart + '</div></div>';
  const dl = (params, what, name) => {
    const u = new URLSearchParams(params);
    u.set('export', what);
    return '<a href="/api/extra30/download?' + esc(u) + '">' + esc(name) + '</a>';
  };
  const link = (url, t) => '<a href="' + url + '" target="_blank" rel="noopener noreferrer">' + esc(t) + '</a>';
  const dots = (t, c = '#215983') => '<span style="background:' + c + '" class="ex-cinline"></span>' + esc(t);
  function heat(r, mode) {
    const h = r.heat;
    if (!h?.rows.length) return '';
    const bubble = mode === 'cci',
      rows = h.rows,
      cols = h.columns;
    const mx = Math.max(0.00001, ...h.values.flat().map(x => Math.abs(x ?? 0))),
      n = cols.length;
    const pos = mode === 'tf';
    const range = mode === 'gsea' ? 1 : mx;
    const base = 235,
      step = Math.min(33, 325 / n),
      height = 164 + 23 * rows.length,
      top = 119;
    let a = '';
    cols.forEach((c, j) => {
      const x = base + (j + .5) * step;
      a += '<g ' + (bubble ? 'data-receiver' : 'data-label') + '="' + c.index + '"><title>' + esc(c.label) + '</title>' + txt(x, top - 6, short(c.label, 17), 'start', 'transform="rotate(-50 ' + x + ' ' + (top - 6) + ')" font-size="12"') + '</g>';
    });
    rows.forEach((t, k) => {
      const y = top + k * 23;
      const name = mode === 'gsea' ? title(t.name) : t.name;
      a += '<g ' + (mode === 'gsea' ? 'data-set="' + t.index + '"' : '') + '><title>' + esc(t.name) + '</title>' + txt(base - 7, y + 15, short(name, 27), 'end', 'font-size="12"') + '</g>';
      cols.forEach((c, j) => {
        const v = h.values[j][k],
          x = base + j * step;
        const s = v == null ? '#dae2eb' : col(v, range);
        const tip = '<title>' + esc(c.label + ' · ' + name + ' · ' + fmt(v)) + '</title>';
        a += '<g ' + (bubble ? 'data-receiver' : 'data-label') + '="' + c.index + '" ' + (mode === 'gsea' && v != null ? 'data-set="' + t.index + '"' : '') + '>' + tip + '<rect x="' + x + '" y="' + y + '" width="' + (step - 1) + '" height="22" fill="' + (bubble ? '#f3f7fb' : s) + '"/>';
        if (bubble && v > 0) a += '<circle cx="' + (x + (step - 1) / 2) + '" cy="' + (y + 11) + '" r="' + Math.sqrt(v / range) * 9.6 + '" fill="#276D9F"/>';
        a += '</g>';
      });
    });
    if (n) a += window.plotFrame61.svg(base, top, n * step - 1, rows.length * 23 - 1);
    const bottom = height - 20;
    const scale = mode === 'gsea' ? 'Enrichment score' : bubble ? 'Mean expression (geometric)' : pos ? '−log10(BH q)' : 'Signed activity';
    a += txt(base - 8, bottom + 4, scale, 'end');
    if (bubble) {
      for (let j = 0; j < 3; j++) {
        const y = [.1, .5, 1][j],
          x = base + 16 + j * 87;
        a += '<circle cx="' + x + '" cy="' + bottom + '" r="' + Math.sqrt(y) * 9.6 + '" fill="#276D9F"/>' + txt(x + 14, bottom + 5, fmt(y * range, 2));
      }
    } else {
      const lo = pos ? 0 : -range;
      for (let j = 0; j <= 75; j++) a += '<rect x="' + (base + j * 3) + '" y="' + (bottom - 13) + '" width="3.2" height="12" fill="' + col(lo + (range - lo) * j / 75, range) + '"/>';
      a += txt(base, bottom + 14, fmt(lo, 2), 'middle') + txt(base + 114, bottom + 14, fmt((lo + range) / 2, 2), 'middle') + txt(base + 228, bottom + 14, fmt(range, 2), 'middle');
    }
    return svg(606, height, scale, a);
  }
  function col(v, range) {
    const q = Math.pow(Math.min(1, Math.abs(v) / range), .72);
    return 'rgb(' + (v < 0 ? [39, 109, 159] : [224, 95, 72]).map(n => Math.round(247 + (n - 247) * q)).join(',') + ')';
  }
  function curve(r) {
    const d = r.detail,
      k = d.hits.length,
      n = d.total,
      diff = 1 / (n - k);
    let value = 0,
      prev = 0,
      pts = [[0, 0]];
    d.hits.forEach(t => {
      value -= (t - prev) * diff;
      pts.push([t, value]);
      value += 1 / k;
      pts.push([t + 1, value]);
      prev = t + 1;
    });
    pts.push([n, 0]);
    const lo = Math.min(-.01, ...pts.map(a => a[1])),
      hi = Math.max(.01, ...pts.map(a => a[1]));
    const x = t => 61 + 471 * t / n,
      y = t => 186 - 154 * (t - lo) / (hi - lo);
    let a = '';
    for (let j = 0; j < 5; j++) {
      const v = lo + (hi - lo) * j / 4;
      a += line(61, y(v), 532, y(v), '#d6e3eb') + txt(54, y(v) + 4, fmt(v, 2), 'end');
    }
    a += window.plotFrame61.svg(61, 27, 471, 192) + line(61, y(0), 532, y(0));
    const stat = r.rows.find(e => e.index === d.index);
    a += path('M' + pts.map(p => x(p[0]) + ',' + y(p[1])).join(' L'), stat.es > 0 ? '#E05F48' : '#276D9F', 2.4);
    a += '<line x1="' + x(d.peak) + '" x2="' + x(d.peak) + '" y1="27" y2="218" stroke="#172334" stroke-dasharray="4,4"/>';
    for (const t of d.hits) a += line(x(t), 197, x(t), 218, '#173f65', .9);
    a += line(61, 194, 532, 194) + txt(61, 237, '1') + txt(532, 237, count(n), 'end') + txt(297, 243, 'Gene rank', 'middle') + txt(14, 112, 'Running ES', 'middle', 'transform="rotate(-90 14 112)"');
    a += txt(60, 16, 'ES ' + fmt(stat.es) + '      NES ' + fmt(stat.nes) + '      BH q ' + fmt(stat.q) + '      ' + count(k) + ' genes');
    return svg(550, 254, d.name, a);
  }
  function network(r) {
    const n = r.groups.length;
    const ix = r.groups.findIndex(v => v.index === r.sender),
      b = r.groups.findIndex(v => v.index === r.receiver);
    let links = r.matrix[ix].map((v, j) => ({
      v,
      j
    })).sort((a, b) => b.v - a.v);
    const ids = Array.from(new Set([ix, b, ...links.filter(x => x.v > 0).map(x => x.j)])).slice(0, 14);
    const initial = -Math.PI / 2;
    const xy = ids.map((_, j) => [275 + 140 * Math.cos(initial + 2 * Math.PI * j / ids.length), 193 + 140 * Math.sin(initial + 2 * Math.PI * j / ids.length)]);
    const x = xy[0][0],
      y = xy[0][1],
      mx = Math.max(...r.matrix[ix], 1);
    let a = '<circle cx="16" cy="17" r="7" fill="white" stroke="#163357" stroke-width="3"/>' + txt(30, 21, 'Sender') + '<circle cx="452" cy="17" r="7" fill="white" stroke="#CE492A" stroke-width="3"/>' + txt(466, 21, 'Receiver');
    ids.forEach((k, j) => {
      const [X, Y] = xy[j],
        v = r.matrix[ix][k],
        c = k === b ? '#E05F48' : '#276D9F';
      if (!v) return;
      const width = 1 + 7 * Math.sqrt(v / mx);
      if (k === ix) {
        a += path('M' + (X - 9) + ' ' + Y + ' c-30 -22 46 -22 18 0', c, width * .65);
        return;
      }
      const dx = X - 275,
        dy = Y - 193;
      const xx = X - dx * .11,
        yy = Y - dy * .11;
      a += '<g data-receiver="' + r.groups[k].index + '"><title>' + esc(r.groups[k].label + ' · ' + v + ' pairs') + '</title>' + path('M' + x + ' ' + y + ' Q275 193 ' + xx + ' ' + yy, c, width) + '<path d="M' + xx + ' ' + yy + ' l' + (-dx * .08 + dy * .04) + ' ' + (-dy * .08 - dx * .04) + ' l' + -dy * .08 + ' ' + dx * .08 + ' Z" fill="' + c + '"/></g>';
    });
    ids.forEach((k, j) => {
      const [X, Y] = xy[j],
        v = r.matrix[ix][k];
      const a1 = X < 258 ? 'end' : X > 292 ? 'start' : 'middle';
      const a2 = a1 === 'end' ? -16 : a1 === 'start' ? 16 : 0;
      const base = a2 === 0 ? Y > 193 ? Y + 27 : 13 : Y + 4;
      a += '<g data-receiver="' + r.groups[k].index + '"><title>' + esc(r.groups[k].label) + '</title>' + '<circle data-node113="' + r.groups[k].index + '" cx="' + X + '" cy="' + Y + '" r="12.5" fill="' + esc(HimoPalette.get(r.groups[k].label) || HimoPalette.cat(k, r.groups[k].label)) + '" stroke="' + (k === ix ? '#163357' : k === b ? '#CE492A' : '#FFFFFF') + '" stroke-width="' + (k === ix || k === b ? 3 : 1) + '"/>' + (k === ix && k === b ? '<circle cx="' + X + '" cy="' + Y + '" r="9.5" fill="none" stroke="#CE492A" stroke-width="2"/>' : '') + txt(X + a2, base, short(r.groups[k].label, 16), a1, 'font-size="12"') + txt(X + a2, base + 14, count(v), a1, 'font-weight="bold" font-size="12"') + '</g>';
    });
    return svg(550, 385, 'Outgoing ligand–receptor pairs', a);
  }
  function kmPlot(km, ipf, follow) {
    const end = ipf ? Math.ceil(follow) : 12.3,
      delta = ipf ? 1 : 2;
    const x = t => 63 + t / end * 500,
      y = p => 254 - p * 225;
    let a = txt(14, 142, ipf ? 'Transplant-free probability' : 'Relapse-free probability', 'middle', 'transform="rotate(-90 14 142)"');
    for (let j = 0; j <= 4; j++) a += (j ? line(63, y(j / 4), 563, y(j / 4), '#d3e0ea') : '') + txt(55, y(j / 4) + 4, (j / 4).toFixed(2), 'end');
    a += window.plotFrame61.svg(63, 23, 500, 231) + txt(306, 297, ipf ? 'Follow-up (years)' : 'Remission duration (years)', 'middle');
    for (let t = 0; t <= end; t += delta) a += txt(x(t), 275, t, 'middle') + line(x(t), 254, x(t), 260);
    a += txt(63, 323, 'At risk');
    [km.lower, km.upper].forEach((g, j) => {
      const c = ['#276D9F', '#E05F48'][j];
      let b = 'M63 29';
      for (const z of g.rows) {
        b += ' H' + x(z.years) + ' V' + y(z.probability);
        if (z.censored) a += line(x(z.years), y(z.probability) - 5, x(z.years), y(z.probability) + 5, c, 2);
      }
      a += path(b, c, 2.6);
      a += line(22, 343 + j * 21, 41, 343 + j * 21, c, 3);
      for (let t = 0; t <= end; t += delta) {
        const row = g.rows.find(z => z.years >= t);
        a += txt(x(t), 347 + j * 21, row ? row.risk : 0, 'middle');
      }
    });
    a += txt(60, 16, 'Log-rank P ' + fmt(km.p) + '      BH q ' + fmt(km.q));
    return svg(600, 383, ipf ? 'Time to transplant or death' : 'Time to UC relapse', a);
  }
  function clinical(r, params) {
    const ipf = r.study !== 'GSE169360',
      study = 'https://www.ncbi.nlm.nih.gov/geo/query/acc.cgi?acc=' + r.study;
    let a = '<h2>' + (ipf ? 'Transplant-free survival' : 'Relapse-free survival') + '</h2><div class="ex-intro"><span>' + link(study, r.study) + ' &nbsp; ' + (ipf ? 'Idiopathic pulmonary fibrosis · PBMC microarray' : 'Ulcerative colitis · Mucosal RNA-seq') + ' · ' + r.people + ' participants · ' + r.events + (ipf ? ' events (death or lung transplant)' : ' relapses') + '</span></div>';
    const options = r.cohorts.map(st => option(st.study, st.study + ' · ' + (st.study === 'GSE169360' ? 'Ulcerative colitis' : 'Idiopathic pulmonary fibrosis') + ' · n = ' + st.people, r.study)).join('');
    a += form(label('cohort', 'Outcome cohort', options, true) + input('gene', 'Gene symbol', r.gene, 'S100A8', 'list="ex30-symbols" autocomplete="off"') + '<datalist id="ex30-symbols"></datalist>');
    const z = r.result;
    const other = '<h3>' + esc(r.gene) + ' across outcome cohorts</h3><div class="ex-table"><table><thead><tr><th>Cohort</th><th>Endpoint</th><th>Events / n</th><th>HR per SD</th><th>95% CI</th><th>Wald P</th><th>BH q</th></tr></thead><tbody>' + r.cohorts.map(o => {
      const v = o.cox;
      return '<tr' + (o.study === r.study ? ' class="ex-on"' : '') + '><td><button class="ex-link" data-cohort="' + o.study + '" type="button">' + o.study + '</button></td><td>' + esc(o.endpoint) + '</td><td>' + o.events + ' / ' + o.people + '</td>' + (v ? '<td>' + fmt(v.hr, 2) + '</td><td>' + fmt(v.low, 2) + ' to ' + fmt(v.high, 2) + '</td><td>' + fmt(v.p) + '</td><td>' + fmt(v.q) + '</td>' : '<td colspan="4">' + (o.measured ? 'Unstable estimate' : 'Gene unavailable') + '</td>') + '</tr>';
    }).join('') + '</tbody></table></div>';
    if (!z) {
      a += '<p>No measurement for <b>' + esc(r.gene) + '</b> in this cohort. Select one of the ' + count(r.genes) + ' measured genes.</p>';
      return a + '<div class="ex-linkrow">' + r.matches.map(g => '<a href="/survival?cohort=' + r.study + '&amp;gene=' + enc(g) + '">' + esc(g) + '</a>').join(' ') + '</div>' + other;
    }
    const c = z.cox,
      k = z.km;
    a += '<div class="ex-toolbar"><h3>' + esc(z.gene) + '</h3>' + dl(params, 'results', 'Download estimates and curve data (TSV)') + '</div><div class="ex-duo ex-km"><div>';
    if (k) a += '<div class="ex-linkrow"><span>' + dots('At or below median (n = ' + k.lower.n + ')') + '</span><span>' + dots('Above median (n = ' + k.upper.n + ')', '#E05F48') + '</span></div>' + panel('Kaplan–Meier curves', kmPlot(k, ipf, r.followup)) + '<div class="ex-mini">Vertical ticks indicate censoring.</div>';else a += '<p>Median split unavailable. One group has fewer than five participants.</p>';
    a += '</div><div><h3>Continuous expression</h3>';
    if (c) a += stat('Hazard ratio per SD', fmt(c.hr, 2)) + stat('95% CI', fmt(c.low, 2) + ' to ' + fmt(c.high, 2)) + stat('Wald P', fmt(c.p)) + stat('BH q', fmt(c.q));else a += '<p>A stable continuous Cox estimate was unavailable.</p>';
    a += stat('Median expression', fmt(z.median));
    if (k) a += stat('Events at or below median', k.lower.events + ' / ' + k.lower.n) + stat('Events above median', k.upper.events + ' / ' + k.upper.n);
    a += '<p>Each model uses the selected bulk cohort and its own expression scale. The median cut point is specific to this cohort.</p>' + geneLink(z.gene) + ' in the single-cell atlas</div></div>';
    const prep = ipf ? (r.study === 'GSE27957' ? 'Expression uses processed log₂ U133 probe summaries of the exon array. We combined repeated probe IDs by their median and mapped unique GPL570 gene symbols.' : 'The processed GPL6480 matrix was restricted to 75 IPF participants. Controls were excluded before survival analysis.') + ' We summarized probes by gene median. Death or lung transplantation was the event. ' : 'We used the study’s processed expression matrix and recorded remission durations. Participants with unknown outcomes, active disease and controls were excluded. Relapse was the event. ';
    return a + other + more(prep + 'Other follow-up was right-censored. The unadjusted Cox model used a population SD and Efron ties. The Kaplan–Meier comparison used a two-sided log-rank test. Benjamini–Hochberg adjustment covered ' + count(r.cox_tests) + ' estimable Cox models and ' + count(r.km_tests) + ' eligible median splits separately in this study. The analysis is exploratory. ' + link(ipf ? 'https://pubmed.ncbi.nlm.nih.gov/24089408/' : 'https://doi.org/10.1007/s10142-023-01099-9', 'Original study'));
  }
  const MSIG = link('https://www.gsea-msigdb.org/gsea/msigdb/human/collections.jsp', 'MSigDB Human 2025.1');
  const TF = link('https://saezlab.github.io/dorothea/reference/dorothea_hs.html', 'DoRothEA');
  const LIANA = link('https://github.com/saezlab/liana-py', 'LIANA');
  const rankDesc = 'Each group is compared with all other retained profiles in this study. Ranked genes have ≥5 measured profiles and ≥80% coverage on both sides, nonzero variance and ≥3 detections or 0.05% of profiles, whichever is larger. Mean log-expression differences are divided by the square root of study variance plus 0.02. These gene-set statistics describe profile groups. They do not test clinical effects across donors. ';
  const methods = {
    gsea: rankDesc + 'Classic unweighted GSEA uses sets of 15–500 genes present in the ranking, up to half of the ranked genes. Positive ES indicates enrichment near the top of the ranking. NES divides ES by the expected absolute score under the asymptotic two-sample Kolmogorov null. Two-sided P values use the finite-size adjusted asymptotic Kolmogorov approximation. BH adjustment is within group and collection. Leading-edge genes extend from the enriched end to the peak deviation. ' + MSIG,
    tf: rankDesc + 'A one-sided hypergeometric test checks overlap with the top 200 positive genes, capped at one tenth of the rank list. Each transcription factor needs ≥5 ranked targets in the A/B confidence tiers. BH adjustment is within group. A separate signed activity score uses a regression on signed target weights and requires ≥10 profiles per side with adequate target coverage. Signed activity is unavailable for groups that fail these criteria. ' + TF,
    cci: 'The ' + LIANA + ' 2.1.2 human consensus resource provided 4,587 ligand–receptor pairs mapped to this atlas. Every subunit needs ≥5 measured profiles and ≥80% coverage in its group. All subunits must be detected in ≥2 profiles and ≥10% of measured profiles. The limiting subunit determines the mean for complexes joined by underscores. Each score is the geometric mean of sender ligand and receiver receptor expression on the log1p per 10,000 scale. P is the exact proportion of eligible ordered group pairs with equal or higher expression-product scores for the same interaction. We compare within-group and between-group pairs separately. This competitive null assumes exchangeable group labels. BH adjustment includes all measured interactions for the selected sender and receiver. Co-expression prioritizes candidates and cannot establish signaling or spatial proximity.'
  };
  function controls(r, p) {
    const t = r.tab;
    const opt = (name, text, v) => label(name, text, r.groups.map(a => option(a.index, r.group === 'local' ? a.label : a.label + ' (' + count(a.n) + ')', v)).join(''), true);
    let h = label('group', 'Annotation', [['lineage', 'Major type'], ['subtype', 'Subtype'], ['local', 'Project cell type']].map(a => option(a[0], a[1], r.group)).join(''));
    if (t === 'cci') h += opt('sender', 'Sender', r.sender) + opt('receiver', 'Receiver', r.receiver) + input('q', 'Ligand or receptor', p.get('q'), 'e.g. CXCL');else {
      h += opt('label', 'Profile group', r.label);
      if (t === 'gsea') h += label('family', 'Collection', r.families.map(x => option(x, x, r.family)).join('')) + label('direction', 'Direction', [['both', 'Both'], ['up', 'Positive ES'], ['down', 'Negative ES']].map(x => option(x[0], x[1], p.get('direction'))).join('')) + input('q', 'Gene set', p.get('q'), 'e.g. interferon');else h += label('sort', 'Sort by', option('p', 'Target enrichment', p.get('sort')) + option('score', 'Absolute activity', p.get('sort'))) + input('q', 'Transcription factor', p.get('q'), 'e.g. STAT1');
    }
    return form(h);
  }
  function studyView(r, p) {
    const tab = r.tab;
    let a = controls(r, p);
    if (!r.groups.length) return a + '<p class="ex-empty">No eligible comparisons in this annotation. Choose another annotation.</p>' + more(methods[tab]);
    const smallGroup = tab === 'cci' ? Math.min(small(r, 'sender').n, small(r, 'receiver').n) : Math.min(small(r, 'label').n, r.profiles - small(r, 'label').n);
    if (smallGroup < 10) a += '<p class="ex-notice">Only ' + smallGroup + ' profiles in one group. This comparison has limited support.</p>';
    if (tab === 'cci') {
      a += '<div class="ex-toolbar"><h3>' + esc(small(r, 'sender').label) + ' → ' + esc(small(r, 'receiver').label) + '</h3><div class="ex-linkrow">' + dl(p, 'counts', 'Pair counts (TSV)') + (r.total ? dl(p, 'results', 'Interaction scores (TSV)') : '') + '</div></div>';
      a += '<p class="ex-mini">' + count(r.total) + ' co-expressed pairs' + (p.get('q') ? ' matching this filter' : ' from ' + count(r.tested) + ' measured pairs') + '.</p>';
      a += '<div class="ex-duo">' + panel('Outgoing pair counts', network(r)) + (r.total ? panel('Ligand–receptor expression', heat(r, 'cci')) : '<div class="ex-empty">No pairs above the expression thresholds in this selection.</div>') + '</div>';
      a += '<div class="mapCounts44" style="--matrixw:' + Math.max(500, 232 + r.groups.length * (r.groups.length > 24 ? 17 : 22)) + 'px"><p>Co-expression by cell group · physical contacts unmeasured</p>' + panel('Pair counts by sender and receiver', countsMap44(r)) + '</div>';
    } else if (r.total) {
      const g = small(r, 'label');
      if (tab === 'gsea') {
        const z = r.detail;
        a += '<div class="ex-toolbar"><h3>' + esc(g.label) + ' · ' + count(r.total) + ' of ' + count(r.tests) + ' gene sets</h3><div class="ex-linkrow">' + dl(p, 'results', 'Gene sets (TSV)') + dl(p, 'leading', 'Leading edge (TSV)') + '</div></div>';
        a += '<div class="ex-duo">' + panel('Enrichment by group', heat(r, 'gsea')) + '<div>' + panel('Running enrichment', curve(r)) + '<h4>' + esc(title(z.name)) + '</h4>';
        a += '<p class="ex-mini">' + count(z.leading.length) + ' leading-edge genes</p><div class="ex-genes">' + z.leading.slice(0, 14).map(geneLink).join('') + '</div>' + (z.leading.length > 14 ? '<details><summary>All leading-edge genes</summary><div class="ex-genes">' + z.leading.map(geneLink).join('') + '</div></details>' : '') + '</div></div>';
      } else {
        const signed = p.get('sort') === 'score';
        a += '<div class="ex-toolbar"><h3>' + esc(g.label) + ' · ' + r.total + ' regulators</h3>' + dl(p, 'results', 'Target enrichment and activity (TSV)') + '</div>';
        const z = r.rows[0];
        a += '<div class="ex-duo">' + panel(signed ? 'Signed activity' : 'Target enrichment', heat(r, signed ? 'score' : 'tf')) + '<div><h3>' + esc(z.name) + ' targets</h3>' + stat('Profiles in group', count(g.n)) + stat('Ranked genes', count(r.background)) + stat('Positive list', count(r.top)) + stat('Overlap', z.hits + ' / ' + z.targets) + stat('BH q', fmt(z.q)) + stat('Signed activity', fmt(z.score)) + '<div class="ex-genes">' + z.overlap.split(' ').filter(Boolean).map(g => '<span>' + esc(g[0]) + geneLink(g.slice(1)) + '</span>').join('') + '</div><p class="ex-mini">Signs denote the direction of each regulatory edge. Blank activity scores indicate insufficient support.</p></div></div>';
      }
    } else a += '<p class="ex-empty">No matching results. Try a different filter or annotation.</p>';
    if (tab === "gsea" && r.detail) a += '<div class="ex-toolbar"><button type="button" data-mapset="' + r.detail.index + '">Map gene set on UMAP</button><span>' + esc(title(r.detail.name)) + '</span></div><div class="ex-map"></div>';
    if (r.total) a += '<div class="ex-rows"></div>';
    return a + more(methods[tab]);
  }
  function page(container, r, start) {
    const t = r.tab;
    const columns = t === 'cci' ? ['ligand', 'receptor', 'sender_mean', 'receiver_mean', 'score', 'eligible_group_pairs', 'p', 'q'] : t === 'tf' ? ['name', 'hits', 'score', 'p', 'q', 'overlap'] : ['name', 'k', 'es', 'nes', 'p', 'q'];
    const sort = container.dataset.sort,
      desc = container.dataset.desc === '1',
      ordered = sort ? [...r.rows].sort((a, b) => {
        if (a[sort] == null) return b[sort] == null ? 0 : 1;
        if (b[sort] == null) return -1;
        const cmp = typeof a[sort] === 'number' ? a[sort] - b[sort] : String(a[sort]).localeCompare(String(b[sort]));
        return desc ? -cmp : cmp;
      }) : r.rows;
    const items = ordered.slice(start, start + 12);
    const heads = t === 'cci' ? ['Ligand', 'Receptor', 'Ligand mean', 'Receptor mean', 'Score', 'Group pairs', 'P', 'BH q'] : t === 'tf' ? ['Factor', 'Overlap', 'Signed activity', 'P', 'BH q', 'Signed targets among top genes'] : ['Gene set', 'Genes', 'ES', 'NES', 'P', 'BH q'];
    const linkGenes = x => x.split('_').map(geneLink).join(' + ');
    let h = '<div class="ex-toolbar"><b>' + count(start + 1) + '–' + count(start + items.length) + ' of ' + count(r.total) + '</b><div class="ex-pager"><button type="button" data-page="' + (start - 12) + '" ' + (start === 0 ? 'disabled' : '') + '>Previous</button><button type="button" data-page="' + (start + 12) + '" ' + (start + 12 >= r.total ? 'disabled' : '') + '>Next</button></div></div>';
    h += '<div class="ex-table"><table><thead><tr>' + heads.map((v, j) => '<th><button type="button" class="ex-sort" data-sorting="' + columns[j] + '" title="Sort by ' + v + '">' + v + (sort === columns[j] ? desc ? ' ↓' : ' ↑' : '') + '</button></th>').join('') + '</tr></thead><tbody>';
    for (const z of items) {
      let cells = [];
      if (t === 'cci') cells = [linkGenes(z.ligand), linkGenes(z.receptor), fmt(z.sender_mean), fmt(z.receiver_mean), fmt(z.score), count(z.eligible_group_pairs), fmt(z.p), fmt(z.q)];
      if (t === 'gsea') cells = ['<button type="button" data-set="' + z.index + '" class="ex-link">' + esc(title(z.name)) + '</button>', z.k, fmt(z.es), fmt(z.nes), fmt(z.p), fmt(z.q)];
      if (t === 'tf') cells = ['<button type="button" class="ex-link" data-factor="' + esc(z.name) + '">' + esc(z.name) + '</button>', z.hits + ' / ' + z.targets, fmt(z.score), fmt(z.p), fmt(z.q), esc(z.overlap) || '—'];
      h += '<tr' + (r.detail?.index === z.index ? ' class="ex-on"' : '') + '>' + cells.map((v, k) => '<td' + (k === 0 && t === 'gsea' || k === 5 && t === 'tf' ? ' class="ex-wrap"' : '') + '>' + v + '</td>').join('') + '</tr>';
    }
    container.innerHTML = h + '</tbody></table></div>';
  }
  const pages = new WeakMap();
  window.extra30 = async function (root, params) {
    const src = new URLSearchParams(params),
      tab = src.get('tab') || (location.pathname === '/survival' ? 'survival' : 'gsea'),
      id = src.get('id');
    const cl = tab === 'survival';
    const box = document.createElement('section');
    box.className = 'ex30';
    root.replaceChildren(box);
    pages.set(root, box);
    let symbols = {},
      request = 0,
      query,
      r;
    function base() {
      return cl ? new URLSearchParams({
        tab
      }) : new URLSearchParams({
        id,
        tab
      });
    }
    const initial = base();
    const allowed = cl ? ['gene', 'cohort'] : tab === 'cci' ? ['group', 'sender', 'receiver', 'q'] : tab === 'gsea' ? ['group', 'label', 'family', 'direction', 'set', 'q'] : ['group', 'label', 'sort', 'q'];
    for (const k of allowed) if (src.get(k)) initial.set(k, src.get(k));
    async function run(p, update = true) {
      const seq = ++request;
      query = p;
      box.setAttribute('aria-busy', 'true');
      if (!box.childElementCount) box.innerHTML = '<p>Loading study results…</p>';
      try {
        const response = await fetch('/api/extra30?' + p);
        const z = await response.json();
        if (seq !== request || pages.get(root) !== box) return;
        if (!response.ok || z.error) throw Error(z.error || 'The lookup did not complete.');
        r = z;
        if (!cl && r.group === 'local') {
          r.groups = r.groups.map(clusterLabels65.group);
          if (r.heat?.columns) r.heat.columns = r.heat.columns.map(clusterLabels65.group);
        }
        if (!cl) {
          p.set('group', r.group);
          for (const key of ['label', 'sender', 'receiver', 'family']) if (r[key] != null) p.set(key, r[key]);
        } else p.set('gene', r.gene);
        if (update) {
          const url = new URL(location.href);
          for (const key of [...allowed, 'tab', 'id']) url.searchParams.delete(key);
          p.forEach((v, k) => {
            if (v !== '' && !(cl && k === 'tab' && location.pathname === '/survival')) url.searchParams.set(k, v);
          });
          history.replaceState(null, '', url);
        }
        box.innerHTML = cl ? clinical(r, p) : studyView(r, p);
        if (r.rows?.length) page(box.querySelector('.ex-rows'), r, 0);
        if (cl) {
          if (!symbols[r.study]) symbols[r.study] = fetch('/api/extra30?tab=survival&list=1&cohort=' + r.study).then(a => a.json()).then(z => z.symbols);
          const inp = box.querySelector('input[name="gene"]'),
            list = box.querySelector('datalist');
          inp.addEventListener('input', async () => {
            const genes = await symbols[r.study],
              q = inp.value.trim().toUpperCase();
            list.innerHTML = genes.filter(g => g.startsWith(q)).slice(0, 40).map(g => '<option value="' + esc(g) + '"></option>').join('');
          });
        }
      } catch (e) {
        if (seq === request) box.innerHTML = '<p class="ex-notice">' + esc(e.message) + '</p><button type="button" data-reset="1">Reset</button>';
      } finally {
        if (seq === request) box.removeAttribute('aria-busy');
      }
    }
    const fromForm = f => {
      const p = base();
      new FormData(f).forEach((v, k) => {
        if (String(v).trim()) p.set(k, String(v).trim());
      });
      return p;
    };
    box.addEventListener('submit', evt => {
      evt.preventDefault();
      run(fromForm(evt.target));
    });
    box.addEventListener('change', evt => {
      const input = evt.target;
      if (input.tagName !== 'SELECT') return;
      const p = fromForm(input.form);
      if (input.name === 'group') {
        for (const k of ['label', 'sender', 'receiver']) p.delete(k);
      }
      run(p);
    });
    box.addEventListener('click', async evt => {
      const sort = evt.target.closest('[data-sorting]');
      if (sort) {
        const holder = sort.closest('.ex-rows'),
          key = sort.dataset.sorting;
        holder.dataset.desc = holder.dataset.sort === key ? holder.dataset.desc === '1' ? '0' : '1' : ['p', 'q', 'name', 'ligand', 'receptor', 'overlap'].includes(key) ? '0' : '1';
        holder.dataset.sort = key;
        page(holder, r, 0);
        return;
      }
      const btn = evt.target.closest('[data-mapset]');
      if (btn) {
        const here = box.querySelector('.ex-map');
        if (here.childElementCount && !btn.disabled) {
          here.replaceChildren();
          btn.textContent = 'Map gene set on UMAP';
          return;
        }
        btn.disabled = true;
        btn.textContent = 'Scoring…';
        try {
          const resp = await fetch('/api/extra30?' + new URLSearchParams({
            id,
            tab: 'mapset',
            group: r.group,
            set: btn.dataset.mapset
          }));
          const d = await resp.json();
          if (!resp.ok || d.error) throw Error(d.error || 'Map unavailable');
          const out = document.createElement('div');
          here.replaceChildren(out);
          map30(out, d, null);
          here.insertAdjacentHTML('beforeend', '<p class="ex-mini">Mean log expression per 10,000 from ' + d.used + ' of ' + d.total + ' mapped genes measured throughout this study.</p>');
        } catch (err) {
          here.innerHTML = '<p class="ex-notice">' + esc(err.message) + '</p>';
        } finally {
          btn.disabled = false;
          btn.textContent = 'Close map';
        }
        return;
      }
      if (evt.target.closest('.ex-map')) return;
      const tr = evt.target.closest('[data-cohort],[data-set],[data-label],[data-page],[data-receiver],[data-reset],[data-factor],[data-svg]');
      if (!tr) return;
      const v = tr.dataset;
      if (v.reset) return run(base());
      if (v.page) return page(box.querySelector('.ex-rows'), r, Number(v.page));
      if (v.svg) {
        const figure = tr.parentElement.parentElement.querySelector('svg').cloneNode(true);
        figure.setAttribute('width', figure.viewBox.baseVal.width);
        figure.setAttribute('height', figure.viewBox.baseVal.height);
        const a = document.createElement('a');
        a.href = URL.createObjectURL(new Blob([new XMLSerializer().serializeToString(figure)], {
          type: 'image/svg+xml'
        }));
        a.download = 'HiMOHub_' + (cl ? r.study + '_' + r.gene : r.id) + '_' + v.svg.replace(/\W+/g, '_') + '.svg';
        a.click();
        setTimeout(() => URL.revokeObjectURL(a.href), 2000);
        return;
      }
      const p = new URLSearchParams(query);
      p.delete('set');
      if (v.label != null) p.set('label', v.label);
      if (v.set != null && (!v.label || String(r.label) === v.label || !['up', 'down'].includes(query.get('direction')))) p.set('set', v.set);
      if (v.sender != null) p.set('sender', v.sender);
      if (v.receiver != null) p.set('receiver', v.receiver);
      if (v.cohort) p.set('cohort', v.cohort);
      if (v.factor) p.set('q', v.factor);
      run(p);
    });
    return run(initial, false);
  };
})();
