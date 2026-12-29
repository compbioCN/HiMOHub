/* links258 */
'use strict';

const title47 = {
  ar105: 'Six months vs baseline · paired',
  ar291: 'Periodontitis · sensitivity analysis',
  ar798: 'RA vs OA',
  ar875: 'RA vs trauma',
  ar877: 'Crohn’s disease vs non-CD',
  ar429: 'Crohn’s disease vs non-IBD',
  ar430: 'Ulcerative colitis vs non-IBD',
  ar437: 'Aggressive periodontitis vs healthy',
  ar438: 'Chronic periodontitis vs healthy',
  ar439: 'Gingivitis vs healthy',
  ar747: 'Remission vs non-remission · baseline',
  ar748: 'Remission vs non-remission · change',
  br220: 'RA vs OA · BCR',
  br221: 'RA vs OA · TCR'
};
const label47 = z => Object.hasOwn(title47, z.key) ? title47[z.key] : z.key === 'ar1025' ? 'Inflamed pemphigoid vs control · whole tissue' : z.contrast === 'RA_16S_shared' ? 'RA vs healthy · four regions' : z.contrast === 'RA_16S_Beijing' ? 'RA vs healthy · Beijing' : z.name;
window.label47 = label47;
// Read-only project analyses. The supplied list contains curated, server-indexed table keys.
async function assay14(dest, list, context258 = null) {
  const $a = s => dest.querySelector(s);
  const names = {
    within25: 'Fraction within 25',
    within50: 'Fraction within 50',
    moran_I: 'Moran’s I',
    mean_clr: 'Mean centered log ratio',
    mean_percent: 'Mean (%)',
    median_percent: 'Median (%)',
    RNA_positive: 'RNA positive fraction',
    gt_isotype: 'Above isotype',
    rich30: 'Richness at 30',
    rich100: 'Richness at 100',
    rich1000: 'Richness at 1,000',
    gene: 'Gene',
    probe: 'Probe',
    p: 'P',
    q: 'q',
    q_recomputed: 'BH q',
    h4: 'PP.H4',
    effect: 'Effect',
    lo: 'Lower CI',
    hi: 'Upper CI',
    case_mean: 'Case mean',
    reference_mean: 'Reference mean',
    p_min: 'Minimum P',
    se: 'SE',
    chr: 'Chr.',
    rs: 'Variant',
    uniprot: 'UniProt',
    fdr: 'FDR',
    nsnps: 'SNP count',
    ensembl: 'Ensembl',
    n_variant_rows: 'Variant rows',
    rows_below_5e8: 'P < 5 × 10⁻⁸',
    qtl_p: 'QTL P',
    gwas_p: 'GWAS P',
    gwas_lead: 'GWAS lead',
    qtl_lead: 'QTL lead'
  };
  const source = {
    legacy: 'Original study model',
    bulk: 'Bulk reanalysis',
    meth: 'Probe analysis',
    genetics: 'Genetic summary',
    extra: 'Project analysis',
    profiles: 'Descriptive expression'
  };
  const nice = k => names[k] || k.replaceAll('_', ' ').replace(/^./, s => s.toUpperCase());
  const show = v => v == null || v === '' ? '—' : typeof v === 'number' ? v !== 0 && Math.abs(v) < .001 ? v.toExponential(3) : fmt(v) : String(v);
  const keyName = s => s.replace(/[^A-Za-z0-9_.-]+/g, '_');
  if (!list?.length) {
    dest.textContent = 'No project-level result tables are available.';
    return;
  }
  dest.classList.add('a14');
  const params = new URLSearchParams(context258 || location.hash.split('?')[1]);
  const pick = list.find(t => t.key === params.get('result')) || list[0];
  const initial = pick.key === (params.get('result') || params.get('key')) ? (params.get('feature') || '').slice(0, 80) : '';
  dest.innerHTML = `
 <article class="a14body">
 <div class="a14bar"><label class="a14grow">Project results (${list.length})
 <select class="a14key">${options(list.map((z, i) => [z.key, i + 1 + '. ' + label47(z) + ' · ' + z.site + ' · ' + (source[z.source] || z.assay) + ' · ' + fmt(z.rows) + ' rows']))}</select>
 </label><a class="a14npz" download>Full NPZ</a></div>
 <section class="result15"></section><div class="a14grid"><div class="a14meta"></div><div class="a14chart"></div></div>
 <form class="a14bar a14filter"><input type="search" class="a14grow" maxlength="80" aria-label="Search project features"><button class="a14submit" type="submit">Search</button><button class="a14clear" type="button">Clear</button><button class="a14save" type="button">Page TSV</button></form>
 <div class="a14bar a14pager"><span class="a14grow" role="status"></span><button class="a14prev">Previous</button><button class="a14next">Next</button></div>
 <div class="a14results"></div>
 </article>`;
  const input = $a('input'),
    select = $a('select'),
    meta = $a('.a14meta'),
    plot = $a('.a14chart'),
    box = $a('.a14results'),
    status = $a('.a14pager span'),
    save = $a('.a14save'),
    prev = $a('.a14prev'),
    next = $a('.a14next');
  select.value = pick.key;
  input.value = initial;
  const review264 = document.createElement('a');
  review264.className = 'review264';
  review264.style.cssText = 'white-space:nowrap;align-self:center;font-weight:600';
  review264.download = '';
  review264.hidden = true;
  const archive264 = (z, count, term) => {
    const ctx = document.querySelector('#bk31')?.study258;
    if (!context258 || !ctx?.matrix || !Object.hasOwn(ctx.links, z.key)) return;
    review264.textContent = count ? 'Results ZIP' : 'Search record ZIP';
    review264.title = (count ? fmt(count) + ' matching rows across all pages' : 'Zero matches') + ' · source and filter details';
    review264.setAttribute('aria-label', review264.textContent + ' · ' + review264.title);
    review264.href = '/api/bk31/download?' + new URLSearchParams({
      view: 'review264',
      idx: ctx.idx,
      key: ctx.matrix,
      result: z.key,
      q: term
    });
    review264.hidden = false;
  };
  if (context258) save.after(review264);
  let token = 0,
    field = initial,
    offset = 0;
  function metadata(z) {
    const details = [['Project', z.project], ['Assay', z.assay], ['Tissue or context', z.site], ['Analysis unit', z.unit], ['Scale', z.scale], ['Method', z.method]];
    const counts = [[z.rows, 'Rows'], [z.descriptive || z.fields.includes('effect') ? null : z.hits, 'q < 0.05']];
    if (z.case != null || z.ref != null) {
      if (z.ref > 0) counts.push([z.case, 'Group 1'], [z.ref, 'Reference']);else counts.push([z.case, 'Units']);
    }
    meta.innerHTML = '<h3>' + e(label47(z)) + '</h3><div class="a14counts">' + counts.filter(x => x[0] != null).map(([n, k]) => '<span><b>' + fmt(n) + '</b>' + e(k) + '</span>').join('') + '</div><dl>' + details.filter(x => x[1]).map(([k, v]) => '<dt>' + e(k) + '</dt><dd>' + e(v) + '</dd>').join('') + '</dl>';
    $a('.a14npz').href = '/api/omdownload?key=' + enc(z.key);
    $a('.a14npz').title = 'All ' + fmt(z.rows) + ' rows in a compressed NumPy archive';
    input.placeholder = z.fields.includes('probe') ? 'Search probe IDs' : z.sort === 'p_min' ? 'Search gene, variant or chromosome' : z.sort === 'h4' ? 'Search gene, locus or cell type' : 'Search genes or features';
  }
  function descriptive(z, rows) {
    const metric = z.display;
    const measured = metric ? rows.filter(a => Number.isFinite(a[metric])) : [];
    const title = 'Feature measurements';
    plot.innerHTML = '<h3>' + title + '</h3>';
    if (!measured.length) {
      plot.insertAdjacentHTML('beforeend', '<p>' + (!rows.length ? 'No matching features.' : 'See the measurements below. No hypothesis test was supplied for this table.') + '</p>');
      return;
    }
    const choices = z.fields.filter(k => !['p', 'q', 'fdr', 'q_recomputed'].includes(k) && rows.some(x => Number.isFinite(x[k])));
    plot.insertAdjacentHTML('beforeend', '<div class="a14bar"><label class="a14grow">Measure <select class="a14metric">' + options(choices.map(k => [k, nice(k)])) + '</select></label></div><div class="a14descriptive"></div><p>Up to 10 finite measurements on this page in table order. Bars extend from zero on the selected scale. No statistical test was supplied for this table.</p>');
    const pick = $a('.a14metric');
    pick.value = metric;
    function bars() {
      const col = pick.value;
      const chosen = rows.filter(a => Number.isFinite(a[col])).slice(0, 10);
      const vals = chosen.map(v => v[col]),
        lo = Math.min(0, ...vals),
        hi = Math.max(0, ...vals);
      const ratio = v => 100 * (v - lo) / (hi - lo || 1),
        zero = ratio(0);
      const short = x => String(x).includes(';') ? String(x).split(';').filter(s => s && !s.endsWith('__')).pop()?.replace(/^[a-z]+__/, '') || x : String(x).replace(/ · GSE[0-9]+_.*_Region_(\d+)$/, ' · Region $1');
      const target = $a('.a14descriptive');
      if (!chosen.length) {
        target.replaceChildren();
        return;
      }
      const h = 26 * chosen.length;
      const label = (text, title) => '<span style="display:block;line-height:26px;white-space:nowrap;overflow:hidden;text-overflow:ellipsis" title="' + title + '">' + e(text) + '</span>';
      let names = '',
        values = '',
        svg = '<svg viewBox="0 0 300 ' + h + '" preserveAspectRatio="none" style="width:100%;min-width:0;height:' + h + 'px;overflow:visible" role="img" aria-label="' + e(nice(col)) + '">';
      if (zero > 0 && zero < 100) svg += '<line x1="' + 3 * zero + '" x2="' + 3 * zero + '" y1="0" y2="' + h + '" stroke="#73879a"/>';
      chosen.forEach((x, i) => {
        const v = x[col],
          name = x[z.fields[0]] || x.gene || x.feature || '—',
          left = Math.min(zero, ratio(v)),
          width = Math.abs(ratio(v) - zero);
        const title = e(name) + ' · ' + e(nice(col)) + ' ' + e(v);
        names += label(short(name), title);
        values += label(show(v), title);
        svg += '<rect x="' + 3 * left + '" y="' + (i * 26 + 6) + '" width="' + 3 * width + '" height="14" fill="' + (v < 0 ? '#726BAE' : '#276D9F') + '"' + window.plotFrame61.bar + '><title>' + title + '</title></rect>';
      });
      svg += window.plotFrame61.svg(0, 0, 300, h) + '</svg>';
      target.innerHTML = '<div><span>' + names + '</span>' + svg + '<span>' + values + '</span></div>';
    }
    pick.onchange = bars;
    bars();
  }
  function chart(z, points, total, stats) {
    if (!points.length) {
      plot.innerHTML = '<p>No finite values to plot for this selection.</p>';
      return;
    }
    if (z.fields.includes('effect')) return window.saved63.assay(plot, meta, z, points, total, stats, field, name => {
      input.value = name;
      search();
    });
    const h4 = z.sort === 'h4',
      gwas = z.sort === 'p_min';
    const title = h4 ? 'Colocalization' : gwas ? 'Variant associations by gene' : z.assay === 'pQTL' ? 'Protein associations' : 'Ranked associations';
    const ytitle = h4 ? 'PP.H4' : gwas ? '−log₁₀(minimum P)' : '−log₁₀(P)';
    const xtitle = 'Rank within selection';
    const left = 82,
      right = 638,
      top = 22,
      bottom = 317;
    const xs = points.map(p => p[0]),
      ys = points.map(p => p[1]);
    const X = Math.max(1e-7, ...xs.map(Math.abs)),
      xmin = 0,
      xmax = Math.max(1, ...xs) * 1.03;
    const ymax = h4 ? 1 : Math.max(1, ...ys) * 1.05;
    const xx = x => left + (right - left) * (x - xmin) / (xmax - xmin),
      yy = y => bottom - (bottom - top) * y / ymax;
    const line = (x1, y1, x2, y2, color = '#ccd7e3', dash = '') => '<line x1="' + x1 + '" y1="' + y1 + '" x2="' + x2 + '" y2="' + y2 + '" stroke="' + color + '" stroke-dasharray="' + dash + '" />';
    const txt = (x, y, value, anchor = 'middle') => '<text x="' + x + '" y="' + y + '" text-anchor="' + anchor + '">' + e(value) + '</text>';
    const tick = k => k === 0 ? '0' : Math.abs(k) < .01 || Math.abs(k) > 999999 ? k.toExponential(1) : fmt(+k.toPrecision(3));
    let svg = '<svg viewBox="0 0 666 381" xmlns="http://www.w3.org/2000/svg" font-family="Arial,sans-serif" font-size="15" fill="#191b38" role="img" aria-label="' + e(title) + '"><rect width="666" height="381" fill="white"/>';
    for (let i = 0; i <= 4; i++) {
      const y = i * ymax / 4;
      if (i > 0 && i < 4) svg += line(left, yy(y), right, yy(y), '#e2e9f0');
      svg += txt(left - 9, yy(y) + 5, tick(y), 'end');
    }
    const xticks = [...new Set([0, 1, 2, 3, 4].map(i => Math.max(1, Math.round(X * i / 4))))];
    for (const x of xticks) svg += line(xx(x), bottom, xx(x), bottom + 5, '#191b38') + txt(xx(x), bottom + 23, tick(x));
    const cutoff = h4 ? .8 : gwas ? -Math.log10(5e-8) : null;
    if (cutoff && cutoff < ymax) svg += line(left, yy(cutoff), right, yy(cutoff), '#726BAE', '6 3');
    svg += window.plotFrame61.svg(left, top, right - left, bottom - top) + txt((left + right) / 2, 370, xtitle) + '<text text-anchor="middle" transform="translate(19,170) rotate(-90)">' + e(ytitle) + '</text>';
    const strong = '#E05F48',
      lower = '#276D9F',
      neutral = '#98acbe';
    const shade = p => !p[3] ? z.sort === 'p' ? lower : neutral : strong;
    const titles = p => String(p[2] || 'Feature') + ' · ' + xtitle + ' ' + show(p[0]) + ' · ' + ytitle + ' ' + show(p[1]);
    const body = [...points].sort((a, b) => a[3] - b[3]).map(p => '<circle cx="' + xx(p[0]) + '" cy="' + yy(p[1]) + '" r="' + (points.length < 80 ? 5 : p[3] ? 3.3 : 2.6) + '" fill="' + shade(p) + '" opacity=".82" data-feature="' + e(p[2] || '') + '"><title>' + e(titles(p)) + '</title></circle>').join('');
    svg += body;
    let last = [];
    for (const p of [...points].sort((a, b) => b[1] - a[1])) {
      if (last.length >= 4) break;
      if (!p[2] || String(p[2]).length > 17) continue;
      const x = xx(p[0]),
        py = yy(p[1]),
        y = py < top + 25 ? py + 20 : py - 10;
      if (y > bottom - 75 || last.some(([a, b]) => Math.abs(a - x) < 175 && Math.abs(b - y) < 23)) continue;
      svg += txt(x, y, p[2], x < left + 86 ? 'start' : x > right - 86 ? 'end' : 'middle');
      last.push([x, y]);
    }
    svg += '</svg>';
    const leg = (color, txt) => '<span><i style="background:' + color + '"></i>' + e(txt) + '</span>';
    const key = gwas ? leg(strong, 'Minimum P < 5 × 10⁻⁸') + leg(neutral, 'Other') : h4 ? leg(strong, 'PP.H4 > 0.80') + leg(neutral, 'Other') : z.fields.includes('q') ? leg(strong, 'q < 0.05') + leg(neutral, 'Other') : leg(lower, 'P value');
    plot.innerHTML = '<div class="a14bar"><h3 class="a14grow">' + title + '</h3><button>SVG</button></div>' + svg + '<div class="a14legend">' + key + '</div><p>' + fmt(points.length) + ' of ' + fmt(total) + ' rows plotted.' + (points.length < total ? ' The preview combines top-ranked rows with evenly spaced ranks.' : '') + ' Select a point to search for its feature.</p>';
    plot.querySelector('svg').onclick = ev => {
      if (ev.target.dataset.feature) {
        input.value = ev.target.dataset.feature.slice(0, 80);
        search();
      }
    };
    plot.querySelector('button').onclick = () => {
      const a = document.createElement('a');
      a.download = 'HiMOHub_' + keyName(z.key) + '_plot.svg';
      a.href = URL.createObjectURL(new Blob([svg], {
        type: 'image/svg+xml'
      }));
      a.click();
      setTimeout(() => URL.revokeObjectURL(a.href), 800);
    };
  }
  function remember() {
    const current = new URLSearchParams(location.hash.split('?')[1]);
    if (!location.hash.startsWith('#datasets?')) return;
    current.set('result', select.value);
    field ? current.set('feature', field) : current.delete('feature');
    history.replaceState(null, '', '#datasets?' + current);
  }
  async function load(page) {
    const seq = ++token,
      z = list.find(v => v.key === select.value);
    prev.disabled = next.disabled = save.disabled = true;
    review264.hidden = true;
    review264.removeAttribute('href');
    box.textContent = '';
    status.textContent = 'Loading project results…';
    if (page === 0) {
      molecular17(dest, z);
      assay15($a(".result15"), z);
      metadata(z);
      plot.textContent = 'Loading plot…';
    }
    try {
      const d = await get('/api/omics14?' + new URLSearchParams({
        view: 'table',
        key: z.key,
        q: field,
        offset: page,
        stats: 1
      }));
      if (seq !== token) return;
      if (d.data.descriptive) descriptive(d.data, d.rows);else if (!page) chart(d.data, d.preview, d.count, d.stats);
      const n = d.rows.length;
      offset = page;
      archive264(z, d.count, field);
      prev.disabled = page === 0;
      next.disabled = page + n >= d.count;
      save.disabled = !n;
      const sorted = z.sort === 'h4' ? 'descending' : 'ascending';
      status.textContent = (n ? fmt(page + 1) + '–' + fmt(page + n) + ' of ' + fmt(d.count) + ' rows' : 'No matching rows') + (field ? ' for “' + field + '”' : '') + (z.descriptive ? ' · Descriptive results' : ' · ' + nice(z.sort) + ' ' + sorted);
      if (!n) return;
      const title = keyName(z.key) + '_' + (page + 1) + '-' + (page + n);
      csvButton(save, 'HiMOHub_' + title, () => d.rows);
      const fields = z.descriptive ? z.fields.filter(k => !['p', 'q', 'q_recomputed'].includes(k) || d.rows.some(v => v[k] != null)) : z.fields;
      box.innerHTML = '<table><thead><tr>' + fields.map(k => '<th title="' + e(k) + '">' + e(nice(k)) + '</th>').join('') + '</tr></thead><tbody>' + d.rows.map(v => '<tr>' + fields.map(k => '<td title="' + e(v[k]) + '">' + e(show(v[k])) + '</td>').join('') + '</tr>').join('') + '</tbody></table>';
    } catch (err) {
      if (seq === token) {
        status.textContent = err.message;
        if (!page) plot.textContent = '';
      }
    }
  }
  function search() {
    field = input.value.trim();
    remember();
    context258?.update?.(select.value, field);
    load(0);
  }
  select.onchange = () => {
    input.value = '';
    field = '';
    remember();
    load(0);
  };
  $a('.a14clear').onclick = () => {
    input.value = '';
    search();
  };
  $a('.a14filter').onsubmit = ev => {
    ev.preventDefault();
    search();
  };
  prev.onclick = () => load(Math.max(0, offset - 50));
  next.onclick = () => load(offset + 50);
  await load(0);
}
