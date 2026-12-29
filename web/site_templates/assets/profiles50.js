'use strict';

;
(() => {
  const names = {
    reads: 'Library size',
    detected: 'Detected genes',
    zero: 'Zero counts (%)',
    richness: 'Observed taxa',
    shannon: 'Shannon diversity',
    simpson: 'Gini–Simpson diversity',
    median: 'Median',
    iqr: 'Interquartile range',
    coverage: 'Measured (%)',
    low: 'β ≤ 0.2 (%)',
    high: 'β ≥ 0.8 (%)'
  };
  const legend = (labels, colors) => '<div class="key50">' + labels.map((l, i) => '<span><i style="background:' + colors[i] + '"></i>' + e(l) + '</span>').join('') + '</div>';
  const short = (v, k) => v.length > k ? v.slice(0, k - 1) + '…' : v;
  const toTSV = (d, rows) => saveRows('HiMOHub_variable_' + d.kind, rows.flatMap(r => d.samples.map((sample, j) => ({
    feature: d.genes[r.i],
    sample,
    group: d.annotation?.rows[j].group ?? '',
    value: r.values[j],
    z: r.values[j] == null ? null : (r.values[j] - r.m) / r.sd
  }))));
  window.profiles50 = (tab, body, d) => {
    const heat = tab === 'variable',
      metrics = d.metrics,
      kind = d.kind,
      microbe = kind === 'microbe',
      annot = d.annotation?.rows,
      samples = d.samples,
      groups = samples.map((x, i) => annot?.[i].group || ''),
      levels = [...new Set(groups)],
      colors = HimoPalette.forLabels(levels),
      color = j => annot ? colors[levels.indexOf(groups[j])] : '#226fa2',
      n = samples.length,
      fields = Object.keys(metrics.columns[0]);
    const grouped = !!annot && levels.length >= 2 && levels.length <= 10;
    const profileState = {
      microbe: 'shannon',
      beta: 'high',
      counts: 'reads',
      protein: 'coverage',
      metabolite: 'coverage'
    };
    const label = kind === 'cluster' ? 'Cluster' : 'Sample';
    if (heat && !d.variable.length) {
      body.textContent = 'Use at least two profiles with varying features measured in 80% or more of the profiles.';
      return;
    }
    const options50 = heat ? [...new Set([15, 30, 50].map(x => Math.min(x, d.variable.length)))].map(x => [x, 'Top ' + x]) : [...(microbe ? [['taxa', 'Taxon composition']] : []), ...fields.map(f => [f, names[f]])];
    body.innerHTML = '<div class="bar30">' + sel('metric50', heat ? 'Variable features' : 'Measure', options(options50)) + (!heat && grouped ? sel('show50', 'Display', options([['all', 'By group'], ['sample', 'By sample']])) : '') + (annot ? sel('ordering50', 'Order', options([['group', 'Group'], ['sample', 'Matrix order'], ...(d.annotation.donors ? [['donor', 'Donor']] : [])])) : '') + '<span class="end30"></span><div id="pages50"></div><button id="save50">Download TSV</button></div><div class="hint50"></div><div id="legend50"></div><div class="plots50" id="graph50"></div><div id="details50"></div>';
    const metric = $('[name=metric50]'),
      order = $('[name=ordering50]'),
      show = $('[name=show50]');
    if (!heat) metric.value = microbe ? 'taxa' : fields.includes(profileState[kind]) ? profileState[kind] : 'median';
    const taxon = r => r.i < 0 ? 'Remaining taxa (combined)' : d.genes[r.i];
    const palette = ['#206e9d', '#e7795f', '#52a495', '#855eaa', '#efb155', '#80b3d6', '#27557d', '#b84258', '#88a965', '#aa7052', '#d2dfe9'];
    let page = 0;
    const per = 40;
    function draw() {
      const measure = metric.value,
        taxa = measure === 'taxa',
        picked = heat ? d.variable.slice(0, +measure) : [];
      const summary = show?.value === 'all' && !taxa;
      if (show) show.parentElement.hidden = taxa;
      if (order) order.parentElement.hidden = summary;
      const idx = samples.map((s, i) => i);
      if (order?.value === 'group') idx.sort((a, b) => levels.indexOf(groups[a]) - levels.indexOf(groups[b]));
      if (order?.value === 'donor') idx.sort((a, b) => annot[a].donor.localeCompare(annot[b].donor, undefined, {
        numeric: true
      }));
      const current = idx.slice(page * per, (page + 1) * per);
      const plot = $('#graph50'),
        target = Math.max(500, plot.clientWidth - 6),
        left = heat ? Math.min(335, Math.max(115, Math.max(...picked.map(r => d.genes[r.i].length)) * 7.5 + 24)) : 95;
      const step = Math.max(20, Math.min(heat ? 115 : 85, (target - left - 26) / current.length)),
        w = left + step * current.length + 22,
        top = heat ? 25 : 34,
        h = heat ? picked.length * 22 : 260;
      const bottom = top + h,
        end = w - 22;
      let s = '';
      const key = $('#legend50'),
        leg = annot ? legend(levels, colors) : '';
      key.innerHTML = leg;
      const note = $('#content47 .hint50');
      $('#save50').onclick = () => toTSV(d, picked);
      if (heat) {
        key.innerHTML += '<div class="key50">Row z score −2 <b class="gradient47"></b> +2 <span><i style="background:#d5dce1"></i>Missing</span></div>';
        note.textContent = 'Ranked by standard deviation on the ' + d.unit + ' scale. At least 80% of profiles measured per feature.';
        picked.forEach((r, i) => {
          const y = top + 22 * i;
          s += '<g><title>' + e(d.genes[r.i]) + '</title>' + tx30(left - 10, y + 15, short(d.genes[r.i], Math.floor((left - 16) / 7.8)), 'end') + '</g>';
          current.forEach((j, k) => {
            const v = r.values[j],
              z = (v - r.m) / r.sd,
              shade = v == null ? '#d5dce1' : HimoPalette.mix('#ffffff', z < 0 ? '#276D9F' : '#E05F48', Math.min(1, Math.abs(z) / 2));
            s += rect30(left + step * k, y, step - .8, 21, shade, d.genes[r.i] + ' · ' + samples[j] + ' · ' + (v == null ? 'NA' : disp(v) + ' · z = ' + disp(z)));
          });
        });
      } else {
        const numbers = metrics.columns.map(r => r[measure]);
        const lo = taxa ? 0 : Math.min(0, ...numbers),
          hi = taxa ? 100 : Math.max(0, ...numbers);
        const upper = lo === hi ? hi + 1 : hi,
          Y = v => top + h * (upper - v) / (upper - lo);
        const txt = taxa ? 'Relative abundance (%)' : names[measure] + (['median', 'iqr'].includes(measure) ? ' · ' + d.unit : '');
        s += tx30(left, 16, txt, 'start', 'font-weight="bold"');
        for (let f = 0; f < 5; f++) {
          const v = lo + (upper - lo) * f / 4;
          if (f > 0 && f < 4 && v !== 0) s += line30(left, Y(v), end, Y(v), '#d6e4ec');
          s += tx30(left - 9, Y(v) + 4, Number(v.toPrecision(3)).toLocaleString('en-US', {
            maximumSignificantDigits: 4
          }), 'end');
        }
        if (taxa) {
          key.innerHTML += legend(metrics.taxa.map(taxon), palette);
          note.textContent = 'Top taxa by mean relative abundance across all samples. Percentages use the original counts.';
          current.forEach((j, k) => {
            let base = 0;
            metrics.taxa.forEach((r, i) => {
              const val = r.p[j];
              if (val > 0) s += rect30(left + step * k + 1, Y(base + val), step - 2, h * val / 100, palette[i], samples[j] + ' · ' + taxon(r) + ' · ' + disp(val) + '%');
              base += val;
            });
            // Outline each stack once to keep narrow taxa visible.
            if (base > 0) s += rect30(left + step * k + 1, Y(base), step - 2, h * base / 100, 'none', '', window.plotFrame61.bar + ' pointer-events="none"');
          });
        } else {
          note.textContent = microbe ? 'Diversity is calculated from counts at the original sequencing depth.' : kind === 'beta' ? 'Percentages are calculated over measured sites within each sample.' : kind === 'counts' ? 'Library size and detected genes use the original counts.' : 'Medians and interquartile ranges use the observed values in each profile.';
          current.forEach((j, k) => {
            const v = numbers[j];
            s += rect30(left + step * k + step * .12, Math.min(Y(0), Y(v)), step * .76, Math.abs(Y(v) - Y(0)), color(j), samples[j] + ' · ' + names[measure] + ' · ' + disp(v), window.plotFrame61.bar);
          });
        }
        if (lo < 0 && upper > 0) s += line30(left, Y(0), end, Y(0), '#37546e');
        const infoRows = idx.map(j => ({
          sample: samples[j],
          ...(annot ? {
            group: groups[j]
          } : {}),
          ...metrics.columns[j]
        }));
        $('#save50').onclick = () => taxa ? saveRows('HiMOHub_taxa', metrics.taxa.flatMap(r => samples.map((sample, j) => ({
          sample,
          group: groups[j],
          taxon: taxon(r),
          percent: r.p[j]
        })))) : saveRows('HiMOHub_profiles_' + kind, infoRows);
        $('#details50').innerHTML = '<details class="manual47"><summary>All ' + (kind === 'cluster' ? 'cluster' : 'sample') + ' measurements</summary><div id="mt50"></div></details>';
        pages30($('#mt50'), infoRows, {
          sample: label,
          ...(annot ? {
            group: 'Group'
          } : {}),
          ...Object.fromEntries(fields.map(f => [f, names[f]]))
        }, {}, 'HiMOHub_metrics', 10);
      }
      const maxLabel = Math.max(...current.map(j => samples[j].length)),
        rotate = maxLabel * 8 + 6 > step;
      current.forEach((j, k) => {
        const x = left + (k + .5) * step,
          y = bottom + (annot ? 24 : 14);
        if (annot) s += rect30(left + k * step, bottom + 3, step - .8, 7, color(j), groups[j]);
        s += '<g><title>' + e(samples[j]) + '</title>' + tx30(x, y, short(samples[j], 18), rotate ? 'end' : 'middle', rotate ? 'transform="rotate(-60 ' + x + ' ' + y + ')"' : '') + '</g>';
      });
      if (summary) {
        $('#pages50').replaceChildren();
        key.innerHTML = '';
        const data = samples.map((sample, i) => ({
          sample,
          i,
          group: groups[i],
          x: metrics.columns[i][measure],
          color: color(i)
        }));
        const label = names[measure] + (['median', 'iqr'].includes(measure) ? ' · ' + d.unit : '');
        plot30(plot, window.distribution50(data, label), 'HiMOHub_' + kind + '_' + measure + '_by_group');
        plot.querySelector('svg').style.width = 'min(760px, 100%)';
        plot.querySelector('svg').style.height = 'auto';
        return;
      }
      s += window.plotFrame61.svg(left, top, end - left, h);
      const height = bottom + 36 + (rotate ? Math.min(maxLabel, 18) * 7.1 : 0);
      plot30(plot, svg30(w, height, s), 'HiMOHub_' + kind + '_' + (heat ? 'heatmap' : measure) + '_' + (page + 1));
      const svg = plot.querySelector('svg');
      svg.style.width = w + 'px';
      svg.style.height = height + 'px';
      plot.querySelector('button').onclick = () => {
        // Include the legend in the exported file regardless of page width.
        const width = Math.max(620, w),
          ctx = document.createElement('canvas').getContext('2d');
        ctx.font = '13px Arial';
        let section = '',
          cursor = 12,
          y = height + 18;
        function addKeys(labels, palette) {
          for (let i = 0; i < labels.length; i++) {
            const label = String(labels[i]),
              len = Math.min(width - 34, ctx.measureText(label).width + 42);
            if (cursor + len > width - 10) {
              y += 23;
              cursor = 12;
            }
            let t = label;
            while (ctx.measureText(t).width > width - 84) t = t.slice(0, -1);
            section += rect30(cursor, y - 11, 12, 12, palette[i], label) + tx30(cursor + 18, y, t === label ? t : t + '…');
            cursor += len;
          }
          y += 23;
          cursor = 12;
        }
        if (annot) addKeys(levels, colors);
        if (taxa) addKeys(metrics.taxa.map(taxon), palette);
        if (heat) addKeys(['z ≤ −2', '−1', '0', '1', 'z ≥ 2', 'Missing'], ['#276D9F', '#93b6cf', '#f8f8f8', '#f0afa4', '#E05F48', '#d5dce1']);
        dl('HiMOHub_' + kind + '_' + (heat ? 'heatmap' : measure) + '_' + (page + 1) + '.svg', svg30(width, Math.ceil(y + 5), s + section), 'image/svg+xml');
      };
      const pagination = $('#pages50');
      pagination.innerHTML = n > per ? '<button aria-label="Previous profiles" ' + (page ? '' : 'disabled') + '>‹</button> ' + (page * per + 1) + '–' + (page * per + current.length) + ' of ' + n + ' <button aria-label="Next profiles" ' + ((page + 1) * per < n ? '' : 'disabled') + '>›</button>' : '';
      all('button', pagination).forEach((b, i) => b.onclick = () => {
        page += i ? 1 : -1;
        draw();
        plot.scrollLeft = 0;
      });
    }
    metric.onchange = () => {
      page = 0;
      draw();
    };
    if (show) show.onchange = metric.onchange;
    if (order) order.onchange = metric.onchange;
    draw();
  };
})();
