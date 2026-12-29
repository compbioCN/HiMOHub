'use strict';

const pval = x => x == null ? '—' : x === 0 ? '&lt;1e−300' : disp(x);
(() => {
  const kinds = [['cluster', 'scRNA / snRNA · cluster means'], ['bulk', 'RNA · normalized log expression'], ['counts', 'RNA · counts per sample'], ['protein', 'Proteins · log₂ abundance'], ['beta', 'Methylation · β values'], ['metabolite', 'Metabolites or lipids · log₂ abundance'], ['microbe', '16S · taxon counts'], ['other', 'Flow cytometry or other · normalized values']]
    .filter(([key]) => Object.hasOwn(window.samples50, key));
  const box = (t, more = '') => '<div class="bar30"><h2>' + e(t) + '</h2><span class="end30"></span>' + more + '</div>';
  const info = '<details class="manual47"><summary>Input format and methods</summary><div class="methodcols47"><div><h3>Expression or abundance matrix</h3><pre>Gene,S1,S2,S3\nISG15,3.5,2.4,6.1\nCXCL9,0.9,1.5,4.3</pre>CSV or TSV, up to 50 MB. Extract ZIP examples before selecting files. Use unique feature names, up to 100,000 rows, 500 samples and 4 million values. Leave missing values blank or use NA. Count matrices must be complete. Use human gene symbols for reference matching and program scoring. For single-cell data, export a mean expression matrix per cluster or pseudobulk per donor and cell type.</div><div><h3>Group table</h3><pre>sample,group,donor\nS1,Control,D1\nS2,Control,D2\nS3,Disease,D3</pre>Use UTF-8. Match all sample IDs exactly. Use donor, donor_id or donor ID for an optional donor column. Use the same donor ID for repeated measurements. Multiple measurements are averaged per donor within each group. Without donor IDs, each sample is treated as independent.</div></div>' + '<h3>Tests and references</h3><p>Two-sided Welch tests compare independent groups. Shared donor IDs select a paired t test on complete pairs. At least three units per group or three pairs with finite values and a positive standard error are required. Benjamini–Hochberg correction is applied separately to features and programs. The table shows units used against the design count. A paired test needs finite values on both sides. Repeated samples with finite values are averaged within each donor and group. Table filters leave the volcano plot and BH correction unchanged. Tests use the displayed scale without adjustment for other covariates.</p>' + '<p>RNA program scores average centered percentile ranks of genes within each profile. Ties share a rank. Each program requires 80% of its genes, at least 100 measured genes overall and variable expression. Compare profiles measured over the same gene background. The scores are relative to each input profile.</p>' + '<p>Reference matching compares a cluster mean with 258 atlas cluster averages across 33 cell types using Spearman correlation. At least 150 of 1,378 reference markers, 30 nonzero measurements and 10 distinct values are required. Similarity below 0.35 is marked low. A gap below 0.03 to a competing type or subtype is marked ambiguous. These are exploratory similarity thresholds.</p>' + '<p>Heatmaps use row z scores of high-variance features measured in at least 80% of profiles. Colors saturate at ±2. The feature explorer reports descriptive Spearman correlations on complete column pairs with averaged ranks for ties. Repeated samples remain separate in these plots.</p>' + '<p>16S comparisons use log₂(count + 0.5) centered across taxa in each sample. Diversity uses untransformed counts. Shannon diversity uses natural logs and Gini–Simpson diversity equals one minus the sum of squared proportions. Richness counts detected taxa. These values depend on read depth.</p>' + '<p>Sample PCA uses up to 1,000 complete features ranked by variance, centered without scaling. <a href="/workspace/reference.json" download>Reference genes and ranks</a></p></details>';
  const lock = '<svg viewBox="0 0 24 24" width="19" height="19" fill="none" stroke="currentColor" stroke-width="1.8"><rect x="5" y="10" width="14" height="11" rx="2"/><path d="M8 10V7a4 4 0 1 1 8 0v3"/><path d="M12 14v3"/></svg>';
  const icon = '<svg viewBox="0 0 24 24" width="23" height="23" fill="none" stroke="currentColor" stroke-width="1.7"><path d="M3 15v5h18v-5M12 16V3M6 9l6-6 6 6"/></svg>';
  const samples = window.samples50;
  const short = {
    cluster: 'scRNA / snRNA',
    bulk: 'Bulk RNA',
    counts: 'RNA counts',
    protein: 'Proteomics',
    beta: 'Methylation',
    metabolite: 'Metabolomics',
    microbe: '16S',
    other: 'Flow cytometry'
  };
  const kindTitles = Object.fromEntries(kinds);
  const shortcuts50 = {
    cluster: [['match', 'Atlas matching'], ['program', '85 programs'], ['features', 'Gene profiles']],
    bulk: [['compare', 'Donor comparison'], ['program', '85 programs'], ['variable', 'Heatmap']],
    counts: [['compare', 'Paired comparison'], ['profiles', 'Library sizes'], ['program', '85 programs']],
    protein: [['features', 'Protein correlation'], ['profiles', 'Coverage'], ['compare', 'Group comparison']],
    beta: [['variable', 'CpG heatmap'], ['profiles', 'Methylation levels'], ['compare', 'Paired comparison']],
    metabolite: [['qc', 'PCA'], ['features', 'Metabolite correlation'], ['profiles', 'Coverage']],
    microbe: [['profiles', 'Composition'], ['shannon', 'Diversity'], ['compare', 'Group comparison']],
    other: [['features', 'Cell frequencies'], ['variable', 'Heatmap'], ['compare', 'Group comparison']]
  };
  const path50 = (key, tail) => '/workspace/examples/' + key + tail;
  const arrow = '<svg width="18" height="18" viewBox="0 0 24 24" fill="none" stroke="currentColor" stroke-width="2" aria-hidden="true"><path d="M12 3v12M6 10l6 6 6-6M4 16v5h16v-5"/></svg>';
  const rows50 = kinds.map(([key]) => {
    const r = samples[key],
      source = r.synthetic ? path50(key, '.tsv') : key === 'cluster' ? '/study?id=0' : '/assay?idx=' + r.idx;
    return '<article data-runrow="' + key + '"><img alt="" src="/v30/preview50-' + key + '.svg"><div><h3>' + e(r.title) + '</h3><div class="source50"><span>' + e(short[key]) + '</span><a href="' + source + '">' + e(r.accession) + '</a><span>' + fmt(r.samples) + (key === 'cluster' ? ' clusters' : ' samples') + '</span></div></div><button aria-label="Run example · ' + e(r.title) + '" type="button" id="' + (key === 'cluster' ? 'tryAtlas47' : key === 'bulk' ? 'tryBulk47' : 'try-' + key) + '" data-demo="' + key + '"><svg width="12" height="12" viewBox="0 0 14 14" aria-hidden="true"><path d="M3 1L13 7L3 13Z" fill="currentColor"/></svg>Run</button></article>';
  }).join('');
  start30('Upload & Analyze', '<div class="privacy47">' + lock + ' Matrix files stay in this browser</div>', `
<nav class="switch51"><a href="/workspace" aria-current="page">Matrix analysis</a><a href="/mapping">Single-cell mapping</a></nav><div id="wk47">
<section class="import47">
<form id="entry47">
<h2>Import a matrix</h2>
${sel('kind', 'Data type', options(kinds))}
<div id="hint47"></div>
<label id="drop47">${icon}<span id="fname47">Choose or drop a CSV or TSV file</span><input id="file47" type="file" multiple accept=".csv,.tsv,.txt" aria-label="Data matrix"></label>
<label id="meta47">Groups or saved design (optional)<input id="groups47" type="file" accept=".csv,.tsv,.txt"></label>
<div class="actions50"><button id="run47" class="primary" disabled>Analyze</button><button id="clear47" type="button">Clear</button><a id="download50" download>${arrow}Download example <span>ZIP</span></a></div>
<div id="check69" role="status" aria-live="polite" hidden></div>
<section id="format50" aria-label="Input preview"></section>
</form>
<section class="examples47" aria-label="Examples">
<h2>Run an example</h2>
${rows50}
</section></section>
<div role="status" aria-live="polite" id="state47"></div>
<div id="answers47"></div>${info}</div>`, 'mine47');
  function local309() {
    return !!(inp.files.length || meta.files.length);
  }
  function examples309() {
    const other = local309();
    for (const old of all('[data-demo]')) {
      if (old.tagName === 'A' === other) continue;
      const key = old.dataset.demo;
      if (!kinds.some(([k]) => k === key)) continue;
      const next = document.createElement(other ? 'a' : 'button');
      next.dataset.demo = key;
      next.id = old.id;
      next.setAttribute('aria-label', (other ? 'Run example in a new tab' : 'Run example') + ' · ' + samples[key].title);
      next.append(old.firstElementChild, other ? 'Run ↗' : 'Run');
      if (other) {
        next.href = '/workspace#example=' + key;
        next.rel = 'noopener noreferrer';
        next.target = '_blank';
        next.title = 'Run in a new tab and keep this analysis';
      } else {
        next.type = 'button';
        next.onclick = () => begin(key);
      }
      old.replaceWith(next);
    }
  }
  function guide50(key) {
    examples309();
    const sample = samples[key],
      isCluster = key === 'cluster';
    const download = $('#download50');
    download.href = path50(key, '.zip');
    download.title = 'Download ' + kindTitles[key] + ' · ' + (isCluster ? 'matrix and instructions' : 'matrix, groups and instructions');
    const guides = $('#format50');
    const opts = [['preview', 'Matrix', '.tsv'], ...(isCluster ? [] : [['groups', 'Groups', '-groups.tsv']])];
    guides.innerHTML = '<div class="previewNav50">' + opts.map(([k, label]) => '<button type="button" data-preview="' + k + '">' + (k === 'preview' ? 'Example matrix' : label) + '</button>').join('') + '<a id="direct50" download></a></div><div id="layout50"></div><div id="guide50"></div>';
    function view(k) {
      for (const b of all('[data-preview]', guides)) b.setAttribute('aria-pressed', String(b.dataset.preview === k));
      const [, label, tail] = opts.find(a => a[0] === k);
      const a = $('#direct50');
      a.href = path50(key, tail);
      a.innerHTML = arrow + label + ' TSV';
      const rows = sample[k];
      $('#layout50').innerHTML = '<table aria-label="' + e(label + ' preview') + '">' + rows.map((row, i) => '<tr>' + row.map((v, j) => {
        const tag = i && j ? 'td' : 'th',
          n = Number(v);
        const text = i && j && k === 'preview' && Number.isFinite(n) ? Number(n.toPrecision(4)).toString() : v;
        return '<' + tag + ' title="' + e(v) + '">' + e(text) + '</' + tag + '>';
      }).join('') + '</tr>').join('') + '</table>';
      $('#guide50').textContent = k === 'groups' ? 'Match sample IDs to the matrix columns. For repeated measurements, use the same ID in the donor column.' : isCluster ? 'For group comparisons, use donor pseudobulk under RNA counts or normalized RNA.' : 'Unzip the example to get both TSV files. Use the group table for comparisons.';
    }
    for (const b of all('[data-preview]', guides)) b.onclick = () => view(b.dataset.preview);
    view('preview');
    if (!inp.files.length && !meta.files.length) {
      guides.insertAdjacentHTML('beforeend', '<div id="shortcuts50"><strong>Try this example</strong>' + shortcuts50[key].map(([id, label]) => '<button type="button" data-try="' + id + '">' + e(label) + '</button>').join('') + '</div>');
      for (const b of all('[data-try]', guides)) b.onclick = () => begin(key, b.dataset.try);
    }
    for (const item of all('[data-runrow]')) item.classList.toggle('chosen50', item.dataset.runrow === key);
  }
  const form = $('#entry47'),
    kind = form.elements.kind,
    inp = $('#file47'),
    meta = $('#groups47'),
    drop = $('#drop47'),
    run = $('#run47'),
    status = $('#state47'),
    root = $('#answers47');
  let uploadId = 0,
    ticket = 0,
    worker,
    stored,
    selected,
    model,
    active,
    demoName,
    custom,
    assigned = '';
  // Validation, parsing and analysis run entirely in the original dedicated worker.
  const checkBox69 = $('#check69');
  let attempt69 = 0,
    delay69,
    checked69 = false,
    regroup69;
  // Keep only dirty-state flags. No file contents or sample identifiers leave this tab.
  const leave268 = (() => {
    let result = false,
      groups = false,
      draft = false,
      active = false;
    function warn(ev) {
      ev.preventDefault();
      ev.returnValue = true;
    }
    function sync() {
      const enable = !!inp.files.length && (result || groups || draft);
      if (enable === active) return;
      active = enable;
      if (active) window.addEventListener('beforeunload', warn);else window.removeEventListener('beforeunload', warn);
    }
    function reset() {
      result = groups = draft = false;
      sync();
    }
    function watch(field) {
      const original = field.value,
        already = draft;
      field.addEventListener('input', () => {
        draft = already || field.value !== original;
        sync();
      });
    }
    function applied() {
      if (draft) {
        groups = true;
        draft = false;
      }
      sync();
    }
    function groupFile() {
      groups = draft = false;
      sync();
    }
    function savedGroups() {
      groups = false;
      sync();
    }
    function computed(ready = true) {
      result = !!ready && !demoName;
      sync();
    }
    function releaseResult() {
      result = false;
      sync();
    }
    return {
      reset,
      watch,
      applied,
      groupFile,
      savedGroups,
      computed,
      releaseResult,
      dirty: () => active,
      manual: () => groups || draft
    };
  })();
  function oneFile69(control, file) {
    const list = new DataTransfer();
    list.items.add(file);
    control.files = list.files;
  }
  // Choosing a matrix scale and the meaning of its columns is a user decision.
  function choice201(prompt, options) {
    const box = document.createElement('section'),
      buttons = document.createElement('div');
    box.id = 'choice201';
    box.setAttribute('role', 'status');
    buttons.className = 'editActions69';
    const question = document.createElement('p');
    question.textContent = prompt;
    box.append(question, buttons);
    for (const [label, fn] of options) {
      const b = document.createElement('button');
      b.type = 'button';
      b.textContent = label;
      b.onclick = fn;
      buttons.append(b);
    }
    run.disabled = true;
    run.closest('.actions50').before(box);
    return box;
  }
  function type201(value, hasConfirmed = false) {
    kind.value = value;
    update(hasConfirmed);
  }
  function twoFiles201() {
    $('#format50').hidden = true;
    choice201('Matrix and groups selected. Choose the sample data type above, or use a shortcut.', [['RNA counts', () => type201('counts')], ['Normalized RNA', () => type201('bulk')], ['Cluster means without groups', () => {
      meta.value = '';
      update();
    }]]);
  }
  function confirm201(type, accept) {
    const cluster = type === 'cluster';
    const box = choice201('All observed values are nonnegative integers, some ≥100. Confirm the units and column type.', [['Raw RNA counts per sample', () => type201('counts')], [cluster ? 'Log-normalized cluster means' : 'Normalized log RNA per sample', () => {
      box.remove();
      accept();
    }], ...(cluster ? [['Normalized log RNA per sample', () => type201('bulk', true)]] : [])]);
  }
  async function pair268(list) {
    if (list.length !== 2) throw new Error('Choose one matrix and an optional sample group table.');
    const roles = await Promise.all(list.map(async f => {
      const cols = ((await f.slice(0, 4096).text()).split(/[\r\n]/).find(x => x.trim()) || '').toLowerCase().split(/[,\t]/).map(x => x.trim().replace(/^"|"$/g, ''));
      return cols.includes('sample') && cols.includes('group');
    }));
    if (roles[0] === roles[1]) throw new Error('Select the files separately. The group table needs sample and group columns.');
    return [list[roles.indexOf(false)], list[roles.indexOf(true)]];
  }
  // Only when work would be lost, validate a replacement before committing it.
  // Keep File references, never copies of either matrix. Cancelled probes cannot commit.
  const stage268 = (() => {
    let accepted, probe;
    const note = document.createElement('div');
    note.id = 'notice268';
    note.hidden = true;
    note.setAttribute('role', 'status');
    note.style.cssText = 'margin-top:10px;overflow-wrap:anywhere';
    run.closest('.actions50').after(note);
    function remember() {
      accepted = inp.files.length === 1 ? {
        matrix: inp.files[0],
        labels: meta.files[0],
        type: kind.value
      } : null;
    }
    function stop(message = '') {
      clearTimeout(probe?.timer);
      probe?.worker?.terminate();
      probe = null;
      note.textContent = message;
      note.hidden = !message;
    }
    function set(file, labels, type) {
      oneFile69(inp, file);
      if (labels) oneFile69(meta, labels);else meta.value = '';
      kind.value = type;
    }
    async function check(swap, list, labels, type) {
      const live = () => probe === swap;
      const fail = why => {
        if (live()) stop('Not replaced. ' + why + ' Your previous input is still selected.');
      };
      try {
        const [file, groups] = list.length > 1 ? await pair268(list) : [list[0], labels];
        if (!live()) return;
        if (!file) return stop();
        if (!/\.(csv|tsv|txt)$/i.test(file.name)) return fail('Choose a CSV or TSV matrix.');
        if (file.size > 50 * 1024 * 1024) return fail('Use a matrix up to 50 MB.');
        if (type === 'cluster' && swap.pair) return fail('Choose a sample data type before replacing both files.');
        const w = swap.worker = new Worker('/v30/workcalc47.js');
        swap.timer = setTimeout(() => fail('The local check did not start.'), 15000);
        w.onerror = () => fail('The local check failed.');
        w.onmessage = ({
          data: d
        }) => {
          if (!live()) return;
          clearTimeout(swap.timer);
          if (d.cmd === 'error' || d.issue) return fail(d.issue || d.message);
          if (d.cmd !== 'checked69') return;
          // Hand the already parsed matrix to the regular preflight controls.
          const commit = () => {
            if (!live()) return;
            swap.worker = null;
            set(file, groups, type);
            selectedFile50 = file;
            update(false, {
              worker: w,
              checked: d
            });
          };
          if (leave268.manual()) {
            const replace = document.createElement('button');
            replace.type = 'button';
            replace.textContent = 'Replace input';
            replace.onclick = commit;
            note.firstChild.textContent = 'New input checked. Replace unsaved group edits? ';
            note.insertBefore(replace, note.lastChild);
          } else commit();
        };
        w.postMessage({
          cmd: 'inspect69',
          kind: type,
          file,
          labels: type === 'cluster' ? null : groups
        });
      } catch {
        fail('Select a matrix and, optionally, its groups.');
      }
    }
    function start(mode) {
      stop();
      if (!accepted || !leave268.dirty()) return false;
      const files = Array.from(inp.files),
        type = kind.value;
      const labels = mode === 'matrix' ? null : meta.files[0];
      const old = accepted;
      set(old.matrix, old.labels, old.type);
      if (!files.length) return true;
      const cancel = document.createElement('button');
      cancel.type = 'button';
      cancel.textContent = 'Cancel';
      cancel.onclick = () => stop();
      note.replaceChildren('Checking replacement… ', cancel);
      note.hidden = false;
      probe = {
        pair: files.length > 1
      };
      check(probe, files, labels, type);
      return true;
    }
    // Editing the retained design supersedes any pending replacement.
    for (const event of ['input', 'click']) document.querySelector('#wk47').addEventListener(event, ev => {
      if (probe && ev.target.closest('#text47,#edit69 textarea,#apply47,#apply69,#removeGroups69,#run47')) stop();
    }, true);
    return {
      start,
      remember,
      reset() {
        stop();
        accepted = null;
      }
    };
  })();
  async function receive69() {
    if (stage268.start('matrix')) return;
    const list = Array.from(inp.files);
    const mode = list.find(f => /\.(h5ad|h5seurat|h5|rds|zip|mtx(\.gz)?|(tsv|csv|txt)\.gz)$/i.test(f.name));
    if (mode) {
      inp.value = meta.value = '';
      update();
      const rds = /\.rds$/i.test(mode.name);
      const archive = /\.zip$/i.test(mode.name);
      const components = list.some(f => /\.mtx(\.gz)?$/i.test(f.name)) || list.every(f => /^(features|barcodes|genes)\.tsv(\.gz)?$/i.test(f.name));
      if (!components && /\.gz$/i.test(mode.name)) {
        message69('Decompress the .gz file, then choose the CSV or TSV matrix here.');
        return;
      }
      const hint = rds ? 'Convert a trusted Seurat RDS locally before mapping. ' : archive ? 'Extract the matrix and group files from the ZIP, then choose them here. ' : components ? 'Bundle matrix.mtx, features.tsv and barcodes.tsv in a 10x ZIP. ' : 'Map individual cells on the HiMOHub server. ';
      message69(hint);
      const action = document.createElement('a');
      action.href = '/mapping' + (rds ? '#rds69' : components ? '#input51' : '');
      action.textContent = rds ? 'Seurat conversion' : components ? '10x ZIP requirements' : archive ? 'For 10x ZIP only, use single-cell mapping' : 'Single-cell mapping';
      checkBox69.append(action);
      return;
    }
    if (list.length <= 1) {
      if (selectedFile50 && selectedFile50 !== list[0]) meta.value = '';
      selectedFile50 = list[0];
      update();
      return;
    }
    reset();
    run.disabled = true;
    const task = attempt69;
    try {
      const [matrix, labels] = await pair268(list);
      if (task !== attempt69) return;
      oneFile69(inp, matrix);
      oneFile69(meta, labels);
      selectedFile50 = inp.files[0];
      update();
    } catch (err) {
      if (task !== attempt69) return;
      inp.value = meta.value = '';
      update();
      message69(err.message, true);
    }
  }
  function message69(text, error = false) {
    checkBox69.hidden = false;
    checkBox69.classList.toggle('invalid69', error);
    checkBox69.textContent = text;
  }
  function template69(ids) {
    // TSV labels use the same quoting convention as the matrix parser.
    const quote = t => '"' + t.replace(/^[=+@-]/, "'$&").replaceAll('"', '""') + '"';
    dl('HiMOHub_groups.tsv', 'sample\tgroup\n' + ids.map(id => quote(id) + '\t').join('\n') + '\n');
  }
  function choice69(annotation) {
    const m = new Map();
    for (const row of annotation.rows) {
      if (!m.has(row.group)) m.set(row.group, new Set());
      m.get(row.group).add(row.donor);
    }
    const all = [...m],
      eligible = all.filter(([, s]) => s.size >= 3);
    const unit = annotation.donors ? 'donors' : 'samples';
    const summary = all.map(([g, s]) => g + ' (' + s.size + ')').join(' · ');
    for (let i = 0; i < eligible.length; i++) for (let j = i + 1; j < eligible.length; j++) {
      const [a, x] = eligible[i],
        [b, y] = eligible[j],
        pairs = [...x].filter(k => y.has(k)).length;
      if (pairs > 0 && pairs < 3) continue;
      const excluded = x.size + y.size - 2 * pairs;
      const test = pairs ? pairs + ' donor pairs · paired t test' + (excluded ? ' · ' + excluded + ' unmatched excluded' : '') : x.size + ' vs ' + y.size + ' ' + unit + ' · Welch t test';
      return {
        summary,
        first: [a, b],
        test: a + ' vs ' + b + ' · ' + test
      };
    }
    return {
      summary,
      test: all.length < 2 ? 'One group. Add another to compare.' : 'No eligible comparison. Use ≥3 independent units per group or ≥3 matched donor pairs.'
    };
  }
  function download173(plan, annotation) {
    const [a, b] = plan.arms;
    const row = (r, i) => {
      const item = plan.details[i];
      return {
        sample: r.sample,
        group: r.group,
        donor: annotation.donors ? r.donor : '',
        arm: item.arm || '',
        status: item.status,
        samples_in_unit_and_group: item.replicates,
        unit: annotation.donors ? 'donor' : 'sample',
        donor_column: annotation.donors ? annotation.donor_column || 'donor' : '',
        group_1: a.label,
        group_2: b?.label || '',
        test: plan.test,
        reason: plan.reason,
        samples_1: a.samples,
        samples_2: b?.samples,
        units_1: a.units,
        units_2: b?.units,
        included_units_1: a.used,
        included_units_2: b?.used,
        paired_donors: plan.pairs,
        unmatched_units_1: a.excluded,
        unmatched_units_2: b?.excluded,
        other_samples: plan.outside,
        scope: 'Before feature-specific missing values'
      };
    };
    const rows = annotation.rows.map(row),
      keys = Object.keys(rows[0]);
    const safe = value => String(value ?? '').replace(/[\n\r\t]/g, ' ').replace(/^(\s*[=+@-])/, "'$1").replaceAll('"', '""');
    const text = [keys.join('\t'), ...rows.map(r => keys.map(k => {
      const v = safe(r[k]);
      return v.includes('"') ? '"' + v + '"' : v;
    }).join('\t'))].join('\n') + '\n';
    dl('HiMOHub_design.tsv', text);
    leave268.savedGroups();
  }
  function setup173(annotation, plan, onChange) {
    const box = $('#design173');
    const opts = plan.levels.map((group, i) => '<option value="' + i + '">' + e(group) + '</option>').join('');
    const picker = k => '<label>Group ' + k + '<select id="arm173' + k + '" autocomplete="off" aria-label="Comparison group ' + k + '">' + opts + '</select></label>';
    box.innerHTML = '<p role="status"></p><details><summary>Check comparison design</summary>' + (plan.levels.length > 1 ? '<div class="sets173">' + picker(1) + picker(2) + '</div>' : '') + '<div class="counts173"></div><button type="button" id="saveDesign173" title="Reload with the same matrix to restore groups and comparison order. Includes sample and any donor IDs.">Design TSV ↓</button></details>';
    const line = box.querySelector('[role=status]'),
      detail = box.querySelector('.counts173');
    const save = box.querySelector('button'),
      picks = Array.from(box.querySelectorAll('select'));
    const remember = plan => picks.forEach((s, i) => s.value = String(plan.levels.indexOf(plan.pair[i])));
    let pair = plan.pair;
    for (const s of picks) s.onchange = () => {
      const next = picks.map(node => plan.levels[Number(node.value)]);
      pair = next[0] === next[1] ? [pair[1], pair[0]] : next;
      remember({
        ...plan,
        pair
      });
      save.disabled = true;
      detail.replaceChildren();
      line.textContent = 'Checking comparison…';
      onChange(pair);
    };
    function draw(p) {
      pair = p.pair;
      remember(p);
      save.disabled = false;
      save.onclick = () => download173(p, annotation);
      const [a, b] = p.arms;
      selected = pair.length === 2 ? [...pair] : null;
      const names = b ? a.label + ' vs ' + b.label + ' · ' : '';
      const method = p.pairs ? p.pairs + ' donor pairs · ' + p.test + (p.excluded ? ' · ' + p.excluded + ' unmatched excluded' : '') : p.reason || a.used + ' vs ' + b?.used + ' ' + p.units + ' · ' + p.test;
      const restored = annotation.restored319?.every((value, i) => pair[i] === value);
      line.textContent = (restored ? 'Saved design · ' : '') + (annotation.donor_column ? 'Donor IDs from ' + annotation.donor_column + ' · ' : '') + names + method;
      const stat = (label, key) => '<tr><th scope="row">' + label + '</th>' + p.arms.map(r => '<td>' + r[key] + '</td>').join('') + '</tr>';
      const cols = p.arms.map(r => '<th scope="col">' + e(r.label) + '</th>').join('');
      const rows = stat('Samples', 'samples') + (annotation.donors ? stat('Donors', 'units') : '') + (p.pairs ? stat('Paired donors', 'used') + stat('Unmatched donors', 'excluded') : '');
      const notes = [p.outside ? p.outside + ' sample' + (p.outside === 1 ? '' : 's') + ' outside these groups.' : '', !p.reason && p.arms.some(r => r.samples > r.units) ? 'Repeated samples are averaged per donor in each group.' : '', p.reason ? 'No group test for this selection.' : b ? 'Group 1 minus group 2. Counts precede feature-specific missing values.' : ''].filter(Boolean);
      detail.innerHTML = '<table><thead><tr><th scope="col">Counts</th>' + cols + '</tr></thead><tbody>' + rows + '</tbody></table><p>' + e(notes.join(' ')) + '</p>';
    }
    draw(plan);
    return draw;
  }
  function inspect69(accepted201 = false, stage = null) {
    let version173 = 0,
      draw173 = null;
    function cancel173() {
      ++version173;
      draw173 = null;
      selected = null;
      $('#design173')?.remove();
    }
    const file = inp.files[0],
      type = kind.value;
    let labels = type === 'cluster' ? null : meta.files[0];
    const seq = attempt69;
    run.disabled = true;
    $('#format50').hidden = true;
    if (!/\.(csv|tsv|txt)$/i.test(file.name)) {
      message69(/\.(h5ad|rds|h5|h5seurat)$/i.test(file.name) ? 'For single-cell files, choose Single-cell mapping.' : 'Select a CSV or TSV matrix. Extract ZIP files first.', true);
      return;
    }
    if (file.size > 50 * 1024 * 1024) {
      message69('Use a matrix up to 50 MB.', true);
      return;
    }
    message69('Checking ' + file.name + '…');
    const w = worker = stage?.worker || new Worker('/v30/workcalc47.js');
    delay69 = setTimeout(() => {
      if (seq !== attempt69 || worker !== w) return;
      w.terminate();
      worker = null;
      run.disabled = true;
      message69('The local input check did not start. Reload the page and select the matrix again.', true);
    }, 15000);
    w.onerror = () => {
      if (seq !== attempt69 || worker !== w) return;
      clearTimeout(delay69);
      message69('Unable to start local analysis. Reload the page.', true);
    };
    w.onmessage = ({
      data: d
    }) => {
      if (seq !== attempt69 || worker !== w) return;
      clearTimeout(delay69);
      if (d.cmd === 'reading69') return;
      if (d.cmd === 'plan173') {
        if (d.ticket !== version173 || !draw173) return;
        draw173(d.plan173);
        checked69 = true;
        run.disabled = !!$('#choice201');
        return;
      }
      if (d.action === 'plan173' && d.ticket !== version173) return;
      if (d.cmd === 'error') {
        message69(d.message, true);
        return;
      }
      if (d.cmd !== 'checked69') return;
      $('#choice201')?.remove();
      checked69 = !d.issue;
      run.disabled = !checked69;
      const pending201 = !d.issue && !accepted201 && d.countLike201;
      if (pending201) {
        confirm201(type, () => {
          accepted201 = true;
          run.disabled = !checked69;
          const label = checkBox69.querySelector('.head69 strong');
          if (label) label.textContent = heading;
        });
      }
      const group = d.annotation && choice69(d.annotation);
      cancel173();
      const coverage = d.coverage;
      const hints = [];
      if (coverage && !d.issue) {
        if (coverage.ensembl > d.features * .5) hints.push('Use human gene symbols for atlas and program matching. Ensembl IDs detected.');
        if (d.features < 100) hints.push('Program scores need ≥100 measured genes per profile.');else hints.push(coverage.active + ' of ' + coverage.total + ' programs with ≥80% of gene IDs present');
        if (type === 'cluster') hints.push(coverage.markers + ' atlas marker IDs matched' + (coverage.markers < 150 ? ' · minimum 150 for annotation' : ''));
      }
      message69('', !!d.issue);
      const heading = fmt(d.features) + ' features × ' + fmt(d.samples.length) + (type === 'cluster' ? ' clusters' : ' samples') + (d.missing ? ' · ' + fmt(d.missing) + ' missing' : '');
      checkBox69.innerHTML = '<div class="head69"><strong>' + e(pending201 ? heading.replace(/ (clusters|samples)\b/, ' columns') : heading) + '</strong>' + (type !== 'cluster' ? '<button type="button" id="template69">Group template ↓</button>' : '') + '</div>' + (d.issue ? '<p class="issue69">' + e(d.issue) + '</p>' : '') + (d.plan173 ? '<section id="design173"></section>' : group ? '<p>' + (d.annotation.donor_column ? 'Donor IDs from <b>' + e(d.annotation.donor_column) + '</b> · ' : '') + e(group.test) + '</p>' : '') + (hints.length ? '<p>' + hints.map(e).join('<br>') + '</p>' : '') + (type === 'cluster' ? '' : '<details id="edit69"><summary>' + (labels ? 'Edit groups' : 'Assign groups') + '</summary><textarea aria-label="Sample groups" cols="20" rows="6" spellcheck="false" maxlength="1048576"></textarea><div class="editActions69"><button type="button" id="apply69">Apply groups</button>' + (labels ? '<button type="button" id="removeGroups69">Remove group table</button>' : '') + '<span>One row per sample · donor optional</span></div></details>') + '<details><summary>Preview input</summary><div class="scroll69"><table>' + d.preview.map((row, i) => '<tr>' + row.map((x, j) => {
        const tag = i && j ? 'td' : 'th';
        return '<' + tag + ' title="' + e(x) + '">' + e(x) + '</' + tag + '>';
      }).join('') + '</tr>').join('') + '</table></div>' + (group ? '<p>' + e(d.annotation.donors ? 'Donors' : 'Samples') + ' · ' + e(group.summary) + '</p>' : '') + '</details>';
      if (d.plan173) draw173 = setup173(d.annotation, d.plan173, pair => {
        checked69 = false;
        run.disabled = true;
        w.postMessage({
          cmd: 'plan173',
          pair,
          ticket: ++version173
        });
      });
      if ($('#template69')) $('#template69').onclick = () => template69(d.samples);
      if (type === 'cluster') return;
      const panel = $('#edit69'),
        text = $('#edit69 textarea'),
        apply = $('#apply69');
      const quote = s => '"' + s.replaceAll('"', '""') + '"';
      text.value = 'sample\tgroup\n' + d.samples.map(id => quote(id) + '\t').join('\n');
      if (labels && labels.size <= 1024 * 1024) {
        text.disabled = apply.disabled = true;
        labels.text().then(raw => {
          text.value = raw;
          text.disabled = apply.disabled = false;
          leave268.watch(text);
        }).catch(() => {
          text.disabled = apply.disabled = false;
          leave268.watch(text);
        });
      }
      panel.open = !!d.issue;
      if (!text.disabled) leave268.watch(text);
      text.oninput = () => {
        cancel173();
        checked69 = false;
        run.disabled = true;
        apply.textContent = 'Apply changes';
      };
      text.addEventListener('keydown', ev => {
        if (ev.key === 'Enter' && (ev.ctrlKey || ev.metaKey)) {
          ev.preventDefault();
          apply.click();
        }
      });
      regroup69 = () => {
        cancel173();
        stage268.remember();
        labels = meta.files[0];
        checked69 = false;
        run.disabled = true;
        message69('Checking groups…');
        w.postMessage({
          cmd: 'repair69',
          labels
        });
      };
      if ($('#removeGroups69')) $('#removeGroups69').onclick = () => {
        leave268.groupFile();
        meta.value = '';
        regroup69();
      };
      apply.onclick = () => {
        if (!text.value.trim()) {
          text.focus();
          return;
        }
        leave268.applied();
        oneFile69(meta, new File([text.value], 'edited-groups.tsv', {
          type: 'text/plain'
        }));
        regroup69();
      };
    };
    if (stage) w.onmessage({
      data: stage.checked
    });else w.postMessage({
      cmd: 'inspect69',
      kind: type,
      file,
      labels
    });
  }
  function input277(d) {
    const transform = {
      counts: 'log2(1 + 1e6 × count / sample total)',
      microbe: 'log2(count + 0.5), centered per sample'
    }[d.kind] || 'Input scale';
    return {
      tool: 'HiMOHub · Matrix analysis',
      schema: 1,
      exported: new Date().toISOString(),
      assay: kindTitles[d.kind],
      example: demoName ? samples[demoName].accession : null,
      input: {
        features: d.features,
        samples: d.samples.length,
        missing: d.missing
      },
      transform,
      scale: d.unit
    };
  }
  function analysis194(aggregate = false) {
    const d = stored;
    if (!d) return;
    const rows = d.annotation?.rows || [];
    const current = model && selected && model.ticket === ticket ? model : null;
    const m = current?.model;
    const rule = $('#diff47 .significance63');
    const metric = rule?.querySelector('select')?.value;
    const cutoff = rule?.querySelector('input')?.valueAsNumber;
    const family = $('[name=type47]')?.value === 'scores' ? 'programs' : 'rows';
    const visibleTest = current && metric && cutoff > 0 && cutoff <= 1 ? {
      family: family === 'rows' ? 'features' : 'programs',
      color_by: metric === 'p' ? 'Raw P' : 'BH q',
      cutoff,
      passing: current[family].filter(r => Number.isFinite(r[metric]) && r[metric] < cutoff).length
    } : undefined;
    const arms = current ? selected.map(g => new Set(rows.filter(r => r.group === g).map(r => r.donor))) : [];
    const record = {
      ...input277(d),
      ...(!aggregate && d.annotation?.donor_column ? {
        donor_column: d.annotation.donor_column
      } : {}),
      programs: d.scores.length ? {
        details: d.scores.map(s => ({
          name: s.name,
          genes: s.total,
          minimum_present: Math.min(...s.coverage),
          maximum_present: Math.max(...s.coverage),
          scored_samples: s.values.filter(Number.isFinite).length
        })),
        count: d.scores.length,
        scored: d.scores.filter(s => s.values.some(Number.isFinite)).length,
        method: 'Mean centered within-sample percentile ranks. ≥100 genes measured, ≥80% program coverage, variable input.'
      } : null,
      ...(m && current.dropped176 ? {
        test_sizes: {
          features: summary176(current.rows, current.dropped176, m),
          programs: summary176(current.programs, current.scores176, m)
        }
      } : {}),
      comparison: m ? {
        first: selected[0],
        second: selected[1],
        direction: 'first minus second',
        test: m.paired ? 'Two-sided paired t test' : 'Two-sided Welch t test',
        unit: m.donors ? 'donor' : 'sample',
        n1: m.n1,
        n2: m.n2,
        unmatched: m.excluded,
        correction: 'BH separately within each test family',
        display: visibleTest,
        features_tested: current.rows.length,
        programs_tested: current.programs.length
      } : null,
      public_comparison: !aggregate && current && family === 'programs' && $('#bridge143')?.open && scope143?.current ? {
        disease: scope143.current.name,
        code: scope143.current.dx,
        tissue: scope143.current.site,
        reference: 'study references',
        matrix_accession: scope143.accession145 || undefined,
        accession_origin: scope143.accession145 ? known143() ? 'example' : 'user' : undefined,
        matrix_accessions: scope143.sources150?.ids.length > 1 ? scope143.sources150.ids : undefined,
        evidence: scope143.filter,
        program_filter: scope143.query,
        bh_threshold: 0.05
      } : undefined,
      profiles: aggregate ? undefined : d.samples.map((id, j) => ({
        sample: id,
        group: rows[j]?.group,
        donor: d.annotation?.donors ? rows[j]?.donor : undefined,
        measured: d.observed[j],
        in_design: current ? selected.includes(rows[j].group) && (!m.paired || arms.every(set => set.has(rows[j].donor))) : undefined
      }))
    };
    return record;
  }
  function record69() {
    const record = analysis194();
    if (!record) return;
    dl('HiMOHub_analysis_record.json', JSON.stringify(record, null, 2), 'application/json');
    if (!assigned && stored.annotation) leave268.savedGroups();
  }
  function reset() {
    stop277?.();
    stage268.reset();
    leave268.reset();
    $('#choice201')?.remove();
    scope143 = null;
    programState99 = null;
    programView99 = false;
    memberHandler99 = null;
    ++attempt69;
    run.textContent = "Analyze";
    regroup69 = null;
    clearTimeout(delay69);
    checked69 = false;
    checkBox69.hidden = true;
    checkBox69.replaceChildren();
    $("#format50").hidden = false;
    worker?.terminate();
    worker = null;
    stored = model = null;
    leave268.releaseResult();
    source239?.caption266();
    selected = null;
    custom = null;
    active = null;
    assigned = '';
    status.textContent = '';
    root.replaceChildren();
    run.disabled = !inp.files.length;
  }
  function update(confirmed201 = false, stage = null) {
    reset();
    stage268.remember();
    if (!inp.files.length) selectedFile50 = null;
    $('#fname47').textContent = inp.files[0]?.name || (kind.value === 'cluster' ? 'Choose or drop a CSV or TSV matrix' : 'Select a CSV or TSV matrix, alone or with groups');
    $('#hint47').textContent = samples[kind.value].hint;
    guide50(kind.value);
    $('#meta47').hidden = kind.value === 'cluster';
    if (inp.files.length && meta.files.length && kind.value === 'cluster') twoFiles201();else if (inp.files.length) inspect69(confirmed201 === true, stage);
  }
  kind.onchange = () => {
    if (!stage268.start('type')) inp.files.length > 1 ? receive69() : update();
  };
  let selectedFile50;
  meta.onchange = () => {
    if (stage268.start('groups')) return;
    leave268.groupFile();
    regroup69 ? regroup69() : update();
  };
  function onMatrix50() {
    receive69();
  }
  inp.onchange = onMatrix50;
  $('#clear47').onclick = () => {
    const k = kind.value;
    form.reset();
    kind.value = k;
    update();
  };
  for (const name of ['dragenter', 'dragover', 'dragleave', 'drop']) drop.addEventListener(name, ev => {
    ev.preventDefault();
    drop.classList.toggle('over47', name === 'dragenter' || name === 'dragover');
    if (name === 'drop' && ev.dataTransfer.files.length) {
      inp.files = ev.dataTransfer.files;
      onMatrix50();
    }
  });
  function unpack218({
    values: v,
    repeated,
    features
  }) {
    let j = 0;
    return features.map(feature => {
      const r = {
        feature,
        effect: v[j++],
        p: v[j++],
        q: v[j++],
        a: v[j++],
        b: v[j++],
        na: v[j++],
        nb: v[j++]
      };
      if (repeated) {
        r.samples_a = v[j++];
        r.samples_b = v[j++];
      }
      return r;
    });
  }
  function begin(demo, view) {
    if (demo && local309()) {
      if (kinds.some(([key]) => key === demo)) window.open('/workspace#example=' + demo, '_blank', 'noopener,noreferrer');
      return;
    }
    const reuse69 = !demo && checked69 && worker;
    if (!reuse69) reset();
    checked69 = false;
    regroup69 = null;
    $('#edit69')?.remove();
    $('#design173')?.remove();
    demoName = demo;
    if (demo) {
      form.reset();
      kind.value = demo;
      update();
    }
    run.disabled = true;
    status.textContent = 'Analyzing profiles…';
    if (!reuse69) worker = new Worker('/v30/workcalc47.js');
    worker.onerror = () => {
      run.disabled = !inp.files.length;
      err30(status, new Error('Unable to load analysis code. Reload this page.'));
    };
    worker.onmessage = ({
      data: d,
      currentTarget
    }) => {
      if (worker !== currentTarget) return;
      if (d.ticket != null && d.ticket !== ticket) return;
      if (d.cmd === 'members99') {
        if (active === 'program') memberHandler99?.(d);
        return;
      }
      if (d.cmd === 'error') {
        if (d.action === 'load') {
          run.disabled = !inp.files.length;
          err30(status, new Error(d.message));
        } else if ($('#msg47')) {
          err30($('#msg47'), new Error(d.message));
          $('#cmp47')?.removeAttribute('disabled');
        }
        return;
      }
      if (d.cmd === 'done') {
        leave268.computed(d.matches.some(x => x.top.length));
        uploadId++;
        stored = d;
        status.textContent = '';
        run.disabled = !inp.files.length;
        const heading = demo ? samples[demo].title + ' · ' + samples[demo].accession : inp.files[0].name;
        root.innerHTML = '<div id="fileSummary47"><strong>' + e(heading) + '</strong> · ' + fmt(d.features) + ' features × ' + fmt(d.samples.length) + (d.kind === 'cluster' ? ' clusters' : ' samples') + ' · ' + e(d.unit) + (d.missing ? ' · ' + fmt(d.missing) + ' missing' : '') + '</div><div id="tabs47" class="tabs30"></div><div id="content47"></div>';
        if (demo) $('#fileSummary47').insertAdjacentHTML('beforeend', '<details><summary>Example design</summary>' + e(samples[demo].detail) + '</details>');
        choose(view === 'shannon' ? 'profiles' : view || (d.matches.some(x => x.top.length) ? 'match' : d.annotation && choice69(d.annotation).first ? 'compare' : d.scores.some(x => x.values.some(Number.isFinite)) ? 'program' : d.scores.length ? 'features' : 'qc'));
        if (view === 'shannon') {
          const select = $('[name=metric50]');
          select.value = 'shannon';
          select.onchange();
        }
        $('#fileSummary47').insertAdjacentHTML('beforeend', '<button type="button" id="record69" title="Download JSON with sample IDs, groups, analysis settings and test counts">Analysis record ↓</button>');
        $('#record69').onclick = record69;
        if (!demo) run.textContent = 'View results';
        root.scrollIntoView({
          block: 'start'
        });
      }
      if (d.cmd === 'groups') {
        leave268.applied();
        if (!demoName && d.labels) oneFile69(meta, new File([d.labels], 'edited-groups.tsv', {
          type: 'text/plain'
        }));
        stage268.remember();
        checkBox69.hidden = true;
        ticket++;
        stored.annotation = d.annotation;
        model = null;
        leave268.releaseResult();
        source239?.caption266();
        selected = null;
        assigned = '';
        choose('compare');
      }
      if (d.cmd === 'diff') {
        if (d.packed218) {
          d.rows = unpack218(d.packed218);
          delete d.packed218;
        }
        model = d;
        leave268.computed(d.rows.length || d.programs.length);
        if (active === 'compare') result();else if (active === 'features') $('#subset50')?.dispatchEvent(new Event('contrast212'));
      }
    };
    if (reuse69) worker.postMessage({
      cmd: 'load',
      reuse69: true,
      kind: kind.value
    });else worker.postMessage({
      cmd: 'load',
      reuse69: false,
      demo,
      file: inp.files[0],
      labels: kind.value === 'cluster' ? null : meta.files[0],
      kind: kind.value
    });
  }
  form.onsubmit = ev => {
    ev.preventDefault();
    if (inp.files[0] && !run.disabled) {
      if (stored) root.scrollIntoView();else begin();
    }
  };
  for (const runDemo of all('[data-demo]')) runDemo.onclick = () => begin(runDemo.dataset.demo);
  function currentPair212() {
    return model && model.ticket === ticket && selected?.length === 2 ? selected.slice() : null;
  }
  function choose(tab) {
    stop277?.();
    memberHandler99 = null;
    if (tab !== 'compare') programView99 = false;
    active = tab;
    const d = stored,
      tabs = [...(d.matches.length ? [['match', 'Atlas matches']] : []), ...(d.scores.length ? [['program', 'Program scores']] : []), ...(d.kind === 'cluster' ? [] : [['compare', 'Compare groups']]), ['features', 'Feature explorer'], ['variable', 'Heatmap'], ['profiles', {
        microbe: 'Diversity & composition',
        beta: 'Methylation profile',
        counts: 'Library size & depth',
        protein: 'Protein coverage',
        metabolite: 'Abundance & coverage'
      }[d.kind] || 'Profile summary'], ['qc', 'Samples & PCA']];
    $('#tabs47').innerHTML = tabs.map(([k, t]) => '<button data-go="' + k + '" class="' + (tab === k ? 'on' : '') + '">' + t + '</button>').join('');
    for (const b of all('[data-go]')) b.onclick = () => choose(b.dataset.go);
    const body = document.createElement('div');
    $('#content47').replaceChildren(body);
    if (tab === 'match') {
      const rows = d.matches.flatMap(r => (r.top.length ? r.top : [{}]).map((m, i) => ({
        sample: r.sample,
        rank: i + 1,
        cell_type: m.type,
        subtype: m.subtype,
        cluster: m.cluster,
        rho: m.rho,
        markers: r.shared,
        assessment: r.status
      })));
      body.innerHTML = box('Closest atlas profiles', '<button id="matchDL47">Download TSV</button>') + table30({
        sample: 'Cluster',
        cell_type: 'Cell type',
        subtype: 'Closest subtype',
        rho: 'Spearman ρ',
        markers: 'Markers',
        assessment: 'Match'
      }, rows.filter(r => r.rank === 1), {
        cell_type: r => r.cell_type ? '<span class="dot47" style="background:' + HimoPalette.cat(1, r.cell_type) + '"></span>' + e(r.cell_type) : '—',
        rho: r => r.rho == null ? '—' : '<div class="rho47"><span style="width:' + Math.max(0, r.rho * 80) + 'px"></span>' + r.rho.toFixed(3) + '</div>'
      }) + '<details class="manual47"><summary>Top three per cluster</summary>' + table30({
        sample: 'Cluster',
        rank: 'Rank',
        cell_type: 'Cell type',
        subtype: 'Subtype',
        cluster: 'Atlas cluster',
        rho: 'Spearman ρ'
      }, rows) + '</details>' + (demoName === 'cluster' ? '<p>Example profiles are drawn from <a href="/study?id=0">this atlas study</a> and overlap the reference.</p>' : '');
      $('#matchDL47').onclick = () => {
        saveRows('HiMOHub_matches', rows);
        leave268.releaseResult();
      };
    } else if (tab === 'program') heat(body);else if (tab === 'compare') compare(body);else if (tab === 'features') window.features50(body, d, worker, (feature, scope212) => {
      if (!model || model.ticket !== ticket || !selected) return null;
      const groups = [...new Set((stored.annotation?.rows || []).map(r => r.group))];
      if (scope212) {
        if (scope212.length !== 2 || scope212.some((g, i) => g !== selected[i] || !groups.includes(g))) return null;
      } else if (groups.length !== 2 || !groups.every(x => selected.includes(x))) return null;
      const row = model.rows.find(t => t.feature === feature);
      if (!row) return null;
      return {
        model: model.model,
        row: scope212 || groups[0] === selected[0] ? row : {
          ...row,
          na: row.nb,
          nb: row.na
        }
      };
    }, currentPair212);else if (tab === 'profiles' || tab === 'variable') window.profiles50(tab, body, d);else qc(body);
    if (programState99?.numbered) {
      for (const b of body.querySelectorAll('#matchDL47,#save50,#sampleTable47>.bar30>button,#tsv50')) {
        b.title = 'Includes the original sample or cluster IDs';
        if (b.id !== 'tsv50') b.textContent = 'TSV · with IDs';
      }
    }
  }
  let programState99 = null,
    programView99 = false,
    memberHandler99 = null,
    request99 = 0;
  const evidence99 = {
    "Interferon response": ["PF004", 54, 14, 0],
    "Mitotic cell cycle": ["PF006", 48, 6, 0],
    "S100 inflammatory response": ["PF011", 52, 14, 0],
    "Vascular inflammatory response": ["PF068", 55, 9, 0],
    "Cellular stress response": ["PF021", 37, 4, 0],
    "Immediate early inflammatory response": ["PF001", 48, 9, 2],
    "OSM and HBEGF expression": ["PF075", 51, 6, 0],
    "CHI3L2-associated response": ["PF036", 47, 8, 0],
    "Cytotoxic lymphocyte activity": ["PF009", 51, 4, 2],
    "IL4I1 and IDO1 expression": ["PF085", 43, 8, 0],
    "Scavenger receptor expression": ["PF071", 48, 6, 0],
    "Lymphoid chemokine expression": ["PF045", 44, 9, 0],
    "Complement and matrix remodeling": ["PF014", 48, 7, 0],
    "GPNMB-associated lipid remodeling": ["PF070", 50, 5, 1],
    "Hyaluronan turnover": ["PF079", 43, 6, 0],
    "Epithelial stress response": ["PF007", 25, 4, 0],
    "IL1R2-associated myeloid response": ["PF016", 49, 4, 1],
    "PLVAP-associated vascular identity": ["PF084", 48, 6, 0],
    "PKHD1L1-associated vascular identity": ["PF039", 39, 3, 1],
    "VEGFA and AREG expression": ["PF081", 47, 3, 0],
    "BRIP1 and CENPK expression": ["PF065", 40, 2, 0],
    "FOLR2-associated macrophage identity": ["PF077", 51, 4, 0],
    "Chitinase and metalloproteinase expression": ["PF078", 45, 3, 0],
    "CHI3L1-associated matrix turnover": ["PF019", 35, 4, 0],
    "CXCL13 and IL21 expression": ["PF017", 37, 1, 0],
    "H2AC11-associated histone expression": ["PF040", 15, 2, 0],
    "MLPH and FER1L6 expression": ["PF055", 44, 0, 1],
    "Fibrillar collagen expression": ["PF074", 47, 4, 1],
    "UTY and LRRN3 expression": ["PF035", 23, 0, 0],
    "IGF1 and FGF10 expression": ["PF034", 27, 1, 1],
    "HLA-DQA2 and FIBCD1 expression": ["PF033", 37, 2, 1],
    "FYB1 and LTB expression": ["PF032", 31, 2, 1],
    "UTY and ZFY expression": ["PF010", 3, 0, 0],
    "Plasmacytoid dendritic cell identity": ["PF020", 42, 3, 3],
    "Motile cilia assembly": ["PF022", 8, 1, 0],
    "Intestinal epithelial secretion": ["PF002", 38, 1, 0],
    "Intestinal nutrient absorption": ["PF024", 31, 1, 0],
    "Enteroendocrine secretion": ["PF025", 37, 1, 1],
    "L1TD1 and CA2 expression": ["PF026", 34, 2, 0],
    "CPVL and NRG3 expression": ["PF023", 34, 1, 0],
    "DPEP2 and RADIL expression": ["PF072", 45, 0, 0],
    "SDR16C5 and PERP expression": ["PF069", 33, 2, 0],
    "HMGA2-AS1 and VEGFC expression": ["PF063", 7, 0, 0],
    "LINC00463 and SIM2 expression": ["PF066", 3, 0, 0],
    "CPAMD8 and CYP4F12 expression": ["PF057", 13, 0, 0],
    "Mural cell contractility": ["PF059", 10, 0, 0],
    "Perivascular matrix organization": ["PF060", 43, 3, 1],
    "EYA4 and MCOLN2 expression": ["PF061", 39, 0, 0],
    "FABP4-associated lipid handling": ["PF056", 22, 2, 0],
    "NXPH4 and HRK expression": ["PF054", 39, 0, 1],
    "TOX2 and SLCO4C1 expression": ["PF053", 43, 1, 0],
    "Lymphatic endothelial identity": ["PF048", 45, 2, 1],
    "SLC4A10 and IL23R expression": ["PF049", 41, 0, 2],
    "TMIGD2 and LRRN3 expression": ["PF050", 40, 1, 3],
    "Hair keratin expression": ["PF051", 29, 1, 0],
    "ABCA6 and ADTRP expression": ["PF052", 50, 1, 1],
    "CD1 antigen presentation": ["PF037", 34, 2, 1],
    "Glandular secretion": ["PF043", 33, 1, 1],
    "ITLN2 and ANKRD1 expression": ["PF042", 35, 1, 0],
    "IgG4 and IgE expression": ["PF038", 3, 0, 0],
    "LGR6 and KCNJ16 expression": ["PF046", 3, 0, 0],
    "CRH and SST neuropeptide expression": ["PF047", 3, 0, 0],
    "CST6 and PDLIM3 expression": ["PF044", 39, 3, 3],
    "CES1 and LAG3 expression": ["PF027", 36, 0, 2],
    "ADAM12 and IL23R expression": ["PF028", 44, 2, 2],
    "Epidermal cornification": ["PF029", 25, 1, 0],
    "RFLNB-associated epithelial identity": ["PF030", 35, 1, 2],
    "Tuft cell differentiation": ["PF031", 23, 1, 1],
    "H3C2-associated histone expression": ["PF076", 19, 2, 0],
    "HLA-DQA2 and DSP expression": ["PF073", 22, 0, 0],
    "AFF3 and SHISA3 expression": ["PF083", 34, 1, 0],
    "Heat shock response": ["PF080", 30, 2, 0],
    "Colonic epithelial identity": ["PF082", 41, 1, 1],
    "EEF1G and NME2 expression": ["PF008", 25, 0, 1],
    "USP9Y and UTY expression": ["PF005", 14, 0, 0],
    "Platelet granule expression": ["PF012", 39, 2, 1],
    "Immunoglobulin expression": ["PF003", 4, 1, 0]
  };
  // Prebuilt public catalogue for the offline workspace. Join by program ID only.
  const demo143 = {
    "bulk": {
      "acc": "GSE230200",
      "dx": "06.02",
      "site": "Skin",
      "name": "Atopic dermatitis",
      "codes": ["PF001", "PF002", "PF004", "PF005", "PF006", "PF007", "PF008", "PF009", "PF011", "PF012", "PF014", "PF016", "PF017", "PF019", "PF020", "PF021", "PF022", "PF023", "PF024", "PF025", "PF026", "PF027", "PF028", "PF029", "PF030", "PF031", "PF032", "PF033", "PF034", "PF035", "PF036", "PF037", "PF039", "PF040", "PF042", "PF043", "PF044", "PF045", "PF048", "PF049", "PF050", "PF051", "PF052", "PF053", "PF054", "PF055", "PF057", "PF059", "PF060", "PF061", "PF065", "PF068", "PF069", "PF070", "PF071", "PF072", "PF073", "PF074", "PF075", "PF076", "PF077", "PF078", "PF079", "PF080", "PF081", "PF082", "PF083", "PF084", "PF085"]
    },
    "counts": {
      "acc": "GSE109843",
      "dx": "01.02",
      "site": "Blood",
      "name": "Systemic lupus erythematosus",
      "codes": ["PF001", "PF002", "PF004", "PF006", "PF007", "PF008", "PF009", "PF011", "PF012", "PF014", "PF016", "PF017", "PF019", "PF020", "PF021", "PF023", "PF024", "PF025", "PF026", "PF027", "PF028", "PF029", "PF030", "PF031", "PF032", "PF033", "PF034", "PF035", "PF036", "PF037", "PF039", "PF042", "PF043", "PF044", "PF045", "PF048", "PF049", "PF050", "PF051", "PF052", "PF053", "PF054", "PF055", "PF056", "PF057", "PF060", "PF061", "PF065", "PF068", "PF069", "PF070", "PF071", "PF072", "PF073", "PF074", "PF075", "PF077", "PF078", "PF079", "PF080", "PF081", "PF082", "PF083", "PF084", "PF085"]
    }
  };
  let scope143 = null,
    catalogue143 = null;
  function known143() {
    const entry = demo143[demoName];
    return entry?.acc === samples[demoName]?.accession ? entry : null;
  }
  function location143(dx, site, code) {
    return '/program-compare?' + new URLSearchParams({
      a: dx,
      siteA: site,
      b: dx,
      siteB: site,
      program: code
    });
  }
  function forProfile143(code) {
    const item = scope143?.current || known143();
    if (!item || !item.codes.includes(code)) return '';
    return '<div class="exact143"><a target="_blank" rel="noopener noreferrer" href="' + e(location143(item.dx, item.site, code)) + '">' + e(item.name + ' · ' + item.site.replaceAll('_', ' ')) + ' ↗</a> · Public disease vs study references</div>';
  }
  function load143() {
    if (catalogue143) return catalogue143;
    const titles = new Map(Object.entries(evidence99).map(([name, [code]]) => [code, name]));
    const data = [["01.01", "PBMC", "Rheumatoid arthritis", {
      "PF001": [-2, 0.741595182377, 0.187302853213],
      "PF004": [2, 1, 0.670639037922],
      "PF006": [2, 0.842220677985, 0.23001690635],
      "PF009": [-2, 0.734582286857, 0.183855133036],
      "PF011": [2, 0.55097673678, 0.112333028115],
      "PF012": [-2, 1, 1],
      "PF016": [2, 0.40393890662, 0.0722142586959],
      "PF021": [-2, 1, 0.793860367477],
      "PF027": [-2, 1, 0.319938138446],
      "PF028": [-2, 1, 0.68287125236],
      "PF036": [-2, 1, 0.510516423827],
      "PF037": [2, 1, 1],
      "PF049": [2, 1, 0.479666753769],
      "PF050": [2, 1, 1],
      "PF068": [-2, 1, 0.816716143564],
      "PF071": [2, 1, 0.852716804648],
      "PF073": [-2, 1, 0.350745156625],
      "PF075": [-2, 1, 0.805261127949],
      "PF077": [2, 1, 0.550595392076],
      "PF079": [-2, 1, 1],
      "PF080": [2, 1, 0.58568488462]
    }], ["01.01", "Synovium", "Rheumatoid arthritis", {
      "PF001": [4, 0.609246375459, 0.132555696753],
      "PF004": [4, 0.724556433178, 0.178589794104],
      "PF006": [4, 0.22929030561, 0.0327059203514],
      "PF009": [3, 0.556446158352, 0.114333685438],
      "PF011": [4, 0.664716042974, 0.153796974654],
      "PF012": [2, 1, 1],
      "PF014": [4, 1, 0.726607779247],
      "PF016": [-4, 1, 1],
      "PF021": [3, 1, 0.649056121452],
      "PF027": [2, 1, 1],
      "PF028": [-3, 1, 1],
      "PF033": [2, 1, 1],
      "PF036": [3, 0.246667372554, 0.0368998924786],
      "PF044": [3, 1, 0.408112018423],
      "PF045": [4, 0.537821945304, 0.107701955794],
      "PF048": [4, 1, 1],
      "PF049": [3, 1, 1],
      "PF050": [3, 1, 0.793357470535],
      "PF052": [4, 1, 0.870293988901],
      "PF053": [3, 1, 0.735135322603],
      "PF055": [-4, 1, 0.511599282018],
      "PF060": [-3, 1, 1],
      "PF065": [3, 1, 0.75337212958],
      "PF068": [4, 0.0507533356612, 0.00472977072537],
      "PF069": [3, 1, 0.682802842658],
      "PF070": [4, 0.24605086649, 0.0362197357671],
      "PF071": [4, 1, 1],
      "PF072": [3, 1, 1],
      "PF073": [2, 1, 1],
      "PF074": [-4, 1, 1],
      "PF075": [4, 1, 1],
      "PF077": [4, 1, 0.951313726385],
      "PF078": [4, 0.24482761937, 0.0358534170626],
      "PF079": [3, 0.736623034777, 0.1847996674],
      "PF080": [-2, 1, 1],
      "PF081": [-4, 0.55097673678, 0.112237440354],
      "PF083": [2, 1, 1],
      "PF084": [-4, 1, 1],
      "PF085": [3, 0.0109943266641, 0.00073602186873],
      "PF002": [-2, 1, 0.651029514419],
      "PF025": [-2, 1, 1],
      "PF082": [-2, 1, 1],
      "PF019": [2, 1, 1],
      "PF020": [-2, 1, 0.707193304893],
      "PF026": [-2, 1, 0.57024183821],
      "PF039": [2, 1, 0.925449832428],
      "PF054": [-2, 1, 1],
      "PF061": [2, 1, 1]
    }], ["01.02", "Blood", "Systemic lupus erythematosus", {
      "PF001": [6, 1.82864140569e-19, 9.04235004715e-22],
      "PF002": [5, 1, 0.764356727851],
      "PF004": [6, 2.90667907865e-19, 1.54787018262e-21],
      "PF006": [6, 1.09717187145e-11, 1.37720318592e-13],
      "PF009": [-6, 0.0610077575257, 0.00584783373772],
      "PF011": [6, 2.47531876911e-07, 4.42525607258e-09],
      "PF012": [-6, 0.00275323863842, 0.000141379694251],
      "PF014": [5, 0.00401602087005, 0.000220582078855],
      "PF016": [6, 0.0127158483148, 0.000875453992004],
      "PF017": [5, 1, 0.553725388009],
      "PF019": [-5, 1, 1],
      "PF020": [-6, 5.60189561377e-13, 5.96626387165e-15],
      "PF021": [5, 1.42116188491e-14, 1.3514281903e-16],
      "PF023": [-5, 1, 1],
      "PF024": [5, 0.788555594069, 0.206662154551],
      "PF025": [5, 0.629843605378, 0.138714129903],
      "PF026": [-5, 1, 1],
      "PF028": [-6, 0.00256598909257, 0.00012883627243],
      "PF030": [5, 0.734582286857, 0.18365418145],
      "PF032": [5, 1, 0.436995131752],
      "PF033": [-5, 0.684816983601, 0.164765190482],
      "PF034": [-5, 1, 0.674915297021],
      "PF036": [6, 0.0153075347128, 0.00106553018351],
      "PF037": [-6, 0.901412181957, 0.266754917293],
      "PF039": [5, 0.23349232779, 0.0340158088793],
      "PF042": [5, 0.512107010744, 0.100902027982],
      "PF043": [5, 0.111143541147, 0.0124311599743],
      "PF044": [-5, 0.317058530946, 0.0528229884193],
      "PF045": [5, 1, 0.508744015479],
      "PF048": [5, 1, 0.755187414775],
      "PF049": [-6, 0.00419618120326, 0.000233032505011],
      "PF050": [-6, 6.51555273228e-09, 9.91335524121e-11],
      "PF051": [-5, 1, 1],
      "PF052": [-6, 1, 0.509296048127],
      "PF053": [6, 0.406458613552, 0.0729739313794],
      "PF054": [6, 1, 0.406849364161],
      "PF055": [5, 0.676151329802, 0.15938470143],
      "PF057": [3, 0.671597445075, 0.156850829698],
      "PF060": [5, 1, 1],
      "PF061": [5, 1, 0.666893649495],
      "PF065": [-5, 0.487386020261, 0.095104232938],
      "PF068": [6, 6.236023754059999e-14, 6.16723535967e-16],
      "PF069": [5, 0.640682432698, 0.142807115086],
      "PF070": [6, 8.46088310851e-07, 1.67351054257e-08],
      "PF071": [6, 0.348453685272, 0.0596440313322],
      "PF072": [5, 1, 0.775956960621],
      "PF074": [-5, 0.0251973952734, 0.00190729618083],
      "PF075": [6, 0.246667372554, 0.0368580717236],
      "PF077": [6, 0.246667372554, 0.036411917897],
      "PF078": [5, 1, 0.376715755109],
      "PF079": [6, 1, 0.557955978554],
      "PF081": [6, 0.291949723976, 0.0474182320798],
      "PF082": [5, 1, 0.407010551531],
      "PF084": [5, 1, 1],
      "PF085": [5, 1, 1],
      "PF031": [3, 1, 0.915196350331],
      "PF056": [3, 0.863637010137, 0.240464926367],
      "PF007": [2, 1, 1],
      "PF008": [2, 1, 1],
      "PF027": [3, 1, 1],
      "PF029": [2, 1, 1],
      "PF035": [-2, 1, 1],
      "PF073": [-3, 1, 0.681525068488],
      "PF080": [2, 1, 0.336057573054],
      "PF083": [-2, 1, 0.958479393369]
    }], ["01.02", "PBMC", "Systemic lupus erythematosus", {
      "PF001": [6, 1, 0.803893207193],
      "PF002": [4, 0.732315173186, 0.182173496867],
      "PF004": [6, 0.00268875964106, 0.00013704594595],
      "PF006": [6, 0.107478652475, 0.0118116916291],
      "PF009": [-6, 7.34770685792e-05, 2.23589406099e-06],
      "PF011": [6, 0.128588252271, 0.0152114668909],
      "PF012": [-5, 1, 1],
      "PF014": [4, 0.109322350212, 0.0121423074408],
      "PF016": [6, 0.273208553651, 0.0430835447224],
      "PF017": [4, 1, 1],
      "PF019": [3, 0.596786072618, 0.127801658001],
      "PF020": [-6, 0.193107748835, 0.0265165071622],
      "PF021": [5, 0.877064609044, 0.246538891626],
      "PF023": [4, 1, 1],
      "PF024": [-4, 1, 0.470016886823],
      "PF025": [4, 0.903096019926, 0.267596728612],
      "PF026": [4, 1, 1],
      "PF028": [-6, 0.276428503174, 0.0438458295258],
      "PF030": [-4, 1, 1],
      "PF031": [4, 1, 1],
      "PF032": [-4, 0.00715103866659, 0.000432489596039],
      "PF033": [-4, 1, 1],
      "PF034": [-4, 0.793049180902, 0.211797450179],
      "PF036": [6, 1, 0.595163725554],
      "PF037": [-4, 1, 0.92725279441],
      "PF039": [3, 0.814341006112, 0.220234482825],
      "PF042": [-4, 1, 1],
      "PF043": [-4, 1, 1],
      "PF044": [-4, 1, 1],
      "PF045": [4, 1, 0.71270293732],
      "PF048": [-4, 1, 1],
      "PF049": [-6, 0.220382693508, 0.0311433264062],
      "PF050": [-5, 0.0494057392694, 0.00454780863568],
      "PF051": [4, 1, 1],
      "PF052": [-5, 1, 1],
      "PF053": [5, 1, 0.735909689212],
      "PF054": [-4, 1, 1],
      "PF055": [4, 1, 0.737370652129],
      "PF056": [3, 1, 0.482226337461],
      "PF060": [-4, 1, 0.349631131808],
      "PF061": [-4, 1, 0.815586983046],
      "PF065": [4, 1, 1],
      "PF068": [6, 1, 0.342171869984],
      "PF069": [5, 0.352590759134, 0.0610227445439],
      "PF070": [5, 0.159945188078, 0.0207460285792],
      "PF071": [5, 0.439840685176, 0.0804729439215],
      "PF072": [-4, 1, 1],
      "PF074": [-4, 0.405189034827, 0.0725918734893],
      "PF075": [6, 1, 1],
      "PF077": [5, 0.355584565553, 0.0616855960255],
      "PF078": [4, 0.335203553829, 0.0568660270095],
      "PF079": [6, 0.893169625751, 0.259062414293],
      "PF081": [5, 1, 0.650055256575],
      "PF082": [-4, 0.216057589604, 0.0301609491763],
      "PF084": [4, 0.179451452487, 0.0239587142727],
      "PF085": [5, 1, 0.684692204512],
      "PF007": [2, 1, 0.445173437519],
      "PF008": [4, 1, 1],
      "PF027": [-5, 0.644449063893, 0.145705768504],
      "PF029": [2, 1, 1],
      "PF035": [-2, 1, 0.908107212307],
      "PF040": [3, 1, 0.861662555633],
      "PF073": [-4, 1, 1],
      "PF076": [4, 1, 0.392104079249],
      "PF080": [5, 0.249249933776, 0.0381127703986],
      "PF083": [-3, 1, 0.498229618505]
    }], ["01.03", "Blood", "Axial spondyloarthritis", {
      "PF001": [2, 1, 1],
      "PF002": [2, 1, 0.397546447504],
      "PF004": [2, 1, 0.367674342815],
      "PF006": [3, 1, 1],
      "PF008": [-2, 1, 1],
      "PF009": [-4, 0.111143541147, 0.0125982408756],
      "PF011": [4, 1, 0.761089917902],
      "PF012": [3, 0.475454064256, 0.0904248885994],
      "PF014": [2, 0.901407619749, 0.263068716856],
      "PF016": [2, 1, 0.328288195499],
      "PF017": [2, 1, 1],
      "PF019": [2, 0.901407619749, 0.265878859691],
      "PF020": [3, 1, 1],
      "PF021": [3, 1, 0.35715518302],
      "PF023": [2, 0.961270166607, 0.296900485084],
      "PF024": [2, 1, 0.578897841716],
      "PF025": [2, 1, 0.481792958899],
      "PF026": [2, 1, 0.446075244164],
      "PF027": [-2, 1, 1],
      "PF028": [-3, 1, 1],
      "PF030": [2, 1, 0.531182128903],
      "PF032": [2, 1, 0.360594975881],
      "PF033": [2, 1, 0.974624740841],
      "PF034": [2, 1, 0.575530627406],
      "PF036": [2, 1, 1],
      "PF037": [2, 1, 1],
      "PF039": [2, 0.791251775936, 0.210378467623],
      "PF040": [-2, 1, 0.844508688844],
      "PF042": [2, 0.897499191514, 0.260817566495],
      "PF043": [2, 1, 0.957678004603],
      "PF044": [2, 1, 0.875081939978],
      "PF045": [2, 1, 1],
      "PF048": [2, 1, 0.448363617568],
      "PF049": [-3, 1, 0.556754793644],
      "PF050": [3, 1, 1],
      "PF051": [2, 0.576761002865, 0.121977602736],
      "PF052": [2, 1, 1],
      "PF053": [2, 1, 1],
      "PF054": [2, 1, 1],
      "PF055": [2, 1, 0.777052268037],
      "PF060": [2, 1, 0.677741812878],
      "PF061": [2, 1, 0.524035223266],
      "PF065": [-2, 1, 1],
      "PF068": [4, 0.644576278638, 0.146126839889],
      "PF069": [2, 1, 1],
      "PF070": [2, 0.648116920902, 0.148519762059],
      "PF071": [-2, 1, 1],
      "PF072": [2, 1, 1],
      "PF074": [-2, 1, 1],
      "PF075": [3, 0.648116920902, 0.147656094319],
      "PF076": [2, 1, 1],
      "PF077": [2, 0.661178799798, 0.152492270255],
      "PF078": [2, 0.875963351647, 0.2458046622],
      "PF079": [2, 0.901407619749, 0.26625257277],
      "PF080": [-2, 1, 1],
      "PF081": [2, 1, 0.387005185737],
      "PF082": [-2, 1, 1],
      "PF084": [2, 1, 0.794172163661],
      "PF085": [-2, 1, 1]
    }], ["01.04", "Blood", "Sj\u00f6gren syndrome", {
      "PF004": [2, 5.15855547364e-06, 1.1576826662e-07],
      "PF009": [-2, 1, 1],
      "PF011": [2, 1, 0.498444005638],
      "PF077": [2, 0.134246143409, 0.0164725122504]
    }], ["01.04", "PBMC", "Sj\u00f6gren syndrome", {
      "PF001": [2, 1, 1],
      "PF004": [2, 0.370476233576, 0.0648227719457],
      "PF006": [2, 1, 0.521894078065],
      "PF009": [-2, 1, 0.495605004072],
      "PF011": [2, 1, 0.585520772666],
      "PF016": [2, 1, 0.773967528092],
      "PF028": [-2, 0.279945855987, 0.0449802571918],
      "PF036": [2, 1, 0.370622236463],
      "PF049": [-2, 1, 0.479636885205],
      "PF050": [-2, 0.679534613119, 0.162581693287],
      "PF052": [2, 0.995754508461, 0.317263214923],
      "PF054": [-2, 1, 1],
      "PF065": [2, 1, 1],
      "PF068": [2, 0.809559539639, 0.218017555749],
      "PF075": [2, 1, 1],
      "PF076": [2, 1, 1]
    }], ["01.04", "Salivary", "Sj\u00f6gren syndrome", {
      "PF004": [3, 0.232446059191, 0.0336924172655],
      "PF006": [3, 1, 0.515926710872],
      "PF009": [3, 0.258383201014, 0.0400007466005],
      "PF011": [3, 1, 1],
      "PF014": [-4, 1, 1],
      "PF016": [-3, 1, 0.636670203164],
      "PF019": [3, 1, 0.950119903773],
      "PF021": [-3, 0.759647127479, 0.194173780778],
      "PF026": [-3, 0.642281887772, 0.144873776892],
      "PF027": [2, 1, 0.747739391855],
      "PF028": [3, 1, 1],
      "PF036": [3, 1, 1],
      "PF045": [3, 0.699021654531, 0.169547250224],
      "PF048": [-3, 1, 1],
      "PF052": [-3, 1, 0.844402851191],
      "PF053": [3, 0.863154379072, 0.2400022256],
      "PF060": [-3, 0.906142917512, 0.26989180428],
      "PF068": [4, 0.70372737747, 0.172060438716],
      "PF070": [3, 1, 0.861931998103],
      "PF071": [4, 1, 0.665248321825],
      "PF072": [-3, 1, 1],
      "PF073": [-2, 1, 1],
      "PF074": [-3, 1, 0.985364555203],
      "PF075": [-3, 1, 1],
      "PF077": [4, 1, 1],
      "PF078": [4, 1, 0.593669500595],
      "PF080": [-2, 1, 1],
      "PF081": [-3, 0.286609594014, 0.0463328556318],
      "PF084": [-3, 0.459721312554, 0.0865584061294],
      "PF085": [3, 0.757173536087, 0.192064025265],
      "PF001": [2, 0.901407619749, 0.264726220767],
      "PF017": [2, 1, 1],
      "PF020": [2, 1, 1],
      "PF023": [-2, 1, 1],
      "PF032": [-2, 1, 1],
      "PF033": [-2, 1, 0.674838404586],
      "PF037": [2, 0.555220486417, 0.113409433703],
      "PF039": [-2, 1, 0.917935171114],
      "PF042": [-2, 1, 1],
      "PF044": [-2, 1, 0.803304740423],
      "PF049": [2, 1, 0.660067708044],
      "PF050": [2, 1, 1],
      "PF054": [-2, 1, 0.725512214042],
      "PF055": [-2, 0.300176058785, 0.0493252405459],
      "PF057": [-2, 1, 1],
      "PF061": [-2, 0.879961528717, 0.247923818687],
      "PF065": [2, 1, 0.763251475037],
      "PF069": [2, 1, 0.905248103313],
      "PF079": [2, 1, 1],
      "PF082": [-2, 1, 1]
    }], ["01.05", "Blood", "Systemic sclerosis", {
      "PF004": [2, 0.00115741543159, 5.45909142326e-05],
      "PF006": [2, 1, 0.737652553211],
      "PF008": [-2, 1, 0.890859280272],
      "PF009": [-2, 0.111143541147, 0.0125869568069],
      "PF011": [2, 0.0124859693266, 0.000854878082463],
      "PF012": [2, 1, 1],
      "PF016": [2, 1, 0.879306947323],
      "PF020": [-2, 1, 1],
      "PF021": [-2, 1, 1],
      "PF027": [-2, 0.0160555484077, 0.00112981226909],
      "PF033": [-2, 1, 0.925920727145],
      "PF035": [-2, 1, 0.361522845479],
      "PF036": [2, 0.0715132817374, 0.00730221592646],
      "PF037": [2, 0.642281887772, 0.144523958215],
      "PF049": [-2, 1, 0.397293798841],
      "PF050": [-2, 1, 1],
      "PF068": [2, 1, 0.609225294465],
      "PF075": [2, 1, 1],
      "PF077": [2, 1, 0.364588452833],
      "PF079": [-2, 1, 0.82624769758],
      "PF080": [2, 1, 1],
      "PF085": [2, 1, 0.676479478397]
    }], ["01.05", "PBMC", "Systemic sclerosis", {
      "PF001": [-2, 1, 1],
      "PF002": [2, 1, 0.675990416256],
      "PF004": [2, 0.478176147773, 0.0913063621842],
      "PF006": [2, 1, 0.787558866857],
      "PF007": [2, 1, 1],
      "PF008": [-2, 1, 0.616409348949],
      "PF009": [-2, 0.119227459911, 0.0138320179813],
      "PF011": [2, 1, 0.34052078529],
      "PF012": [2, 1, 0.750004805555],
      "PF014": [2, 1, 0.461559970134],
      "PF016": [2, 0.925302473082, 0.279104169325],
      "PF017": [-2, 1, 1],
      "PF019": [2, 1, 1],
      "PF020": [-2, 1, 0.925201741271],
      "PF021": [2, 1, 1],
      "PF023": [2, 1, 0.690515031751],
      "PF024": [2, 1, 1],
      "PF025": [-2, 1, 1],
      "PF026": [-2, 1, 0.635649376415],
      "PF027": [-2, 0.22940040063, 0.0328088819464],
      "PF028": [-2, 0.612441723262, 0.133483875021],
      "PF029": [2, 1, 1],
      "PF030": [-2, 1, 1],
      "PF031": [-2, 1, 1],
      "PF032": [-2, 1, 0.979759506222],
      "PF033": [2, 1, 1],
      "PF034": [-2, 1, 0.762632610148],
      "PF035": [-2, 1, 0.458407590656],
      "PF036": [2, 1, 0.806830963795],
      "PF037": [2, 1, 1],
      "PF039": [2, 1, 0.800884012134],
      "PF040": [-2, 1, 1],
      "PF042": [2, 1, 0.615569540729],
      "PF043": [2, 1, 1],
      "PF044": [-2, 1, 1],
      "PF045": [2, 0.478176147773, 0.0912193435944],
      "PF048": [2, 1, 0.793677605087],
      "PF049": [-2, 0.685366398415, 0.165665624372],
      "PF050": [-2, 1, 0.785302074794],
      "PF052": [-2, 1, 0.566630792593],
      "PF053": [-2, 1, 1],
      "PF054": [-2, 1, 0.447346073706],
      "PF055": [2, 1, 0.722670569236],
      "PF056": [2, 0.631842773794, 0.139635089986],
      "PF060": [-2, 1, 0.805763673631],
      "PF061": [-2, 1, 1],
      "PF065": [-2, 1, 1],
      "PF068": [-2, 1, 1],
      "PF069": [2, 1, 0.398454844314],
      "PF070": [2, 1, 0.370195988137],
      "PF071": [2, 0.593456548874, 0.126856423696],
      "PF072": [2, 1, 1],
      "PF073": [-2, 1, 1],
      "PF074": [-2, 1, 0.451888992222],
      "PF075": [-2, 1, 1],
      "PF076": [2, 1, 1],
      "PF077": [2, 0.129084087943, 0.0153883331105],
      "PF078": [2, 1, 0.556558228788],
      "PF079": [-2, 1, 0.677368227738],
      "PF080": [2, 0.251692267848, 0.038755511299],
      "PF081": [2, 1, 0.427279171752],
      "PF082": [2, 1, 1],
      "PF083": [-2, 1, 0.597861294593],
      "PF084": [2, 0.818274466899, 0.221609517091],
      "PF085": [2, 1, 0.49530014076]
    }], ["01.05", "Skin", "Systemic sclerosis", {
      "PF001": [-3, 1, 0.407354126365],
      "PF004": [2, 4.7667268747e-05, 1.37798114293e-06],
      "PF006": [3, 1, 0.343458914356],
      "PF007": [3, 0.642281887772, 0.144660434723],
      "PF008": [2, 1, 0.370077137765],
      "PF009": [2, 3.62180868964e-07, 6.61265945617e-09],
      "PF011": [2, 0.0008215814714, 3.56258226472e-05],
      "PF014": [3, 0.089003277148, 0.00920840296092],
      "PF016": [3, 1, 0.785288996323],
      "PF017": [2, 0.0960496188978, 0.0100835659246],
      "PF020": [2, 0.000681237839665, 2.90219239416e-05],
      "PF021": [-2, 1, 1],
      "PF027": [2, 1, 1],
      "PF028": [2, 0.48038653611, 0.0920938813995],
      "PF029": [-3, 0.13666213585, 0.0171071308247],
      "PF033": [2, 1, 0.984694450652],
      "PF036": [3, 0.0633584228491, 0.00621775317423],
      "PF038": [2, 0.0883424999516, 0.00910643495127],
      "PF039": [2, 0.17689029663, 0.02354948795],
      "PF040": [2, 1, 0.465659263829],
      "PF043": [3, 1, 1],
      "PF044": [-3, 0.971821787139, 0.303486377802],
      "PF045": [2, 0.044444175674, 0.00393894748271],
      "PF048": [-3, 1, 1],
      "PF051": [2, 1, 0.409255260047],
      "PF052": [2, 0.0326616635901, 0.00263380474747],
      "PF053": [2, 0.364942253289, 0.0637156691744],
      "PF054": [-2, 1, 1],
      "PF059": [2, 0.519169853392, 0.102835676831],
      "PF060": [3, 1, 0.402881240548],
      "PF061": [2, 0.146197621855, 0.0185179947043],
      "PF065": [2, 0.00342105651357, 0.000180877464962],
      "PF068": [-3, 1, 1],
      "PF069": [-2, 0.136328219763, 0.0170086177566],
      "PF070": [3, 1, 0.818823374645],
      "PF071": [3, 0.000460829181816, 1.73534001521e-05],
      "PF072": [-2, 1, 1],
      "PF073": [2, 1, 0.569985804142],
      "PF074": [3, 1, 1],
      "PF075": [3, 1, 1],
      "PF076": [2, 0.901407619749, 0.266259341653],
      "PF077": [3, 0.000574788303006, 2.33539654189e-05],
      "PF078": [3, 0.944347697457, 0.288440928512],
      "PF079": [2, 0.249301491884, 0.0382154816392],
      "PF080": [-2, 1, 1],
      "PF081": [3, 0.108020057609, 0.0119154875263],
      "PF083": [2, 0.135773112407, 0.0168877169103],
      "PF084": [2, 0.0154068232706, 0.00107830181886],
      "PF085": [3, 2.19606283836e-05, 6.01432196128e-07]
    }], ["01.06", "Muscle", "Polymyositis", {
      "PF011": [2, 0.519169853392, 0.102886075929],
      "PF014": [2, 0.0190306499153, 0.00138259951838],
      "PF045": [2, 0.123744552805, 0.0144972697846],
      "PF055": [2, 1, 0.770253223831],
      "PF068": [2, 0.247901989275, 0.0375020745671],
      "PF070": [2, 0.0361159921359, 0.00299478367654],
      "PF074": [2, 0.880317600977, 0.250020924797],
      "PF075": [2, 1, 0.660233633567],
      "PF077": [2, 0.017742229877, 0.00127549693677],
      "PF081": [2, 1, 1],
      "PF082": [2, 1, 1],
      "PF084": [2, 1, 0.362153245625]
    }], ["01.07", "Muscle", "Dermatomyositis", {
      "PF001": [2, 1, 0.675852121037],
      "PF004": [2, 0.0114409822714, 0.000770275337407],
      "PF006": [3, 0.550336239202, 0.111783777761],
      "PF009": [2, 0.626963630779, 0.137364416633],
      "PF011": [3, 0.246667372554, 0.0371136796456],
      "PF012": [2, 1, 1],
      "PF014": [3, 0.0900786932461, 0.00935393048923],
      "PF016": [2, 0.455953215264, 0.0854269086791],
      "PF020": [2, 1, 1],
      "PF021": [2, 1, 0.499585757612],
      "PF036": [2, 0.104794414316, 0.0113576073737],
      "PF039": [2, 1, 0.366948630797],
      "PF044": [2, 1, 0.320652039681],
      "PF045": [3, 0.0399674676064, 0.00342057063958],
      "PF048": [3, 1, 0.463118544653],
      "PF052": [2, 0.963490326873, 0.298319180705],
      "PF053": [2, 1, 0.343313998442],
      "PF060": [2, 1, 0.460178447045],
      "PF068": [3, 0.0477852780574, 0.00430776375032],
      "PF070": [3, 0.214785598427, 0.0299016846802],
      "PF071": [2, 0.0715132817374, 0.0073172585726],
      "PF072": [2, 1, 1],
      "PF074": [3, 0.329974245811, 0.0556023548476],
      "PF075": [3, 0.702384927658, 0.170987582237],
      "PF077": [3, 0.0320760996673, 0.00256722230222],
      "PF079": [-2, 1, 0.872447339818],
      "PF081": [3, 1, 0.477318139802],
      "PF084": [3, 0.114855655203, 0.0132374528439],
      "PF055": [-2, 1, 0.428002703686],
      "PF082": [2, 1, 1]
    }], ["01.07", "Skin", "Dermatomyositis", {
      "PF001": [2, 0.933178914032, 0.282899807715],
      "PF002": [-2, 1, 0.750988288085],
      "PF004": [2, 0.00921393761986, 0.000595804258416],
      "PF005": [-2, 1, 0.958520566738],
      "PF006": [2, 1, 1],
      "PF007": [2, 1, 1],
      "PF009": [2, 0.279076166448, 0.0445842487289],
      "PF011": [2, 0.103570897876, 0.0110701492215],
      "PF012": [-2, 1, 0.824792968543],
      "PF014": [2, 0.638309363022, 0.141792570561],
      "PF016": [2, 0.759382505902, 0.193528443878],
      "PF017": [2, 1, 0.789129669356],
      "PF019": [2, 0.301744671121, 0.0496977720027],
      "PF020": [-2, 1, 1],
      "PF022": [-2, 1, 1],
      "PF023": [-2, 1, 1],
      "PF024": [-2, 1, 0.466096805553],
      "PF025": [-2, 1, 1],
      "PF026": [-2, 0.984362224669, 0.311146827197],
      "PF027": [2, 1, 1],
      "PF028": [2, 1, 1],
      "PF029": [2, 1, 1],
      "PF030": [-2, 1, 0.652870627321],
      "PF031": [-2, 1, 0.657764548305],
      "PF032": [2, 1, 1],
      "PF033": [-2, 1, 0.533236332866],
      "PF034": [2, 1, 0.616061762713],
      "PF035": [-2, 1, 1],
      "PF036": [2, 1, 1],
      "PF037": [2, 1, 1],
      "PF039": [2, 0.0256443686952, 0.00195143763625],
      "PF042": [-2, 1, 1],
      "PF043": [-2, 1, 0.976352656878],
      "PF044": [-2, 1, 1],
      "PF045": [2, 0.0380576669194, 0.00320135521107],
      "PF048": [2, 0.673162407922, 0.157728430308],
      "PF049": [-2, 1, 1],
      "PF050": [-2, 1, 0.696308839761],
      "PF051": [-2, 0.872087053227, 0.243149414232],
      "PF052": [2, 0.190754228367, 0.0259756613752],
      "PF053": [-2, 1, 1],
      "PF054": [-2, 0.25984231882, 0.0403254720725],
      "PF055": [-2, 1, 0.477287249485],
      "PF057": [-2, 1, 1],
      "PF059": [-2, 1, 1],
      "PF060": [2, 0.676151329802, 0.159152715207],
      "PF061": [2, 0.76365852319, 0.196649096459],
      "PF065": [2, 0.567871423272, 0.118585550162],
      "PF068": [2, 0.255898622826, 0.0395187679221],
      "PF069": [-2, 1, 1],
      "PF070": [2, 1, 0.489388114261],
      "PF071": [2, 0.00491307618028, 0.000281568272514],
      "PF072": [-2, 0.873352084353, 0.244065062735],
      "PF074": [2, 1, 0.795813123765],
      "PF075": [2, 1, 0.613740054708],
      "PF077": [2, 0.0664468903066, 0.0066472164894],
      "PF078": [2, 1, 1],
      "PF079": [2, 1, 0.802739315524],
      "PF081": [2, 1, 0.998428860578],
      "PF082": [-2, 1, 1],
      "PF083": [-2, 1, 0.751826947697],
      "PF084": [2, 1, 0.663414875667],
      "PF085": [2, 1, 0.395464911685]
    }], ["01.08", "PBMC", "Beh\u00e7et disease", {
      "PF009": [-2, 1, 0.901086194344],
      "PF068": [2, 1, 1]
    }], ["01.11", "Blood", "Still disease", {
      "PF001": [2, 1, 0.600812167229],
      "PF002": [-2, 1, 1],
      "PF004": [2, 1, 1],
      "PF006": [2, 1, 0.820567640114],
      "PF009": [-2, 0.296219059651, 0.0484496750284],
      "PF011": [2, 0.0436661393843, 0.00381479921824],
      "PF012": [2, 0.684816983601, 0.165147952683],
      "PF014": [2, 0.135380731134, 0.0167874166412],
      "PF016": [2, 0.984114484468, 0.310030237127],
      "PF017": [-2, 1, 1],
      "PF019": [2, 0.908605964788, 0.271303036272],
      "PF020": [-2, 0.415246339451, 0.0748675408519],
      "PF021": [2, 0.880317600977, 0.250466932496],
      "PF023": [2, 1, 1],
      "PF024": [2, 1, 0.378944003175],
      "PF025": [2, 1, 1],
      "PF026": [2, 1, 1],
      "PF028": [-2, 0.438725716704, 0.0801020707562],
      "PF030": [2, 1, 1],
      "PF032": [2, 1, 0.978275302815],
      "PF033": [-2, 0.731638771715, 0.181660317811],
      "PF034": [-2, 1, 1],
      "PF036": [2, 0.676816307189, 0.161158998973],
      "PF037": [-2, 0.731638771715, 0.181328622459],
      "PF039": [2, 0.541650328724, 0.108783329618],
      "PF042": [-2, 1, 1],
      "PF043": [2, 1, 0.360351526315],
      "PF044": [-2, 0.40282739491, 0.0718623233977],
      "PF045": [-2, 1, 0.986244831245],
      "PF048": [2, 1, 1],
      "PF049": [-2, 0.443832146185, 0.081961762952],
      "PF050": [-2, 0.232446059191, 0.0337749694222],
      "PF051": [-2, 1, 1],
      "PF052": [-2, 1, 0.74664390416],
      "PF053": [2, 1, 0.974670284111],
      "PF054": [-2, 1, 0.821716313699],
      "PF055": [2, 1, 0.595799025379],
      "PF060": [2, 1, 0.526674434726],
      "PF061": [2, 1, 0.579206214629],
      "PF065": [-2, 1, 1],
      "PF068": [2, 0.349489748358, 0.0602201810599],
      "PF069": [-2, 1, 0.781880137138],
      "PF070": [2, 0.791210500022, 0.208679655251],
      "PF071": [2, 1, 0.802819706702],
      "PF072": [2, 1, 1],
      "PF074": [-2, 0.106200597692, 0.0115935989113],
      "PF075": [2, 1, 0.49242574498],
      "PF077": [2, 0.854198913628, 0.235887566107],
      "PF078": [2, 0.724972845816, 0.178968192063],
      "PF079": [2, 1, 0.344879842351],
      "PF081": [2, 1, 1],
      "PF082": [-2, 1, 1],
      "PF084": [2, 1, 1],
      "PF085": [2, 0.879961528717, 0.248254690358]
    }], ["02.01", "Blood", "Crohn disease", {
      "PF001": [2, 1, 0.963106251958],
      "PF002": [2, 1, 0.723952224717],
      "PF004": [3, 1, 1],
      "PF006": [2, 0.938450106206, 0.285811926558],
      "PF007": [2, 1, 1],
      "PF009": [-3, 0.0697137520487, 0.00702706135143],
      "PF011": [3, 0.648116920902, 0.148533819701],
      "PF012": [2, 1, 1],
      "PF014": [2, 1, 1],
      "PF016": [2, 0.614653173061, 0.134199665781],
      "PF017": [-2, 1, 1],
      "PF019": [2, 1, 0.784256037196],
      "PF020": [-3, 0.133292081627, 0.0162242168584],
      "PF021": [-2, 1, 1],
      "PF023": [2, 0.791210500022, 0.208441507101],
      "PF024": [2, 1, 0.494666425357],
      "PF025": [-2, 1, 1],
      "PF026": [-2, 1, 1],
      "PF027": [-2, 1, 0.559593283357],
      "PF028": [-2, 1, 1],
      "PF029": [2, 1, 1],
      "PF030": [2, 1, 0.758699946736],
      "PF031": [2, 0.550336239202, 0.111593613403],
      "PF032": [2, 0.823122890531, 0.223235686934],
      "PF033": [-2, 1, 1],
      "PF034": [-2, 1, 1],
      "PF035": [-2, 1, 1],
      "PF036": [3, 0.0971019984521, 0.010262308114],
      "PF037": [-2, 1, 1],
      "PF039": [2, 0.556440212028, 0.113965558471],
      "PF042": [2, 1, 1],
      "PF043": [-2, 1, 1],
      "PF044": [-2, 1, 0.412303247171],
      "PF045": [2, 1, 0.328033842407],
      "PF048": [2, 1, 1],
      "PF049": [-2, 1, 1],
      "PF050": [-2, 0.593456548874, 0.126862906226],
      "PF051": [2, 1, 1],
      "PF052": [-2, 0.938450106206, 0.285910209051],
      "PF053": [2, 1, 0.48761211471],
      "PF054": [2, 1, 0.53722559502],
      "PF055": [-2, 1, 1],
      "PF056": [2, 1, 0.612241521589],
      "PF060": [2, 1, 0.611572959251],
      "PF061": [2, 1, 1],
      "PF065": [2, 1, 1],
      "PF068": [3, 0.061064440791, 0.00592294880247],
      "PF069": [-2, 1, 1],
      "PF070": [2, 0.661178799798, 0.152657105925],
      "PF071": [2, 1, 0.780066716286],
      "PF072": [2, 1, 0.642667588841],
      "PF074": [-2, 0.702384927658, 0.170914148334],
      "PF075": [2, 0.220382693508, 0.0311838577348],
      "PF077": [3, 1, 1],
      "PF078": [2, 1, 0.535672425639],
      "PF079": [2, 1, 0.432093582768],
      "PF080": [2, 1, 1],
      "PF081": [2, 0.182826314718, 0.0246179214188],
      "PF082": [-2, 1, 0.652798644399],
      "PF083": [-2, 1, 0.683661877106],
      "PF084": [2, 1, 0.621192997556],
      "PF085": [2, 1, 1]
    }], ["02.01", "Colon", "Crohn disease", {
      "PF001": [7, 0.000265378181563, 9.43152400725e-06],
      "PF002": [7, 1, 0.572712603728],
      "PF007": [3, 0.0971019984521, 0.0102679176758],
      "PF014": [7, 0.0436661393843, 0.00382016434324],
      "PF021": [3, 0.814341006112, 0.219796754425],
      "PF054": [4, 0.987146291756, 0.313153293011],
      "PF068": [7, 0.000217101141457, 7.43214253752e-06],
      "PF070": [7, 0.133753832857, 0.0163312972032],
      "PF071": [6, 0.00356007773745, 0.00018958192592],
      "PF074": [7, 0.180825440887, 0.024210937692],
      "PF077": [5, 1, 1],
      "PF078": [7, 0.00219270711602, 0.000107591942931],
      "PF080": [-4, 0.438698532442, 0.0799302385089],
      "PF081": [6, 1, 0.776219715947],
      "PF004": [5, 0.000281444303086, 1.01701060453e-05],
      "PF005": [2, 1, 1],
      "PF006": [5, 1, 1],
      "PF009": [5, 0.00276014034843, 0.000142783981509],
      "PF011": [4, 0.000838690181955, 3.66867139311e-05],
      "PF012": [3, 0.550336239202, 0.111692074858],
      "PF016": [4, 0.176715663965, 0.0234590211958],
      "PF017": [4, 0.0510820325874, 0.00477983264226],
      "PF019": [3, 0.00382322208675, 0.000206503437169],
      "PF020": [4, 0.0318868044222, 0.00253493424277],
      "PF023": [3, 1, 0.923992378681],
      "PF024": [-3, 1, 0.447743938034],
      "PF025": [-3, 1, 1],
      "PF026": [4, 1, 1],
      "PF027": [4, 1, 0.628866326654],
      "PF028": [5, 0.0426778484401, 0.00370123600013],
      "PF029": [-3, 1, 0.616991330105],
      "PF030": [-4, 0.974601043611, 0.305095724189],
      "PF031": [-4, 0.14626145478, 0.0187193464384],
      "PF032": [3, 0.0066198152273, 0.000395325595544],
      "PF033": [3, 0.108770641958, 0.0120396564511],
      "PF034": [-3, 1, 1],
      "PF035": [-2, 0.487386020261, 0.0948575422211],
      "PF036": [4, 1.50293752138e-05, 3.88740020744e-07],
      "PF037": [2, 0.0168210873593, 0.00119647901719],
      "PF039": [3, 0.471500929022, 0.0893143638847],
      "PF042": [-4, 1, 1],
      "PF043": [3, 1, 0.608320472806],
      "PF044": [4, 0.00219069171038, 0.000106659771369],
      "PF045": [5, 0.00853927984132, 0.000545682393816],
      "PF048": [4, 1, 1],
      "PF049": [4, 1, 1],
      "PF050": [3, 0.349489748358, 0.0599914319194],
      "PF051": [2, 1, 0.535954790453],
      "PF052": [5, 1, 1],
      "PF053": [4, 1, 1],
      "PF055": [-5, 0.151974924208, 0.0195966144186],
      "PF056": [2, 1, 0.402911032263],
      "PF060": [4, 0.0286249773852, 0.00224296133182],
      "PF061": [-3, 1, 0.636143569402],
      "PF063": [2, 1, 1],
      "PF065": [4, 0.978156693237, 0.306580873042],
      "PF069": [5, 1, 0.805072193771],
      "PF072": [-5, 1, 1],
      "PF075": [6, 0.0134262000875, 0.000929466875593],
      "PF079": [3, 0.512387211287, 0.101152134902],
      "PF082": [-5, 0.537821945304, 0.107809876445],
      "PF083": [-5, 1, 1],
      "PF084": [6, 0.0552841190635, 0.00523611473823],
      "PF085": [5, 0.000187055071749, 6.20262291821e-06],
      "PF003": [2, 0.000496205270736, 1.89079882828e-05],
      "PF008": [2, 1, 0.802213851791]
    }], ["02.01", "Ileum", "Crohn disease", {
      "PF001": [5, 6.93096563711e-06, 1.58181033939e-07],
      "PF002": [-5, 1, 1],
      "PF004": [5, 0.000214411146057, 7.25849828797e-06],
      "PF006": [5, 0.00560129548435, 0.000328109358916],
      "PF009": [5, 1, 1],
      "PF011": [4, 8.01305215972e-09, 1.24965819151e-10],
      "PF012": [3, 0.300164511952, 0.0492091687529],
      "PF014": [5, 0.0467784994358, 0.00419921105623],
      "PF016": [4, 3.15801809927e-06, 6.72685483299e-08],
      "PF017": [4, 1, 1],
      "PF019": [3, 0.112146755908, 0.0127972714996],
      "PF020": [4, 1, 0.533621386188],
      "PF021": [3, 0.0418488354699, 0.00359750354363],
      "PF023": [-4, 0.984114484468, 0.310319858358],
      "PF024": [3, 1, 0.351758631691],
      "PF025": [-4, 0.0066789407791, 0.000401396973411],
      "PF026": [4, 0.0175846599655, 0.00125748043877],
      "PF028": [5, 0.485741169198, 0.0940442202821],
      "PF030": [-5, 0.000136233865428, 4.40467043035e-06],
      "PF031": [-4, 0.00764180872526, 0.000467984482605],
      "PF032": [-3, 1, 1],
      "PF033": [4, 0.0446697631026, 0.0039759317482],
      "PF034": [-3, 1, 0.950039288364],
      "PF036": [4, 3.44897178329e-05, 9.70802251668e-07],
      "PF037": [2, 1, 0.560172555104],
      "PF039": [4, 0.617592065378, 0.135076241001],
      "PF042": [-4, 0.371042303056, 0.0652465750301],
      "PF043": [3, 1, 1],
      "PF044": [4, 0.0486143348834, 0.00443797655839],
      "PF045": [5, 1, 1],
      "PF048": [4, 1, 1],
      "PF049": [-4, 1, 1],
      "PF050": [4, 1, 0.401936214786],
      "PF051": [-2, 1, 0.890560977288],
      "PF052": [5, 1, 0.322296734185],
      "PF053": [4, 0.165872111209, 0.0218282298815],
      "PF054": [-3, 0.248181334207, 0.0376661667359],
      "PF055": [5, 1, 0.886824983548],
      "PF056": [2, 1, 0.83510851004],
      "PF060": [4, 0.601876195714, 0.130424753471],
      "PF061": [3, 0.413530786586, 0.0744009364987],
      "PF065": [4, 1, 0.884422612758],
      "PF068": [5, 0.00240238062237, 0.000119707821046],
      "PF069": [-5, 1, 1],
      "PF070": [5, 0.601876195714, 0.130570076439],
      "PF071": [4, 0.000265378181563, 9.32360573908e-06],
      "PF072": [-5, 0.104831053726, 0.0114042150497],
      "PF074": [5, 4.00799782348e-05, 1.1433999116e-06],
      "PF075": [5, 0.0337703359039, 0.00274889763538],
      "PF077": [4, 0.232446059191, 0.0334685165947],
      "PF078": [5, 0.370580775268, 0.0649820225936],
      "PF079": [4, 0.0296826820109, 0.00234842063837],
      "PF081": [4, 1, 0.490032422124],
      "PF082": [5, 1, 0.575843886885],
      "PF084": [5, 0.00227691448612, 0.00011258991373],
      "PF085": [5, 0.00261601697669, 0.000132343194332],
      "PF027": [3, 0.642281887772, 0.144049449721],
      "PF029": [-2, 1, 0.852837251185],
      "PF035": [-2, 0.881164623384, 0.251378268367],
      "PF083": [-4, 0.882471369642, 0.252422392534],
      "PF003": [2, 0.165872111209, 0.0218302588355],
      "PF008": [2, 1, 0.953657292972],
      "PF080": [3, 1, 1]
    }], ["02.01", "PBMC", "Crohn disease", {
      "PF001": [2, 1, 1],
      "PF002": [2, 1, 0.46404606801],
      "PF004": [2, 1, 0.826286168321],
      "PF006": [2, 1, 0.394849362866],
      "PF011": [2, 1, 1],
      "PF014": [2, 0.292103248292, 0.0476370357348],
      "PF016": [2, 1, 0.620743989495],
      "PF025": [2, 1, 0.627180549352],
      "PF045": [2, 1, 1],
      "PF048": [2, 1, 0.371476021768],
      "PF052": [2, 1, 0.81270723791],
      "PF055": [2, 1, 1],
      "PF068": [2, 1, 1],
      "PF070": [2, 0.791210500022, 0.209962743081],
      "PF071": [2, 1, 1],
      "PF074": [2, 1, 1],
      "PF075": [2, 1, 1],
      "PF077": [2, 0.981659824046, 0.308770657573],
      "PF078": [2, 1, 1],
      "PF081": [2, 1, 1],
      "PF082": [2, 1, 1],
      "PF084": [2, 1, 0.806010744405]
    }], ["02.01", "Rectum", "Crohn disease", {
      "PF001": [3, 1, 0.487643261598],
      "PF002": [3, 1, 0.530919182064],
      "PF004": [3, 0.629843605378, 0.138533089937],
      "PF006": [3, 0.995754508461, 0.316600104443],
      "PF009": [3, 1, 0.362680572924],
      "PF011": [2, 0.455953215264, 0.0855020673737],
      "PF012": [2, 1, 0.869381344786],
      "PF014": [3, 0.995754508461, 0.317399116809],
      "PF016": [2, 1, 0.863921168688],
      "PF017": [2, 1, 1],
      "PF020": [2, 1, 0.641558933295],
      "PF021": [2, 1, 0.600972306183],
      "PF023": [-2, 1, 1],
      "PF024": [-2, 0.567257232758, 0.118241522842],
      "PF025": [-2, 0.548871202622, 0.11081796777],
      "PF026": [2, 1, 1],
      "PF028": [3, 0.672749733618, 0.157375841071],
      "PF030": [-3, 1, 1],
      "PF031": [2, 1, 1],
      "PF033": [2, 1, 1],
      "PF034": [-2, 1, 1],
      "PF036": [2, 0.80430722377, 0.215991213382],
      "PF039": [2, 1, 1],
      "PF042": [-3, 1, 0.607020699959],
      "PF043": [2, 1, 0.934256248484],
      "PF044": [2, 1, 1],
      "PF045": [3, 1, 0.71102297386],
      "PF048": [-2, 1, 1],
      "PF049": [2, 1, 1],
      "PF050": [2, 0.933178914032, 0.282896322482],
      "PF052": [-3, 1, 1],
      "PF053": [-2, 1, 0.42379706107],
      "PF054": [-2, 1, 1],
      "PF055": [-3, 1, 0.545435038607],
      "PF060": [2, 0.76365852319, 0.197522934868],
      "PF061": [-2, 1, 0.709124248732],
      "PF065": [2, 1, 0.759378220727],
      "PF068": [3, 0.648116920902, 0.148655193345],
      "PF069": [3, 1, 0.892328066899],
      "PF070": [-3, 1, 1],
      "PF071": [2, 1, 1],
      "PF072": [-3, 1, 0.574738110298],
      "PF074": [3, 0.916696395069, 0.274416151738],
      "PF075": [3, 1, 1],
      "PF077": [-2, 1, 1],
      "PF078": [3, 1, 0.34061175822],
      "PF079": [2, 0.349489748358, 0.0602187170133],
      "PF081": [2, 1, 0.528920604714],
      "PF082": [3, 1, 1],
      "PF084": [3, 1, 0.380552472118],
      "PF085": [3, 0.673889983941, 0.158155237768],
      "PF080": [-2, 1, 1],
      "PF083": [-2, 1, 1]
    }], ["02.02", "Blood", "Ulcerative colitis", {
      "PF009": [-4, 0.18237093634, 0.0244872348908],
      "PF011": [4, 0.109510276403, 0.0122048349129],
      "PF012": [3, 1, 0.694552851468],
      "PF021": [-3, 1, 0.629407762023],
      "PF050": [-3, 0.661178799798, 0.15218287227],
      "PF068": [4, 1, 0.580179220413],
      "PF075": [3, 0.646886852774, 0.146896710196],
      "PF001": [2, 1, 0.51880719153],
      "PF002": [2, 1, 0.621913986315],
      "PF004": [3, 1, 0.913857244344],
      "PF006": [2, 0.770230414738, 0.199808726836],
      "PF007": [2, 0.676816307189, 0.161121579551],
      "PF014": [2, 1, 1],
      "PF016": [2, 1, 0.377288046749],
      "PF017": [2, 1, 1],
      "PF019": [2, 1, 0.393159896317],
      "PF020": [-3, 0.0197410235366, 0.00144171796083],
      "PF023": [2, 0.70372737747, 0.17208915017],
      "PF024": [2, 1, 0.988270341504],
      "PF025": [2, 1, 1],
      "PF026": [2, 1, 1],
      "PF027": [-2, 1, 0.988855701522],
      "PF028": [-2, 1, 1],
      "PF029": [2, 1, 1],
      "PF030": [2, 1, 1],
      "PF031": [2, 0.791210500022, 0.20833859501],
      "PF032": [2, 1, 1],
      "PF033": [-2, 1, 1],
      "PF034": [2, 1, 1],
      "PF035": [2, 1, 1],
      "PF036": [3, 1, 0.724637221492],
      "PF037": [-2, 1, 1],
      "PF039": [2, 1, 0.84503967492],
      "PF042": [2, 1, 0.641080496174],
      "PF043": [2, 1, 0.663798260399],
      "PF044": [-2, 1, 0.674653629329],
      "PF045": [2, 0.676816307189, 0.161040351842],
      "PF048": [2, 1, 1],
      "PF049": [-2, 1, 1],
      "PF051": [2, 1, 0.796796775269],
      "PF052": [-2, 1, 0.4314926445],
      "PF053": [2, 1, 0.326856539153],
      "PF054": [2, 1, 0.731627032494],
      "PF055": [2, 1, 1],
      "PF056": [2, 0.737842174614, 0.185793655228],
      "PF060": [2, 1, 0.709034930647],
      "PF061": [2, 1, 0.770626835358],
      "PF065": [2, 0.938450106206, 0.286282611326],
      "PF069": [-2, 1, 1],
      "PF070": [2, 0.748326287794, 0.189287554729],
      "PF071": [2, 1, 0.598264923318],
      "PF072": [2, 1, 0.763915984327],
      "PF074": [-2, 1, 0.400086877719],
      "PF077": [3, 1, 0.547794180038],
      "PF078": [2, 0.458633572977, 0.0861791498862],
      "PF079": [2, 1, 0.524252194096],
      "PF080": [2, 1, 1],
      "PF081": [2, 0.631340270677, 0.139283893873],
      "PF082": [2, 1, 1],
      "PF083": [-2, 0.597299054428, 0.128690186977],
      "PF084": [2, 0.483937259847, 0.0929586596512],
      "PF085": [2, 1, 0.584318733952]
    }], ["02.02", "Colon", "Ulcerative colitis", {
      "PF001": [14, 4.41838429632e-22, 1.680633053e-24],
      "PF002": [13, 0.359958801695, 0.0627086843576],
      "PF004": [13, 7.05132522376e-14, 7.24175660104e-16],
      "PF006": [13, 0.000631834724181, 2.64365993381e-05],
      "PF009": [13, 1.49778159327e-06, 3.0764627629e-08],
      "PF011": [12, 5.798809255249999e-16, 4.41141822385e-18],
      "PF012": [11, 1.86834067403e-05, 5.04572795193e-07],
      "PF014": [14, 6.427212637090001e-12, 7.578683596419999e-14],
      "PF016": [11, 7.37326023392e-07, 1.37424781842e-08],
      "PF017": [11, 8.42680926878e-06, 1.95525053403e-07],
      "PF019": [9, 6.985485413640001e-23, 2.39137956344e-25],
      "PF020": [11, 0.000101609567587, 3.20790951301e-06],
      "PF021": [8, 8.13336139283e-08, 1.39216912391e-09],
      "PF023": [11, 0.505558803818, 0.0992272129213],
      "PF024": [-12, 0.0528757586563, 0.00498789963742],
      "PF025": [-11, 0.487386020261, 0.0949496339356],
      "PF026": [-11, 1, 0.898204123575],
      "PF028": [13, 0.000146180913741, 4.78187850199e-06],
      "PF030": [-12, 0.000669640370968, 2.82731385232e-05],
      "PF031": [-9, 1, 0.342961962931],
      "PF032": [9, 0.0716047956996, 0.00735385882042],
      "PF033": [12, 0.0380576669194, 0.00321369420164],
      "PF034": [10, 1, 0.697719756184],
      "PF036": [12, 8.14097648538e-28, 1.23864229523e-30],
      "PF037": [9, 0.00142517363136, 6.83042516361e-05],
      "PF039": [11, 0.000496205270736, 1.90630400701e-05],
      "PF042": [13, 1, 0.555627994936],
      "PF043": [10, 0.601876195714, 0.130723205688],
      "PF044": [12, 1.71985282874e-05, 4.52062213928e-07],
      "PF045": [13, 1.7684212988e-15, 1.47985045925e-17],
      "PF048": [12, 0.000340847966819, 1.24463312342e-05],
      "PF049": [11, 0.0623635462855, 0.00609639840067],
      "PF050": [11, 0.0384118953246, 0.00325821706253],
      "PF051": [10, 0.219724342869, 0.0308399705283],
      "PF052": [13, 1, 1],
      "PF053": [12, 0.339268512614, 0.0576846805395],
      "PF054": [11, 0.104118518269, 0.0111682853373],
      "PF055": [-13, 0.000187055071749, 6.26125763175e-06],
      "PF056": [6, 9.96113788464e-06, 2.36303886319e-07],
      "PF060": [12, 8.46088310851e-07, 1.65161466138e-08],
      "PF061": [-12, 0.251692267848, 0.0387734379911],
      "PF065": [12, 0.0052470765298, 0.000303368441434],
      "PF068": [13, 2.26509782486e-24, 6.03107066339e-27],
      "PF069": [13, 0.00823379881577, 0.000519897528877],
      "PF070": [14, 0.0337075749894, 0.00273096746776],
      "PF071": [12, 5.08739191119e-10, 7.353400252e-12],
      "PF072": [12, 0.424735996391, 0.0767400526001],
      "PF074": [14, 1.74067418528e-25, 3.97263032015e-28],
      "PF075": [14, 3.9451046486e-11, 5.10207523973e-13],
      "PF077": [12, 0.273208553651, 0.0431272536193],
      "PF078": [14, 1.11257669709e-10, 1.52349794961e-12],
      "PF079": [12, 0.000229186457333, 7.9330420758e-06],
      "PF081": [12, 0.859749254743, 0.238728397095],
      "PF082": [-13, 0.00114468899561, 5.35552477978e-05],
      "PF084": [13, 3.43774703233e-15, 3.1383008283e-17],
      "PF085": [12, 9.25555619316e-20, 4.22467380441e-22],
      "PF005": [-3, 0.350115972093, 0.0604612595397],
      "PF007": [4, 0.0256947644738, 0.00197426490061],
      "PF027": [4, 0.0614843118088, 0.00598706117271],
      "PF029": [-3, 1, 1],
      "PF035": [-2, 0.880317600977, 0.250345925168],
      "PF063": [2, 1, 0.857170314346],
      "PF083": [-7, 1, 1],
      "PF057": [-4, 0.066373397074, 0.00661461773807],
      "PF080": [3, 1, 0.334583506975],
      "PF008": [2, 1, 1],
      "PF076": [2, 1, 1]
    }], ["02.02", "Ileum", "Ulcerative colitis", {
      "PF001": [2, 1, 1],
      "PF002": [-2, 0.563991165229, 0.116888531945],
      "PF004": [-2, 1, 1],
      "PF006": [2, 1, 0.986246927678],
      "PF009": [-2, 1, 0.91702491374],
      "PF014": [-2, 1, 1],
      "PF028": [2, 1, 0.94769035354],
      "PF030": [-2, 0.973200719987, 0.30428717833],
      "PF042": [-2, 1, 1],
      "PF045": [2, 1, 0.795849395487],
      "PF052": [-2, 1, 1],
      "PF055": [-2, 1, 0.874478657942],
      "PF068": [2, 1, 1],
      "PF069": [-2, 1, 0.700660915535],
      "PF070": [2, 1, 0.809753268859],
      "PF072": [-2, 0.946018323458, 0.28987504116],
      "PF074": [-2, 1, 1],
      "PF075": [-2, 1, 1],
      "PF078": [-2, 1, 0.887895019386],
      "PF080": [-2, 1, 0.74324842779],
      "PF082": [2, 1, 0.775770829282],
      "PF083": [-2, 1, 0.856222662011],
      "PF084": [-2, 1, 1],
      "PF085": [-2, 1, 0.996448793962]
    }], ["02.02", "Intestine_unspecified", "Ulcerative colitis", {
      "PF001": [2, 0.049659030975, 0.0045900131331],
      "PF002": [2, 1, 1],
      "PF004": [2, 0.0488525537139, 0.00447830560861],
      "PF006": [2, 1, 0.804046929201],
      "PF009": [2, 0.201224641024, 0.0277841554552],
      "PF011": [2, 0.0107633824899, 0.000716467073313],
      "PF012": [2, 0.246043376374, 0.0361250449907],
      "PF014": [2, 0.0486143348834, 0.00442150152796],
      "PF016": [2, 0.484194002586, 0.0935604995487],
      "PF017": [2, 1, 0.37945312415],
      "PF019": [2, 0.0340244912682, 0.00278252781387],
      "PF020": [2, 0.311328855125, 0.0513947216145],
      "PF021": [2, 0.556440212028, 0.114081884474],
      "PF023": [-2, 1, 1],
      "PF024": [2, 1, 1],
      "PF025": [-2, 0.219925616575, 0.0309518745275],
      "PF026": [2, 1, 1],
      "PF028": [2, 0.997410612242, 0.318306391659],
      "PF030": [-2, 1, 1],
      "PF032": [2, 1, 0.828851041901],
      "PF033": [2, 0.484194002586, 0.09340846009],
      "PF034": [-2, 1, 0.627614777696],
      "PF036": [2, 0.0179364994266, 0.00129628561851],
      "PF037": [2, 0.826741518605, 0.224531549747],
      "PF039": [2, 1, 0.351957217093],
      "PF042": [-2, 1, 1],
      "PF043": [2, 0.676816307189, 0.160781070548],
      "PF044": [2, 1, 1],
      "PF045": [2, 0.0484083234242, 0.00438234346708],
      "PF048": [2, 1, 1],
      "PF049": [2, 1, 1],
      "PF050": [2, 0.791210500022, 0.210065510107],
      "PF051": [2, 0.453670247055, 0.0845335877849],
      "PF052": [2, 0.899420722496, 0.262060202903],
      "PF053": [-2, 1, 1],
      "PF054": [2, 1, 1],
      "PF055": [-2, 0.292103248292, 0.0476653836125],
      "PF060": [2, 0.119227459911, 0.0138153277416],
      "PF061": [-2, 1, 1],
      "PF065": [2, 0.544443075702, 0.109551307359],
      "PF068": [2, 0.000780715510951, 3.35568097138e-05],
      "PF069": [2, 1, 0.606278967255],
      "PF070": [2, 1, 1],
      "PF071": [2, 0.14626145478, 0.0186017025051],
      "PF072": [2, 1, 0.532487395914],
      "PF074": [2, 0.000918069016141, 4.08573886986e-05],
      "PF075": [2, 0.134246143409, 0.0165253705849],
      "PF077": [2, 1, 0.677342738479],
      "PF078": [2, 0.491803359474, 0.0961532623695],
      "PF079": [2, 0.679045689905, 0.162206425736],
      "PF081": [2, 1, 1],
      "PF082": [-2, 0.76365852319, 0.197007804873],
      "PF084": [2, 0.00884347798298, 0.000568485271633],
      "PF085": [2, 0.00401602087005, 0.000221499819763]
    }], ["02.02", "Rectum", "Ulcerative colitis", {
      "PF001": [2, 1, 1],
      "PF002": [2, 1, 0.42306134339],
      "PF004": [2, 0.279945855987, 0.0450426386773],
      "PF006": [2, 0.901407619749, 0.264715005507],
      "PF009": [2, 0.731638771715, 0.181403461188],
      "PF014": [2, 1, 0.805805214215],
      "PF028": [2, 0.971821787139, 0.302432518405],
      "PF030": [-2, 1, 0.50683491942],
      "PF042": [-2, 1, 0.963663655786],
      "PF045": [2, 0.26022372597, 0.0404836454628],
      "PF052": [-2, 0.56867062171, 0.120050283396],
      "PF055": [-2, 1, 0.334773087848],
      "PF068": [2, 1, 0.375917216159],
      "PF069": [2, 1, 0.372067275625],
      "PF070": [2, 1, 1],
      "PF072": [-2, 1, 1],
      "PF074": [2, 0.431441152732, 0.0784438459512],
      "PF075": [2, 1, 0.787764314645],
      "PF078": [2, 0.355584565553, 0.0618113908169],
      "PF080": [2, 1, 1],
      "PF082": [-2, 1, 0.811127732413],
      "PF083": [2, 1, 1],
      "PF084": [2, 1, 1],
      "PF085": [2, 0.148370045393, 0.0190753424659]
    }], ["02.04", "Liver", "Autoimmune hepatitis", {
      "PF001": [2, 1, 0.533275231525],
      "PF004": [2, 0.759647127479, 0.194148139662],
      "PF009": [2, 0.334916798473, 0.0566899868088],
      "PF011": [2, 1, 1],
      "PF014": [2, 0.733090430561, 0.182687087344],
      "PF016": [2, 0.207974200068, 0.0287952106598],
      "PF020": [2, 1, 0.814628669468],
      "PF027": [2, 1, 1],
      "PF036": [2, 1, 0.564134991484],
      "PF044": [2, 0.998424838702, 0.319009838155],
      "PF045": [2, 1, 0.337544135928],
      "PF048": [2, 1, 0.821515780057],
      "PF052": [2, 1, 1],
      "PF053": [2, 1, 1],
      "PF060": [2, 0.566534031848, 0.117875281636],
      "PF068": [2, 1, 0.75830348213],
      "PF070": [2, 1, 0.419278965383],
      "PF071": [2, 0.597299054428, 0.129047494452],
      "PF075": [2, 1, 0.495372192668],
      "PF077": [2, 1, 0.532095084871],
      "PF078": [2, 0.291153097898, 0.0471780980238],
      "PF079": [2, 0.946018323458, 0.289857805215],
      "PF081": [2, 1, 0.423401333391],
      "PF084": [2, 0.581111971129, 0.123118816249]
    }], ["02.06", "Liver", "Metabolic steatohepatitis", {
      "PF001": [-4, 0.00923318704342, 0.000600561043904],
      "PF002": [3, 1, 0.368650747707],
      "PF004": [5, 1, 0.590874125704],
      "PF005": [3, 1, 1],
      "PF006": [-4, 1, 0.758195019046],
      "PF007": [-2, 1, 0.790676162494],
      "PF008": [2, 1, 1],
      "PF009": [4, 1, 0.338256453213],
      "PF011": [5, 1, 1],
      "PF012": [-4, 1, 1],
      "PF014": [-5, 1, 1],
      "PF016": [-5, 1, 1],
      "PF017": [-3, 0.949414518999, 0.292155323648],
      "PF019": [-3, 1, 1],
      "PF020": [4, 1, 1],
      "PF021": [-3, 1, 1],
      "PF023": [-3, 1, 1],
      "PF024": [4, 1, 0.792676717086],
      "PF025": [-3, 1, 1],
      "PF026": [3, 1, 1],
      "PF027": [2, 0.664716042974, 0.153979486562],
      "PF028": [4, 1, 0.498645582035],
      "PF029": [-2, 1, 1],
      "PF030": [3, 0.873352084353, 0.244395596355],
      "PF031": [2, 1, 1],
      "PF032": [3, 1, 1],
      "PF033": [-3, 1, 1],
      "PF034": [-2, 1, 0.825327413541],
      "PF036": [-4, 1, 1],
      "PF037": [3, 0.736623034777, 0.184926284881],
      "PF039": [-3, 0.583521216004, 0.124073168409],
      "PF040": [2, 0.834347620636, 0.226914624859],
      "PF042": [-3, 1, 1],
      "PF043": [-3, 1, 0.346840748092],
      "PF044": [-4, 1, 0.426826551619],
      "PF045": [-5, 1, 0.410640863493],
      "PF048": [-5, 1, 0.425384634805],
      "PF049": [-4, 1, 1],
      "PF050": [-4, 1, 1],
      "PF051": [-3, 1, 1],
      "PF052": [-5, 1, 1],
      "PF053": [5, 0.78480704815, 0.204544000314],
      "PF054": [-2, 1, 0.753533236697],
      "PF055": [3, 1, 1],
      "PF056": [3, 0.0558901609854, 0.00531477377191],
      "PF060": [4, 1, 0.892169699055],
      "PF061": [3, 1, 1],
      "PF065": [3, 1, 1],
      "PF068": [-5, 0.966235597334, 0.299536710471],
      "PF069": [3, 1, 1],
      "PF070": [5, 0.648116920902, 0.148645252764],
      "PF071": [5, 1, 1],
      "PF072": [-4, 1, 1],
      "PF074": [-4, 1, 0.842721596125],
      "PF075": [-4, 1, 1],
      "PF076": [2, 0.667405871404, 0.155364166337],
      "PF077": [-5, 1, 1],
      "PF078": [4, 0.737842174614, 0.185734091965],
      "PF079": [-4, 1, 0.871013666021],
      "PF080": [-2, 0.791210500022, 0.207719416753],
      "PF081": [-4, 0.371042303056, 0.0654863555032],
      "PF082": [-3, 1, 0.758507461618],
      "PF083": [-3, 1, 1],
      "PF084": [5, 0.85377308255, 0.235445220559],
      "PF085": [3, 1, 0.480827436176]
    }], ["03.01", "Airway_epithelium", "Asthma", {
      "PF001": [-4, 1, 0.693794261342],
      "PF004": [-4, 1, 1],
      "PF009": [-4, 1, 1],
      "PF011": [-4, 1, 1],
      "PF014": [-4, 1, 0.952253625593],
      "PF016": [-4, 1, 1],
      "PF036": [-4, 1, 1],
      "PF044": [-4, 1, 1],
      "PF052": [4, 1, 1],
      "PF055": [-4, 1, 1],
      "PF068": [-4, 1, 1],
      "PF069": [4, 1, 1],
      "PF070": [4, 1, 1],
      "PF071": [-4, 1, 1],
      "PF072": [-4, 1, 1],
      "PF075": [4, 1, 1],
      "PF078": [-4, 1, 1],
      "PF081": [-4, 1, 1],
      "PF084": [-4, 1, 1],
      "PF085": [-4, 1, 0.801064552615],
      "PF002": [3, 1, 1],
      "PF006": [-3, 1, 1],
      "PF012": [-3, 1, 1],
      "PF020": [3, 1, 1],
      "PF021": [3, 1, 0.68404746555],
      "PF023": [-3, 1, 0.572419617673],
      "PF028": [3, 1, 1],
      "PF033": [-3, 1, 1],
      "PF034": [-3, 1, 1],
      "PF042": [3, 1, 1],
      "PF045": [-3, 1, 1],
      "PF048": [-3, 1, 1],
      "PF050": [3, 1, 1],
      "PF053": [-3, 1, 0.793034848783],
      "PF054": [3, 1, 1],
      "PF060": [3, 1, 1],
      "PF061": [-3, 1, 1],
      "PF065": [3, 1, 1],
      "PF077": [3, 1, 1],
      "PF082": [3, 1, 0.916788223325],
      "PF026": [-3, 1, 1],
      "PF030": [3, 1, 1],
      "PF032": [-3, 1, 0.645590714464],
      "PF039": [3, 1, 1],
      "PF049": [-3, 1, 1],
      "PF005": [-2, 1, 1],
      "PF007": [2, 1, 1],
      "PF008": [-2, 1, 1],
      "PF010": [2, 1, 1],
      "PF017": [-2, 1, 0.881439260503],
      "PF019": [-2, 1, 1],
      "PF024": [2, 1, 0.910971637598],
      "PF025": [-2, 1, 0.681412445238],
      "PF027": [-2, 1, 1],
      "PF029": [2, 1, 1],
      "PF031": [2, 1, 0.976817339034],
      "PF035": [-2, 1, 0.922831172817],
      "PF037": [-2, 1, 0.801998476306],
      "PF040": [-2, 1, 1],
      "PF043": [-2, 1, 1],
      "PF046": [2, 1, 0.892839739184],
      "PF047": [2, 1, 1],
      "PF051": [-2, 1, 0.960331631894],
      "PF056": [2, 1, 1],
      "PF057": [-2, 1, 1],
      "PF059": [2, 1, 0.758673688262],
      "PF063": [2, 1, 1],
      "PF066": [-2, 1, 0.777212059112],
      "PF073": [-2, 1, 1],
      "PF074": [-2, 1, 1],
      "PF076": [-2, 1, 0.820075769412],
      "PF079": [2, 1, 1],
      "PF080": [2, 1, 1],
      "PF083": [-2, 1, 0.995774666501]
    }], ["03.01", "Blood", "Asthma", {
      "PF001": [-6, 1, 1],
      "PF002": [4, 1, 0.837478460904],
      "PF004": [-7, 1, 0.75732137722],
      "PF005": [-3, 1, 1],
      "PF006": [-7, 1, 1],
      "PF007": [3, 1, 1],
      "PF009": [-7, 1, 0.46988006621],
      "PF011": [-7, 1, 1],
      "PF012": [-7, 1, 1],
      "PF014": [-5, 1, 1],
      "PF016": [6, 1, 1],
      "PF017": [4, 1, 1],
      "PF019": [4, 1, 1],
      "PF020": [-7, 1, 0.35455461336],
      "PF022": [3, 1, 1],
      "PF023": [4, 1, 1],
      "PF024": [4, 1, 0.690058796112],
      "PF025": [4, 1, 1],
      "PF026": [4, 1, 1],
      "PF027": [5, 1, 0.822878579861],
      "PF028": [-6, 1, 1],
      "PF029": [3, 1, 0.808478048669],
      "PF030": [4, 1, 1],
      "PF031": [3, 1, 0.990950750601],
      "PF032": [4, 1, 1],
      "PF033": [4, 1, 0.812867929213],
      "PF034": [4, 1, 1],
      "PF035": [-3, 1, 1],
      "PF036": [6, 1, 0.483914512935],
      "PF037": [4, 1, 1],
      "PF039": [4, 1, 0.83599598795],
      "PF042": [5, 1, 1],
      "PF043": [4, 1, 1],
      "PF044": [-4, 1, 1],
      "PF045": [4, 1, 1],
      "PF048": [-4, 1, 1],
      "PF049": [-7, 1, 1],
      "PF050": [-7, 1, 0.419259569214],
      "PF051": [4, 1, 0.586498630187],
      "PF052": [-4, 1, 0.852651113252],
      "PF053": [5, 1, 1],
      "PF054": [4, 1, 0.624335580378],
      "PF055": [4, 1, 1],
      "PF057": [3, 1, 0.837036527532],
      "PF059": [-2, 1, 1],
      "PF060": [4, 1, 1],
      "PF061": [4, 1, 1],
      "PF065": [-4, 1, 1],
      "PF068": [-7, 1, 1],
      "PF069": [-3, 1, 1],
      "PF070": [-5, 1, 1],
      "PF071": [-5, 1, 1],
      "PF072": [-4, 1, 1],
      "PF074": [4, 1, 1],
      "PF075": [7, 1, 1],
      "PF077": [-6, 1, 1],
      "PF078": [5, 1, 0.937311886615],
      "PF079": [-5, 1, 0.490240443605],
      "PF081": [4, 1, 0.702701495079],
      "PF082": [-4, 1, 1],
      "PF083": [3, 1, 0.685755701918],
      "PF084": [-4, 1, 1],
      "PF085": [-4, 1, 1],
      "PF021": [4, 1, 1],
      "PF008": [-4, 0.901407619749, 0.264727926921],
      "PF080": [-3, 1, 0.653171855211],
      "PF040": [3, 1, 1],
      "PF073": [2, 1, 1],
      "PF076": [3, 1, 1]
    }], ["03.01", "Bronchus", "Asthma", {
      "PF001": [2, 1, 0.612162937616],
      "PF002": [2, 1, 1],
      "PF004": [2, 1, 0.502140516306],
      "PF006": [2, 1, 0.34528024881],
      "PF011": [2, 1, 0.906387921678],
      "PF014": [-2, 1, 0.823173162735],
      "PF016": [-2, 1, 1],
      "PF025": [-2, 0.971821787139, 0.302314549247],
      "PF045": [-2, 1, 0.894814003858],
      "PF048": [-2, 0.102969528703, 0.0109667052251],
      "PF052": [-2, 1, 0.733951125442],
      "PF055": [2, 1, 0.749573349243],
      "PF068": [2, 1, 0.584676245586],
      "PF070": [-2, 1, 0.495291876525],
      "PF071": [2, 1, 0.851096990354],
      "PF074": [-2, 1, 0.789650412355],
      "PF075": [2, 1, 0.700051748782],
      "PF077": [-2, 1, 1],
      "PF078": [-2, 1, 0.985583248161],
      "PF081": [2, 1, 0.326118819112],
      "PF082": [2, 1, 0.833313511033],
      "PF084": [2, 1, 0.703540289312]
    }], ["03.01", "Nose", "Asthma", {
      "PF001": [-3, 1, 0.916279403013],
      "PF002": [2, 0.791210500022, 0.210066538233],
      "PF004": [-5, 1, 1],
      "PF005": [2, 1, 1],
      "PF006": [-5, 1, 1],
      "PF007": [3, 1, 1],
      "PF008": [2, 1, 1],
      "PF009": [-4, 1, 1],
      "PF010": [-2, 1, 1],
      "PF011": [4, 1, 0.826386112419],
      "PF012": [2, 1, 0.959989519727],
      "PF014": [-4, 1, 1],
      "PF016": [3, 1, 1],
      "PF017": [-2, 0.111143541147, 0.0125240736222],
      "PF019": [-2, 0.731638771715, 0.181726937212],
      "PF020": [2, 1, 1],
      "PF021": [-2, 1, 0.865342880718],
      "PF023": [2, 1, 1],
      "PF024": [-2, 1, 1],
      "PF025": [-2, 1, 1],
      "PF026": [2, 1, 0.447860971774],
      "PF027": [2, 1, 1],
      "PF028": [-2, 0.278964234828, 0.0444602565207],
      "PF029": [-2, 1, 1],
      "PF030": [-2, 1, 0.987095927631],
      "PF031": [2, 1, 1],
      "PF032": [-2, 1, 0.727958992261],
      "PF033": [-2, 1, 1],
      "PF034": [-2, 1, 1],
      "PF035": [-2, 1, 1],
      "PF036": [4, 1, 0.952810382823],
      "PF037": [-2, 1, 0.615106813249],
      "PF039": [-2, 1, 1],
      "PF040": [2, 1, 1],
      "PF042": [-2, 1, 1],
      "PF043": [2, 1, 1],
      "PF044": [4, 1, 1],
      "PF045": [-2, 1, 1],
      "PF046": [-2, 1, 1],
      "PF047": [-2, 1, 1],
      "PF048": [-2, 1, 1],
      "PF049": [-2, 0.507503527298, 0.0998019488828],
      "PF050": [-2, 1, 1],
      "PF051": [-2, 0.76365852319, 0.197374393207],
      "PF052": [-3, 1, 0.345323084923],
      "PF053": [2, 1, 0.999855335396],
      "PF054": [-2, 1, 0.558644741338],
      "PF055": [5, 1, 1],
      "PF056": [-2, 1, 0.943064003045],
      "PF057": [-2, 1, 0.664036660838],
      "PF059": [2, 1, 1],
      "PF060": [-2, 1, 0.8870909116],
      "PF061": [3, 1, 0.575235644604],
      "PF063": [-2, 1, 0.358736332921],
      "PF065": [-2, 1, 1],
      "PF066": [2, 1, 1],
      "PF068": [-5, 1, 0.686994520264],
      "PF069": [3, 1, 1],
      "PF070": [-5, 1, 1],
      "PF071": [-3, 1, 0.424948810955],
      "PF072": [3, 1, 1],
      "PF073": [-2, 1, 0.416502005199],
      "PF074": [-3, 1, 1],
      "PF075": [4, 1, 1],
      "PF076": [2, 1, 1],
      "PF077": [2, 1, 1],
      "PF078": [5, 1, 0.390262078237],
      "PF079": [-2, 1, 0.790929823305],
      "PF080": [-2, 1, 0.987579721669],
      "PF081": [5, 1, 0.513436158098],
      "PF082": [2, 1, 1],
      "PF083": [-2, 1, 1],
      "PF084": [-3, 1, 1],
      "PF085": [-4, 1, 1]
    }], ["03.01", "PBMC", "Asthma", {
      "PF001": [-8, 1, 0.413569087783],
      "PF002": [6, 1, 1],
      "PF004": [-8, 1, 1],
      "PF005": [4, 1, 1],
      "PF006": [-8, 1, 0.799421943647],
      "PF007": [5, 1, 1],
      "PF009": [-8, 1, 1],
      "PF010": [-3, 1, 1],
      "PF011": [8, 1, 0.376213607261],
      "PF012": [-7, 1, 1],
      "PF014": [6, 1, 0.67590773],
      "PF016": [-8, 1, 0.940644316192],
      "PF017": [6, 1, 1],
      "PF019": [-5, 1, 1],
      "PF020": [-8, 1, 1],
      "PF021": [-6, 1, 1],
      "PF022": [2, 1, 1],
      "PF023": [-6, 1, 1],
      "PF024": [6, 1, 1],
      "PF025": [6, 0.906142917512, 0.269437322385],
      "PF026": [6, 1, 1],
      "PF027": [-6, 1, 0.588393101157],
      "PF028": [-7, 1, 1],
      "PF029": [4, 1, 0.565251131523],
      "PF030": [6, 0.676151329802, 0.159457521673],
      "PF031": [6, 0.92882121919, 0.280518846724],
      "PF032": [5, 1, 0.82046475972],
      "PF033": [-7, 1, 1],
      "PF034": [6, 0.76365852319, 0.197151154724],
      "PF035": [-4, 1, 0.973566009432],
      "PF036": [-8, 1, 1],
      "PF037": [6, 1, 1],
      "PF038": [-2, 1, 1],
      "PF039": [6, 1, 1],
      "PF040": [-4, 1, 0.546337012049],
      "PF042": [6, 1, 0.880284853354],
      "PF043": [6, 0.925235401955, 0.27780552347],
      "PF044": [-6, 1, 0.885272744998],
      "PF045": [6, 1, 0.622352463923],
      "PF046": [3, 1, 1],
      "PF047": [-3, 1, 0.883063100453],
      "PF048": [6, 1, 0.371836884349],
      "PF049": [-8, 1, 1],
      "PF050": [-8, 1, 1],
      "PF051": [-6, 1, 1],
      "PF052": [-7, 1, 1],
      "PF053": [-6, 0.129762614279, 0.0156564059368],
      "PF054": [-6, 1, 1],
      "PF055": [6, 1, 0.683912884948],
      "PF056": [-5, 1, 1],
      "PF057": [-3, 1, 1],
      "PF059": [-3, 1, 1],
      "PF060": [6, 1, 1],
      "PF061": [6, 1, 0.992284417095],
      "PF063": [4, 1, 0.96488827713],
      "PF065": [-6, 1, 0.484463319661],
      "PF066": [-3, 1, 1],
      "PF068": [-9, 0.0715132817374, 0.00730967577912],
      "PF069": [-6, 1, 1],
      "PF070": [-8, 1, 0.87116828394],
      "PF071": [8, 1, 0.673447720048],
      "PF072": [6, 1, 1],
      "PF073": [-5, 0.724515020291, 0.178304000809],
      "PF074": [6, 1, 0.499545719958],
      "PF075": [-8, 1, 0.332722577876],
      "PF077": [8, 1, 1],
      "PF078": [-6, 1, 0.42640638938],
      "PF079": [8, 1, 1],
      "PF080": [4, 0.0438174747833, 0.00385007100607],
      "PF081": [-8, 1, 0.428804821389],
      "PF082": [-6, 1, 1],
      "PF083": [5, 1, 1],
      "PF084": [6, 1, 0.528692847473],
      "PF085": [-7, 1, 1],
      "PF008": [2, 1, 1],
      "PF076": [-3, 1, 0.789543387059]
    }], ["03.01", "Sputum", "Asthma", {
      "PF001": [5, 1, 1],
      "PF002": [3, 1, 0.658684026589],
      "PF004": [-5, 0.681123618457, 0.16322095079],
      "PF006": [-4, 1, 1],
      "PF007": [4, 1, 1],
      "PF009": [4, 1, 0.537007102778],
      "PF011": [5, 1, 0.993760681178],
      "PF012": [4, 1, 0.347864457254],
      "PF014": [-3, 0.667405871404, 0.15514428467],
      "PF016": [5, 0.644449063893, 0.145852869158],
      "PF017": [3, 1, 0.597577098155],
      "PF019": [-4, 1, 1],
      "PF020": [-4, 1, 1],
      "PF021": [3, 1, 1],
      "PF023": [-3, 1, 1],
      "PF024": [3, 1, 0.428249837542],
      "PF025": [3, 1, 0.685708368508],
      "PF027": [3, 1, 1],
      "PF028": [4, 1, 1],
      "PF029": [-3, 1, 1],
      "PF030": [3, 1, 1],
      "PF031": [-3, 1, 1],
      "PF033": [4, 1, 0.65674978533],
      "PF035": [3, 1, 0.612574185523],
      "PF036": [5, 1, 1],
      "PF037": [4, 1, 1],
      "PF039": [3, 0.906142917512, 0.269718759875],
      "PF040": [3, 0.759382505902, 0.193269557715],
      "PF042": [3, 1, 0.843607978557],
      "PF043": [3, 0.984885847768, 0.311686962854],
      "PF044": [-3, 1, 1],
      "PF048": [-3, 1, 1],
      "PF049": [-4, 1, 1],
      "PF050": [4, 1, 1],
      "PF051": [-3, 1, 1],
      "PF052": [-4, 1, 1],
      "PF053": [4, 1, 1],
      "PF054": [-4, 1, 1],
      "PF055": [-5, 1, 1],
      "PF060": [4, 1, 1],
      "PF061": [-3, 1, 1],
      "PF065": [-4, 1, 1],
      "PF068": [5, 1, 1],
      "PF069": [2, 1, 0.699836810412],
      "PF070": [-5, 1, 1],
      "PF071": [-4, 0.312247224389, 0.0516650979875],
      "PF072": [-4, 0.246667372554, 0.0367372765867],
      "PF073": [-3, 1, 0.598977098553],
      "PF074": [3, 1, 1],
      "PF075": [5, 1, 0.931929986737],
      "PF076": [3, 1, 0.823137536051],
      "PF077": [-4, 1, 0.936744990939],
      "PF078": [-5, 1, 1],
      "PF079": [4, 1, 1],
      "PF080": [4, 1, 0.712194187697],
      "PF081": [5, 0.901407619749, 0.265425065264],
      "PF082": [3, 1, 1],
      "PF083": [3, 1, 0.353160606317],
      "PF084": [3, 0.901407619749, 0.265144576042],
      "PF085": [5, 1, 0.870750206639],
      "PF056": [-2, 1, 0.93617354381]
    }], ["03.02", "Blood", "COPD", {
      "PF004": [-2, 1, 1],
      "PF009": [-2, 1, 1],
      "PF011": [2, 0.00812799940305, 0.000507033815938],
      "PF012": [-2, 1, 1],
      "PF068": [2, 1, 0.411262424205]
    }], ["03.02", "Lung", "COPD", {
      "PF001": [6, 1, 0.965893265722],
      "PF002": [-3, 1, 0.779247786403],
      "PF004": [-5, 1, 1],
      "PF006": [-6, 1, 1],
      "PF016": [6, 0.371042303056, 0.0654570141601],
      "PF043": [-3, 1, 1],
      "PF044": [-5, 1, 1],
      "PF048": [6, 0.981659824046, 0.308799039363],
      "PF051": [3, 1, 1],
      "PF054": [-4, 1, 1],
      "PF055": [-6, 1, 0.727638051401],
      "PF060": [6, 1, 1],
      "PF065": [4, 0.162203210238, 0.021168588316],
      "PF068": [6, 1, 1],
      "PF069": [-4, 0.851275768406, 0.233785129247],
      "PF070": [6, 1, 1],
      "PF071": [6, 0.893169625751, 0.258556008013],
      "PF072": [6, 1, 1],
      "PF073": [3, 1, 1],
      "PF075": [6, 0.791210500022, 0.209014840861],
      "PF077": [5, 1, 0.366861367443],
      "PF078": [6, 1, 1],
      "PF081": [-6, 1, 0.49053219421],
      "PF082": [-3, 1, 0.471856940364],
      "PF083": [-3, 1, 0.627036267263],
      "PF008": [-2, 1, 1],
      "PF009": [-5, 1, 1],
      "PF011": [-5, 1, 1],
      "PF012": [-4, 1, 1],
      "PF014": [-5, 1, 1],
      "PF019": [-3, 1, 1],
      "PF020": [-4, 1, 1],
      "PF021": [-4, 1, 1],
      "PF026": [-4, 1, 1],
      "PF027": [2, 1, 0.652645631109],
      "PF028": [5, 1, 1],
      "PF032": [-3, 1, 1],
      "PF033": [4, 1, 1],
      "PF034": [3, 1, 1],
      "PF036": [-5, 1, 1],
      "PF037": [-3, 1, 1],
      "PF039": [-4, 1, 1],
      "PF042": [-4, 1, 0.347879489218],
      "PF045": [4, 0.104332370318, 0.0112309093952],
      "PF049": [-3, 1, 0.750485448706],
      "PF052": [4, 1, 0.429228452939],
      "PF053": [-5, 1, 1],
      "PF056": [-2, 1, 1],
      "PF061": [5, 0.640805981573, 0.143284884301],
      "PF074": [5, 1, 1],
      "PF079": [4, 1, 0.498068264378],
      "PF080": [2, 1, 1],
      "PF084": [-5, 1, 1],
      "PF085": [5, 1, 1],
      "PF017": [-3, 1, 0.822849756536],
      "PF023": [-3, 1, 1],
      "PF025": [-3, 1, 1],
      "PF050": [-4, 1, 1],
      "PF024": [-2, 1, 0.810800214248],
      "PF030": [-2, 1, 0.881050193512],
      "PF057": [2, 1, 1]
    }], ["03.02", "Sputum", "COPD", {
      "PF001": [2, 1, 1],
      "PF004": [-2, 0.583521216004, 0.124042962692],
      "PF006": [-2, 1, 0.732609847682],
      "PF007": [2, 1, 0.979597782459],
      "PF009": [-2, 1, 0.957376738409],
      "PF011": [2, 1, 1],
      "PF012": [2, 1, 0.718022811564],
      "PF016": [2, 1, 1],
      "PF019": [-2, 1, 1],
      "PF020": [-2, 1, 1],
      "PF021": [2, 1, 1],
      "PF028": [-2, 1, 0.575862810913],
      "PF033": [-2, 1, 1],
      "PF036": [2, 1, 1],
      "PF037": [-2, 1, 1],
      "PF049": [-2, 1, 1],
      "PF050": [-2, 1, 1],
      "PF051": [2, 1, 0.556705292454],
      "PF052": [-2, 1, 1],
      "PF053": [2, 1, 0.924920466965],
      "PF054": [-2, 1, 1],
      "PF055": [-2, 1, 1],
      "PF056": [-2, 0.328392064243, 0.0550859263337],
      "PF060": [-2, 1, 0.88495512885],
      "PF065": [2, 1, 0.427996527416],
      "PF068": [2, 1, 1],
      "PF070": [-2, 0.858883975316, 0.238076746641],
      "PF071": [-2, 0.377450384277, 0.0669044804386],
      "PF072": [-2, 1, 0.48168191701],
      "PF075": [2, 1, 1],
      "PF077": [-2, 1, 0.930500374469],
      "PF078": [2, 1, 1],
      "PF080": [2, 1, 0.473124279905],
      "PF081": [2, 1, 1],
      "PF085": [2, 1, 1]
    }], ["03.05", "Blood", "Rhinitis", {
      "PF001": [2, 1, 1],
      "PF002": [2, 1, 0.948683884622],
      "PF004": [2, 1, 1],
      "PF005": [2, 0.886383350908, 0.25489000125],
      "PF006": [2, 1, 0.901143804629],
      "PF007": [2, 1, 0.523123832664],
      "PF009": [-2, 1, 0.819225786425],
      "PF011": [2, 1, 0.953148996375],
      "PF012": [2, 0.885242520302, 0.253551775499],
      "PF014": [2, 1, 0.700398259102],
      "PF016": [2, 1, 1],
      "PF017": [2, 1, 0.849915488605],
      "PF019": [2, 1, 0.531350939148],
      "PF020": [2, 1, 1],
      "PF022": [2, 1, 0.725953746503],
      "PF023": [2, 1, 0.328247449856],
      "PF024": [2, 1, 0.544506730075],
      "PF025": [2, 1, 0.676909562712],
      "PF026": [2, 1, 1],
      "PF027": [2, 1, 1],
      "PF028": [-2, 1, 0.889704885336],
      "PF029": [2, 1, 0.409843876635],
      "PF030": [2, 1, 0.387433716877],
      "PF031": [2, 1, 0.626688972219],
      "PF032": [2, 1, 0.594784391979],
      "PF033": [2, 1, 0.408124919341],
      "PF034": [2, 1, 0.47329148659],
      "PF035": [2, 1, 0.588947320481],
      "PF036": [2, 1, 0.759608872428],
      "PF037": [2, 1, 0.555903883554],
      "PF039": [2, 1, 0.453413859354],
      "PF042": [2, 1, 0.880037214847],
      "PF043": [2, 1, 0.527067863688],
      "PF044": [2, 1, 1],
      "PF045": [2, 1, 0.639894423082],
      "PF048": [2, 1, 0.387852177668],
      "PF049": [2, 1, 1],
      "PF050": [-2, 1, 1],
      "PF051": [2, 1, 0.725682694239],
      "PF052": [2, 1, 0.787566106105],
      "PF053": [2, 1, 0.817947079613],
      "PF054": [2, 1, 0.528041395758],
      "PF055": [2, 1, 0.824577603917],
      "PF057": [2, 1, 0.547895944663],
      "PF059": [2, 1, 1],
      "PF060": [2, 1, 0.866248607177],
      "PF061": [2, 1, 0.539448135091],
      "PF065": [2, 1, 0.871581627969],
      "PF068": [2, 1, 0.372837999408],
      "PF069": [2, 1, 0.930903542187],
      "PF070": [2, 1, 0.874171871247],
      "PF071": [2, 0.901407619749, 0.265723478063],
      "PF072": [2, 1, 0.847425324435],
      "PF074": [2, 1, 1],
      "PF075": [2, 1, 1],
      "PF077": [2, 0.925302473082, 0.278724726929],
      "PF078": [2, 1, 1],
      "PF079": [2, 1, 0.988405864534],
      "PF081": [2, 1, 0.726838253703],
      "PF082": [2, 1, 0.60254137906],
      "PF083": [-2, 1, 1],
      "PF084": [2, 1, 0.918816491087],
      "PF085": [2, 1, 0.609323304895]
    }], ["03.05", "Nose", "Rhinitis", {
      "PF001": [2, 1, 1],
      "PF002": [2, 1, 0.859706357927],
      "PF004": [-2, 1, 1],
      "PF006": [-2, 1, 0.849798226891],
      "PF007": [-2, 1, 0.676941905209],
      "PF008": [-2, 1, 1],
      "PF009": [2, 1, 1],
      "PF011": [-2, 1, 1],
      "PF012": [-2, 1, 0.916783390021],
      "PF014": [-2, 1, 0.479661794773],
      "PF016": [-2, 1, 1],
      "PF017": [-2, 1, 1],
      "PF019": [-2, 1, 0.407327178362],
      "PF020": [2, 1, 1],
      "PF023": [2, 1, 1],
      "PF024": [-2, 1, 1],
      "PF025": [-2, 1, 1],
      "PF026": [-2, 0.792692548655, 0.211063059741],
      "PF027": [-2, 1, 1],
      "PF028": [-2, 1, 1],
      "PF029": [-2, 1, 0.802454887224],
      "PF030": [-2, 1, 0.997528920336],
      "PF031": [-2, 1, 1],
      "PF032": [2, 1, 1],
      "PF033": [2, 1, 1],
      "PF034": [-2, 1, 0.374723744334],
      "PF035": [-2, 1, 1],
      "PF036": [-2, 1, 0.902400933628],
      "PF037": [2, 1, 1],
      "PF039": [-2, 1, 0.414950151594],
      "PF040": [2, 1, 0.919268398545],
      "PF042": [-2, 0.886085709728, 0.25413032527],
      "PF043": [-2, 1, 0.908445423164],
      "PF044": [2, 1, 1],
      "PF045": [-2, 1, 0.421649318332],
      "PF048": [-2, 0.962507454926, 0.297648748899],
      "PF049": [-2, 1, 0.760978088121],
      "PF050": [2, 1, 1],
      "PF052": [-2, 1, 1],
      "PF053": [-2, 1, 0.662375146661],
      "PF054": [-2, 1, 0.856908632749],
      "PF055": [2, 1, 1],
      "PF056": [-2, 1, 0.57172028897],
      "PF060": [-2, 0.925235401955, 0.278028135239],
      "PF061": [-2, 1, 0.75157529728],
      "PF065": [-2, 1, 0.391667850624],
      "PF068": [2, 1, 1],
      "PF070": [-2, 1, 0.93327341914],
      "PF071": [-2, 1, 1],
      "PF072": [-2, 1, 1],
      "PF073": [-2, 1, 0.435202024728],
      "PF074": [-2, 1, 0.383777559811],
      "PF075": [2, 1, 1],
      "PF076": [-2, 1, 1],
      "PF077": [2, 1, 0.634899062136],
      "PF078": [-2, 1, 1],
      "PF079": [-2, 1, 0.966305018126],
      "PF080": [-2, 1, 0.961194938117],
      "PF081": [2, 1, 1],
      "PF082": [2, 1, 0.696186023213],
      "PF083": [2, 1, 1],
      "PF084": [2, 1, 0.57240411873],
      "PF085": [2, 1, 0.351785867068]
    }], ["04.01", "Blood", "Multiple sclerosis", {
      "PF001": [2, 1, 1],
      "PF002": [2, 0.834413473039, 0.227249922669],
      "PF004": [2, 1, 0.569213619652],
      "PF006": [-2, 1, 1],
      "PF009": [2, 1, 1],
      "PF011": [2, 1, 0.828568694134],
      "PF012": [2, 1, 1],
      "PF014": [2, 1, 0.530761343114],
      "PF016": [2, 0.442129502297, 0.0810598783215],
      "PF017": [-2, 1, 1],
      "PF019": [2, 1, 1],
      "PF020": [-2, 1, 1],
      "PF021": [-2, 1, 1],
      "PF023": [2, 1, 0.700891922421],
      "PF024": [-2, 1, 1],
      "PF025": [2, 1, 1],
      "PF026": [2, 1, 0.331452697461],
      "PF028": [-2, 1, 0.588984686094],
      "PF030": [-2, 1, 0.842532953668],
      "PF032": [-2, 1, 0.916807527821],
      "PF033": [2, 1, 1],
      "PF036": [2, 1, 0.629431688396],
      "PF037": [-2, 1, 1],
      "PF039": [2, 1, 1],
      "PF042": [2, 1, 1],
      "PF043": [-2, 1, 0.440528605146],
      "PF044": [2, 1, 0.689550804613],
      "PF045": [2, 1, 1],
      "PF048": [2, 1, 0.804317234379],
      "PF049": [2, 1, 1],
      "PF050": [2, 1, 0.824711115494],
      "PF052": [2, 1, 1],
      "PF053": [-2, 1, 1],
      "PF054": [-2, 1, 1],
      "PF055": [2, 1, 1],
      "PF060": [-2, 1, 1],
      "PF061": [2, 1, 1],
      "PF065": [2, 1, 0.86616520093],
      "PF068": [-2, 1, 1],
      "PF070": [2, 1, 1],
      "PF071": [-2, 1, 0.650154724129],
      "PF072": [2, 1, 0.396602125587],
      "PF074": [2, 1, 0.623258040847],
      "PF075": [-2, 1, 1],
      "PF077": [-2, 1, 1],
      "PF078": [-2, 1, 1],
      "PF079": [-2, 1, 1],
      "PF081": [-2, 1, 1],
      "PF082": [2, 1, 1],
      "PF084": [2, 1, 1],
      "PF085": [2, 1, 0.919510230284]
    }], ["04.01", "Cortex", "Multiple sclerosis", {
      "PF004": [2, 1, 1],
      "PF008": [2, 1, 1],
      "PF011": [2, 1, 0.903788766396],
      "PF014": [2, 1, 0.91943453487],
      "PF016": [2, 1, 0.908001275411],
      "PF017": [-2, 1, 1],
      "PF025": [2, 1, 0.999222888141],
      "PF027": [2, 1, 1],
      "PF036": [2, 1, 0.727591872884],
      "PF039": [2, 1, 1],
      "PF048": [2, 1, 1],
      "PF052": [2, 1, 0.830882818049],
      "PF053": [2, 1, 0.881150286865],
      "PF054": [-2, 1, 0.737097293031],
      "PF060": [2, 1, 0.983856702236],
      "PF061": [2, 1, 1],
      "PF068": [2, 1, 0.752742828292],
      "PF070": [2, 1, 0.702593435725],
      "PF071": [2, 1, 0.677709855704],
      "PF072": [2, 1, 1],
      "PF074": [2, 1, 1],
      "PF075": [2, 1, 1],
      "PF077": [2, 1, 0.67880975474],
      "PF081": [2, 1, 0.650437817456],
      "PF083": [-2, 1, 0.763663453859],
      "PF084": [-2, 1, 1],
      "PF065": [-2, 1, 1]
    }], ["04.01", "PBMC", "Multiple sclerosis", {
      "PF001": [3, 1, 0.588413062712],
      "PF002": [3, 1, 0.727996930563],
      "PF004": [3, 1, 0.543277564501],
      "PF006": [3, 1, 0.886777508702],
      "PF009": [-2, 0.971821787139, 0.301864598181],
      "PF011": [3, 1, 1],
      "PF012": [2, 1, 1],
      "PF014": [-3, 1, 1],
      "PF016": [3, 1, 1],
      "PF017": [2, 1, 1],
      "PF019": [2, 1, 1],
      "PF020": [-2, 1, 1],
      "PF023": [2, 1, 1],
      "PF024": [2, 1, 1],
      "PF025": [3, 1, 0.854097590494],
      "PF026": [2, 1, 0.965952053095],
      "PF028": [2, 1, 0.962588244055],
      "PF030": [-2, 1, 1],
      "PF032": [2, 1, 1],
      "PF033": [2, 1, 1],
      "PF034": [-2, 1, 1],
      "PF036": [2, 1, 0.665080286074],
      "PF037": [-2, 1, 0.902931520159],
      "PF039": [-2, 1, 1],
      "PF043": [2, 1, 1],
      "PF044": [-2, 1, 0.662360763455],
      "PF045": [3, 1, 0.874549660387],
      "PF048": [3, 1, 0.89534729416],
      "PF049": [2, 1, 1],
      "PF050": [2, 1, 1],
      "PF051": [2, 1, 1],
      "PF052": [3, 1, 1],
      "PF053": [-2, 1, 0.588204802272],
      "PF055": [3, 1, 0.786896248295],
      "PF060": [2, 1, 1],
      "PF061": [2, 1, 1],
      "PF065": [2, 1, 1],
      "PF068": [3, 1, 1],
      "PF069": [2, 1, 0.830304998823],
      "PF070": [3, 1, 0.533098717631],
      "PF071": [-3, 1, 1],
      "PF072": [2, 1, 1],
      "PF074": [3, 1, 1],
      "PF075": [3, 1, 0.356112210137],
      "PF077": [-3, 1, 0.513791425842],
      "PF078": [3, 1, 1],
      "PF079": [-2, 1, 1],
      "PF081": [-3, 1, 0.596984433023],
      "PF082": [2, 1, 0.504637709994],
      "PF084": [3, 1, 0.482531864737],
      "PF085": [-2, 1, 1]
    }], ["04.01", "White_matter", "Multiple sclerosis", {
      "PF004": [-2, 1, 0.901660814967],
      "PF014": [2, 0.879961528717, 0.248357342833],
      "PF016": [2, 0.236759476661, 0.0345818330307],
      "PF017": [2, 1, 1],
      "PF021": [2, 0.893169625751, 0.258709079629],
      "PF023": [-2, 1, 1],
      "PF026": [-2, 1, 0.635715542312],
      "PF035": [-2, 1, 0.962714417605],
      "PF036": [2, 0.925302473082, 0.278809187482],
      "PF048": [2, 1, 0.503993048138],
      "PF049": [-2, 1, 1],
      "PF052": [2, 0.676816307189, 0.160039612642],
      "PF053": [-2, 1, 1],
      "PF060": [2, 1, 1],
      "PF061": [-2, 1, 1],
      "PF068": [2, 0.899026761133, 0.261603450843],
      "PF070": [2, 0.759382505902, 0.193516483898],
      "PF071": [2, 1, 0.73677183352],
      "PF072": [2, 1, 1],
      "PF074": [-2, 1, 1],
      "PF075": [-2, 1, 1],
      "PF077": [2, 0.78480704815, 0.204979294268],
      "PF081": [-2, 1, 1],
      "PF083": [2, 1, 1],
      "PF084": [-2, 1, 1]
    }], ["06.01", "PBMC", "Psoriasis", {
      "PF001": [2, 1, 1],
      "PF004": [-2, 0.76365852319, 0.196162926599],
      "PF006": [2, 1, 0.323950337454],
      "PF009": [-2, 0.947628395985, 0.291245243041],
      "PF011": [2, 1, 1],
      "PF020": [-2, 1, 1],
      "PF027": [-2, 1, 1],
      "PF028": [-2, 1, 1],
      "PF036": [2, 1, 1],
      "PF049": [-2, 1, 1],
      "PF052": [-2, 1, 1],
      "PF053": [2, 1, 1],
      "PF054": [-2, 1, 1],
      "PF068": [-2, 1, 0.955351238285],
      "PF070": [2, 1, 0.47943495881],
      "PF071": [2, 1, 0.693518084913],
      "PF072": [2, 0.906142917512, 0.270222916443],
      "PF075": [2, 1, 1],
      "PF077": [2, 1, 0.489482483435],
      "PF078": [-2, 1, 1],
      "PF079": [-2, 1, 1],
      "PF081": [2, 1, 0.351110207535],
      "PF085": [-2, 1, 0.4877688717],
      "PF012": [2, 0.880317600977, 0.249843863011],
      "PF050": [-2, 1, 0.544842342687]
    }], ["06.01", "Skin", "Psoriasis", {
      "PF004": [13, 3.76132810912e-16, 2.7183428708e-18],
      "PF006": [15, 9.36250340888e-16, 7.478606754900001e-18],
      "PF007": [11, 3.39154824117e-21, 1.41905784149e-23],
      "PF011": [14, 2.50155678744e-10, 3.52063906943e-12],
      "PF014": [-14, 0.0528417653817, 0.00496459340026],
      "PF016": [-14, 0.00764180872526, 0.0004651273666],
      "PF021": [9, 0.0650744449405, 0.00643566210899],
      "PF029": [11, 1, 0.65192472022],
      "PF036": [14, 9.96113788464e-06, 2.38703570457e-07],
      "PF043": [-13, 0.000951679208665, 4.33338695231e-05],
      "PF044": [-12, 3.42625173898e-09, 5.08268610956e-11],
      "PF048": [-14, 0.000951679208665, 4.34391422746e-05],
      "PF052": [-13, 0.000519971151475, 2.02274160481e-05],
      "PF060": [-13, 7.73615970248e-05, 2.38352581172e-06],
      "PF068": [15, 6.24441762573e-08, 1.04509081602e-09],
      "PF070": [-15, 0.00841920002531, 0.000534806544019],
      "PF071": [14, 0.198014861136, 0.0272656446296],
      "PF074": [-15, 1, 1],
      "PF077": [14, 0.313762233123, 0.0521323339061],
      "PF078": [14, 0.11447584947, 0.0131501356181],
      "PF079": [12, 0.00107799618455, 5.00249275448e-05],
      "PF084": [14, 0.0119276814627, 0.000807579802345],
      "PF085": [13, 3.13194482755e-15, 2.74000498416e-17],
      "PF001": [13, 0.000574788303006, 2.35825334947e-05],
      "PF002": [-7, 1, 0.746359755421],
      "PF003": [2, 0.193107748835, 0.0265078882838],
      "PF005": [-5, 1, 1],
      "PF009": [12, 1.43168318949e-05, 3.59418373931e-07],
      "PF012": [-7, 0.642281887772, 0.144704523417],
      "PF017": [-7, 1, 1],
      "PF019": [-8, 1, 1],
      "PF020": [10, 1, 0.615228520559],
      "PF022": [-5, 0.676816307189, 0.161121827287],
      "PF023": [-9, 0.13666213585, 0.0171542429938],
      "PF024": [-7, 0.684816983601, 0.165115288611],
      "PF025": [-7, 0.39970210806, 0.071152752595],
      "PF026": [-8, 0.597299054428, 0.128860393383],
      "PF027": [-9, 1, 1],
      "PF028": [11, 0.981659824046, 0.308052313338],
      "PF030": [-7, 1, 0.454252043039],
      "PF031": [-6, 0.971821787139, 0.303220729137],
      "PF032": [-7, 1, 0.746316468367],
      "PF033": [9, 0.583685865787, 0.124330195831],
      "PF034": [-7, 0.00819251858976, 0.000514174806889],
      "PF035": [-6, 1, 1],
      "PF037": [10, 0.246667372554, 0.0367112650464],
      "PF039": [-11, 0.00490816776306, 0.000278173068351],
      "PF040": [3, 0.000597425362436, 2.47696327522e-05],
      "PF042": [-8, 1, 0.847950961757],
      "PF045": [13, 0.0037925290494, 0.000203403041448],
      "PF049": [-10, 0.269834836321, 0.0422867830218],
      "PF050": [-9, 0.48038653611, 0.091912813908],
      "PF051": [-12, 0.880317600977, 0.249154348537],
      "PF053": [-12, 0.347011604158, 0.0592651997972],
      "PF054": [-8, 0.971821787139, 0.303459091236],
      "PF055": [-7, 0.121637920888, 0.0141579322144],
      "PF056": [-4, 0.143423943867, 0.0180575600684],
      "PF057": [-5, 1, 0.64855118696],
      "PF059": [-5, 0.0985302193185, 0.0104564211449],
      "PF061": [-10, 0.764925718147, 0.198141656165],
      "PF063": [-2, 1, 0.595315326085],
      "PF065": [11, 0.249249933776, 0.0380703923434],
      "PF069": [9, 1, 0.418474214036],
      "PF072": [-12, 0.629843605378, 0.138398903796],
      "PF073": [-5, 1, 1],
      "PF075": [13, 1.31827347621e-06, 2.65760723618e-08],
      "PF080": [-5, 1, 1],
      "PF081": [14, 0.010745476508, 0.000704096525055],
      "PF082": [-7, 1, 1],
      "PF083": [-8, 0.246667372554, 0.0371549180416],
      "PF008": [4, 0.216086809622, 0.0302472217348],
      "PF076": [2, 0.00490816776306, 0.000277448084997]
    }], ["06.02", "Skin", "Atopic dermatitis", {
      "PF004": [9, 0.00131015274246, 6.22933027036e-05],
      "PF006": [9, 0.000574788303006, 2.34780706463e-05],
      "PF007": [5, 0.000265378181563, 9.48860748076e-06],
      "PF011": [9, 0.0107633824899, 0.000712850459703],
      "PF014": [-9, 1, 0.581689172104],
      "PF016": [-9, 1, 0.495176988532],
      "PF021": [4, 0.232446059191, 0.0336345939273],
      "PF029": [6, 1, 1],
      "PF043": [7, 1, 1],
      "PF044": [-7, 0.0265541962676, 0.00206050058524],
      "PF045": [8, 0.061064440791, 0.00588881714965],
      "PF048": [-9, 0.156396722556, 0.020226278307],
      "PF051": [6, 1, 1],
      "PF052": [-9, 0.809080520754, 0.217580801892],
      "PF053": [-7, 0.14626145478, 0.018696231275],
      "PF060": [-7, 0.521207434577, 0.103635828624],
      "PF068": [10, 0.0295093214169, 0.00232348023328],
      "PF070": [-10, 0.22313107503, 0.0316576230453],
      "PF071": [9, 0.637092319167, 0.141279886677],
      "PF072": [-7, 1, 1],
      "PF074": [-10, 1, 1],
      "PF077": [9, 0.112218970236, 0.0128481970488],
      "PF078": [9, 0.933178914032, 0.282447685563],
      "PF079": [7, 0.00561505855643, 0.000331051379326],
      "PF080": [3, 1, 0.374008313556],
      "PF084": [9, 0.0346582463624, 0.0028607225031],
      "PF085": [7, 0.0031961281262, 0.000167769372923],
      "PF001": [8, 0.426320915853, 0.0771885720602],
      "PF002": [6, 1, 0.75668805718],
      "PF008": [2, 0.852590348267, 0.234794755476],
      "PF009": [6, 0.281386994918, 0.0453815465368],
      "PF012": [-4, 1, 1],
      "PF017": [4, 1, 1],
      "PF019": [-4, 1, 1],
      "PF020": [4, 0.453670247055, 0.0845562651415],
      "PF023": [-5, 0.946018323458, 0.290030722216],
      "PF024": [4, 1, 1],
      "PF025": [-6, 0.793049180902, 0.212325072958],
      "PF026": [4, 1, 1],
      "PF027": [-4, 1, 1],
      "PF028": [-6, 1, 0.984041669529],
      "PF030": [-4, 0.653673551244, 0.150178328243],
      "PF031": [3, 1, 1],
      "PF032": [4, 0.548871202622, 0.110859873942],
      "PF033": [4, 0.893169625751, 0.259219636534],
      "PF034": [-4, 1, 0.543011406377],
      "PF035": [-4, 1, 1],
      "PF036": [6, 0.00559530016432, 0.000325629868825],
      "PF037": [5, 0.677514090223, 0.161582858338],
      "PF039": [-6, 1, 0.354009184641],
      "PF040": [2, 0.46222984138, 0.0872413484053],
      "PF042": [-4, 1, 1],
      "PF049": [-5, 1, 0.658101310909],
      "PF050": [5, 1, 1],
      "PF054": [-4, 1, 0.60219446943],
      "PF055": [-6, 1, 0.359040617373],
      "PF061": [-6, 1, 0.6024356243],
      "PF065": [4, 0.0940416702023, 0.00983699479103],
      "PF069": [-5, 1, 1],
      "PF073": [2, 1, 0.759115067761],
      "PF075": [8, 0.0220389600104, 0.00162630591176],
      "PF076": [2, 1, 1],
      "PF081": [8, 0.0260768869752, 0.00201354433471],
      "PF082": [-6, 1, 0.40347450601],
      "PF083": [3, 1, 1],
      "PF005": [-2, 1, 0.364892867677],
      "PF022": [-2, 0.273609657061, 0.0432946433387],
      "PF057": [-3, 1, 1],
      "PF059": [2, 1, 1]
    }], ["06.06", "Skin", "Hidradenitis suppurativa", {
      "PF001": [4, 0.264654995449, 0.0412736965136],
      "PF002": [-2, 1, 0.752205751444],
      "PF004": [4, 0.122877020632, 0.0143488951442],
      "PF006": [4, 0.56867062171, 0.120025296092],
      "PF007": [4, 0.757173536087, 0.192101463891],
      "PF008": [4, 0.901407619749, 0.26641069629],
      "PF009": [4, 0.134246143409, 0.0165445988834],
      "PF011": [4, 0.0249545247066, 0.00186043622765],
      "PF012": [2, 1, 1],
      "PF014": [4, 0.880317600977, 0.249073099196],
      "PF016": [4, 1, 0.366892670838],
      "PF020": [4, 0.279945855987, 0.0449268235918],
      "PF021": [4, 1, 0.349664286273],
      "PF023": [-3, 1, 0.48024192234],
      "PF025": [-2, 1, 1],
      "PF028": [4, 0.249249933776, 0.0379713229436],
      "PF029": [-4, 1, 0.467836432461],
      "PF030": [-2, 1, 1],
      "PF032": [3, 0.88063828192, 0.25089314308],
      "PF033": [3, 1, 1],
      "PF036": [4, 0.246667372554, 0.0370192642728],
      "PF042": [-2, 1, 0.673120294205],
      "PF044": [-4, 0.49278790005, 0.0965331945705],
      "PF045": [4, 0.0423531178071, 0.00365696376653],
      "PF048": [4, 1, 0.823358536225],
      "PF050": [2, 0.559717872662, 0.115605479215],
      "PF051": [-3, 0.886153251719, 0.254486764948],
      "PF052": [4, 1, 1],
      "PF054": [-4, 1, 0.812867936475],
      "PF055": [-2, 1, 0.730394817344],
      "PF060": [-4, 1, 1],
      "PF061": [4, 1, 0.384074683964],
      "PF065": [4, 0.247901989275, 0.0375294757441],
      "PF068": [4, 0.231955559497, 0.0332625507533],
      "PF070": [4, 1, 0.83115820333],
      "PF071": [4, 0.129084087943, 0.0154665225188],
      "PF072": [4, 1, 1],
      "PF074": [4, 0.273208553651, 0.0429336787275],
      "PF075": [4, 0.129762614279, 0.0156958962879],
      "PF077": [4, 0.699021654531, 0.169637054238],
      "PF078": [-4, 1, 0.87278306489],
      "PF079": [4, 0.0438368907101, 0.00386845136735],
      "PF080": [4, 1, 1],
      "PF082": [2, 1, 0.698501829855],
      "PF083": [-2, 0.906142917512, 0.269560812358],
      "PF084": [4, 0.455006149821, 0.0849783261932],
      "PF085": [4, 0.183897962662, 0.0249021204669],
      "PF005": [2, 0.597299054428, 0.128802686277],
      "PF017": [2, 0.56867062171, 0.119624094361],
      "PF019": [3, 0.145219677922, 0.0183388866756],
      "PF026": [-3, 1, 1],
      "PF027": [-3, 1, 1],
      "PF039": [3, 1, 0.621491087349],
      "PF040": [3, 1, 1],
      "PF043": [-3, 0.160982996525, 0.0209418732641],
      "PF049": [3, 0.528980573506, 0.105635146858],
      "PF053": [3, 1, 0.63139201098],
      "PF056": [-2, 1, 0.596601678751],
      "PF069": [-3, 0.946555761224, 0.29055553416],
      "PF073": [3, 1, 0.444342699286],
      "PF076": [3, 1, 0.764731830628],
      "PF081": [-3, 1, 1],
      "PF003": [2, 0.111776961164, 0.012712556633],
      "PF038": [2, 1, 1]
    }], ["07.01", "Tubulointerstitium", "IgA nephropathy", {
      "PF001": [-3, 5.45336399541e-05, 1.59721958024e-06],
      "PF004": [3, 0.443832146185, 0.082047327138],
      "PF006": [3, 1, 0.370190142617],
      "PF009": [2, 0.851116886599, 0.233417753989],
      "PF011": [-3, 1, 1],
      "PF014": [3, 1, 0.578076206521],
      "PF016": [-2, 1, 1],
      "PF048": [-3, 1, 1],
      "PF052": [2, 1, 1],
      "PF055": [3, 1, 0.855237154137],
      "PF068": [-3, 0.329974245811, 0.0555378143427],
      "PF070": [3, 0.0123641466566, 0.000841834253152],
      "PF071": [2, 1, 1],
      "PF074": [3, 0.445543016927, 0.0825330731241],
      "PF077": [2, 0.267645922094, 0.041841945219],
      "PF078": [-3, 0.191609408265, 0.0261649971728],
      "PF081": [-2, 1, 1],
      "PF084": [3, 0.129084087943, 0.0154367832393],
      "PF002": [-2, 0.733090430561, 0.182924048097],
      "PF025": [-2, 0.787134513339, 0.205990317679],
      "PF082": [-2, 1, 0.34154540241]
    }], ["07.02", "Kidney", "Lupus nephritis", {
      "PF001": [-2, 1, 0.825662250184],
      "PF004": [2, 0.188039109715, 0.0255344093451],
      "PF006": [2, 0.670690042262, 0.156383794563],
      "PF008": [-2, 1, 1],
      "PF009": [2, 1, 1],
      "PF011": [2, 1, 0.84865149619],
      "PF014": [2, 1, 0.640405326404],
      "PF016": [2, 0.44287377738, 0.0815010067826],
      "PF017": [2, 1, 1],
      "PF019": [2, 1, 0.851803016582],
      "PF020": [2, 1, 1],
      "PF021": [-2, 1, 0.766987960901],
      "PF027": [2, 1, 1],
      "PF028": [2, 1, 1],
      "PF030": [2, 1, 1],
      "PF036": [2, 1, 1],
      "PF039": [2, 1, 0.969683963405],
      "PF042": [-2, 1, 1],
      "PF044": [2, 1, 1],
      "PF045": [2, 1, 0.438714581517],
      "PF048": [2, 1, 1],
      "PF052": [2, 0.933811416143, 0.283446751648],
      "PF053": [2, 0.892656318793, 0.257584816049],
      "PF054": [2, 1, 0.656705198755],
      "PF055": [2, 1, 0.432606358338],
      "PF056": [2, 1, 1],
      "PF060": [2, 1, 0.529772955974],
      "PF061": [2, 0.568409692977, 0.118914161711],
      "PF065": [2, 1, 1],
      "PF068": [2, 1, 1],
      "PF070": [2, 1, 0.577878620869],
      "PF071": [2, 0.46222984138, 0.0873823625584],
      "PF072": [2, 1, 1],
      "PF073": [2, 1, 0.403278008058],
      "PF074": [2, 1, 0.788365507903],
      "PF075": [-2, 1, 1],
      "PF077": [2, 0.873352084353, 0.244498719697],
      "PF078": [2, 1, 1],
      "PF079": [2, 0.995754508461, 0.31701307632],
      "PF081": [2, 1, 1],
      "PF083": [2, 0.639662437214, 0.142336449513],
      "PF084": [2, 1, 0.565459483698],
      "PF085": [2, 1, 1]
    }], ["07.04", "Bladder", "Interstitial cystitis", {
      "PF001": [2, 0.76365852319, 0.196282755972],
      "PF002": [-2, 1, 0.591172811752],
      "PF004": [2, 0.889447542896, 0.256109467468],
      "PF006": [2, 0.131391085718, 0.0159428514051],
      "PF009": [2, 1, 0.725910446047],
      "PF011": [2, 0.104794414316, 0.0113603682313],
      "PF012": [2, 1, 0.625743760271],
      "PF014": [2, 1, 0.947137078936],
      "PF016": [2, 1, 1],
      "PF017": [2, 1, 1],
      "PF019": [2, 1, 0.669090943823],
      "PF020": [2, 0.951778314276, 0.293244744984],
      "PF021": [2, 1, 0.341651428878],
      "PF023": [-2, 1, 1],
      "PF024": [-2, 1, 1],
      "PF025": [-2, 1, 0.811964795443],
      "PF026": [-2, 1, 0.453424843314],
      "PF028": [2, 1, 1],
      "PF030": [2, 1, 0.775189492249],
      "PF032": [2, 1, 0.782796704947],
      "PF033": [2, 1, 1],
      "PF034": [-2, 1, 0.959201011099],
      "PF036": [2, 1, 0.633727392451],
      "PF037": [2, 0.521207434577, 0.103686378199],
      "PF039": [-2, 1, 1],
      "PF042": [2, 1, 0.722702692767],
      "PF043": [2, 1, 0.483093034334],
      "PF044": [-2, 1, 1],
      "PF045": [2, 0.685366398415, 0.165801836969],
      "PF048": [-2, 1, 1],
      "PF049": [2, 1, 1],
      "PF050": [2, 1, 0.544700958396],
      "PF051": [2, 1, 0.976678751612],
      "PF052": [-2, 1, 0.426010683006],
      "PF053": [-2, 1, 0.834490156497],
      "PF054": [-2, 1, 1],
      "PF055": [-2, 1, 0.629525455614],
      "PF060": [-2, 1, 0.88345961953],
      "PF061": [-2, 0.985546079419, 0.312270781345],
      "PF065": [2, 1, 1],
      "PF068": [2, 0.984198963589, 0.310720859558],
      "PF069": [2, 1, 0.531025556652],
      "PF070": [2, 0.953706602407, 0.294201618316],
      "PF071": [2, 1, 0.714018840569],
      "PF072": [-2, 1, 1],
      "PF074": [-2, 1, 0.700555788511],
      "PF075": [2, 1, 0.509423463627],
      "PF077": [2, 1, 0.549309880846],
      "PF078": [2, 0.633925469479, 0.140336486587],
      "PF079": [2, 1, 0.811648225822],
      "PF081": [-2, 1, 0.778361819414],
      "PF082": [2, 1, 1],
      "PF084": [2, 1, 1],
      "PF085": [2, 1, 0.541520081652]
    }], ["07.05", "Endometrium", "Endometriosis", {
      "PF001": [4, 0.70372737747, 0.172117422485],
      "PF002": [-2, 0.665831578782, 0.1544911613],
      "PF004": [4, 0.858883975316, 0.23816143705],
      "PF006": [-4, 0.793049180902, 0.212364634216],
      "PF007": [-2, 1, 1],
      "PF009": [-4, 1, 1],
      "PF011": [4, 0.851116886599, 0.233126287775],
      "PF012": [2, 1, 1],
      "PF014": [4, 0.793049180902, 0.211728258669],
      "PF016": [4, 0.14626145478, 0.0187486155424],
      "PF017": [-3, 0.78480704815, 0.205082709045],
      "PF019": [2, 1, 1],
      "PF020": [-4, 1, 0.577598048217],
      "PF021": [3, 1, 1],
      "PF023": [-2, 1, 1],
      "PF024": [-2, 1, 1],
      "PF025": [-2, 1, 1],
      "PF026": [3, 1, 1],
      "PF027": [4, 1, 1],
      "PF028": [3, 0.875963351647, 0.245896140554],
      "PF029": [-2, 1, 1],
      "PF030": [2, 1, 1],
      "PF031": [2, 1, 0.766204081013],
      "PF032": [2, 1, 1],
      "PF033": [2, 1, 1],
      "PF035": [-2, 1, 1],
      "PF036": [4, 0.162203210238, 0.0212240031654],
      "PF037": [-3, 1, 1],
      "PF039": [4, 1, 1],
      "PF042": [-3, 1, 1],
      "PF043": [-2, 0.566259418135, 0.117602754774],
      "PF044": [4, 1, 0.407563694617],
      "PF048": [4, 1, 0.705404585831],
      "PF049": [2, 1, 0.584979783103],
      "PF050": [-3, 1, 1],
      "PF052": [-3, 1, 0.614797291147],
      "PF053": [-4, 1, 1],
      "PF054": [2, 1, 1],
      "PF055": [-2, 0.225021544817, 0.0320114331538],
      "PF056": [2, 1, 1],
      "PF060": [-4, 1, 1],
      "PF061": [3, 1, 1],
      "PF065": [-4, 0.124468244626, 0.0146767424245],
      "PF068": [4, 1, 0.449695928801],
      "PF070": [4, 0.712686742661, 0.174850874483],
      "PF071": [4, 0.170016553028, 0.0225050439155],
      "PF072": [2, 1, 1],
      "PF073": [-3, 1, 0.504576369653],
      "PF074": [4, 1, 0.958763598264],
      "PF075": [4, 0.373484398658, 0.0660594314857],
      "PF076": [-2, 0.78480704815, 0.205052035498],
      "PF077": [3, 1, 0.33304730734],
      "PF078": [-4, 0.91373525098, 0.273182163283],
      "PF079": [4, 0.486262472472, 0.0943301106736],
      "PF081": [-4, 1, 1],
      "PF082": [-2, 0.276626584874, 0.0439824695615],
      "PF083": [-3, 1, 1],
      "PF084": [4, 0.597299054428, 0.129031069248],
      "PF085": [3, 1, 0.33054924602],
      "PF008": [-3, 1, 0.633854316598],
      "PF045": [-2, 1, 1],
      "PF022": [-2, 1, 1]
    }], ["08.01", "Gingiva", "Periodontitis", {
      "PF001": [5, 0.0362701239525, 0.00303515681611],
      "PF004": [5, 1, 1],
      "PF006": [-5, 1, 0.470628247111],
      "PF007": [5, 1, 1],
      "PF009": [5, 0.938450106206, 0.286023034782],
      "PF011": [5, 0.854817494458, 0.236383536885],
      "PF014": [5, 1, 0.8052266609],
      "PF016": [5, 1, 0.372242292744],
      "PF021": [-4, 1, 1],
      "PF029": [-3, 1, 0.447755244325],
      "PF036": [5, 0.563991165229, 0.116917149125],
      "PF044": [5, 0.56862555417, 0.11922889187],
      "PF048": [5, 1, 0.857240676215],
      "PF052": [5, 1, 0.850680922672],
      "PF055": [-5, 1, 1],
      "PF060": [-5, 1, 1],
      "PF065": [-5, 1, 1],
      "PF068": [5, 0.923477426265, 0.276797341916],
      "PF070": [5, 1, 0.608539310301],
      "PF071": [5, 1, 0.324044683441],
      "PF073": [-3, 1, 0.570459948337],
      "PF074": [5, 1, 1],
      "PF075": [5, 0.323374727574, 0.0541212933178],
      "PF077": [5, 1, 0.531668539971],
      "PF078": [5, 0.331899065802, 0.0560529422655],
      "PF081": [5, 0.129464139637, 0.0155613039654],
      "PF084": [5, 1, 0.985913335425],
      "PF085": [5, 1, 0.498899275599],
      "PF008": [-2, 1, 1],
      "PF019": [3, 1, 0.931905815984],
      "PF027": [4, 1, 0.809465485454],
      "PF028": [4, 1, 0.634863664281],
      "PF045": [4, 1, 1],
      "PF050": [3, 1, 0.672247506533],
      "PF053": [4, 1, 1],
      "PF069": [4, 1, 1],
      "PF079": [4, 0.43029021199, 0.0780709133204],
      "PF002": [-2, 1, 1],
      "PF005": [2, 1, 1],
      "PF012": [2, 0.761052254882, 0.194822429645],
      "PF017": [2, 1, 0.779443758966],
      "PF020": [2, 1, 0.890528173414],
      "PF023": [2, 1, 0.843483137973],
      "PF024": [-2, 1, 0.790950048995],
      "PF025": [2, 1, 0.955384192608],
      "PF026": [2, 1, 1],
      "PF030": [2, 1, 0.930141251438],
      "PF031": [2, 1, 1],
      "PF032": [2, 1, 0.903997036237],
      "PF033": [-2, 1, 1],
      "PF034": [2, 1, 1],
      "PF035": [2, 1, 0.374397715789],
      "PF037": [-2, 1, 1],
      "PF039": [2, 1, 1],
      "PF042": [-2, 1, 1],
      "PF043": [2, 1, 1],
      "PF049": [-2, 1, 1],
      "PF051": [-2, 1, 1],
      "PF054": [2, 1, 1],
      "PF056": [2, 1, 0.948183703508],
      "PF061": [-3, 1, 0.915063801797],
      "PF063": [2, 0.648116920902, 0.148191749857],
      "PF072": [3, 1, 0.331637791784],
      "PF082": [-2, 1, 1],
      "PF083": [-2, 1, 1]
    }], ["08.04", "Oral_mucosa", "Oral lichen planus", {
      "PF001": [2, 1, 0.951594883145],
      "PF004": [2, 0.640805981573, 0.143322144224],
      "PF006": [-2, 1, 1],
      "PF007": [-2, 1, 1],
      "PF009": [2, 0.839943225199, 0.229075425054],
      "PF011": [2, 1, 0.694477469531],
      "PF014": [2, 0.892656318793, 0.25771249371],
      "PF016": [2, 1, 0.526966068332],
      "PF020": [2, 1, 0.437008668244],
      "PF027": [2, 1, 1],
      "PF028": [2, 1, 0.386317137987],
      "PF029": [2, 1, 0.573639899689],
      "PF036": [2, 1, 0.719098066169],
      "PF039": [2, 1, 0.991115501795],
      "PF044": [2, 1, 1],
      "PF045": [2, 0.559717872662, 0.115418659468],
      "PF048": [2, 0.882471369642, 0.252355103947],
      "PF049": [2, 1, 0.945408924357],
      "PF050": [2, 1, 0.424502773465],
      "PF052": [2, 0.44287377738, 0.0815332477186],
      "PF053": [2, 1, 0.721793775651],
      "PF055": [-2, 1, 0.365007366268],
      "PF060": [2, 1, 0.832545218093],
      "PF061": [2, 1, 0.794676962309],
      "PF065": [2, 1, 0.35389414569],
      "PF068": [2, 1, 0.332805195206],
      "PF070": [2, 0.390825054444, 0.0694238495342],
      "PF071": [2, 1, 0.336883983081],
      "PF072": [2, 1, 1],
      "PF074": [2, 1, 0.691988700997],
      "PF075": [2, 1, 0.853442221754],
      "PF077": [2, 0.814341006112, 0.220130183525],
      "PF078": [2, 1, 0.549514786675],
      "PF079": [-2, 1, 1],
      "PF081": [-2, 1, 1],
      "PF083": [2, 1, 1],
      "PF084": [2, 1, 0.365383197689],
      "PF085": [2, 0.741595182377, 0.187108676603]
    }], ["08.09", "Pulp", "Pulpitis", {
      "PF004": [2, 0.183792208058, 0.0248178903996],
      "PF009": [2, 0.128680002389, 0.0152712669248],
      "PF011": [2, 0.712686742661, 0.174614461242],
      "PF014": [2, 0.56862555417, 0.119391900305],
      "PF016": [2, 1, 0.731956234729],
      "PF028": [2, 1, 1],
      "PF036": [2, 0.246667372554, 0.0365085681733],
      "PF045": [2, 0.556446158352, 0.114506417523],
      "PF048": [-2, 0.852590348267, 0.23451693113],
      "PF052": [2, 1, 1],
      "PF060": [-2, 1, 0.619910601316],
      "PF068": [2, 0.0589522964988, 0.00562838585819],
      "PF070": [2, 0.453670247055, 0.0843616137387],
      "PF071": [2, 0.714017858085, 0.175449043866],
      "PF072": [2, 0.484194002586, 0.093449642436],
      "PF074": [-2, 1, 1],
      "PF077": [2, 0.775693685947, 0.20152102986],
      "PF079": [2, 0.791210500022, 0.20939846462],
      "PF083": [-2, 1, 1],
      "PF084": [2, 0.682721927142, 0.163863650067],
      "PF085": [2, 0.169832693001, 0.0224161066837]
    }], ["09.01", "Blood", "Sepsis", {
      "PF001": [7, 7.81994962108e-07, 1.48724793098e-08],
      "PF002": [7, 1.48889180445e-05, 3.79443708248e-07],
      "PF004": [10, 0.00769056688412, 0.000473895715187],
      "PF005": [2, 0.214027234699, 0.0297146978567],
      "PF006": [9, 8.81772847654e-12, 1.0732876046e-13],
      "PF007": [5, 3.26298269466e-08, 5.33694392813e-10],
      "PF009": [-11, 1.40278107758e-37, 5.33579717604e-41],
      "PF011": [11, 7.56087989883e-30, 8.627858385879999e-33],
      "PF012": [10, 0.000885540087029, 3.90728984767e-05],
      "PF014": [8, 1.22992594577e-07, 2.15201953235e-09],
      "PF016": [11, 7.34764409498e-32, 5.58968740584e-35],
      "PF017": [7, 0.0930628112635, 0.00969920512978],
      "PF019": [6, 1.71985282874e-05, 4.57929623477e-07],
      "PF020": [-9, 4.27932821644e-06, 9.44089146267e-08],
      "PF022": [2, 6.20081416044e-05, 1.83972424692e-06],
      "PF023": [7, 0.0250122823448, 0.00187425622744],
      "PF024": [7, 1.14998627527e-05, 2.84325248736e-07],
      "PF025": [7, 0.000946918736118, 4.25014875854e-05],
      "PF026": [7, 0.0256443686952, 0.00196063830648],
      "PF027": [-6, 2.45246513936e-08, 3.91797397692e-10],
      "PF028": [-7, 0.000574788303006, 2.36041026298e-05],
      "PF029": [5, 0.000134869188201, 4.30924754999e-06],
      "PF030": [7, 0.0499667063364, 0.00463745772008],
      "PF031": [5, 0.0320760996673, 0.0025743845682],
      "PF032": [7, 0.00491307618028, 0.000282188856304],
      "PF033": [-8, 0.0232945139239, 0.00172781674217],
      "PF034": [7, 0.0387461947255, 0.00330131138019],
      "PF035": [-5, 0.111143541147, 0.0124720537267],
      "PF036": [10, 3.14720935182e-16, 2.03509163107e-18],
      "PF037": [-7, 0.000364533241538, 1.34498761617e-05],
      "PF039": [7, 0.00142980725612, 6.90701869634e-05],
      "PF042": [7, 0.00625992072898, 0.000371452123895],
      "PF043": [7, 2.36538879222e-06, 4.94851211761e-08],
      "PF044": [-7, 0.000956575521809, 4.40264884514e-05],
      "PF045": [7, 0.00386205343836, 0.000210069852296],
      "PF048": [7, 0.000411463778022, 1.5337942277e-05],
      "PF049": [-8, 5.47517386686e-12, 6.24782107287e-14],
      "PF050": [-11, 5.24822632172e-23, 1.59702588717e-25],
      "PF051": [5, 1.09755676039e-05, 2.67187648023e-07],
      "PF052": [8, 0.343095328567, 0.0584658452636],
      "PF053": [7, 0.0167388398618, 0.00118426177797],
      "PF054": [-7, 6.28466805756e-05, 1.88850808881e-06],
      "PF055": [7, 0.124218314502, 0.0146000225109],
      "PF057": [4, 0.313762233123, 0.0521544678109],
      "PF059": [2, 0.135379374738, 0.0167357538189],
      "PF060": [7, 2.34231046186e-05, 6.50394308542e-07],
      "PF061": [7, 0.0699084338482, 0.00707327630416],
      "PF065": [7, 0.0681553717556, 0.00684405406751],
      "PF068": [11, 8.04101895674e-05, 2.50803938552e-06],
      "PF069": [6, 0.000574788303006, 2.36124521585e-05],
      "PF070": [7, 2.80735388535e-16, 1.70854553692e-18],
      "PF071": [7, 4.44193316988e-12, 4.899812169129999e-14],
      "PF072": [7, 0.0633704775773, 0.00624304058293],
      "PF074": [7, 0.034057731095, 0.00279820080506],
      "PF075": [10, 3.18709814531e-19, 1.81842800227e-21],
      "PF077": [10, 2.9962053294e-27, 5.69837453291e-30],
      "PF078": [7, 0.0028843089902, 0.000150304424366],
      "PF079": [7, 0.0251973952734, 0.00190470388166],
      "PF081": [7, 3.20345675358e-16, 2.19331386704e-18],
      "PF082": [7, 0.00429143576317, 0.000239954757393],
      "PF083": [5, 0.0362658322006, 0.00302100313881],
      "PF084": [7, 0.322013989092, 0.0537710693083],
      "PF085": [6, 1, 0.474118044321],
      "PF021": [8, 4.83088967883e-11, 6.43138603116e-13],
      "PF080": [8, 3.29421683775e-06, 7.1422730982e-08],
      "PF008": [-5, 0.0460229789853, 0.00411388362934],
      "PF040": [4, 0.000519971151475, 2.03716350711e-05],
      "PF056": [4, 0.010745476508, 0.000707100584211],
      "PF073": [4, 1, 0.609002011278],
      "PF076": [3, 0.0078456075886, 0.000486433639004]
    }], ["09.01", "PBMC", "Sepsis", {
      "PF001": [3, 0.0270012221772, 0.00210545855699],
      "PF002": [2, 1, 1],
      "PF004": [3, 1, 1],
      "PF006": [3, 0.066373397074, 0.00660982179056],
      "PF009": [-3, 0.528930374763, 0.105423931676],
      "PF011": [3, 0.0218787492563, 0.00160616150873],
      "PF012": [3, 1, 1],
      "PF014": [2, 1, 0.464907383993],
      "PF016": [3, 0.107478652475, 0.0118148842013],
      "PF017": [2, 1, 1],
      "PF019": [2, 1, 0.337531399332],
      "PF020": [-3, 0.232446059191, 0.0336606304766],
      "PF021": [2, 1, 0.391671108954],
      "PF023": [2, 1, 0.361703538178],
      "PF024": [2, 1, 0.835650113305],
      "PF025": [2, 1, 0.469826903082],
      "PF026": [2, 1, 1],
      "PF028": [-2, 1, 0.867829971453],
      "PF030": [2, 1, 0.465013048571],
      "PF032": [2, 1, 0.82076738175],
      "PF033": [-2, 1, 0.990450606901],
      "PF036": [3, 0.473537443727, 0.0898802527273],
      "PF037": [-2, 1, 0.700353442155],
      "PF039": [2, 1, 0.696781774579],
      "PF042": [2, 1, 1],
      "PF043": [2, 1, 0.87729184998],
      "PF044": [-2, 1, 1],
      "PF045": [2, 1, 0.874047387745],
      "PF048": [2, 1, 0.43954017685],
      "PF049": [-3, 1, 0.610569622239],
      "PF050": [-3, 1, 0.518056981512],
      "PF051": [2, 1, 0.658221968985],
      "PF052": [-3, 1, 0.707805283364],
      "PF053": [2, 1, 1],
      "PF054": [-3, 1, 0.481209290791],
      "PF055": [2, 1, 0.979672702638],
      "PF060": [2, 1, 0.651584711111],
      "PF061": [2, 1, 0.764462923709],
      "PF065": [2, 1, 1],
      "PF068": [3, 0.061064440791, 0.00590938987433],
      "PF070": [2, 1, 0.62125605952],
      "PF071": [2, 1, 1],
      "PF072": [2, 1, 1],
      "PF074": [2, 1, 0.686924504361],
      "PF075": [3, 1, 1],
      "PF077": [3, 0.850917313778, 0.232715689847],
      "PF078": [2, 1, 0.821618054819],
      "PF079": [3, 1, 0.666189706569],
      "PF081": [3, 1, 0.413567353054],
      "PF082": [2, 1, 0.382531531985],
      "PF084": [-2, 1, 1],
      "PF085": [-2, 1, 1],
      "PF008": [2, 0.794224953404, 0.212981586972],
      "PF027": [-2, 1, 0.999279749418],
      "PF073": [-2, 1, 0.407554219902],
      "PF076": [-2, 1, 0.855734461674]
    }]];
    catalogue143 = data.map(([dx, site, name, rows]) => {
      const byName = new Map();
      for (const [family, [support, q, p]] of Object.entries(rows)) {
        const key = titles.get(family);
        if (!key || byName.has(key)) throw Error('Program catalogue changed');
        byName.set(key, {
          family,
          blocks: Math.abs(support),
          direction: Math.sign(support),
          q,
          p
        });
      }
      return {
        dx,
        site,
        name,
        byName,
        codes: Object.keys(rows)
      };
    }).sort((a, b) => a.name.localeCompare(b.name) || a.site.localeCompare(b.site));
    return catalogue143;
  }
  // Data are the representatives actually used for each (disease, tissue, program).
  let registry145;
  function accession145(text) {
    const id = /^(?:GEO\/)?(GSE[1-9]\d{0,7})$/i.exec(text.trim());
    return id ? id[1].toUpperCase() : '';
  }
  function get145() {
    if (registry145) return registry145;
    const [groups, pools, keys] = [{
      "fbadb83dd1f38650ea35": [3365],
      "aedbee0351a9636209d7": [6012],
      "5e2405273b31581d1c17": [6731],
      "57e39c9d0a81d5639804": [8581],
      "9c2001d2973aa4e22b63": [9960],
      "3bc8a9e1384d1b0a5bcc": [11501],
      "ca34007ca728ca6c5ca8": [11783],
      "4d0be7ef26c2e83c5504": [13205],
      "50ef1fedf5add4623bc9": [14580],
      "756ca07c879fe7110da3": [14905],
      "08ea61365dee8c7f99c2": [15573],
      "dd9a81ec42cde3d0293a": [16161],
      "ae6763016fea4b003573": [17048],
      "c467f39d50f3f8ac3dfb": [17114],
      "6c203c5e7f2e94c1319e": [17393],
      "92d40bc3d25e651812ed": [18781],
      "bd343ea39b462d7ed14f": [18885],
      "4bbac54af37450e79fbc": [21942],
      "697e8b48590db7f6d39e": [22619],
      "3544be0489f5725871cb": [23117],
      "8f541399149148e30c12": [23339],
      "31af72e33490ab1d92b0": [23832],
      "57eb212e8de268566cdb": [26484],
      "83e01550c2708a27858e": [27536],
      "521f838719acd888a79c": [27876],
      "5384375e9eeeb8ab7a73": [28750],
      "d7bf6aca90d5a7198fe9": [31014],
      "b1fa7c27130237be39bc": [32591],
      "f0597d2922722496ce54": [32645],
      "c1fcbd5529a72aaacee6": [33463],
      "788d3a0a95f4c7fa9935": [33774],
      "da6782008d4aa3976bdd": [35487],
      "60413e5775b92a154322": [35488],
      "feb4c6983cc1eaf961c7": [35571],
      "e6fd7360e79a0c890bcd": [36807],
      "c924cfb66543831daccc": [37265],
      "236f4cf0d33e1c5eccb3": [37283],
      "fb012b4b1754abcc0bcd": [37768],
      "3d57944ba36f8b1d9d52": [38616],
      "bb84a3279d4f6ab1fdd2": [39454],
      "a6606cdf21489d291fcb": [40263],
      "bbbd1f8ef9b23a6bd7d5": [40568],
      "fa6c274a9525781eb5e0": [40888],
      "3b288141da9a1559d7ed": [41649],
      "6efd0b8647ca1a7f04af": [41861],
      "2706cb857614293fbc93": [41862, 41863],
      "d45744221afebceaff37": [42057],
      "560aa5e16e8386c6c70b": [42911],
      "9fb30a15768e8ad69877": [43523],
      "b593db42b38a3d570034": [45923],
      "29ffab8c7a2c133cc2c9": [47460],
      "e29533fa4e0579e5fb18": [47908],
      "f4eb9bccff510e728bd3": [48080],
      "4922545662d558a0d88f": [48378],
      "6b50d844482cb489de8c": [48452],
      "00ee1390233f634f48d6": [48634],
      "068ba67463fa7f1bb8db": [51092],
      "9ca0bac8ff447822c2c1": [52471],
      "1bf0a9c60c8c381524e2": [53146],
      "f5a9ef7f72cde3ae343e": [53306],
      "0575f57d5d3dac2aed79": [54514],
      "21b938de2ec94efd5c5b": [55201],
      "823f5cddbc94288fe65b": [55235, 55457],
      "ee306ca5cb440403bc84": [55962],
      "b9989c213ea1e87655ce": [56341],
      "e4dd48b10408b1909f81": [57148],
      "e855ebb432f703badadf": [57183],
      "143ae817e7a9b06e861f": [57560],
      "0f885fe89582eca6db74": [59019],
      "9a0e6454ec07fd79307b": [60677],
      "adc934d1f4cac49a7eab": [60709],
      "e591d55c12ff8f24cd2f": [61635],
      "c664bb764b7d16f2dd01": [63067],
      "f5e622e52ebc84121a3a": [64913],
      "a6b211e393f5894129e6": [65204],
      "66446c3297a2e1656b78": [66099],
      "269a948637437af2156d": [66407],
      "e79dc6ffd684599142af": [69063],
      "b508dca7a3b3ebcc6cb8": [69528],
      "537595a0d76fa5de2b23": [71220],
      "e72421487e10cd2d0c1b": [72326],
      "f414a53a542e0f305826": [72748],
      "b034c370e20d6185d819": [73754],
      "2e034f83445dd5c049a8": [74075],
      "ef233ace54d06e9a2fa9": [75214],
      "de09de4cea76259e7549": [75890],
      "b2641f231364d0572fa2": [76807],
      "db9b8c8bf94bb446e11a": [76925],
      "d99381c09d189fd55f10": [77298],
      "807eaa7c54fb80c555a5": [77459],
      "74186ad683bd69080f93": [78097, 182740],
      "a36a89244b3a4e682a3b": [79149],
      "3589d4bfe7fb8a9b46ae": [79704, 83582],
      "d26300ffd35e55875d68": [79962],
      "4620bdb4baa91d4b6a32": [80060],
      "c2ced52d7023cf0c2a1a": [80183],
      "e019591849f32883c123": [80496],
      "b5d96cf1e2bbd6d3151e": [81622],
      "1aeaeae360965d174c70": [84844],
      "0903114fe8fb8fbc89e5": [89408],
      "6439bb11337cba35a506": [89632],
      "beef13d570c2232ffe31": [90880],
      "3a53947398c2a763af36": [92415],
      "763d71cf3df35eef1e74": [93272],
      "bd53b1bcff6d1273ccc8": [96783],
      "7d54d96454da361a2d94": [98422],
      "441d4797c31e113f47ff": [100152, 100153, 100159],
      "adadb1788d82e1687202": [101720],
      "afef386f071820f93f4d": [102628],
      "46080f1de146880d42c1": [103174],
      "9d761a3bf388f7c898b6": [104066],
      "cdc92c3fb8a23cc50e0b": [104468],
      "c011bc486e2749fc49c4": [106230],
      "b9afabe9fe468bcbba54": [107871],
      "fd759da1c9fca060511b": [108000],
      "dffe02d4f4554d05a778": [109248],
      "9f34a19644808e20f6e2": [110174],
      "cd7fab584c18b469bdb0": [110186],
      "e5a31605bbd26c2a9250": [110396],
      "a23450950ec635da3e55": [112366, 207022],
      "5a2ba3d28ffc2d30a41d": [112943],
      "69558f703c263e8e3abc": [113469],
      "677c620bffd029c90727": [114286],
      "7614bc35e9c8ea5bc7f0": [114527],
      "b84b9133171e1b24f119": [114669],
      "34e40e0b95d09588f158": [115099],
      "2eb8603020b5b117c96f": [115390],
      "8dabe7b0f893e9b12912": [115857, 116626],
      "b341e9233b45025aeef6": [116486],
      "95d29efcf2e75b7530dd": [117405],
      "cfada7e037ff22bf8805": [117928],
      "0f04780a4652fc6e033a": [118243],
      "830049af8578cc43f565": [119136],
      "488a01deb21bb2d8c9ba": [119600],
      "ee13ee14396504b4f422": [120103],
      "6752b3aa2d1252a8a87a": [121212],
      "07ab12f400789c7b3c20": [121239],
      "5211aeccb58b22f60894": [122592],
      "c31064bfe174e01af480": [123496],
      "db2e89689e1904873495": [125818],
      "64b608c250ac7f883395": [126124],
      "2a43545f658a1868f85c": [126307],
      "b33bc923f220f086f354": [127773],
      "4f482dc3f0e8142f35d8": [128314],
      "1da38c3186318d719104": [128470],
      "d09f9677834a8ca816ba": [128637],
      "fdc70bab0e71d39dc64a": [130953],
      "10d427d3818e12cd9d80": [130955],
      "f42e11e3b0cd3383dbc4": [134025],
      "263f57385f4449288781": [134347],
      "f28a4d10fcd853e936f8": [134544],
      "7642035bc3967ed35872": [137141],
      "4764ef0aa1ba0b6edb80": [137268],
      "5f75993e36d01a62b2bb": [137340],
      "c9c56b5b1074d8b08a77": [141623],
      "a7093c1e1963671902d2": [141631],
      "c9514261207df303b10f": [142807],
      "c08db091f9a3003e642e": [143323],
      "fe43e8c6d8ef98c4cafe": [144302],
      "aaeb9c104f360696d1b1": [145304],
      "dd4ebfcbb6295bc49a23": [147878, 147880],
      "491e54ca7a5a1aa98ddc": [148004],
      "6d774a33701ee620223e": [153739, 153740],
      "0f06fcc5dc62b8bb1ab3": [154926],
      "0b83e1824a810de072e7": [156993],
      "70a4874210d4dec47538": [159574],
      "f0ce2c9ab44575d291ba": [159676],
      "e55bafb054e6da40c6da": [160932],
      "89ee7943e1b196d4f7dd": [164885],
      "f6e13f85eeaecba33104": [165254],
      "f57b0e8be1f97f261961": [165934],
      "c3e0a53017c9d0eb23ed": [169568],
      "fbe5b675f2331bcb5104": [173078],
      "8e9ecf31f4187bd476b2": [173735],
      "a31994161ed029074988": [174325],
      "99970728b8ece92ba2a3": [174582],
      "8a7b890c0d519a6ae9e5": [175759],
      "271a6558aa7f2f570fdd": [175839],
      "b3723258d52f87957220": [177044],
      "21e924b0219b1e7551d1": [181364],
      "eee8dd077b86b04a38a0": [182503],
      "60b2cdf1c6dfb5a58046": [185047],
      "ec22d24c04cbfe173d05": [185263],
      "5653c378a2a48b609806": [185764],
      "dcfb24a90ee213f9478c": [194331],
      "1382ac051c2cb4a9b314": [195599],
      "c473e4ca8d353279c908": [198359],
      "cbdacd0c15a2c2d79c51": [199819],
      "8467823f2daa19d01ef2": [200977],
      "b6878cf18d1995c37fad": [205645],
      "6a3d43aca866346b31f7": [206285],
      "882ec0585a1e5f35f8dc": [206364],
      "87861fbefe1128de17b1": [209567],
      "17b46c6ba0ea56f11d43": [212331],
      "502dbedbe0b78d4bbf79": [212787],
      "15413eb9a4c5c696e394": [214334],
      "6ceb98fc4d58ec38dbf2": [223328],
      "ea574604c3d135ad585b": [223924],
      "c312c77daf757081cb31": [226244],
      "6416d70ed1d89db11bef": [226933],
      "fdd83b8d10e3493df04d": [230524],
      "10a5be5840671130a989": [231691, 231692],
      "24856ea93a425e2fb8b8": [231693],
      "735d32ccb235dc74dd21": [232753],
      "cb2306d41a3c1e798d09": [233900],
      "795aec36cd93fc6e784f": [237920],
      "fe1456559d6c49a48713": [241238],
      "3b340d6788cc102e7361": [252637],
      "a74cc53f5b4efb8399b8": [268958],
      "732d6cd6dd9a4090e22c": [298367],
      "023ff25bdb3057a97396": [299639],
      "42aeab54379ce178143c": [300310],
      "dbf57613de3686be1670": [303468],
      "5d2c14cd04d3953dfcda": [311923],
      "3d23ae7f4b34ebc3a6d6": [351251]
    }, [[15573, 300310], [55457, 77298, 89408, 311923], [77298, 89408, 311923], [77298, 89408], [89408, 311923], [55457, 77298], [77298, 311923], [61635, 72326, 80183, 110174, 110396, 185047], [61635, 72326, 110174, 110396, 185047], [61635, 72326, 80183, 110174, 185047], [61635, 110396, 185047], [72326, 110174, 110396], [72326, 110396], [72326, 80183], [72326, 80183, 110396], [45923, 81622, 121239, 126307, 175839, 226933], [45923, 81622, 121239, 126307], [45923, 81622, 121239, 126307, 226933], [81622, 121239, 126307], [81622, 121239, 126307, 175839, 226933], [45923, 81622, 121239, 126307, 175839], [81622, 126307], [81622, 126307, 175839, 226933], [45923, 81622, 126307, 175839, 226933], [81622, 126307, 226933], [45923, 81622, 126307, 226933], [45923, 81622, 126307], [18781, 73754], [18781, 73754, 181364], [73754, 181364], [18781, 73754, 181364, 299639], [51092, 84844], [48378, 164885], [23117, 154926, 159574], [23117, 40568, 154926, 159574], [154926, 159574], [23117, 159574], [130953, 231691], [33463, 117928], [76807, 130955, 231692], [130955, 231692], [76807, 130955], [39454, 128470], [39454, 143323], [39454, 128470, 143323], [128314, 142807], [17114, 165254], [57183, 80060], [119600, 126124], [119600, 126124, 169568], [119600, 169568], [6731, 48634, 66407, 75214, 115390, 126124, 230524], [75214, 126124, 230524], [66407, 115390, 230524], [66407, 75214, 126124, 230524], [6731, 48634, 75214, 115390, 126124, 230524], [48634, 75214, 115390, 126124, 230524], [48634, 66407, 115390, 230524], [6731, 66407, 75214, 115390, 126124, 230524], [48634, 66407, 75214, 115390, 126124], [75214, 126124], [66407, 75214, 115390, 126124], [66407, 75214, 126124], [75214, 115390, 126124], [48634, 66407, 75214, 126124], [6731, 48634, 66407, 75214, 115390, 126124], [66407, 115390], [48634, 115390], [48634, 66407, 75214, 112366, 233900], [66407, 75214, 112366, 233900], [66407, 75214, 112366], [75214, 112366, 233900], [66407, 112366, 233900], [75214, 112366], [48634, 66407, 75214, 112366], [48634, 75214, 112366, 233900], [66407, 75214, 233900], [66407, 75214], [75214, 233900], [48634, 66407, 75214, 233900], [66407, 233900], [48634, 233900], [48634, 66407, 233900], [3365, 110186], [48634, 66407, 207022], [66407, 207022], [48634, 207022], [48634, 66407], [119600, 126124, 169568, 177044], [119600, 126124, 177044], [119600, 169568, 177044], [6731, 14580, 22619, 37283, 42911, 47908, 48634, 53306, 66407, 75214, 92415, 126124, 134025, 206285], [6731, 14580, 22619, 37283, 42911, 47908, 48634, 53306, 66407, 75214, 92415, 126124, 206285], [14580, 22619, 37283, 42911, 47908, 48634, 53306, 66407, 75214, 92415, 126124, 134025, 206285], [14580, 22619, 37283, 42911, 47908, 53306, 66407, 75214, 92415, 126124, 134025, 206285], [14580, 22619, 37283, 42911, 47908, 53306, 66407, 75214, 92415, 126124, 206285], [14580, 22619, 37283, 47908, 53306, 75214, 92415, 126124, 206285], [14580, 22619, 37283, 47908, 53306, 66407, 92415, 206285], [14580, 22619, 37283, 42911, 47908, 48634, 53306, 66407, 75214, 92415, 126124, 206285], [37283, 42911, 53306, 66407, 75214, 92415, 126124, 134025, 206285], [14580, 22619, 37283, 42911, 47908, 66407, 75214, 92415, 126124, 206285], [14580, 22619, 37283, 42911, 47908, 75214, 92415, 126124, 134025, 206285], [37283, 53306, 75214, 92415, 126124, 206285], [6731, 14580, 22619, 37283, 42911, 47908, 48634, 75214, 92415, 126124, 134025, 206285], [14580, 22619, 37283, 42911, 47908, 48634, 53306, 75214, 92415, 126124, 134025, 206285], [6731, 14580, 22619, 37283, 42911, 47908, 53306, 66407, 75214, 92415, 126124, 206285], [53306, 75214, 126124], [42911, 53306, 75214, 126124], [53306, 66407, 75214, 126124], [42911, 48634, 53306, 66407, 75214, 126124, 134025], [14580, 22619, 47908, 66407], [48634, 53306, 66407], [48634, 53306], [53306, 134025], [36807, 114527], [159676, 206364], [48452, 63067, 89632, 159676], [48452, 63067, 89632], [48452, 63067, 89632, 159676, 173735], [48452, 89632, 173735], [48452, 63067, 89632, 173735], [48452, 89632], [89632, 173735], [63067, 89632, 173735], [89632, 159676], [63067, 89632], [63067, 89632, 159676], [48452, 89632, 159676], [41861, 64913, 104468, 127773], [64913, 104468, 127773], [104468, 127773], [27876, 35571, 134544, 141623, 141631, 195599], [27876, 35571, 141623, 141631], [27876, 35571, 106230, 134544, 141623, 141631, 195599], [27876, 141623, 141631], [27876, 35571, 134544, 141623, 141631], [27876, 134544, 141623, 141631, 195599], [27876, 35571, 106230, 141623, 141631, 195599], [35571, 141623, 141631], [141623, 141631], [27876, 35571, 141623, 141631, 195599], [27876, 35571, 106230, 141623, 141631], [35571, 106230, 134544, 195599], [27876, 106230, 134544, 195599], [106230, 134544, 195599], [27876, 106230, 195599], [27876, 195599], [41649, 147878], [41862, 104468, 252637], [104468, 252637], [41861, 41862, 65204, 104468, 252637], [65204, 104468, 252637], [41861, 41862, 104468, 252637], [41861, 104468, 252637], [40888, 59019, 96783, 104468, 114669, 165934, 182503, 298367], [40888, 59019, 104468, 114669, 165934, 298367], [40888, 104468, 165934, 298367], [40888, 59019, 104468, 165934, 298367], [104468, 165934, 298367], [40888, 59019, 104468, 114669, 165934, 182503, 298367], [40888, 104468, 114669, 165934, 298367], [96783, 104468, 114669, 174325, 182503, 298367], [165934, 298367], [40888, 96783, 104468, 165934, 182503, 298367], [40888, 104468, 114669, 165934, 182503, 298367], [104468, 174325, 182503, 298367], [40888, 59019, 96783, 104468, 114669, 165934, 298367], [40888, 59019, 96783, 104468, 114669, 165934, 174325, 182503, 298367], [96783, 104468, 165934, 182503, 298367], [40888, 59019, 96783, 104468, 114669, 165934, 174325, 298367], [96783, 104468, 182503, 298367], [104468, 182503], [104468, 174325, 182503], [41863, 74075, 137268, 147880, 148004], [74075, 137268, 147880], [74075, 137268, 147880, 148004], [137268, 147880, 148004], [137268, 147880], [41863, 74075, 137268, 147880], [74075, 148004], [71220, 100153], [8581, 37768, 47460, 57148, 76925, 103174], [8581, 37768, 47460], [8581, 37768, 47460, 57148, 76925], [8581, 37768, 47460, 103174], [8581, 37768, 47460, 57148], [8581, 37768, 47460, 76925], [47460, 57148, 76925], [57148, 76925], [8581, 37768, 57148, 76925, 103174], [8581, 37768, 57148, 76925], [8581, 37768, 57148], [8581, 37768, 76925], [8581, 37768, 76925, 103174], [8581, 37768], [148004, 212331], [43523, 118243], [17048, 26484], [32645, 123496], [17393, 21942, 23832], [21942, 23832], [17393, 21942], [108000, 214334], [40263, 200977], [14905, 75890, 78097, 83582, 109248, 114286, 117405, 121212, 145304, 160932, 185764, 226244, 268958], [14905, 52471, 75890, 78097, 83582, 107871, 109248, 114286, 117405, 121212, 145304, 160932, 185764, 226244, 268958], [75890, 83582, 107871, 109248, 114286, 117405, 121212, 145304, 160932, 185764, 268958], [14905, 52471, 75890, 78097, 83582, 109248, 114286, 117405, 121212, 145304, 160932, 185764, 226244, 268958], [14905, 83582, 107871, 109248, 114286, 117405, 121212, 182740, 268958], [14905, 75890, 78097, 83582, 107871, 109248, 114286, 117405, 121212, 145304, 160932, 185764, 226244, 268958], [14905, 75890, 78097, 83582, 109248, 114286, 117405, 121212, 145304, 160932, 185764, 226244], [14905, 75890, 78097, 83582, 109248, 117405, 121212, 145304, 160932, 185764, 226244, 268958], [14905, 52471, 75890, 78097, 83582, 109248, 114286, 117405, 145304, 160932, 185764, 226244, 268958], [14905, 75890, 83582, 109248, 145304, 160932, 185764], [75890, 83582], [75890, 83582, 145304, 185764, 268958], [14905, 75890, 78097, 83582, 109248, 114286, 117405, 145304, 160932, 185764, 226244, 268958], [14905, 75890, 78097, 83582, 109248, 145304, 160932, 185764], [14905, 75890, 78097, 83582, 109248, 114286, 145304, 160932, 185764, 268958], [75890, 83582, 145304, 160932, 185764], [14905, 75890, 83582, 109248, 117405, 145304, 160932, 185764, 268958], [14905, 75890, 83582, 109248, 145304, 160932, 185764, 268958], [75890, 83582, 109248, 114286, 117405, 145304, 160932, 185764, 268958], [14905, 75890, 78097, 83582, 109248, 117405, 145304, 160932, 185764, 226244, 268958], [75890, 83582, 109248, 145304, 160932, 185764], [14905, 75890, 78097, 83582, 109248, 145304, 160932, 185764, 268958], [14905, 75890, 83582, 109248, 114286, 117405, 145304, 160932, 185764, 268958], [83582, 109248, 117405], [14905, 75890, 78097, 83582, 109248, 145304, 160932, 185764, 226244, 268958], [14905, 75890, 78097, 83582, 109248, 145304, 160932, 185764, 226244], [83582, 109248, 160932, 268958], [14905, 75890, 83582, 145304, 185764], [14905, 75890, 78097, 83582, 109248, 117405, 145304, 160932, 185764, 268958], [83582, 160932], [14905, 75890, 83582, 109248, 145304, 160932, 182740, 185764, 268958], [83582, 109248, 117405, 160932, 268958], [83582, 109248, 114286, 117405, 268958], [14905, 52471, 75890, 78097, 83582, 107871, 109248, 114286, 117405, 145304, 160932, 185764, 226244, 268958], [75890, 83582, 109248, 117405, 145304, 160932, 185764, 268958], [107871, 109248, 114286, 117405], [109248, 117405], [6012, 16161, 60709, 75890, 121212, 174582, 182740, 185764, 237920], [60709, 75890, 121212, 185764, 237920], [16161, 60709, 121212, 237920], [60709, 75890, 102628, 121212, 185764, 237920], [16161, 60709, 75890, 121212, 182740, 185764, 237920], [6012, 16161, 60709, 75890, 121212, 174582, 182740, 185764], [16161, 75890, 121212, 182740, 185764, 237920], [6012, 16161, 60709, 75890, 102628, 121212, 174582, 182740, 185764, 237920], [60709, 121212, 237920], [6012, 16161, 60709, 75890, 174582, 182740, 185764, 237920], [6012, 16161, 60709, 75890, 174582, 185764], [60709, 237920], [16161, 60709, 75890, 182740, 185764, 237920], [16161, 60709, 75890, 185764], [16161, 60709, 75890, 185764, 237920], [60709, 75890, 185764, 237920], [60709, 75890, 185764], [16161, 60709, 75890, 182740, 185764], [75890, 185764], [16161, 75890, 185764], [115099, 122592, 128637, 137141], [128637, 137141], [115099, 128637, 137141], [122592, 128637, 137141], [115099, 137141], [122592, 137141], [115099, 122592, 137141], [115099, 122592], [35487, 35488, 175759], [35488, 175759], [35487, 175759], [35487, 35488], [98422, 112943], [11783, 57560], [23339, 120103, 153740, 212787], [23339, 120103], [23339, 120103, 153739], [23339, 153740, 212787], [23339, 120103, 212787], [23339, 120103, 153739, 212787], [23339, 120103, 153740], [120103, 153740, 212787], [120103, 153739], [153739, 212787], [33774, 173078, 223328, 223924, 351251], [173078, 223328, 223924, 351251], [33774, 173078, 223328], [173078, 223328, 223924], [223328, 223924], [33774, 223328, 223924], [33774, 223328, 223924, 351251], [33774, 223328], [33774, 223328, 351251], [38616, 303468], [77459, 198359], [28750, 66099, 69063, 80496, 100159, 134347, 137340], [28750, 54514, 66099, 69063, 69528, 80496, 100159, 134347, 137340, 185263], [69063, 134347], [28750, 54514, 66099, 69063, 80496, 100159, 134347, 137340, 185263], [69063, 80496, 100159, 134347, 137340], [28750, 54514, 66099, 69063, 69528, 80496, 100159, 134347, 137340, 185263, 232753], [28750, 54514, 66099, 69063, 80496, 100159, 134347, 137340, 185263, 232753], [28750, 54514, 66099, 69063, 80496, 100159, 134347, 137340], [28750, 66099, 69063, 80496, 100159, 134347], [28750, 66099, 69063, 80496, 100159, 134347, 137340, 185263, 232753], [69063, 80496, 100159, 134347, 137340, 185263], [28750, 66099, 69063, 80496, 100159, 134347, 137340, 185263], [28750, 66099, 69063, 134347, 137340], [28750, 66099, 69063, 134347], [28750, 66099, 69063, 100159, 134347, 137340], [28750, 66099, 69063, 69528, 100159, 137340, 185263, 232753], [54514, 69063, 69528, 80496, 100159, 137340, 185263, 232753], [54514, 80496, 100159, 137340, 232753], [69063, 80496, 100159, 137340], [80496, 100159, 137340], [9960, 48080, 241238], [9960, 48080], [9960, 241238], [48080, 241238]], {
      "01.01|PBMC": {
        "1": 0,
        "4": 0,
        "6": 0,
        "9": 0,
        "11": 0,
        "12": 0,
        "16": 0,
        "21": 0,
        "27": 0,
        "28": 0,
        "36": 0,
        "37": 0,
        "49": 0,
        "50": 0,
        "68": 0,
        "71": 0,
        "73": 0,
        "75": 0,
        "77": 0,
        "79": 0,
        "80": 0
      },
      "01.01|Synovium": {
        "1": 1,
        "4": 1,
        "6": 1,
        "9": 2,
        "11": 1,
        "12": 3,
        "14": 1,
        "16": 1,
        "21": 2,
        "27": 4,
        "28": 2,
        "33": 3,
        "36": 2,
        "44": 2,
        "45": 1,
        "48": 1,
        "49": 2,
        "50": 2,
        "52": 1,
        "53": 2,
        "55": 1,
        "60": 2,
        "65": 2,
        "68": 1,
        "69": 2,
        "70": 1,
        "71": 1,
        "72": 2,
        "73": 4,
        "74": 1,
        "75": 1,
        "77": 1,
        "78": 1,
        "79": 2,
        "80": 4,
        "81": 1,
        "83": 4,
        "84": 1,
        "85": 2,
        "2": 5,
        "25": 5,
        "82": 5,
        "19": 6,
        "20": 6,
        "26": 6,
        "39": 6,
        "54": 6,
        "61": 6
      },
      "01.02|Blood": {
        "1": 7,
        "2": 8,
        "4": 7,
        "6": 7,
        "9": 7,
        "11": 7,
        "12": 7,
        "14": 8,
        "16": 7,
        "17": 8,
        "19": 8,
        "20": 7,
        "21": 9,
        "23": 8,
        "24": 8,
        "25": 8,
        "26": 8,
        "28": 7,
        "30": 8,
        "32": 8,
        "33": 8,
        "34": 8,
        "36": 7,
        "37": 7,
        "39": 8,
        "42": 8,
        "43": 8,
        "44": 8,
        "45": 8,
        "48": 8,
        "49": 7,
        "50": 7,
        "51": 8,
        "52": 7,
        "53": 7,
        "54": 7,
        "55": 8,
        "57": 10,
        "60": 8,
        "61": 8,
        "65": 8,
        "68": 7,
        "69": 8,
        "70": 7,
        "71": 7,
        "72": 8,
        "74": 8,
        "75": 7,
        "77": 7,
        "78": 8,
        "79": 7,
        "81": 7,
        "82": 8,
        "84": 8,
        "85": 8,
        "31": 11,
        "56": 11,
        "7": 12,
        "8": 13,
        "27": 14,
        "29": 12,
        "35": 12,
        "73": 14,
        "80": 13,
        "83": 12
      },
      "01.02|PBMC": {
        "1": 15,
        "2": 16,
        "4": 15,
        "6": 15,
        "9": 15,
        "11": 15,
        "12": 17,
        "14": 16,
        "16": 15,
        "17": 16,
        "19": 18,
        "20": 15,
        "21": 19,
        "23": 16,
        "24": 16,
        "25": 16,
        "26": 16,
        "28": 15,
        "30": 16,
        "31": 16,
        "32": 16,
        "33": 16,
        "34": 16,
        "36": 15,
        "37": 16,
        "39": 18,
        "42": 16,
        "43": 16,
        "44": 16,
        "45": 16,
        "48": 16,
        "49": 15,
        "50": 19,
        "51": 16,
        "52": 17,
        "53": 17,
        "54": 16,
        "55": 16,
        "56": 18,
        "60": 16,
        "61": 16,
        "65": 16,
        "68": 15,
        "69": 17,
        "70": 20,
        "71": 20,
        "72": 16,
        "74": 16,
        "75": 15,
        "77": 19,
        "78": 16,
        "79": 15,
        "81": 17,
        "82": 16,
        "84": 16,
        "85": 20,
        "7": 21,
        "8": 22,
        "27": 23,
        "29": 21,
        "35": 21,
        "40": 24,
        "73": 25,
        "76": 25,
        "80": 23,
        "83": 26
      },
      "01.03|Blood": {
        "1": 27,
        "2": 27,
        "4": 27,
        "6": 28,
        "8": 29,
        "9": 30,
        "11": 30,
        "12": 28,
        "14": 27,
        "16": 27,
        "17": 27,
        "19": 27,
        "20": 28,
        "21": 28,
        "23": 27,
        "24": 27,
        "25": 27,
        "26": 27,
        "27": 29,
        "28": 28,
        "30": 27,
        "32": 27,
        "33": 27,
        "34": 27,
        "36": 27,
        "37": 27,
        "39": 27,
        "40": 29,
        "42": 27,
        "43": 27,
        "44": 27,
        "45": 27,
        "48": 27,
        "49": 28,
        "50": 28,
        "51": 27,
        "52": 27,
        "53": 27,
        "54": 27,
        "55": 27,
        "60": 27,
        "61": 27,
        "65": 27,
        "68": 30,
        "69": 27,
        "70": 27,
        "71": 27,
        "72": 27,
        "74": 27,
        "75": 28,
        "76": 29,
        "77": 27,
        "78": 27,
        "79": 27,
        "80": 29,
        "81": 27,
        "82": 27,
        "84": 27,
        "85": 27
      },
      "01.04|Blood": {
        "4": 31,
        "9": 31,
        "11": 31,
        "77": 31
      },
      "01.04|PBMC": {
        "1": 32,
        "4": 32,
        "6": 32,
        "9": 32,
        "11": 32,
        "16": 32,
        "28": 32,
        "36": 32,
        "49": 32,
        "50": 32,
        "52": 32,
        "54": 32,
        "65": 32,
        "68": 32,
        "75": 32,
        "76": 32
      },
      "01.04|Salivary": {
        "4": 33,
        "6": 33,
        "9": 33,
        "11": 33,
        "14": 34,
        "16": 33,
        "19": 33,
        "21": 33,
        "26": 33,
        "27": 35,
        "28": 33,
        "36": 33,
        "45": 33,
        "48": 33,
        "52": 33,
        "53": 33,
        "60": 33,
        "68": 34,
        "70": 33,
        "71": 34,
        "72": 33,
        "73": 35,
        "74": 33,
        "75": 33,
        "77": 34,
        "78": 34,
        "80": 35,
        "81": 33,
        "84": 33,
        "85": 33,
        "1": 36,
        "17": 36,
        "20": 36,
        "23": 36,
        "32": 36,
        "33": 36,
        "37": 36,
        "39": 36,
        "42": 36,
        "44": 36,
        "49": 36,
        "50": 36,
        "54": 36,
        "55": 36,
        "57": 36,
        "61": 36,
        "65": 36,
        "69": 36,
        "79": 36,
        "82": 36
      },
      "01.05|Blood": {
        "4": 37,
        "6": 37,
        "8": 37,
        "9": 37,
        "11": 37,
        "12": 37,
        "16": 37,
        "20": 37,
        "21": 37,
        "27": 37,
        "33": 37,
        "35": 37,
        "36": 37,
        "37": 37,
        "49": 37,
        "50": 37,
        "68": 37,
        "75": 37,
        "77": 37,
        "79": 37,
        "80": 37,
        "85": 37
      },
      "01.05|PBMC": {
        "1": 38,
        "2": 38,
        "4": 38,
        "6": 38,
        "7": 38,
        "8": 38,
        "9": 38,
        "11": 38,
        "12": 38,
        "14": 38,
        "16": 38,
        "17": 38,
        "19": 38,
        "20": 38,
        "21": 38,
        "23": 38,
        "24": 38,
        "25": 38,
        "26": 38,
        "27": 38,
        "28": 38,
        "29": 38,
        "30": 38,
        "31": 38,
        "32": 38,
        "33": 38,
        "34": 38,
        "35": 38,
        "36": 38,
        "37": 38,
        "39": 38,
        "40": 38,
        "42": 38,
        "43": 38,
        "44": 38,
        "45": 38,
        "48": 38,
        "49": 38,
        "50": 38,
        "52": 38,
        "53": 38,
        "54": 38,
        "55": 38,
        "56": 38,
        "60": 38,
        "61": 38,
        "65": 38,
        "68": 38,
        "69": 38,
        "70": 38,
        "71": 38,
        "72": 38,
        "73": 38,
        "74": 38,
        "75": 38,
        "76": 38,
        "77": 38,
        "78": 38,
        "79": 38,
        "80": 38,
        "81": 38,
        "82": 38,
        "83": 38,
        "84": 38,
        "85": 38
      },
      "01.05|Skin": {
        "1": 39,
        "4": 40,
        "6": 39,
        "7": 39,
        "8": 41,
        "9": 40,
        "11": 40,
        "14": 39,
        "16": 39,
        "17": 40,
        "20": 40,
        "21": 40,
        "27": 40,
        "28": 40,
        "29": 39,
        "33": 40,
        "36": 39,
        "38": 40,
        "39": 40,
        "40": 41,
        "43": 39,
        "44": 39,
        "45": 40,
        "48": 39,
        "51": 40,
        "52": 40,
        "53": 40,
        "54": 40,
        "59": 40,
        "60": 39,
        "61": 40,
        "65": 40,
        "68": 39,
        "69": 40,
        "70": 39,
        "71": 39,
        "72": 40,
        "73": 40,
        "74": 39,
        "75": 39,
        "76": 41,
        "77": 39,
        "78": 39,
        "79": 40,
        "80": 40,
        "81": 39,
        "83": 40,
        "84": 40,
        "85": 39
      },
      "01.06|Muscle": {
        "11": 42,
        "14": 42,
        "45": 42,
        "55": 42,
        "68": 42,
        "70": 42,
        "74": 42,
        "75": 42,
        "77": 42,
        "81": 42,
        "82": 42,
        "84": 42
      },
      "01.07|Muscle": {
        "1": 43,
        "4": 43,
        "6": 44,
        "9": 43,
        "11": 44,
        "12": 43,
        "14": 44,
        "16": 43,
        "20": 43,
        "21": 43,
        "36": 43,
        "39": 43,
        "44": 43,
        "45": 44,
        "48": 44,
        "52": 43,
        "53": 43,
        "60": 43,
        "68": 44,
        "70": 44,
        "71": 43,
        "72": 43,
        "74": 44,
        "75": 44,
        "77": 44,
        "79": 43,
        "81": 44,
        "84": 44,
        "55": 42,
        "82": 42
      },
      "01.07|Skin": {
        "1": 45,
        "2": 45,
        "4": 45,
        "5": 45,
        "6": 45,
        "7": 45,
        "9": 45,
        "11": 45,
        "12": 45,
        "14": 45,
        "16": 45,
        "17": 45,
        "19": 45,
        "20": 45,
        "22": 45,
        "23": 45,
        "24": 45,
        "25": 45,
        "26": 45,
        "27": 45,
        "28": 45,
        "29": 45,
        "30": 45,
        "31": 45,
        "32": 45,
        "33": 45,
        "34": 45,
        "35": 45,
        "36": 45,
        "37": 45,
        "39": 45,
        "42": 45,
        "43": 45,
        "44": 45,
        "45": 45,
        "48": 45,
        "49": 45,
        "50": 45,
        "51": 45,
        "52": 45,
        "53": 45,
        "54": 45,
        "55": 45,
        "57": 45,
        "59": 45,
        "60": 45,
        "61": 45,
        "65": 45,
        "68": 45,
        "69": 45,
        "70": 45,
        "71": 45,
        "72": 45,
        "74": 45,
        "75": 45,
        "77": 45,
        "78": 45,
        "79": 45,
        "81": 45,
        "82": 45,
        "83": 45,
        "84": 45,
        "85": 45
      },
      "01.08|PBMC": {
        "9": 46,
        "68": 46
      },
      "01.11|Blood": {
        "1": 47,
        "2": 47,
        "4": 47,
        "6": 47,
        "9": 47,
        "11": 47,
        "12": 47,
        "14": 47,
        "16": 47,
        "17": 47,
        "19": 47,
        "20": 47,
        "21": 47,
        "23": 47,
        "24": 47,
        "25": 47,
        "26": 47,
        "28": 47,
        "30": 47,
        "32": 47,
        "33": 47,
        "34": 47,
        "36": 47,
        "37": 47,
        "39": 47,
        "42": 47,
        "43": 47,
        "44": 47,
        "45": 47,
        "48": 47,
        "49": 47,
        "50": 47,
        "51": 47,
        "52": 47,
        "53": 47,
        "54": 47,
        "55": 47,
        "60": 47,
        "61": 47,
        "65": 47,
        "68": 47,
        "69": 47,
        "70": 47,
        "71": 47,
        "72": 47,
        "74": 47,
        "75": 47,
        "77": 47,
        "78": 47,
        "79": 47,
        "81": 47,
        "82": 47,
        "84": 47,
        "85": 47
      },
      "02.01|Blood": {
        "1": 48,
        "2": 48,
        "4": 49,
        "6": 48,
        "7": 48,
        "9": 49,
        "11": 49,
        "12": 48,
        "14": 48,
        "16": 48,
        "17": 48,
        "19": 48,
        "20": 49,
        "21": 50,
        "23": 48,
        "24": 48,
        "25": 48,
        "26": 48,
        "27": 48,
        "28": 48,
        "29": 48,
        "30": 48,
        "31": 48,
        "32": 48,
        "33": 48,
        "34": 48,
        "35": 48,
        "36": 49,
        "37": 48,
        "39": 48,
        "42": 48,
        "43": 48,
        "44": 48,
        "45": 48,
        "48": 48,
        "49": 48,
        "50": 48,
        "51": 48,
        "52": 48,
        "53": 48,
        "54": 48,
        "55": 48,
        "56": 48,
        "60": 48,
        "61": 48,
        "65": 48,
        "68": 49,
        "69": 48,
        "70": 48,
        "71": 48,
        "72": 48,
        "74": 48,
        "75": 48,
        "77": 49,
        "78": 48,
        "79": 48,
        "80": 50,
        "81": 48,
        "82": 48,
        "83": 48,
        "84": 48,
        "85": 48
      },
      "02.01|Colon": {
        "1": 51,
        "2": 51,
        "7": 52,
        "14": 51,
        "21": 53,
        "54": 54,
        "68": 51,
        "70": 51,
        "71": 55,
        "74": 51,
        "77": 56,
        "78": 51,
        "80": 57,
        "81": 58,
        "4": 59,
        "5": 60,
        "6": 59,
        "9": 59,
        "11": 61,
        "12": 62,
        "16": 61,
        "17": 61,
        "19": 63,
        "20": 61,
        "23": 62,
        "24": 62,
        "25": 62,
        "26": 61,
        "27": 61,
        "28": 59,
        "29": 62,
        "30": 64,
        "31": 61,
        "32": 63,
        "33": 62,
        "34": 62,
        "35": 60,
        "36": 61,
        "37": 60,
        "39": 62,
        "42": 64,
        "43": 62,
        "44": 61,
        "45": 59,
        "48": 61,
        "49": 61,
        "50": 62,
        "51": 60,
        "52": 59,
        "53": 61,
        "55": 59,
        "56": 60,
        "60": 61,
        "61": 62,
        "63": 60,
        "65": 61,
        "69": 59,
        "72": 59,
        "75": 65,
        "79": 62,
        "82": 59,
        "83": 59,
        "84": 65,
        "85": 59,
        "3": 66,
        "8": 67
      },
      "02.01|Ileum": {
        "1": 68,
        "2": 68,
        "4": 68,
        "6": 68,
        "9": 68,
        "11": 69,
        "12": 70,
        "14": 68,
        "16": 69,
        "17": 69,
        "19": 71,
        "20": 69,
        "21": 72,
        "23": 69,
        "24": 70,
        "25": 69,
        "26": 69,
        "28": 68,
        "30": 68,
        "31": 69,
        "32": 71,
        "33": 69,
        "34": 70,
        "36": 69,
        "37": 73,
        "39": 69,
        "42": 74,
        "43": 70,
        "44": 69,
        "45": 68,
        "48": 69,
        "49": 69,
        "50": 69,
        "51": 73,
        "52": 68,
        "53": 69,
        "54": 70,
        "55": 68,
        "56": 73,
        "60": 69,
        "61": 70,
        "65": 69,
        "68": 68,
        "69": 68,
        "70": 68,
        "71": 75,
        "72": 68,
        "74": 68,
        "75": 68,
        "77": 75,
        "78": 68,
        "79": 69,
        "81": 69,
        "82": 68,
        "84": 68,
        "85": 68,
        "27": 76,
        "29": 77,
        "35": 78,
        "83": 79,
        "3": 80,
        "8": 81,
        "80": 82
      },
      "02.01|PBMC": {
        "1": 83,
        "2": 83,
        "4": 83,
        "6": 83,
        "11": 83,
        "14": 83,
        "16": 83,
        "25": 83,
        "45": 83,
        "48": 83,
        "52": 83,
        "55": 83,
        "68": 83,
        "70": 83,
        "71": 83,
        "74": 83,
        "75": 83,
        "77": 83,
        "78": 83,
        "81": 83,
        "82": 83,
        "84": 83
      },
      "02.01|Rectum": {
        "1": 84,
        "2": 84,
        "4": 84,
        "6": 84,
        "9": 84,
        "11": 85,
        "12": 85,
        "14": 84,
        "16": 85,
        "17": 85,
        "20": 85,
        "21": 85,
        "23": 85,
        "24": 85,
        "25": 85,
        "26": 85,
        "28": 84,
        "30": 84,
        "31": 85,
        "33": 85,
        "34": 85,
        "36": 85,
        "39": 85,
        "42": 84,
        "43": 85,
        "44": 85,
        "45": 84,
        "48": 85,
        "49": 85,
        "50": 85,
        "52": 84,
        "53": 85,
        "54": 85,
        "55": 84,
        "60": 85,
        "61": 85,
        "65": 85,
        "68": 84,
        "69": 84,
        "70": 84,
        "71": 86,
        "72": 84,
        "74": 84,
        "75": 84,
        "77": 86,
        "78": 84,
        "79": 85,
        "81": 85,
        "82": 84,
        "84": 84,
        "85": 84,
        "80": 87,
        "83": 87
      },
      "02.02|Blood": {
        "9": 88,
        "11": 88,
        "12": 89,
        "21": 90,
        "50": 89,
        "68": 88,
        "75": 89,
        "1": 48,
        "2": 48,
        "4": 49,
        "6": 48,
        "7": 48,
        "14": 48,
        "16": 48,
        "17": 48,
        "19": 48,
        "20": 49,
        "23": 48,
        "24": 48,
        "25": 48,
        "26": 48,
        "27": 48,
        "28": 48,
        "29": 48,
        "30": 48,
        "31": 48,
        "32": 48,
        "33": 48,
        "34": 48,
        "35": 48,
        "36": 49,
        "37": 48,
        "39": 48,
        "42": 48,
        "43": 48,
        "44": 48,
        "45": 48,
        "48": 48,
        "49": 48,
        "51": 48,
        "52": 48,
        "53": 48,
        "54": 48,
        "55": 48,
        "56": 48,
        "60": 48,
        "61": 48,
        "65": 48,
        "69": 48,
        "70": 48,
        "71": 48,
        "72": 48,
        "74": 48,
        "77": 49,
        "78": 48,
        "79": 48,
        "80": 50,
        "81": 48,
        "82": 48,
        "83": 48,
        "84": 48,
        "85": 48
      },
      "02.02|Colon": {
        "1": 91,
        "2": 92,
        "4": 93,
        "6": 93,
        "9": 93,
        "11": 94,
        "12": 95,
        "14": 91,
        "16": 95,
        "17": 95,
        "19": 96,
        "20": 95,
        "21": 97,
        "23": 95,
        "24": 94,
        "25": 95,
        "26": 95,
        "28": 93,
        "30": 98,
        "31": 99,
        "32": 96,
        "33": 94,
        "34": 100,
        "36": 94,
        "37": 96,
        "39": 95,
        "42": 93,
        "43": 100,
        "44": 94,
        "45": 93,
        "48": 94,
        "49": 95,
        "50": 95,
        "51": 101,
        "52": 93,
        "53": 94,
        "54": 95,
        "55": 93,
        "56": 102,
        "60": 94,
        "61": 94,
        "65": 94,
        "68": 92,
        "69": 93,
        "70": 91,
        "71": 103,
        "72": 98,
        "74": 91,
        "75": 91,
        "77": 104,
        "78": 91,
        "79": 94,
        "81": 105,
        "82": 93,
        "84": 92,
        "85": 98,
        "5": 106,
        "7": 107,
        "27": 108,
        "29": 62,
        "35": 60,
        "63": 60,
        "83": 109,
        "57": 110,
        "80": 111,
        "8": 112,
        "76": 113
      },
      "02.02|Ileum": {
        "1": 87,
        "2": 87,
        "4": 87,
        "6": 87,
        "9": 87,
        "14": 87,
        "28": 87,
        "30": 87,
        "42": 87,
        "45": 87,
        "52": 87,
        "55": 87,
        "68": 87,
        "69": 87,
        "70": 87,
        "72": 87,
        "74": 87,
        "75": 87,
        "78": 87,
        "80": 87,
        "82": 87,
        "83": 87,
        "84": 87,
        "85": 87
      },
      "02.02|Intestine_unspecified": {
        "1": 114,
        "2": 114,
        "4": 114,
        "6": 114,
        "9": 114,
        "11": 114,
        "12": 114,
        "14": 114,
        "16": 114,
        "17": 114,
        "19": 114,
        "20": 114,
        "21": 114,
        "23": 114,
        "24": 114,
        "25": 114,
        "26": 114,
        "28": 114,
        "30": 114,
        "32": 114,
        "33": 114,
        "34": 114,
        "36": 114,
        "37": 114,
        "39": 114,
        "42": 114,
        "43": 114,
        "44": 114,
        "45": 114,
        "48": 114,
        "49": 114,
        "50": 114,
        "51": 114,
        "52": 114,
        "53": 114,
        "54": 114,
        "55": 114,
        "60": 114,
        "61": 114,
        "65": 114,
        "68": 114,
        "69": 114,
        "70": 114,
        "71": 114,
        "72": 114,
        "74": 114,
        "75": 114,
        "77": 114,
        "78": 114,
        "79": 114,
        "81": 114,
        "82": 114,
        "84": 114,
        "85": 114
      },
      "02.02|Rectum": {
        "1": 87,
        "2": 87,
        "4": 87,
        "6": 87,
        "9": 87,
        "14": 87,
        "28": 87,
        "30": 87,
        "42": 87,
        "45": 87,
        "52": 87,
        "55": 87,
        "68": 87,
        "69": 87,
        "70": 87,
        "72": 87,
        "74": 87,
        "75": 87,
        "78": 87,
        "80": 87,
        "82": 87,
        "83": 87,
        "84": 87,
        "85": 87
      },
      "02.04|Liver": {
        "1": 115,
        "4": 115,
        "9": 115,
        "11": 115,
        "14": 115,
        "16": 115,
        "20": 115,
        "27": 115,
        "36": 115,
        "44": 115,
        "45": 115,
        "48": 115,
        "52": 115,
        "53": 115,
        "60": 115,
        "68": 115,
        "70": 115,
        "71": 115,
        "75": 115,
        "77": 115,
        "78": 115,
        "79": 115,
        "81": 115,
        "84": 115
      },
      "02.06|Liver": {
        "1": 116,
        "2": 117,
        "4": 118,
        "5": 119,
        "6": 120,
        "7": 121,
        "8": 122,
        "9": 116,
        "11": 118,
        "12": 116,
        "14": 118,
        "16": 118,
        "17": 117,
        "19": 117,
        "20": 116,
        "21": 123,
        "23": 117,
        "24": 116,
        "25": 117,
        "26": 117,
        "27": 124,
        "28": 120,
        "29": 121,
        "30": 117,
        "31": 121,
        "32": 117,
        "33": 117,
        "34": 125,
        "36": 116,
        "37": 126,
        "39": 117,
        "40": 121,
        "42": 117,
        "43": 117,
        "44": 116,
        "45": 118,
        "48": 118,
        "49": 120,
        "50": 116,
        "51": 117,
        "52": 118,
        "53": 118,
        "54": 125,
        "55": 117,
        "56": 127,
        "60": 116,
        "61": 117,
        "65": 117,
        "68": 118,
        "69": 117,
        "70": 118,
        "71": 118,
        "72": 116,
        "74": 120,
        "75": 116,
        "76": 121,
        "77": 118,
        "78": 116,
        "79": 116,
        "80": 122,
        "81": 116,
        "82": 117,
        "83": 127,
        "84": 118,
        "85": 117
      },
      "03.01|Airway_epithelium": {
        "1": 128,
        "4": 128,
        "9": 128,
        "11": 128,
        "14": 128,
        "16": 128,
        "36": 128,
        "44": 128,
        "52": 128,
        "55": 128,
        "68": 128,
        "69": 128,
        "70": 128,
        "71": 128,
        "72": 128,
        "75": 128,
        "78": 128,
        "81": 128,
        "84": 128,
        "85": 128,
        "2": 129,
        "6": 129,
        "12": 129,
        "20": 129,
        "21": 129,
        "23": 129,
        "28": 129,
        "33": 129,
        "34": 129,
        "42": 129,
        "45": 129,
        "48": 129,
        "50": 129,
        "53": 129,
        "54": 129,
        "60": 129,
        "61": 129,
        "65": 129,
        "77": 129,
        "82": 129,
        "26": 129,
        "30": 129,
        "32": 129,
        "39": 129,
        "49": 129,
        "5": 130,
        "7": 130,
        "8": 130,
        "10": 130,
        "17": 130,
        "19": 130,
        "24": 130,
        "25": 130,
        "27": 130,
        "29": 130,
        "31": 130,
        "35": 130,
        "37": 130,
        "40": 130,
        "43": 130,
        "46": 130,
        "47": 130,
        "51": 130,
        "56": 130,
        "57": 130,
        "59": 130,
        "63": 130,
        "66": 130,
        "73": 130,
        "74": 130,
        "76": 130,
        "79": 130,
        "80": 130,
        "83": 130
      },
      "03.01|Blood": {
        "1": 131,
        "2": 132,
        "4": 133,
        "5": 134,
        "6": 133,
        "7": 134,
        "9": 133,
        "11": 133,
        "12": 133,
        "14": 135,
        "16": 131,
        "17": 132,
        "19": 132,
        "20": 133,
        "22": 134,
        "23": 132,
        "24": 132,
        "25": 132,
        "26": 132,
        "27": 136,
        "28": 131,
        "29": 134,
        "30": 132,
        "31": 134,
        "32": 132,
        "33": 132,
        "34": 132,
        "35": 134,
        "36": 137,
        "37": 132,
        "39": 132,
        "42": 135,
        "43": 132,
        "44": 132,
        "45": 132,
        "48": 132,
        "49": 133,
        "50": 133,
        "51": 132,
        "52": 132,
        "53": 135,
        "54": 132,
        "55": 132,
        "57": 138,
        "59": 139,
        "60": 132,
        "61": 132,
        "65": 132,
        "68": 133,
        "69": 138,
        "70": 135,
        "71": 140,
        "72": 132,
        "74": 132,
        "75": 133,
        "77": 131,
        "78": 135,
        "79": 141,
        "81": 132,
        "82": 132,
        "83": 134,
        "84": 132,
        "85": 132,
        "21": 142,
        "8": 143,
        "80": 144,
        "40": 145,
        "73": 146,
        "76": 145
      },
      "03.01|Bronchus": {
        "1": 147,
        "2": 147,
        "4": 147,
        "6": 147,
        "11": 147,
        "14": 147,
        "16": 147,
        "25": 147,
        "45": 147,
        "48": 147,
        "52": 147,
        "55": 147,
        "68": 147,
        "70": 147,
        "71": 147,
        "74": 147,
        "75": 147,
        "77": 147,
        "78": 147,
        "81": 147,
        "82": 147,
        "84": 147
      },
      "03.01|Nose": {
        "1": 148,
        "2": 149,
        "4": 150,
        "5": 149,
        "6": 150,
        "7": 151,
        "8": 149,
        "9": 152,
        "10": 149,
        "11": 152,
        "12": 149,
        "14": 152,
        "16": 153,
        "17": 149,
        "19": 149,
        "20": 149,
        "21": 149,
        "23": 149,
        "24": 149,
        "25": 149,
        "26": 149,
        "27": 149,
        "28": 149,
        "29": 149,
        "30": 149,
        "31": 149,
        "32": 149,
        "33": 149,
        "34": 149,
        "35": 149,
        "36": 152,
        "37": 149,
        "39": 149,
        "40": 149,
        "42": 149,
        "43": 149,
        "44": 152,
        "45": 149,
        "46": 149,
        "47": 149,
        "48": 149,
        "49": 149,
        "50": 149,
        "51": 149,
        "52": 153,
        "53": 149,
        "54": 149,
        "55": 150,
        "56": 149,
        "57": 149,
        "59": 149,
        "60": 149,
        "61": 153,
        "63": 149,
        "65": 149,
        "66": 149,
        "68": 150,
        "69": 153,
        "70": 150,
        "71": 151,
        "72": 153,
        "73": 149,
        "74": 148,
        "75": 152,
        "76": 149,
        "77": 149,
        "78": 150,
        "79": 149,
        "80": 149,
        "81": 150,
        "82": 149,
        "83": 149,
        "84": 153,
        "85": 152
      },
      "03.01|PBMC": {
        "1": 154,
        "2": 155,
        "4": 154,
        "5": 156,
        "6": 154,
        "7": 157,
        "9": 154,
        "10": 158,
        "11": 154,
        "12": 159,
        "14": 155,
        "16": 154,
        "17": 155,
        "19": 160,
        "20": 154,
        "21": 161,
        "22": 162,
        "23": 155,
        "24": 155,
        "25": 155,
        "26": 155,
        "27": 163,
        "28": 159,
        "29": 156,
        "30": 155,
        "31": 155,
        "32": 160,
        "33": 159,
        "34": 155,
        "35": 156,
        "36": 154,
        "37": 164,
        "38": 162,
        "39": 155,
        "40": 165,
        "42": 155,
        "43": 155,
        "44": 155,
        "45": 155,
        "46": 158,
        "47": 158,
        "48": 155,
        "49": 154,
        "50": 154,
        "51": 155,
        "52": 166,
        "53": 155,
        "54": 155,
        "55": 155,
        "56": 160,
        "57": 158,
        "59": 158,
        "60": 155,
        "61": 155,
        "63": 156,
        "65": 155,
        "66": 158,
        "68": 167,
        "69": 155,
        "70": 154,
        "71": 154,
        "72": 155,
        "73": 168,
        "74": 155,
        "75": 154,
        "77": 154,
        "78": 155,
        "79": 169,
        "80": 170,
        "81": 154,
        "82": 155,
        "83": 157,
        "84": 155,
        "85": 166,
        "8": 171,
        "76": 172
      },
      "03.01|Sputum": {
        "1": 173,
        "2": 174,
        "4": 173,
        "6": 175,
        "7": 175,
        "9": 175,
        "11": 173,
        "12": 175,
        "14": 174,
        "16": 173,
        "17": 174,
        "19": 175,
        "20": 175,
        "21": 176,
        "23": 174,
        "24": 174,
        "25": 174,
        "27": 174,
        "28": 175,
        "29": 174,
        "30": 174,
        "31": 174,
        "33": 175,
        "35": 174,
        "36": 173,
        "37": 175,
        "39": 174,
        "40": 174,
        "42": 174,
        "43": 174,
        "44": 174,
        "48": 174,
        "49": 175,
        "50": 175,
        "51": 176,
        "52": 175,
        "53": 175,
        "54": 175,
        "55": 173,
        "60": 175,
        "61": 174,
        "65": 175,
        "68": 173,
        "69": 177,
        "70": 173,
        "71": 175,
        "72": 175,
        "73": 174,
        "74": 174,
        "75": 173,
        "76": 174,
        "77": 175,
        "78": 173,
        "79": 178,
        "80": 175,
        "81": 173,
        "82": 174,
        "83": 174,
        "84": 174,
        "85": 173,
        "56": 179
      },
      "03.02|Blood": {
        "4": 180,
        "9": 180,
        "11": 180,
        "12": 180,
        "68": 180
      },
      "03.02|Lung": {
        "1": 181,
        "2": 182,
        "4": 183,
        "6": 181,
        "16": 181,
        "43": 182,
        "44": 183,
        "48": 181,
        "51": 182,
        "54": 184,
        "55": 181,
        "60": 181,
        "65": 185,
        "68": 181,
        "69": 186,
        "70": 181,
        "71": 181,
        "72": 181,
        "73": 187,
        "75": 181,
        "77": 183,
        "78": 181,
        "81": 181,
        "82": 182,
        "83": 187,
        "8": 188,
        "9": 189,
        "11": 189,
        "12": 190,
        "14": 189,
        "19": 191,
        "20": 190,
        "21": 190,
        "26": 190,
        "27": 188,
        "28": 189,
        "32": 191,
        "33": 190,
        "34": 191,
        "36": 189,
        "37": 191,
        "39": 190,
        "42": 190,
        "45": 190,
        "49": 191,
        "52": 190,
        "53": 189,
        "56": 188,
        "61": 189,
        "74": 189,
        "79": 190,
        "80": 188,
        "84": 189,
        "85": 189,
        "17": 192,
        "23": 192,
        "25": 192,
        "50": 193,
        "24": 194,
        "30": 194,
        "57": 194
      },
      "03.02|Sputum": {
        "1": 195,
        "4": 195,
        "6": 195,
        "7": 195,
        "9": 195,
        "11": 195,
        "12": 195,
        "16": 195,
        "19": 195,
        "20": 195,
        "21": 195,
        "28": 195,
        "33": 195,
        "36": 195,
        "37": 195,
        "49": 195,
        "50": 195,
        "51": 195,
        "52": 195,
        "53": 195,
        "54": 195,
        "55": 195,
        "56": 195,
        "60": 195,
        "65": 195,
        "68": 195,
        "70": 195,
        "71": 195,
        "72": 195,
        "75": 195,
        "77": 195,
        "78": 195,
        "80": 195,
        "81": 195,
        "85": 195
      },
      "03.05|Blood": {
        "1": 139,
        "2": 139,
        "4": 139,
        "5": 139,
        "6": 139,
        "7": 139,
        "9": 139,
        "11": 139,
        "12": 139,
        "14": 139,
        "16": 139,
        "17": 139,
        "19": 139,
        "20": 139,
        "22": 139,
        "23": 139,
        "24": 139,
        "25": 139,
        "26": 139,
        "27": 139,
        "28": 139,
        "29": 139,
        "30": 139,
        "31": 139,
        "32": 139,
        "33": 139,
        "34": 139,
        "35": 139,
        "36": 139,
        "37": 139,
        "39": 139,
        "42": 139,
        "43": 139,
        "44": 139,
        "45": 139,
        "48": 139,
        "49": 139,
        "50": 139,
        "51": 139,
        "52": 139,
        "53": 139,
        "54": 139,
        "55": 139,
        "57": 139,
        "59": 139,
        "60": 139,
        "61": 139,
        "65": 139,
        "68": 139,
        "69": 139,
        "70": 139,
        "71": 139,
        "72": 139,
        "74": 139,
        "75": 139,
        "77": 139,
        "78": 139,
        "79": 139,
        "81": 139,
        "82": 139,
        "83": 139,
        "84": 139,
        "85": 139
      },
      "03.05|Nose": {
        "1": 196,
        "2": 196,
        "4": 196,
        "6": 196,
        "7": 196,
        "8": 196,
        "9": 196,
        "11": 196,
        "12": 196,
        "14": 196,
        "16": 196,
        "17": 196,
        "19": 196,
        "20": 196,
        "23": 196,
        "24": 196,
        "25": 196,
        "26": 196,
        "27": 196,
        "28": 196,
        "29": 196,
        "30": 196,
        "31": 196,
        "32": 196,
        "33": 196,
        "34": 196,
        "35": 196,
        "36": 196,
        "37": 196,
        "39": 196,
        "40": 196,
        "42": 196,
        "43": 196,
        "44": 196,
        "45": 196,
        "48": 196,
        "49": 196,
        "50": 196,
        "52": 196,
        "53": 196,
        "54": 196,
        "55": 196,
        "56": 196,
        "60": 196,
        "61": 196,
        "65": 196,
        "68": 196,
        "70": 196,
        "71": 196,
        "72": 196,
        "73": 196,
        "74": 196,
        "75": 196,
        "76": 196,
        "77": 196,
        "78": 196,
        "79": 196,
        "80": 196,
        "81": 196,
        "82": 196,
        "83": 196,
        "84": 196,
        "85": 196
      },
      "04.01|Blood": {
        "1": 197,
        "2": 197,
        "4": 197,
        "6": 197,
        "9": 197,
        "11": 197,
        "12": 197,
        "14": 197,
        "16": 197,
        "17": 197,
        "19": 197,
        "20": 197,
        "21": 197,
        "23": 197,
        "24": 197,
        "25": 197,
        "26": 197,
        "28": 197,
        "30": 197,
        "32": 197,
        "33": 197,
        "36": 197,
        "37": 197,
        "39": 197,
        "42": 197,
        "43": 197,
        "44": 197,
        "45": 197,
        "48": 197,
        "49": 197,
        "50": 197,
        "52": 197,
        "53": 197,
        "54": 197,
        "55": 197,
        "60": 197,
        "61": 197,
        "65": 197,
        "68": 197,
        "70": 197,
        "71": 197,
        "72": 197,
        "74": 197,
        "75": 197,
        "77": 197,
        "78": 197,
        "79": 197,
        "81": 197,
        "82": 197,
        "84": 197,
        "85": 197
      },
      "04.01|Cortex": {
        "4": 198,
        "8": 198,
        "11": 198,
        "14": 198,
        "16": 198,
        "17": 198,
        "25": 198,
        "27": 198,
        "36": 198,
        "39": 198,
        "48": 198,
        "52": 198,
        "53": 198,
        "54": 198,
        "60": 198,
        "61": 198,
        "68": 198,
        "70": 198,
        "71": 198,
        "72": 198,
        "74": 198,
        "75": 198,
        "77": 198,
        "81": 198,
        "83": 198,
        "84": 198,
        "65": 198
      },
      "04.01|PBMC": {
        "1": 199,
        "2": 199,
        "4": 199,
        "6": 199,
        "9": 200,
        "11": 199,
        "12": 200,
        "14": 199,
        "16": 199,
        "17": 200,
        "19": 200,
        "20": 200,
        "23": 200,
        "24": 200,
        "25": 199,
        "26": 200,
        "28": 200,
        "30": 200,
        "32": 200,
        "33": 200,
        "34": 200,
        "36": 200,
        "37": 200,
        "39": 200,
        "43": 200,
        "44": 200,
        "45": 199,
        "48": 199,
        "49": 200,
        "50": 200,
        "51": 200,
        "52": 199,
        "53": 200,
        "55": 199,
        "60": 200,
        "61": 200,
        "65": 200,
        "68": 199,
        "69": 200,
        "70": 199,
        "71": 199,
        "72": 200,
        "74": 199,
        "75": 199,
        "77": 199,
        "78": 199,
        "79": 200,
        "81": 199,
        "82": 201,
        "84": 199,
        "85": 200
      },
      "04.01|White_matter": {
        "4": 202,
        "14": 202,
        "16": 202,
        "17": 202,
        "21": 202,
        "23": 202,
        "26": 202,
        "35": 202,
        "36": 202,
        "48": 202,
        "49": 202,
        "52": 202,
        "53": 202,
        "60": 202,
        "61": 202,
        "68": 202,
        "70": 202,
        "71": 202,
        "72": 202,
        "74": 202,
        "75": 202,
        "77": 202,
        "81": 202,
        "83": 202,
        "84": 202
      },
      "06.01|PBMC": {
        "1": 203,
        "4": 203,
        "6": 203,
        "9": 203,
        "11": 203,
        "20": 203,
        "27": 203,
        "28": 203,
        "36": 203,
        "49": 203,
        "52": 203,
        "53": 203,
        "54": 203,
        "68": 203,
        "70": 203,
        "71": 203,
        "72": 203,
        "75": 203,
        "77": 203,
        "78": 203,
        "79": 203,
        "81": 203,
        "85": 203,
        "12": 203,
        "50": 203
      },
      "06.01|Skin": {
        "4": 204,
        "6": 205,
        "7": 206,
        "11": 207,
        "14": 207,
        "16": 207,
        "21": 208,
        "29": 206,
        "36": 209,
        "43": 204,
        "44": 210,
        "48": 207,
        "52": 204,
        "60": 204,
        "68": 205,
        "70": 205,
        "71": 207,
        "74": 205,
        "77": 207,
        "78": 207,
        "79": 211,
        "84": 207,
        "85": 204,
        "1": 212,
        "2": 213,
        "3": 214,
        "5": 215,
        "9": 216,
        "12": 213,
        "17": 213,
        "19": 217,
        "20": 218,
        "22": 219,
        "23": 220,
        "24": 213,
        "25": 213,
        "26": 221,
        "27": 222,
        "28": 223,
        "30": 213,
        "31": 224,
        "32": 213,
        "33": 225,
        "34": 213,
        "35": 224,
        "37": 226,
        "39": 223,
        "40": 227,
        "42": 217,
        "45": 212,
        "49": 228,
        "50": 229,
        "51": 216,
        "53": 216,
        "54": 221,
        "55": 213,
        "56": 230,
        "57": 231,
        "59": 215,
        "61": 232,
        "63": 233,
        "65": 223,
        "69": 234,
        "72": 216,
        "73": 235,
        "75": 212,
        "80": 236,
        "81": 237,
        "82": 213,
        "83": 238,
        "8": 239,
        "76": 240
      },
      "06.02|Skin": {
        "4": 241,
        "6": 241,
        "7": 242,
        "11": 241,
        "14": 241,
        "16": 241,
        "21": 243,
        "29": 244,
        "43": 245,
        "44": 245,
        "45": 246,
        "48": 241,
        "51": 247,
        "52": 241,
        "53": 245,
        "60": 245,
        "68": 248,
        "70": 248,
        "71": 241,
        "72": 245,
        "74": 248,
        "77": 241,
        "78": 241,
        "79": 245,
        "80": 249,
        "84": 241,
        "85": 245,
        "1": 250,
        "2": 251,
        "8": 252,
        "9": 253,
        "12": 254,
        "17": 254,
        "19": 254,
        "20": 254,
        "23": 255,
        "24": 254,
        "25": 251,
        "26": 254,
        "27": 256,
        "28": 253,
        "30": 254,
        "31": 257,
        "32": 254,
        "33": 254,
        "34": 254,
        "35": 256,
        "36": 253,
        "37": 255,
        "39": 253,
        "40": 252,
        "42": 254,
        "49": 258,
        "50": 258,
        "54": 254,
        "55": 251,
        "61": 253,
        "65": 254,
        "69": 258,
        "73": 252,
        "75": 250,
        "76": 252,
        "81": 250,
        "82": 251,
        "83": 257,
        "5": 259,
        "22": 259,
        "57": 260,
        "59": 259
      },
      "06.06|Skin": {
        "1": 261,
        "2": 262,
        "4": 261,
        "6": 261,
        "7": 261,
        "8": 261,
        "9": 261,
        "11": 261,
        "12": 262,
        "14": 261,
        "16": 261,
        "20": 261,
        "21": 261,
        "23": 263,
        "25": 262,
        "28": 261,
        "29": 261,
        "30": 262,
        "32": 264,
        "33": 264,
        "36": 261,
        "42": 262,
        "44": 261,
        "45": 261,
        "48": 261,
        "50": 262,
        "51": 264,
        "52": 261,
        "54": 261,
        "55": 262,
        "60": 261,
        "61": 261,
        "65": 261,
        "68": 261,
        "70": 261,
        "71": 261,
        "72": 261,
        "74": 261,
        "75": 261,
        "77": 261,
        "78": 261,
        "79": 261,
        "80": 261,
        "82": 262,
        "83": 262,
        "84": 261,
        "85": 261,
        "5": 265,
        "17": 266,
        "19": 267,
        "26": 267,
        "27": 267,
        "39": 267,
        "40": 267,
        "43": 267,
        "49": 267,
        "53": 267,
        "56": 266,
        "69": 267,
        "73": 267,
        "76": 267,
        "81": 267,
        "3": 268,
        "38": 268
      },
      "07.01|Tubulointerstitium": {
        "1": 269,
        "4": 269,
        "6": 269,
        "9": 270,
        "11": 269,
        "14": 269,
        "16": 271,
        "48": 269,
        "52": 271,
        "55": 269,
        "68": 269,
        "70": 269,
        "71": 271,
        "74": 269,
        "77": 271,
        "78": 269,
        "81": 271,
        "84": 269,
        "2": 272,
        "25": 272,
        "82": 272
      },
      "07.02|Kidney": {
        "1": 273,
        "4": 273,
        "6": 273,
        "8": 273,
        "9": 273,
        "11": 273,
        "14": 273,
        "16": 273,
        "17": 273,
        "19": 273,
        "20": 273,
        "21": 273,
        "27": 273,
        "28": 273,
        "30": 273,
        "36": 273,
        "39": 273,
        "42": 273,
        "44": 273,
        "45": 273,
        "48": 273,
        "52": 273,
        "53": 273,
        "54": 273,
        "55": 273,
        "56": 273,
        "60": 273,
        "61": 273,
        "65": 273,
        "68": 273,
        "70": 273,
        "71": 273,
        "72": 273,
        "73": 273,
        "74": 273,
        "75": 273,
        "77": 273,
        "78": 273,
        "79": 273,
        "81": 273,
        "83": 273,
        "84": 273,
        "85": 273
      },
      "07.04|Bladder": {
        "1": 274,
        "2": 274,
        "4": 274,
        "6": 274,
        "9": 274,
        "11": 274,
        "12": 274,
        "14": 274,
        "16": 274,
        "17": 274,
        "19": 274,
        "20": 274,
        "21": 274,
        "23": 274,
        "24": 274,
        "25": 274,
        "26": 274,
        "28": 274,
        "30": 274,
        "32": 274,
        "33": 274,
        "34": 274,
        "36": 274,
        "37": 274,
        "39": 274,
        "42": 274,
        "43": 274,
        "44": 274,
        "45": 274,
        "48": 274,
        "49": 274,
        "50": 274,
        "51": 274,
        "52": 274,
        "53": 274,
        "54": 274,
        "55": 274,
        "60": 274,
        "61": 274,
        "65": 274,
        "68": 274,
        "69": 274,
        "70": 274,
        "71": 274,
        "72": 274,
        "74": 274,
        "75": 274,
        "77": 274,
        "78": 274,
        "79": 274,
        "81": 274,
        "82": 274,
        "84": 274,
        "85": 274
      },
      "07.05|Endometrium": {
        "1": 275,
        "2": 276,
        "4": 275,
        "6": 275,
        "7": 276,
        "9": 275,
        "11": 275,
        "12": 276,
        "14": 275,
        "16": 275,
        "17": 277,
        "19": 276,
        "20": 275,
        "21": 278,
        "23": 276,
        "24": 276,
        "25": 276,
        "26": 279,
        "27": 280,
        "28": 279,
        "29": 276,
        "30": 276,
        "31": 276,
        "32": 276,
        "33": 276,
        "35": 276,
        "36": 275,
        "37": 277,
        "39": 275,
        "42": 277,
        "43": 276,
        "44": 275,
        "48": 275,
        "49": 276,
        "50": 277,
        "52": 278,
        "53": 275,
        "54": 276,
        "55": 276,
        "56": 276,
        "60": 275,
        "61": 279,
        "65": 275,
        "68": 275,
        "70": 275,
        "71": 275,
        "72": 276,
        "73": 281,
        "74": 275,
        "75": 275,
        "76": 276,
        "77": 278,
        "78": 280,
        "79": 275,
        "81": 275,
        "82": 276,
        "83": 277,
        "84": 275,
        "85": 278,
        "8": 282,
        "45": 283,
        "22": 284
      },
      "08.01|Gingiva": {
        "1": 285,
        "4": 285,
        "6": 285,
        "7": 285,
        "9": 285,
        "11": 285,
        "14": 285,
        "16": 285,
        "21": 286,
        "29": 287,
        "36": 285,
        "44": 285,
        "48": 285,
        "52": 285,
        "55": 285,
        "60": 285,
        "65": 285,
        "68": 285,
        "70": 285,
        "71": 285,
        "73": 288,
        "74": 285,
        "75": 285,
        "77": 285,
        "78": 285,
        "81": 285,
        "84": 285,
        "85": 285,
        "8": 289,
        "19": 290,
        "27": 291,
        "28": 291,
        "45": 291,
        "50": 290,
        "53": 291,
        "69": 291,
        "79": 291,
        "2": 292,
        "5": 292,
        "12": 292,
        "17": 292,
        "20": 292,
        "23": 292,
        "24": 292,
        "25": 292,
        "26": 292,
        "30": 292,
        "31": 292,
        "32": 292,
        "33": 292,
        "34": 292,
        "35": 292,
        "37": 292,
        "39": 292,
        "42": 292,
        "43": 292,
        "49": 292,
        "51": 292,
        "54": 292,
        "56": 292,
        "61": 293,
        "63": 292,
        "72": 293,
        "82": 292,
        "83": 292
      },
      "08.04|Oral_mucosa": {
        "1": 294,
        "4": 294,
        "6": 294,
        "7": 294,
        "9": 294,
        "11": 294,
        "14": 294,
        "16": 294,
        "20": 294,
        "27": 294,
        "28": 294,
        "29": 294,
        "36": 294,
        "39": 294,
        "44": 294,
        "45": 294,
        "48": 294,
        "49": 294,
        "50": 294,
        "52": 294,
        "53": 294,
        "55": 294,
        "60": 294,
        "61": 294,
        "65": 294,
        "68": 294,
        "70": 294,
        "71": 294,
        "72": 294,
        "74": 294,
        "75": 294,
        "77": 294,
        "78": 294,
        "79": 294,
        "81": 294,
        "83": 294,
        "84": 294,
        "85": 294
      },
      "08.09|Pulp": {
        "4": 295,
        "9": 295,
        "11": 295,
        "14": 295,
        "16": 295,
        "28": 295,
        "36": 295,
        "45": 295,
        "48": 295,
        "52": 295,
        "60": 295,
        "68": 295,
        "70": 295,
        "71": 295,
        "72": 295,
        "74": 295,
        "77": 295,
        "79": 295,
        "83": 295,
        "84": 295,
        "85": 295
      },
      "09.01|Blood": {
        "1": 296,
        "2": 296,
        "4": 297,
        "5": 298,
        "6": 299,
        "7": 300,
        "9": 301,
        "11": 301,
        "12": 302,
        "14": 303,
        "16": 301,
        "17": 296,
        "19": 304,
        "20": 305,
        "22": 298,
        "23": 296,
        "24": 296,
        "25": 296,
        "26": 296,
        "27": 306,
        "28": 296,
        "29": 300,
        "30": 296,
        "31": 300,
        "32": 296,
        "33": 303,
        "34": 296,
        "35": 300,
        "36": 302,
        "37": 296,
        "39": 296,
        "42": 296,
        "43": 296,
        "44": 296,
        "45": 296,
        "48": 296,
        "49": 307,
        "50": 301,
        "51": 308,
        "52": 303,
        "53": 296,
        "54": 296,
        "55": 296,
        "57": 309,
        "59": 298,
        "60": 296,
        "61": 296,
        "65": 296,
        "68": 301,
        "69": 310,
        "70": 296,
        "71": 296,
        "72": 296,
        "74": 296,
        "75": 297,
        "77": 302,
        "78": 296,
        "79": 296,
        "81": 296,
        "82": 296,
        "83": 300,
        "84": 296,
        "85": 304,
        "21": 311,
        "80": 312,
        "8": 313,
        "40": 314,
        "56": 314,
        "73": 314,
        "76": 315
      },
      "09.01|PBMC": {
        "1": 316,
        "2": 317,
        "4": 316,
        "6": 316,
        "9": 316,
        "11": 316,
        "12": 316,
        "14": 317,
        "16": 316,
        "17": 317,
        "19": 317,
        "20": 316,
        "21": 318,
        "23": 317,
        "24": 317,
        "25": 317,
        "26": 317,
        "28": 317,
        "30": 317,
        "32": 317,
        "33": 317,
        "36": 316,
        "37": 317,
        "39": 317,
        "42": 317,
        "43": 317,
        "44": 317,
        "45": 317,
        "48": 317,
        "49": 316,
        "50": 316,
        "51": 317,
        "52": 316,
        "53": 317,
        "54": 316,
        "55": 317,
        "60": 317,
        "61": 317,
        "65": 317,
        "68": 316,
        "70": 317,
        "71": 317,
        "72": 317,
        "74": 317,
        "75": 316,
        "77": 316,
        "78": 317,
        "79": 316,
        "81": 316,
        "82": 317,
        "84": 317,
        "85": 317,
        "8": 319,
        "27": 319,
        "73": 319,
        "76": 319
      }
    }];
    const sources = new Map();
    for (const [key, ids] of Object.entries(groups)) for (const id of ids) sources.set('GSE' + id, key);
    return registry145 = {
      sources,
      keys,
      projects: pools.map(ids => ids.map(id => 'GSE' + id))
    };
  }
  function parse150(text) {
    const unique = new Set(),
      bad = new Set();
    let repeats = 0;
    for (const part of text.split(/[\s,;，；、|]+/)) {
      if (!part) continue;
      const id = accession145(part);
      if (!id) bad.add(part);else if (unique.has(id)) repeats++;else unique.add(id);
    }
    // An invalid entry blocks the list. Neither partial nor invalid input goes into exports.
    const ids = bad.size ? [] : [...unique];
    const {
      sources
    } = get145();
    const inside = ids.filter(id => sources.has(id)),
      outside = ids.filter(id => !sources.has(id));
    return {
      ids,
      inside,
      outside,
      bad: [...bad],
      repeats,
      common: {
        matrix_accession: ids.join('|'),
        matrix_source_group: [...new Set(inside.map(id => sources.get(id)))].join('|'),
        matrix_project_sources: inside.map(id => id + '>' + sources.get(id)).join('|'),
        outside_registry: outside.join('|')
      }
    };
  }
  function source150(list, dx, site, family) {
    const {
      sources,
      keys,
      projects
    } = get145();
    const used = family ? projects[keys[dx + '|' + site][Number(family.slice(2))]] : [];
    const exact = [],
      related = [],
      absent = [],
      matched = new Set();
    if (family && list.inside.length) {
      const representatives = new Map(used.map(id => [sources.get(id), id]));
      for (const id of list.inside) {
        const representative = representatives.get(sources.get(id));
        if (!representative) {
          absent.push(id);
          continue;
        }
        matched.add(representative);
        if (id === representative) exact.push(id);else related.push(id + '>' + representative);
      }
    }
    const status = !family ? 'No public test' : !list.ids.length ? 'Not checked' : !list.inside.length ? 'Outside source registry' : exact.length ? 'Same project' : related.length ? 'Same source group' : 'No indexed match';
    return {
      ...list.common,
      matched_public_project: [...matched].join('|'),
      public_projects: used.join('|'),
      same_projects: exact.join('|'),
      same_source_pairs: related.join('|'),
      no_indexed_match: absent.join('|'),
      source_check: status
    };
  }
  // Preserve the single-identifier interface for existing offline checks.
  function source145(accession, dx, site, family) {
    return source150(parse150(accession || ''), dx, site, family);
  }
  function label145(audit) {
    if (!audit.matrix_accession || audit.source_check === 'No public test') return '';
    if (!audit.matrix_accession.includes('|')) {
      if (!audit.matched_public_project) return '';
      return '<span class="hit145">' + e(audit.source_check) + ' · ' + e(audit.matched_public_project) + '</span>';
    }
    const fields = [['Same project', audit.same_projects], ['Same source group', audit.same_source_pairs], ['No indexed match', audit.no_indexed_match], ['Outside registry', audit.outside_registry]];
    const details = fields.filter(([, v]) => v).map(([label, values]) => '<div><b>' + label + '</b> ' + e(values.replaceAll('|', ', ').replaceAll('>', ' → ')) + '</div>').join('');
    const n = audit.matched_public_project ? audit.matched_public_project.split('|').length : 0;
    const summary = n ? n + (n === 1 ? ' matched source' : ' matched sources') : audit.source_check;
    return '<details class="audit150"><summary' + (n ? ' class="matched150"' : '') + '>' + e(summary) + '</summary>' + details + '</details>';
  }
  function setup145(content, state, changed) {
    const entry = known143();
    const area = document.createElement('div');
    area.id = 'source145';
    area.innerHTML = (entry ? '<b>Example · ' + e(entry.acc) + '</b>' : '<label for="accession145">Check source overlap</label><textarea id="accession145" rows="2" placeholder="Optional GSE IDs, separated by commas or new lines" aria-describedby="report145" spellcheck="false" autocomplete="off" autocorrect="off"></textarea>') + '<div id="report145" role="status"></div>';
    content.querySelector('#summary143').before(area);
    const input = area.querySelector('textarea'),
      msg = area.querySelector('#report145');
    const read = value => {
      state.input150 = value;
      state.sources150 = parse150(value);
      state.accession145 = state.sources150.common.matrix_accession;
    };
    if (entry) read(entry.acc);else {
      input.value = state.input150 || '';
      read(input.value);
      input.oninput = () => {
        read(input.value);
        changed();
      };
    }
    return {
      enable(ready) {
        area.hidden = !ready;
      },
      report(rows) {
        const {
          ids,
          bad,
          repeats,
          inside,
          outside
        } = state.sources150;
        const preview = values => values.slice(0, 3).map(v => v.length > 30 ? v.slice(0, 30) + '…' : v).join(', ') + (values.length > 3 ? ' +' + (values.length - 3) : '');
        const describe = (text, values) => {
          msg.textContent = text;
          if (values.length <= 3 && values.every(v => v.length <= 30)) return;
          const detail = document.createElement('details'),
            title = document.createElement('summary');
          title.textContent = 'View all ' + values.length + ' entries';
          detail.append(title, document.createTextNode(values.join(', ')));
          msg.append(detail);
        };
        if (input) input.setAttribute('aria-invalid', String(!!bad.length));
        if (bad.length) {
          describe('Invalid entries · ' + preview(bad) + '. Use one GEO series ID per entry. List not checked.', bad);
          return;
        }
        if (!ids.length) {
          msg.textContent = '';
          return;
        }
        const parts = [];
        if (ids.length > 1 || repeats) parts.push(ids.length + (ids.length === 1 ? ' ID' : ' IDs'));
        if (repeats) parts.push(repeats + (repeats === 1 ? ' duplicate ignored' : ' duplicates ignored'));
        const n = rows.filter(x => x.source_check !== 'No public test').length;
        const exact = rows.filter(x => x.source_check === 'Same project').length;
        const related = rows.filter(x => x.source_check === 'Same source group').length;
        const tests = n + (n === 1 ? ' displayed test' : ' displayed tests');
        if (!n) parts.push('No displayed public test to check.');else if (inside.length) {
          if (exact + related) parts.push(tests, 'same project ' + exact, 'same source group only ' + related);else parts.push('No indexed match in ' + tests + '. Donor overlap unknown.');
          if (ids.length > 1 && exact + related) parts.push('Original results unchanged');
        }
        if (outside.length) parts.push('Outside registry (' + preview(outside) + '). Overlap unknown.');
        describe(parts.join(' · '), outside);
      }
    };
  }

  // The program catalog directional partial conjunction requires at least two retained sources.
  // BH covers all eligible Full tests, including those outside the selected disease or filters.
  function calculate154(index, excluded) {
    const table = new Map(),
      eligible = [],
      removed = new Set();
    for (const [key, reps] of index) {
      const out = {
        removed: [],
        kept: [],
        positive: 0,
        negative: 0,
        p: null,
        q: null,
        direction: null
      };
      const up = [],
        down = [];
      for (const {
        id,
        block,
        sign,
        p
      } of reps) {
        if (excluded.has(block)) {
          out.removed.push(id);
          removed.add(block);
          continue;
        }
        out.kept.push(id);
        if (sign > 0) out.positive++;
        if (sign < 0) out.negative++;
        up.push(sign > 0 ? p / 2 : 1 - p / 2);
        down.push(sign < 0 ? p / 2 : 1 - p / 2);
      }
      table.set(key, out);
      const n = out.kept.length;
      if (n < 2) continue;
      const partial = tail => Math.min(1, (n - 1) * tail.sort((a, b) => a - b)[1]);
      const a = partial(up),
        b = partial(down);
      out.p = Math.min(1, 2 * Math.min(a, b));
      out.direction = a < b ? 1 : -1; // program catalog tie convention. A tied test cannot support a direction.
      eligible.push(out);
    }
    eligible.sort((a, b) => a.p - b.p);
    let q = 1;
    for (let i = eligible.length - 1; i >= 0; i--) {
      q = Math.min(q, eligible[i].p * (eligible.length / (i + 1)));
      eligible[i].q = q;
    }
    return {
      table,
      size: eligible.length,
      removed
    };
  }
  function prepare154(data, catalog) {
    const {
      sources,
      projects,
      keys
    } = get145();
    const index = new Map();
    if (data.length !== 2629) throw Error('Incomplete public test family');
    for (const [key, rows] of data) {
      const [dx, tissue, program] = key.split('|');
      const selected = projects[keys[dx + '|' + tissue][Number(program.slice(2))]];
      if (index.has(key) || rows.length !== selected.length || rows.length < 2) throw Error('Invalid source counts');
      const seen = new Set();
      index.set(key, rows.map(([num, sign, p], i) => {
        const id = 'GSE' + num,
          block = sources.get(id);
        if (!block || id !== selected[i] || seen.has(block) || ![-1, 0, 1].includes(sign) || !Number.isFinite(p) || p < 0 || p > 1) throw Error('Invalid public representative');
        seen.add(block);
        return {
          id,
          block,
          sign,
          p
        };
      }));
    }
    // The published inputs and context-level results are independently rounded to 12 significant digits.
    const baseline = calculate154(index, new Set());
    const close = (a, b) => Math.abs(a - b) <= 5e-12 && Math.abs(a - b) <= 8e-12 * Math.abs(b) && a < .05 === b < .05;
    const covered = new Set();
    for (const item of catalog) for (const x of item.byName.values()) {
      const key = item.dx + '|' + item.site + '|' + x.family,
        r = baseline.table.get(key);
      if (!r || r.kept.length !== x.blocks || r.direction !== x.direction || !close(r.p, x.p) || !close(r.q, x.q)) throw Error('Public baseline changed');
      covered.add(key);
    }
    if (covered.size !== index.size) throw Error('Missing baseline tests');
    return index;
  }
  let estimates154;
  function load154() {
    if (!estimates154) estimates154 = new Promise((resolve, reject) => {
      const script = document.createElement('script');
      script.src = '/v30/omit154.js';
      script.integrity = 'sha384-dJDalxipf9kjmVBm6id3uxC0Oiw6ZtSdr/6XVk6DrJw6ibE4YLAxr2gKb/fLuELd';
      script.referrerPolicy = 'no-referrer';
      script.onload = () => {
        script.remove();
        const data = window.publicSources154;
        delete window.publicSources154;
        resolve(data);
      };
      script.onerror = () => {
        script.remove();
        reject(Error('Source data unavailable'));
      };
      document.head.append(script);
    }).then(data => prepare154(data, load143())).catch(err => {
      estimates154 = undefined;
      throw err;
    });
    return estimates154;
  }
  function setup154(content, state, probability) {
    const section = document.createElement('details');
    section.id = 'omit154';
    section.innerHTML = '<summary>Sensitivity analysis · exclude matching public sources</summary><div></div>';
    content.querySelector('#source145').after(section);
    const panel = section.lastChild;
    let revision = 0,
      item,
      shown,
      cache,
      cacheKey;
    const render = async () => {
      const current = ++revision;
      panel.replaceChildren();
      if (!section.open || section.hidden) return;
      if (!shown.length) {
        panel.textContent = 'No programs match the current filters.';
        return;
      }
      if (!shown.some(x => x.public_program_id)) {
        panel.textContent = 'No public test for the displayed programs.';
        return;
      }
      const list = state.sources150,
        excluded = new Set(list.common.matrix_source_group.split('|'));
      const id = list.common.matrix_source_group;
      if (cacheKey !== id) {
        panel.textContent = 'Checking public tests…';
        try {
          const index = await load154();
          if (current !== revision || !section.isConnected) return;
          cache = {
            ...calculate154(index, excluded),
            index
          };
          cacheKey = id;
        } catch {
          if (current === revision) panel.textContent = 'Public test verification failed. Close and reopen to retry.';
          return;
        }
      }
      const {
        table,
        size,
        removed
      } = cache;
      const status = r => !r ? 'No public test' : r.q === null ? 'Insufficient sources' : r.q >= .05 ? 'Not significant' : r.direction > 0 ? 'Higher' : 'Lower';
      const stats = x => x.public_program_id ? table.get(item.dx + '|' + item.site + '|' + x.public_program_id) : null;
      const number = v => v == null ? '—' : probability(v);
      const details = r => r.removed.length ? '<details class="audit150"><summary>Excluded · ' + r.removed.length + '</summary>' + e(r.removed.join(', ')) + '</details>' : '';
      const rows = shown.map(x => {
        const r = stats(x);
        return '<tr><th scope="row">' + e(x.program) + (r ? details(r) : '') + '</th>' + (r ? '<td data-label="Source groups">' + x.public_source_groups + ' → ' + r.kept.length + '</td><td data-label="Original q">' + number(x.public_bh_q) + '</td>' + '<td data-label="New P">' + number(r.p) + '</td><td data-label="New q">' + number(r.q) + '</td><td data-label="After exclusion">' + status(r) + '</td>' : '<td colspan="5">No public test</td>') + '</tr>';
      }).join('');
      const label = size ? 'Global BH family · 2,629 → ' + size.toLocaleString('en-US') + ' tests' : 'No tests retain two sources. BH unavailable.';
      const partial = list.outside.length ? ' · ' + list.outside.length + ' outside registry, not excluded' : '';
      panel.innerHTML = '<div class="bar154"><b>' + removed.size + (removed.size === 1 ? ' source group removed' : ' source groups removed') + ' across all tests · ' + label + partial + '</b>' + '<button type="button" id="save154">Sensitivity TSV</button></div>' + '<div class="results154" role="region" tabindex="0" aria-label="Sensitivity results"><table><thead><tr><th>Program</th><th>Source groups</th><th>Original q</th><th>New P</th><th>New q</th><th>After exclusion</th></tr></thead><tbody>' + rows + '</tbody></table></div>' + '<details class="method143"><summary>Exclusion and correction</summary>Each registered GEO ID excludes its whole source group across diseases and tissues. The two-sided partial conjunction test uses the second-smallest one-sided P in each direction, multiplied by the number of remaining sources minus one. The smaller result is doubled and capped at 1. Tests retaining fewer than two sources have no P or q. BH covers all remaining eligible tests, so q can change even for programs with no local exclusion. Filters use the original results. Published source values are rounded. Donor independence is unknown.</details><details class="method143 replicate162"><summary>Reproduce all 2,629 public tests</summary><p>Includes public inputs and excluded source groups. No uploaded values, file names or search terms.</p><button type="button" data-data162>Public tests JSON</button> <button type="button" data-script162>Python script</button><p>Save both files in the same folder. Run with Python 3 to verify every P and q and write the full table.</p><code style="white-space:pre-wrap;overflow-wrap:anywhere">python3 verify_public.py public_tests.json &gt; verified.tsv</code></details>';
      const replay = panel.querySelector('.replicate162');
      const offer = (name, body, type) => {
        const url = URL.createObjectURL(new Blob([body], {
          type
        }));
        const link = document.createElement('a');
        link.download = name;
        link.href = url;
        link.click();
        setTimeout(() => URL.revokeObjectURL(url), 30000);
      };
      replay.querySelector('[data-script162]').onclick = () => offer('verify_public.py', "\"\"\"Replay HiMOHub public program tests locally with the Python 3 standard library.\n\npython3 verify_public.py public_tests.json > verified.tsv\n\nThis checks the published representative inputs and re-runs the source exclusions.\nIt does not analyze the user's matrix or establish donor-level independence.\n\"\"\"\nimport csv\nimport hashlib\nimport json\nimport math\nimport sys\nfrom collections import defaultdict\nfrom pathlib import Path\n\nREFERENCE = '0675f043fe3794ba46fbaa1c8a2c14aa6323b4f7a075cb435b6a07505ca1d8d9'\n\n\ndef require(condition, what):\n    if not condition:\n        raise ValueError(what)\n\n\ndef replicate(inputs, exclusions):\n    rows, family = {}, []\n    for key, group in inputs.items():\n        retained = [v for v in group if v[1] not in exclusions]\n        k = len(retained)\n        row = rows[key] = [k, None, None, 'Insufficient sources']\n        if k < 2:\n            continue\n        # Partial conjunction for at least two sources in the same direction.\n        tails = []\n        for direction in (1, -1):\n            adjusted = sorted(p/2 if sign == direction else 1-p/2\n                              for _, _, sign, p in retained)\n            tails.append(min(1., adjusted[1]*(k-1)))\n        row[1] = min(1., 2*min(tails))\n        row[3] = 'Higher' if tails[0] < tails[1] else 'Lower'\n        family.append(key)\n    family.sort(key=lambda key: rows[key][1])\n    q = 1.\n    for rank in range(len(family), 0, -1):\n        row = rows[family[rank-1]]\n        row[2] = q = min(q, row[1]*len(family)/rank)\n        if q >= .05:\n            row[3] = 'Not significant'\n    return rows, len(family)\n\n\ndef replay(bundle):\n    require(bundle.get('schema') == 'HiMOHub.public_programs.1', 'Unsupported export')\n    raw = bundle['reference_tsv']\n    require(hashlib.sha256(raw.encode()).hexdigest() == bundle['reference_sha256'] == REFERENCE, 'Reference differs')\n    groups = defaultdict(list)\n    seen = set()\n    for line in raw.splitlines():\n        key, project, block, sign, p = line.split('\\t')\n        require((key, block) not in seen, 'Duplicate source')\n        groups[key].append((project, block, int(sign), float(p)))\n        seen.add((key, block))\n    require(len(groups) == 2629 and len(seen) == 8962, 'Incomplete reference')\n    omit = set(bundle['removed_groups'])\n    require(len(omit) == len(bundle['removed_groups']) and omit <= {v[1] for v in seen}, 'Unknown or repeated group')\n    original, _ = replicate(groups, set())\n    result, total = replicate(groups, omit)\n    require(total == bundle['eligible_tests'], 'Different BH family')\n    expected = bundle['expected']\n    require(len(expected) == len(groups) and set(expected) == set(groups), 'Incomplete browser output')\n    for key, row in result.items():\n        check = expected[key]\n        require(len(check) == 4 and check[0] == row[0] and check[3] == row[3], 'Status differs for '+key)\n        for x, y in zip(check[1:3], row[1:3]):\n            require((x is None and y is None) or\n                    (type(x) in (int, float) and y is not None and math.isclose(x, y, rel_tol=1e-12, abs_tol=0.)),\n                    'P or q differs for '+key)\n    return groups, omit, original, result\n\n\ndef main(path):\n    bundle = json.load(sys.stdin) if path == '-' else json.loads(Path(path).read_text(encoding='utf-8'))\n    groups, omit, original, result = replay(bundle)\n    out = csv.writer(sys.stdout, delimiter='\\t', lineterminator='\\n')\n    fields = ['sources', 'p', 'bh_q', 'result']\n    out.writerow(['disease_code', 'tissue', 'program_id'] +\n                 ['original_'+k for k in fields] + fields +\n                 ['eligible_tests', 'removed_projects', 'retained_projects', 'reference_sha256'])\n    for key, row in result.items():\n        def names(match):\n            return '|'.join(project for project, block, _, _ in groups[key] if (block in omit) == match)\n        out.writerow(key.split('|') + original[key] + row +\n                     [bundle['eligible_tests'], names(True), names(False), REFERENCE])\n    print('Verified 2629 public tests. Eligible after exclusion:', bundle['eligible_tests'], file=sys.stderr)\n\n\nif __name__ == '__main__':\n    if len(sys.argv) != 2:\n        raise SystemExit(__doc__)\n    main(sys.argv[1])\n", 'text/plain');
      replay.querySelector('[data-data162]').onclick = () => {
        const expected = Object.create(null);
        let reference = '';
        for (const [k, reps] of cache.index) {
          for (const {
            id,
            block,
            sign,
            p
          } of reps) reference += [k, id, block, sign, p].join('\t') + '\n';
          const r = table.get(k);
          expected[k] = [r.kept.length, r.p, r.q, status(r)];
        }
        const bundle = {
          schema: 'HiMOHub.public_programs.1',
          reference_sha256: '0675f043fe3794ba46fbaa1c8a2c14aa6323b4f7a075cb435b6a07505ca1d8d9',
          reference_columns: ['disease|tissue|program', 'GEO_project', 'source_group', 'effect_sign', 'two_sided_p'],
          reference_tsv: reference,
          removed_groups: [...removed].sort(),
          eligible_tests: size,
          expected_columns: ['sources', 'p', 'bh_q', 'result'],
          expected
        };
        offer('public_tests.json', JSON.stringify(bundle), 'application/json');
      };
      panel.querySelector('#save154').onclick = () => saveRows('HiMOHub_program_sensitivity', shown.map(x => {
        const r = stats(x);
        return {
          ...x,
          excluded_registry_groups: list.common.matrix_source_group,
          removed_groups_global: removed.size,
          removed_public_projects: r ? r.removed.join('|') : '',
          retained_public_projects: r ? r.kept.join('|') : '',
          retained_sources: r ? r.kept.length : '',
          positive_effect_sources: r ? r.positive : '',
          negative_effect_sources: r ? r.negative : '',
          sensitivity_p: r?.p ?? '',
          sensitivity_bh_q: r?.q ?? '',
          sensitivity_family_size: size,
          sensitivity_result: status(r)
        };
      }));
    };
    section.ontoggle = render;
    return (scope, output) => {
      item = scope;
      shown = output;
      section.hidden = !scope || !state.sources150.inside.length;
      if (section.hidden) {
        section.open = false;
        cache = undefined;
        cacheKey = undefined;
      }
      render();
    };
  }
  function attach143(container, programs, m, query) {
    const state = scope143 ??= {
      open: false,
      current: known143(),
      filter: 'all',
      query
    };
    if (query !== state.target) {
      state.target = query;
      state.query = query;
    }
    const block = document.createElement('details');
    block.id = 'bridge143';
    block.innerHTML = '<summary>Compare with public studies</summary><div class="panel143"></div>';
    container.querySelector('#diff47').before(block);
    const content = block.lastChild;
    const isCurrent = () => block.isConnected && state === scope143;
    let loaded = false;
    function init() {
      if (loaded || !isCurrent()) return;
      loaded = true;
      const options = load143();
      content.innerHTML = '<div class="criteria143"><select id="site143" aria-label="Public disease and tissue"></select><input id="term143" type="search" placeholder="Program name" aria-label="Search compared programs" maxlength="140"><select id="show143" aria-label="Program evidence filter"><option value="all">All tested here</option><option value="matched">With public data</option><option value="both">BH q &lt; 0.05 in both</option><option value="missing">No public test</option></select><button id="save143" type="button">Export TSV</button></div><div id="summary143" role="status"></div><div id="results143"></div>';
      const picker = $('#site143'),
        filter = $('#show143'),
        field = $('#term143'),
        save = $('#save143'),
        host = $('#results143'),
        summary = $('#summary143');
      picker.add(new Option('Select public disease and tissue', ''));
      for (const item of options) picker.add(new Option(item.name + ' · ' + item.site.replaceAll('_', ' '), item.dx + '|' + item.site));
      picker.value = state.current ? state.current.dx + '|' + state.current.site : '';
      field.value = state.query;
      filter.value = state.filter;
      const fmt143 = v => v === 0 ? '0' : Math.abs(v) < .001 ? v.toExponential(2) : String(+v.toPrecision(4));
      const probability = v => v === 0 ? '0' : v !== .05 && Number(fmt143(v)) === .05 ? String(v) : fmt143(v);
      const emphasis = (v, test) => test ? '<strong>' + v + '</strong>' : v;
      const check145 = setup145(content, state, () => refresh());
      const omit154 = setup154(content, state, probability);
      let output = [];
      save.onclick = () => {
        if (output.length) saveRows('HiMOHub_program_evidence', output);
      };
      const refresh = () => {
        const item = options.find(x => x.dx + '|' + x.site === picker.value);
        state.current = item || null;
        state.filter = filter.value;
        state.query = field.value;
        output = [];
        host.replaceChildren();
        save.disabled = true;
        check145.enable(!!item);
        if (!item) omit154(null, []);
        filter.disabled = field.disabled = !item;
        if (!item) {
          summary.textContent = 'Choose a disease and tissue to match programs by name.';
          return;
        }
        const term = state.query.trim().toLowerCase(),
          matches = [];
        for (const z of programs) {
          const pub = item.byName.get(z.feature);
          if (!z.feature.toLowerCase().includes(term) || state.filter === 'matched' && !pub || state.filter === 'missing' && pub || state.filter === 'both' && !(pub?.q < .05 && z.q < .05)) continue;
          const shared = pub && pub.q < .05;
          const href = pub ? location143(item.dx, item.site, pub.family) : '';
          const dir = shared ? pub.direction > 0 ? 'Higher' : 'Lower' : '';
          const audit = source150(state.sources150, item.dx, item.site, pub?.family);
          output.push({
            program: z.feature,
            group_1: selected[0],
            group_2: selected[1],
            test: m.paired ? 'paired t' : 'Welch t',
            unit: m.donors ? 'donor' : 'sample',
            n_1: z.na,
            n_2: z.nb,
            delta_score: z.effect,
            p: z.p,
            bh_q: z.q,
            upload_family_size: programs.length,
            public_disease: item.name,
            public_disease_code: item.dx,
            public_tissue: item.site,
            public_reference: 'study references',
            public_family_size: 2629,
            public_program_id: pub?.family,
            public_source_groups: pub?.blocks,
            public_p: pub?.p,
            public_bh_q: pub?.q,
            public_direction: pub ? dir || 'Not significant' : 'No public test',
            public_url: href ? location.origin + href : '',
            ...audit
          });
          matches.push('<tr><th scope="row">' + (pub ? '<a href="' + e(href) + '" target="_blank" rel="noopener noreferrer">' + e(z.feature) + ' ↗</a>' : e(z.feature)) + label145(audit) + '</th><td data-label="Matrix Δ">' + fmt143(z.effect) + '</td><td data-label="Matrix BH q">' + emphasis(probability(z.q), z.q < .05) + '</td>' + (pub ? '<td data-label="Source groups">' + pub.blocks + '</td><td data-label="Public BH q">' + emphasis(probability(pub.q), shared) + '</td><td data-label="Public result">' + e(dir || 'Not significant') + '</td>' : '<td colspan="3">No public test</td>') + '</tr>');
        }
        check145.report(output);
        omit154(item, output);
        const both = programs.filter(z => item.byName.has(z.feature)).length;
        summary.textContent = both + ' of ' + programs.length + ' programs tested in both · ' + matches.length + ' shown';
        if (!matches.length) {
          host.textContent = 'No programs match these filters.';
          return;
        }
        save.disabled = false;
        host.innerHTML = '<div class="caption143">Matrix · ' + e(selected[0]) + ' − ' + e(selected[1]) + '<br>Public · ' + e(item.name) + ' vs study references, ' + e(item.site.replaceAll('_', ' ')) + ' · bulk RNA &amp; microarray</div>' + '<div class="scroll143" tabindex="0" role="region" aria-label="Program evidence"><table><thead><tr><th scope="col">Program</th><th scope="col">Matrix Δ</th><th scope="col">Matrix BH q</th><th scope="col">Source groups</th><th scope="col">Public BH q</th><th scope="col">Public result</th></tr></thead><tbody>' + matches.join('') + '</tbody></table></div>' + '<details class="method143"><summary>How to compare</summary>Matrix Δ is the mean score difference between your groups. Public results test disease against study-specific references across source groups. BH correction covers the ' + programs.length + ' tested matrix programs and, separately, all ' + catalogue143.reduce((n, item) => n + item.codes.length, 0).toLocaleString('en-US') + ' public tests. A public result requires BH q &lt; 0.05. Shared significance does not establish the same direction or independent replication. Source check compares the supplied GEO series with the contributing projects for each program, including other projects in the same source group. Each displayed public test counts once. A direct project match takes priority over a shared source group. Donor overlap remains unknown. The original comparison retains all projects. Sensitivity results are shown separately.</details>';
      };
      picker.onchange = filter.onchange = field.oninput = refresh;
      refresh();
    }
    block.ontoggle = () => {
      if (isCurrent()) {
        state.open = block.open;
        if (block.open) init();
      }
    };
    if (state.open) {
      block.open = true;
      init();
    }
  }
  function public99(name) {
    const entry = evidence99[name];
    if (!entry) return '';
    const [code, n, up, down] = entry;
    return forProfile143(code) + '<div id="public99"><a target="_blank" rel="noopener noreferrer" href="/program-compare?program=' + encodeURIComponent(code) + '">Other disease &amp; tissue comparisons ↗</a> · ' + n + ' disease–tissue tests · ' + up + ' higher, ' + down + ' lower vs study references (BH q &lt; 0.05)</div>';
  }
  // Export only the displayed program definitions, across every profile page.
  // A single short worker batch is in flight so Clear, replacement or a new
  // selection can cancel the download without discarding the parsed matrix.
  let stop277 = null,
    job277 = 0;
  // Program downloads share one choice and use the input column, never page order.
  const header285 = 'profile\tprogram\tscore\tmatched\tsize\tabsent_genes\tmissing_values\tstatus\n';
  function scoreLine285(o, p, j, absent) {
    const matched = p.coverage[j];
    return ['P' + (j + 1), p.name, p.values[j], matched, p.total, absent, p.total - matched - absent, scoreReason180(o, p, j)].map(cell272).join('\t') + '\n';
  }
  function numberMember285(yes) {
    const b = $('#traceDL99');
    if (!b) return;
    const id = 'P' + (Number($('#profile99').value) + 1);
    b.textContent = yes ? 'Gene ranks TSV · ' + id : 'Gene values TSV';
    b.title = yes ? 'Program member ranks for ' + id + ' without expression values or labels' : 'Includes the original profile label, group if assigned, expression values and ranks';
  }
  function memberFile285(o, p, j, members) {
    const n = o.observed[j];
    // A midrank is always an integer or half-integer. Undo the centering in
    // score47 using the measured background, including ties and singleton columns.
    const rank = g => Number.isFinite(g.centered_rank) ? Math.round(g.centered_rank * (n - 1) + 1 + n) / 2 : g.measured === 'Not in matrix' ? 'Absent' : 'Missing';
    saveRows('HiMOHub_numbered_ranks_P' + (j + 1), members.map(g => ({
      profile: 'P' + (j + 1),
      program: p.name,
      gene: g.gene,
      midrank: rank(g),
      centered_rank: g.centered_rank,
      score: p.values[j],
      matched: p.coverage[j],
      size: p.total,
      measured_genes: n,
      status: scoreReason180(o, p, j)
    })));
  }
  function scoreFiles285(o, button, rows, original) {
    const option = $('#omit280');
    let revision = 0;
    const refresh = () => {
      ++revision;
      const numbered = option.checked;
      button.textContent = numbered ? 'Numbered scores TSV' : 'Scores TSV';
      button.title = o.samples.length + ' profiles × ' + rows().length + ' programs. ' + (numbered ? 'Input column numbers only.' : 'Includes original labels and any assigned groups.');
      button.disabled = !rows().length;
      button.removeAttribute('aria-busy');
      const record = $('#record69');
      if (record) record.textContent = numbered ? 'Analysis record · with IDs ↓' : 'Analysis record ↓';
      numberMember285(numbered);
    };
    option.addEventListener('change', refresh);
    button.onclick = async () => {
      if (button.disabled || stored !== o || !button.isConnected) return;
      if (!option.checked) return original();
      const current = rows(),
        id = ++revision;
      const valid = () => id === revision && button.isConnected && stored === o && option.checked && rows() === current;
      button.disabled = true;
      button.setAttribute('aria-busy', 'true');
      try {
        const input = new Set(o.genes);
        const missing = current.map(p => p.genes.reduce((n, g) => n + Number(!input.has(g.toUpperCase())), 0));
        const parts = [header285];
        let j = 0;
        while (j < o.samples.length) {
          let text = '',
            stop = performance.now() + 8;
          do {
            for (let i = 0; i < current.length; i++) text += scoreLine285(o, current[i], j, missing[i]);
            j++;
          } while (j < o.samples.length && performance.now() < stop);
          parts.push(text);
          if (j < o.samples.length) {
            button.textContent = 'TSV · ' + Math.floor(100 * j / o.samples.length) + '%';
            await new Promise(done => setTimeout(done, 0));
            if (!valid()) return;
          }
        }
        if (valid()) dl('HiMOHub_numbered_scores.tsv', new Blob(parts));
      } catch {
        if (valid()) $('#progress277').textContent = 'Could not export this table. Try the numbered ZIP.';
      } finally {
        if (valid()) refresh();
      }
    };
    return refresh;
  }
  function bundle277(o, after) {
    const button = el('button', 'Score bundle ZIP'),
      status = el('span');
    button.id = 'bundle277';
    button.type = 'button';
    status.id = 'progress277';
    status.setAttribute('role', 'status');
    const option = el('label', '<input id="omit280" type="checkbox" aria-describedby="scope280"> Use profile numbers', 'covered69');
    const checkbox = option.firstElementChild;
    const scope = el('span', 'Program files use P1, P2… in input order. Other downloads may include IDs.');
    scope.id = 'scope280';
    const bar = el('span', '', 'bar30');
    bar.append(button, option);
    after.after(bar, status, scope);
    checkbox.checked = !!programState99.numbered;
    const caption = () => checkbox.checked ? 'Numbered ZIP' : 'Score bundle ZIP';
    function showMode() {
      button.textContent = caption();
      scope.hidden = !checkbox.checked;
      button.title = selected.length + ' programs across all ' + o.samples.length + ' profiles. ' + (checkbox.checked ? 'P1, P2, … in input order. No sample, cluster, group or donor labels.' : 'Includes sample or cluster labels, groups, genes, ranks, settings and a Python checker.');
    }
    checkbox.onchange = () => {
      stop277?.();
      programState99.numbered = checkbox.checked;
      showMode();
    };
    let selected = [],
      keys = '';
    const same = (v, w) => JSON.stringify(v) === JSON.stringify(w);
    const row = values => values.map(cell272).join('\t') + '\n';
    button.onclick = () => {
      if (stop277) {
        stop277();
        return;
      }
      if (!selected.length || stored !== o || !worker) return;
      const w = worker,
        id = ++job277,
        zip = archive194(),
        programs = selected.slice();
      const numbered = checkbox.checked;
      const N = o.samples.length,
        cluster = o.kind === 'cluster';
      let j = 0,
        genes,
        index,
        observed,
        version,
        ranks,
        scores,
        timer,
        scored = 0;
      const labels = Array.from({
        length: N
      }, (_, i) => 'P' + (i + 1));
      function stop(note = '') {
        clearTimeout(timer);
        w.removeEventListener('message', receive);
        w.removeEventListener('error', fail);
        if (stop277 !== stop) return;
        stop277 = null;
        showMode();
        status.textContent = note;
      }
      function fail() {
        stop('Could not verify the scores. Run this matrix again or download the TSV files.');
      }
      function next() {
        status.textContent = 'Preparing ' + j + ' / ' + N;
        clearTimeout(timer);
        timer = setTimeout(fail, 30000);
        w.postMessage({
          cmd: 'ranks277',
          id,
          start: j,
          keys: programs.map(r => r.k)
        });
      }
      function write(name, text) {
        const f = zip.file(name);
        f.push(text);
        f.end();
      }
      function begin(d) {
        if (!d.version || !same(d.definitions, programs.map(({
          name,
          theme,
          genes
        }) => ({
          name,
          theme,
          genes
        })))) throw Error();
        version = d.version;
        genes = Array.from(new Set(programs.flatMap(p => p.genes)));
        index = new Map(genes.map((g, i) => [g, i]));
        observed = new Int32Array(genes.length);
        // -1 means no such gene in this matrix. Zero means present but all values missing.
        const input = new Set(o.genes);
        genes.forEach((g, i) => {
          if (!input.has(g.toUpperCase())) observed[i] = -1;
        });
        ranks = zip.file('midranks.tsv');
        // Score rows are buffered separately until the rank matrix entry is closed.
        ranks.push(row(['profile', ...genes]));
        scores = [header285];
      }
      function append(d) {
        if (d.end <= j || d.end > N || d.ranks.length !== (d.end - j) * genes.length || version !== d.version) throw Error();
        let text = '',
          table = '';
        for (; j < d.end; j++) {
          const off = (j - d.start) * genes.length,
            v = d.ranks.subarray(off, off + genes.length);
          const n = o.observed[j];
          const fields = [labels[j]];
          for (let i = 0; i < v.length; i++) {
            const value = v[i];
            if (observed[i] < 0 !== (value === -1) || value < -1 || value === 1 || value > 2 * n) throw Error();
            if (value > 0) observed[i]++;
            fields.push(value < 0 ? 'Absent' : value === 0 ? 'Missing' : value / 2);
          }
          text += fields.join('\t') + '\n';
          for (const p of programs) {
            let matched = 0,
              absent = 0,
              sum = 0;
            for (const g of p.genes) {
              const value = v[index.get(g)];
              if (value < 0) absent++;
              if (value > 0) {
                matched++;
                sum += (value - 1 - n) / Math.max(1, n - 1);
              }
            }
            const score = p.values[j];
            const ok = n >= 100 && !o.flat99[j] && 5 * matched >= 4 * p.total;
            if (p.total !== p.genes.length || matched !== p.coverage[j] || ok !== Number.isFinite(score) || ok && Math.abs(score - sum / matched) > 1e-12) throw Error();
            if (ok) scored++;
            table += scoreLine285(o, p, j, absent);
          }
        }
        ranks.push(text);
        scores.push(table);
      }
      function finish() {
        ranks.end();
        const data = zip.file('scores.tsv');
        for (const block of scores) data.push(block);
        data.end();
        const profilesFile = zip.file('profiles.tsv');
        if (numbered) {
          profilesFile.push(row(['profile', 'measured_genes', 'missing_genes', 'variable']));
          for (let i = 0; i < N; i++) profilesFile.push(row([labels[i], o.observed[i], o.features - o.observed[i], +!o.flat99[i]]));
        } else {
          const profiles = o.annotation?.rows || [];
          profilesFile.push(row(['profile', cluster ? 'cluster' : 'sample', 'group', 'measured_genes', 'missing_genes', 'variable', 'label_escaped', 'group_escaped']));
          const guarded = text => +/^\s*[=+@-]/.test(text);
          for (let i = 0; i < N; i++) {
            const group = profiles[i]?.group ?? '';
            profilesFile.push(row([labels[i], o.samples[i], group, o.observed[i], o.features - o.observed[i], +!o.flat99[i], guarded(o.samples[i]), guarded(group)]));
          }
        }
        profilesFile.end();
        const def = zip.file('program_genes.tsv');
        def.push(row(['program', 'theme', 'gene', 'in_matrix', 'profiles_measured', 'profiles_missing']));
        for (const p of programs) def.push(p.genes.map(g => {
          const n = observed[index.get(g)];
          return row([p.name, p.theme, g, +(n >= 0), Math.max(n, 0), n < 0 ? '' : N - n]);
        }).join(''));
        def.end();
        const {
          assay,
          example,
          input,
          scale,
          transform,
          exported
        } = input277(o);
        write('settings.json', JSON.stringify({
          schema: 'HiMOHub RNA programs 1',
          ...(numbered ? {
            assay,
            profile_labels: 'omitted'
          } : {
            exported,
            assay,
            example
          }),
          input,
          scale,
          transform,
          kind: o.kind,
          score_unit: 'dimensionless',
          reference: version,
          programs_total: o.scores.length,
          programs_exported: programs.length,
          program_genes: genes.length,
          genes_in_matrix: observed.filter(n => n >= 0).length,
          scores: scored,
          not_scored: N * programs.length - scored,
          profile_unit: cluster ? 'cluster' : 'sample',
          scoring: {
            minimum_measured: 100,
            minimum_distinct: 2,
            minimum_coverage: 0.8,
            rank: '1-based ascending midrank',
            centered: '(2 * midrank - 1 - measured_genes) / (measured_genes - 1)',
            score: 'Unweighted mean of measured member centered ranks'
          }
        }, null, 2) + '\n');
        write('README.txt', ['HiMOHub RNA program scores', programs.length + ' of ' + o.scores.length + ' programs after filtering, all ' + N + ' ' + (cluster ? 'clusters' : 'samples') + ' in input order.', assay + ' | ' + transform + ' | ' + scale, ...(numbered ? ['Profiles are numbered P1, P2 and so on, in input order. No original labels or group assignments are included.', 'Individual ranks, scores and column order remain. Check data sharing terms before distributing this file.'] : ['profiles.tsv contains profile labels and any group labels. P1 is the first data column after the gene column.', 'Keep these labels private. Text starting with a formula character has a leading apostrophe for spreadsheets.', 'A flag of 1 in label_escaped or group_escaped means exactly one protective apostrophe was added.']), 'Use profile IDs when joining tables. No donor field or raw expression matrix is included.', 'program_genes.tsv lists every gene in each exported program. Matching ignores letter case.', 'midranks.tsv uses all measured genes in each input column, including genes outside the exported programs.', 'The variable flag is 1 if the measured values in that profile include at least two distinct values.', 'Ranks ascend from 1. Ties share their average rank. Absent means no input row. Missing means no value in that column.', 'A program requires at least 100 measured genes with variation and at least 80% of its members measured.', 'For N measured genes, average (2 × midrank − 1 − N) / (N − 1) over measured members without weights.', 'scores.tsv leaves unscored values blank and lists the reason. These scores are dimensionless, from −1 to +1.', 'To recalculate after extraction, run Python 3.8 or newer in this directory.', 'python3 recompute.py . --output recalculated.tsv', 'Omit --output to check without writing. Python uses only its standard library.', 'The check uses the supplied ranks and profile metadata. It cannot verify the original matrix or group assignments.'].join('\n') + '\n');
        write('recompute.py', "\"\"\"Recalculate HiMOHub RNA program scores from a local ZIP or extracted directory.\"\"\"\nimport argparse, csv, io, json, math, sys, zipfile\nfrom collections import Counter, defaultdict\nfrom contextlib import nullcontext\nfrom pathlib import Path\n\n\nclass Invalid(ValueError):\n    pass\n\n\ndef require(test, what):\n    if not test:\n        raise Invalid(what)\n\n\ndef load(bundle, name):\n    if isinstance(bundle, Path):\n        p = bundle / name\n        require(not p.is_symlink() and p.is_file() and p.stat().st_size <= 32000000, name)\n        return p.read_text(encoding=\"utf-8\")\n    entries = [e for e in bundle.infolist() if e.filename == name]\n    require(len(entries) == 1 and entries[0].file_size <= 32000000, name)\n    return bundle.read(name).decode(\"utf-8\")\n\n\ndef rows(bundle, name):\n    table = csv.DictReader(io.StringIO(load(bundle, name), newline=\"\"), delimiter=\"\\t\", strict=True)\n    require(table.fieldnames and len(table.fieldnames) == len(set(table.fieldnames)), name)\n    for row in table:\n        require(None not in row and None not in row.values(), name)\n        yield row\n\n\ndef calculate(bundle):\n    cfg = json.loads(load(bundle, \"settings.json\"))\n    inp = cfg[\"input\"]\n    size, count = inp[\"features\"], inp[\"samples\"]\n    rule = cfg[\"scoring\"]\n    require(cfg[\"schema\"] == \"HiMOHub RNA programs 1\" and 1 <= count <= 500 and\n            1 <= size <= 100000 and size * count <= 4000000, \"settings or dimensions\")\n    require((rule[\"minimum_measured\"], rule[\"minimum_distinct\"], rule[\"minimum_coverage\"])\n            == (100, 2, 0.8), \"scoring thresholds\")\n    profiles = {}\n    for i, row in enumerate(rows(bundle, \"profiles.tsv\"), 1):\n        n = int(row[\"measured_genes\"])\n        require(row[\"profile\"] == \"P\"+str(i) and 0 < n <= size and row[\"variable\"] in (\"0\", \"1\")\n                and n + int(row[\"missing_genes\"]) == size, \"profile dimensions\")\n" + (numbered ? "        require(cfg.get(\"profile_labels\") == \"omitted\" and\n                set(row) == {\"profile\", \"measured_genes\", \"missing_genes\", \"variable\"},\n                \"numbered profile table\")\n" : "        for key, flag in [(cfg[\"profile_unit\"], \"label_escaped\"), (\"group\", \"group_escaped\")]:\n            field = row[key].lstrip()\n            require(row[flag] in (\"0\", \"1\") and not field.startswith((\"=\", \"+\", \"-\", \"@\"))\n                    and (row[flag] == \"0\" or field.startswith((\"'=\", \"'+\", \"'-\", \"'@\"))), \"label escaping\")\n") + "        profiles[row[\"profile\"]] = n, bool(int(row[\"variable\"]))\n    require(len(profiles) == count and sum(size - n for n, _ in profiles.values()) == inp[\"missing\"],\n            \"profile count or missing measurements\")\n    members, coverage = defaultdict(list), {}\n    for row in rows(bundle, \"program_genes.tsv\"):\n        p, g = row[\"program\"], row[\"gene\"]\n        require(p and g and g not in members[p] and not p.lstrip().startswith((\"=\", \"+\", \"-\", \"@\")), \"program definition\")\n        members[p].append(g)\n        state = (row[\"in_matrix\"], row[\"profiles_measured\"], row[\"profiles_missing\"])\n        require(coverage.setdefault(g, state) == state, \"inconsistent gene coverage\")\n    require(len(members) == cfg[\"programs_exported\"] and len(coverage) == cfg[\"program_genes\"]\n            and 1 <= len(members) <= cfg[\"programs_total\"] == 85, \"program or gene count\")\n    expected, measured, absent, seen = {}, Counter(), Counter(), set()\n    for row in rows(bundle, \"midranks.tsv\"):\n        pid = row.pop(\"profile\")\n        require(pid in profiles and pid not in seen and row.keys() == coverage.keys(), \"midrank table\")\n        seen.add(pid)\n        n, variable = profiles[pid]\n        ranks = {}\n        for g, value in row.items():\n            if value == \"Absent\":\n                absent[g] += 1\n            elif value != \"Missing\":\n                r = float(value)\n                require(1 <= r <= n and (2*r).is_integer() and (variable or 2*r == n+1), \"midrank range\")\n                ranks[g] = (2*r - 1 - n) / max(1, n-1)\n                measured[g] += 1\n        require(len(ranks) <= n, \"measured gene count\")\n        for program, genes in members.items():\n            values = [ranks[g] for g in genes if g in ranks]\n            missing = sum(row[g] == \"Missing\" for g in genes)\n            k, m = len(values), len(genes)\n            score = math.fsum(values)/k if n >= 100 and variable and 5*k >= 4*m else None\n            expected[pid, program] = score, k, m, m-k-missing, missing\n    require(seen == profiles.keys(), \"missing profile\")\n    for g, state in coverage.items():\n        valid = (absent[g] == count and state == (\"0\", \"0\", \"\")) or (\n            absent[g] == 0 and state == (\"1\", str(measured[g]), str(count - measured[g])))\n        require(valid, \"gene coverage\")\n    require(sum(absent[g] == 0 for g in coverage) == cfg[\"genes_in_matrix\"], \"genes present\")\n    output, scored = [], 0\n    for line, row in enumerate(rows(bundle, \"scores.tsv\"), 2):\n        key = row[\"profile\"], row[\"program\"]\n        why = \"scores.tsv line \"+str(line)\n        require(key in expected, why)\n        score, *counts = expected.pop(key)\n        require(counts == [int(row[k]) for k in (\"matched\", \"size\", \"absent_genes\", \"missing_values\")], why)\n        if score is None:\n            n, variable = profiles[key[0]]\n            k, m = counts[:2]\n            reasons = []\n            if n < 100:\n                reasons.append(f\"{n} measured genes (minimum 100)\")\n            if not variable:\n                reasons.append(\"No expression variation\")\n            if 5*k < 4*m:\n                reasons.append(f\"{k}/{m} program genes (minimum {(4*m+4)//5})\")\n            require(row[\"score\"] == \"\" and row[\"status\"] == \" · \".join(reasons), why)\n        else:\n            require(row[\"status\"] == \"Scored\" and abs(float(row[\"score\"])-score) <= 1e-12, why)\n            scored += 1\n        output.append((*key, score))\n    require(not expected and scored == cfg[\"scores\"] and len(output)-scored == cfg[\"not_scored\"], \"score totals\")\n    return output, scored\n\n\ndef main():\n    parser = argparse.ArgumentParser(description=__doc__)\n    parser.add_argument(\"bundle\", type=Path, nargs=\"?\", default=Path(\".\"))\n    parser.add_argument(\"--output\", type=Path, help=\"Optional new TSV file. Existing files are never overwritten.\")\n    args = parser.parse_args()\n    try:\n        with nullcontext(args.bundle) if args.bundle.is_dir() else zipfile.ZipFile(args.bundle) as data:\n            output, count = calculate(data)\n        if args.output:\n            with args.output.open(\"x\", newline=\"\", encoding=\"utf-8\") as fp:\n                writer = csv.writer(fp, delimiter=\"\\t\", lineterminator=\"\\n\")\n                writer.writerow((\"profile\", \"program\", \"recalculated_score\"))\n                writer.writerows(output)\n    except Invalid as err:\n        print(\"FAIL\", err, file=sys.stderr)\n        return 1\n    except (OSError, KeyError, ValueError, TypeError, OverflowError, RuntimeError, csv.Error, zipfile.BadZipFile):\n        print(\"FAIL Check the input files and use a new output path.\", file=sys.stderr)\n        return 1\n    print(\"PASS\", count, \"scores recalculated and\", len(output)-count, \"unscored rows checked from exported ranks\")\n    return 0\n\n\nif __name__ == \"__main__\":\n    sys.exit(main())\n");
        const url = URL.createObjectURL(zip.finish()),
          link = document.createElement('a');
        link.href = url;
        link.download = numbered ? 'HiMOHub_numbered_scores.zip' : 'HiMOHub_program_scores.zip';
        setTimeout(() => URL.revokeObjectURL(url), 30000);
        link.click();
        stop();
      }
      function receive({
        data: d
      }) {
        if (d.cmd !== 'ranks277' || d.id !== id) return;
        if (checkbox.checked !== numbered) {
          stop();
          return;
        }
        if (stored !== o || !button.isConnected || worker !== w || active !== 'program') {
          stop();
          return;
        }
        try {
          if (d.failed || d.start !== j) throw Error();
          if (!j) begin(d);
          append(d);
          if (j < N) next();else finish();
        } catch {
          fail();
        }
      }
      stop277 = stop;
      button.textContent = 'Cancel ZIP';
      w.addEventListener('message', receive);
      w.addEventListener('error', fail);
      try {
        next();
      } catch {
        fail();
      }
    };
    return rows => {
      const scope = rows.map(r => r.k).join(',');
      if (scope !== keys) {
        stop277?.();
        status.textContent = '';
      }
      keys = scope;
      selected = rows;
      button.disabled = !rows.length;
      if (!stop277) showMode();
    };
  }
  function heat(body) {
    const o = stored;
    const state = programState99 ??= {
      filter: '',
      only: false,
      page: 0
    };
    const isCluster = o.kind === 'cluster',
      unit = isCluster ? 'Cluster' : 'Sample';
    const pageSize = 24;
    const sets = new Map(window.sets47.map(r => [r.name, r]));
    const programData = o.scores.map((s, k) => {
      const values = s.values.filter(Number.isFinite),
        set = sets.get(s.name);
      return {
        ...s,
        k,
        genes: set.genes,
        terms: [s.name, s.theme, ...set.genes].join('\n').toLowerCase(),
        n: values.length,
        avg: values.length ? values.reduce((a, b) => a + b, 0) / values.length : -2
      };
    }).sort((a, b) => b.avg - a.avg);
    const available = programData.some(r => r.n);
    const canCompare = available && !isCluster && !assigned && o.annotation && choice69(o.annotation).first;
    const reason = (r, j) => scoreReason180(o, r, j);
    body.innerHTML = box('RNA programs', (canCompare ? '<button id="compare99">Compare programs</button>' : '') + '<button id="genesDL47">Program genes TSV</button><button id="scoreDL47">Scores TSV</button>') + '<div class="bar30 controls99"><input id="filter47" type="search" placeholder="Program, theme or gene" aria-label="Filter programs"><label class="covered69"><input type="checkbox" id="coveredOnly69"> Scored only</label>' + '<span id="covered47" role="status"></span><span class="legend99">−1 <i class="gradient47"></i> +1</span></div>' + '<div id="scope99"></div><div id="members99" hidden></div><div id="heat47" class="scroll30"></div>';
    const filter = $('#filter47'),
      only = $('#coveredOnly69'),
      matrix = $('#heat47'),
      panel = $('#members99');
    const byId = new Map(programData.map(r => [r.k, r]));
    let visible = [],
      prior = null,
      picked = '';
    body.firstElementChild.classList.add('heading99');
    filter.value = state.filter;
    only.checked = state.only;
    if (canCompare) $('#compare99').onclick = () => {
      state.target = picked || (visible.length === 1 ? visible[0].name : '');
      programView99 = true;
      choose('compare');
      $('#content47').scrollIntoView({
        block: 'start'
      });
    };
    const status = $('#covered47');
    const namesButton = $('#genesDL47'),
      scoresButton = $('#scoreDL47');
    const update277 = bundle277(o, scoresButton);
    namesButton.onclick = () => saveRows('HiMOHub_program_genes', visible.flatMap(r => r.genes.map(g => ({
      program: r.name,
      theme: r.theme,
      gene: g
    }))));
    const refresh285 = scoreFiles285(o, scoresButton, () => visible, () => saveRows('HiMOHub_programs', visible.flatMap(r => r.values.map((v, j) => ({
      program: r.name,
      sample: o.samples[j],
      score: v,
      matched: r.coverage[j],
      size: r.total,
      status: reason(r, j),
      measured_genes: o.observed[j],
      group: o.annotation?.rows[j]?.group ?? ''
    })))));
    const startPage = () => state.page * pageSize;
    const routes = $('#scope99');
    function dismiss(restore) {
      picked = '';
      memberHandler99 = null;
      panel.hidden = true;
      panel.replaceChildren();
      matrix.querySelector('.picked99')?.classList.remove('picked99');
      if (restore && prior?.isConnected) prior.focus();
    }
    function inspect(k, j, trigger) {
      const r = byId.get(k);
      if (!r || j < 0 || j >= o.samples.length) return;
      if (trigger) prior = trigger;
      matrix.querySelector('.picked99')?.classList.remove('picked99');
      matrix.querySelector('button[data-k="' + k + '"][data-j="' + j + '"]')?.classList.add('picked99');
      const score = r.values[j],
        sample = o.samples[j],
        group = o.annotation?.rows[j]?.group;
      picked = r.name;
      panel.hidden = false;
      panel.innerHTML = '<div class="bar30"><h3>' + e(r.name) + '</h3><button id="close99">Close</button></div>' + '<div class="bar30"><label class="profile99">' + unit + ' <select id="profile99">' + o.samples.map((t, i) => '<option value="' + i + '">' + e(t) + '</option>').join('') + '</select></label>' + (group ? '<strong>' + e(group) + '</strong>' : '') + '<button id="traceDL99" disabled>Gene values TSV</button></div>' + '<div class="status99" role="status">' + (Number.isFinite(score) ? '<b>Score ' + e(disp(score)) + '</b> · ' + r.coverage[j] + '/' + r.total + ' program genes · ' + fmt(o.observed[j]) + ' measured genes' : '<b>Not scored</b> · ' + e(reason(r, j))) + '</div>' + '<div id="genes99" aria-live="polite">Reading gene values…</div>' + public99(r.name);
      const select = $('#profile99');
      select.value = String(j);
      numberMember285($('#omit280').checked);
      select.onchange = () => {
        const next = Number(select.value);
        if (Math.floor(next / pageSize) !== state.page) {
          state.page = Math.floor(next / pageSize);
          draw();
          prior = matrix.querySelector('button[data-k="' + k + '"][data-j="' + next + '"]');
        }
        inspect(k, next);
      };
      $('#close99').onclick = () => dismiss(true);
      panel.onkeydown = ev => {
        if (ev.key === 'Escape') {
          ev.preventDefault();
          dismiss(true);
        }
      };
      const request = ++request99;
      memberHandler99 = d => {
        if (d.request !== request || d.k !== k || d.j !== j) return;
        const host = $('#genes99');
        if (d.error) {
          host.textContent = d.error;
          return;
        }
        const members = d.members.sort((x, y) => (y.centered_rank ?? -2) - (x.centered_rank ?? -2));
        const measured = members.filter(g => Number.isFinite(g.value));
        const notFound = members.filter(g => g.measured === 'Not in matrix');
        const noValue = members.filter(g => g.measured === 'Missing value');
        const missing = (title, list) => list.length ? '<details><summary>' + title + ' (' + list.length + ')</summary>' + e(list.map(x => x.gene).join(', ')) + '</details>' : '';
        host.innerHTML = (measured.length ? '<div class="scroll30 ranked99"><table class="grid30"><thead><tr><th>Gene</th><th>' + e(o.unit) + '</th><th>Centered rank</th></tr></thead><tbody>' + measured.map(g => '<tr><th>' + e(g.gene) + '</th><td>' + e(disp(g.value)) + '</td><td>' + e(disp(g.centered_rank)) + '</td></tr>').join('') + '</tbody></table></div>' : '') + missing('Missing value', noValue) + missing('Not in matrix', notFound);
        const button = $('#traceDL99');
        button.disabled = false;
        if (trigger) panel.scrollIntoView({
          block: 'nearest'
        });
        button.onclick = () => {
          if (!button.isConnected || stored !== o || $('#profile99') !== select || +select.value !== j) return;
          if ($('#omit280').checked) return memberFile285(o, r, j, members);
          saveRows('HiMOHub_program_profile', members.map(g => ({
            program: r.name,
            sample,
            group: group ?? '',
            gene: g.gene,
            measurement: g.measured,
            unit: o.unit,
            value: g.value,
            centered_rank: g.centered_rank,
            score,
            matched: r.coverage[j],
            size: r.total,
            measured_genes: o.observed[j],
            status: reason(r, j)
          })));
        };
      };
      worker.postMessage({
        cmd: 'members99',
        k,
        j,
        request
      });
      select.focus({
        preventScroll: true
      });
      if (trigger) panel.scrollIntoView({
        block: 'nearest'
      });
    }
    function draw() {
      dismiss(false);
      const q = filter.value.trim().toLowerCase();
      state.filter = filter.value;
      state.only = only.checked;
      visible = programData.filter(r => (!state.only || r.n) && r.terms.includes(q));
      const scored = visible.filter(r => r.n > 0).length;
      const n = visible.length;
      status.textContent = n + ' of ' + o.scores.length + ' programs · ' + scored + ' scored';
      scoresButton.disabled = namesButton.disabled = !n;
      update277(visible);
      refresh285();
      if (canCompare) $('#compare99').disabled = !scored;
      namesButton.title = 'Genes for all ' + n + ' displayed programs';
      if (!n) {
        routes.replaceChildren();
        matrix.innerHTML = '<p id="empty99">No matching programs. <button id="reset99">Clear filters</button></p>';
        $('#reset99').onclick = () => {
          filter.value = '';
          only.checked = false;
          draw();
          filter.focus();
        };
        return;
      }
      const pages = Math.ceil(o.samples.length / pageSize);
      const start = startPage(),
        end = Math.min(start + pageSize, o.samples.length);
      routes.innerHTML = (pages > 1 ? '<label>' + unit + 's <select id="page99">' + Array.from({
        length: pages
      }, (_, page) => '<option value="' + page + '">' + (page * pageSize + 1) + '–' + Math.min((page + 1) * pageSize, o.samples.length) + '</option>').join('') + '</select> of ' + o.samples.length + '</label>' : '') + (!scored && o.observed.every(x => x < 100) ? '<span>At least 100 measured genes per profile required.</span>' : !scored && o.flat99?.every(Boolean) ? '<span>Expression is constant within each profile.</span>' : !scored ? '<span>Select a score to check gene coverage.</span>' : '');
      if (pages > 1) {
        const picker = $('#page99');
        picker.value = String(state.page);
        picker.onchange = () => {
          state.page = Number(picker.value);
          draw();
          $('#page99').focus({
            preventScroll: true
          });
        };
      }
      matrix.innerHTML = '<table aria-label="RNA program scores"><thead><tr><th scope="col">Program</th>' + o.samples.slice(start, end).map(x => '<th scope="col" title="' + e(x) + '">' + e(tip30(x, 13)) + '</th>').join('') + '</tr></thead><tbody>' + visible.map(r => '<tr><th scope="row"><button class="program99" data-k="' + r.k + '" aria-label="' + e('Inspect ' + r.name) + '">' + e(r.name) + '</button></th>' + r.values.slice(start, end).map((v, i) => {
        const j = start + i,
          c = v == null ? '#edf2f7' : HimoPalette.mix('#ffffff', v < 0 ? '#276D9F' : '#E05F48', Math.abs(v));
        const label = o.samples[j] + ' · ' + r.name + ' · ' + (v == null ? reason(r, j) : disp(v) + ' · ' + r.coverage[j] + '/' + r.total + ' genes');
        return '<td style="background:' + c + ';color:' + (v < -.72 ? 'white' : '#091528') + '"><button class="score99" data-k="' + r.k + '" data-j="' + j + '" aria-label="' + e(label) + '" title="' + e(label) + '">' + (v == null ? '—' : v.toFixed(2)) + '</button></td>';
      }).join('') + '</tr>').join('') + '</tbody></table>';
      matrix.scrollTop = matrix.scrollLeft = 0;
    }
    matrix.onclick = ev => {
      const b = ev.target.closest('button[data-k]');
      if (b) inspect(Number(b.dataset.k), Number(b.dataset.j ?? startPage()), b);
    };
    only.onchange = filter.oninput = draw;
    draw();
  }
  function qc(body) {
    const o = stored,
      p = o.pca;
    const names = o.annotation?.rows.map(r => r.group) || o.samples.map(() => ''),
      levels = [...new Set(names)],
      colors = HimoPalette.forLabels(levels);
    const rows = o.samples.map((sample, j) => ({
      sample,
      group: names[j],
      observed: o.observed[j],
      pc1: p?.points[j][0],
      pc2: p?.points[j][1]
    }));
    body.innerHTML = '<div class="twocol44"><div id="sampleTable47"></div><div id="pca47"></div></div>';
    pages30($('#sampleTable47'), rows, {
      sample: 'Profile',
      ...(o.annotation ? {
        group: 'Group'
      } : {}),
      observed: 'Measured',
      ...(p ? {
        pc1: 'PC1',
        pc2: 'PC2'
      } : {})
    }, {}, 'HiMOHub_profiles', 10);
    if (!p) {
      $('#pca47').textContent = 'PCA needs three profiles and two stable dimensions.';
      return;
    }
    const axis = (k, left, w) => {
      const x = p.points.map(v => v[k]),
        lo = Math.min(...x),
        hi = Math.max(...x),
        pad = (hi - lo) * .08 || .1;
      return [v => left + w * (v - lo + pad) / (hi - lo + 2 * pad), Array.from({
        length: 5
      }, (_, i) => lo - pad + i * (hi - lo + 2 * pad) / 4)];
    };
    const [X, xs] = axis(0, 82, 432),
      [Y, ys] = axis(1, 310, -280);
    let s = '';
    for (const v of xs) s += line30(X(v), 30, X(v), 310, '#dce6ef') + tx30(X(v), 332, +v.toPrecision(3), 'middle');
    for (const v of ys) s += line30(82, Y(v), 514, Y(v), '#dce6ef') + tx30(72, Y(v) + 4, +v.toPrecision(3), 'end');
    s += tx30(300, 359, 'PC1 (' + p.pct[0].toFixed(1) + '%)', 'middle') + tx30(17, 168, 'PC2 (' + p.pct[1].toFixed(1) + '%)', 'middle', 'transform="rotate(-90 17 168)"');
    rows.forEach(r => {
      s += '<circle cx="' + X(r.pc1) + '" cy="' + Y(r.pc2) + '" r="5.5" fill="' + colors[levels.indexOf(r.group)] + '" fill-opacity=".87"><title>' + e(r.sample + ' · ' + r.group) + '</title></circle>';
    });
    $('#pca47').innerHTML = '<h3>PCA · ' + fmt(p.used) + ' features</h3>' + levels.map((t, i) => t ? '<span class="pkey47"><i class="dot47" style="background:' + colors[i] + '"></i>' + e(t) + '</span>' : '').join('') + '<div id="scatter47"></div>';
    plot30($('#scatter47'), svg30(554, 365, s + window.plotFrame61.svg(82, 30, 432, 280)), 'HiMOHub_PCA');
  }
  function compare(body) {
    const o = stored,
      meta = o.annotation,
      levels = [...new Set((meta?.rows || []).map(r => r.group))];
    const csv = t => '"' + t.replaceAll('"', '""') + '"';
    body.innerHTML = '<div id="setup47"></div><details class="manual47" ' + (!meta || levels.length < 2 ? 'open' : '') + '><summary>Assign sample groups</summary><label>Paste a group table or edit the template. Remove the donor column for independent samples without donor codes.<textarea spellcheck="false" id="text47" rows="7" maxlength="1048576"></textarea></label><button id="apply47">Apply groups</button></details><div id="msg47" role="status"></div><div id="test47"></div>';
    const edit = $('#text47');
    if (!meta) {
      edit.parentElement.insertAdjacentHTML('beforebegin', '<button id="blankGroups50" type="button">Download group template</button>');
      $('#blankGroups50').onclick = () => template69(o.samples);
    }
    edit.value = assigned || meta?.edit312 || 'sample,group' + (meta?.donors ? ',' + (meta.donor_column || 'donor') : '') + '\n' + o.samples.map((s, i) => csv(s) + ',' + csv(meta?.rows[i].group || '') + (meta?.donors ? ',' + csv(meta.rows[i].donor) : '')).join('\n');
    function changed69() {
      programView99 = false;
      assigned = edit.value;
      ++ticket;
      model = null;
      leave268.releaseResult();
      source239?.caption266();
      selected = null;
      $('#test47').replaceChildren();
      $('#setup47').replaceChildren();
      $('#msg47').textContent = 'Apply the edited groups to compare.';
      edit.closest('details').open = true;
    }
    leave268.watch(edit);
    edit.oninput = changed69;
    $('#apply47').onclick = () => {
      worker.postMessage({
        cmd: 'groups',
        labels: edit.value,
        ticket: ++ticket
      });
    };
    if (assigned) {
      changed69();
      return;
    }
    if (levels.length < 2) {
      if (meta) $('#msg47').textContent = 'At least two groups are needed.';
      return;
    }
    $('#setup47').innerHTML = '<div class="bar30">' + sel('left47', 'Group 1', opts(levels)) + '<button id="swap47" aria-label="Swap groups">⇄</button>' + sel('right47', 'Group 2', opts(levels)) + '<button class="primary" id="cmp47">Compare</button></div>';
    const a = $('[name=left47]'),
      b = $('[name=right47]');
    selected = selected || meta?.restored319?.slice() || choice69(meta).first || [levels[0], levels[1]];
    function calc() {
      a.value = selected[0];
      b.value = selected[1];
      $('#test47').replaceChildren();
      if (model) return result();
      $('#msg47').textContent = 'Computing group differences…';
      $('#cmp47').disabled = true;
      worker.postMessage({
        cmd: 'diff',
        plan323: true,
        audit317: true,
        pack218: true,
        ticket: ++ticket,
        a: a.value,
        b: b.value
      });
    }
    a.onchange = b.onchange = ev => {
      ++ticket;
      if (a.value === b.value) selected.reverse();else selected = [a.value, b.value];
      a.value = selected[0];
      b.value = selected[1];
      model = null;
      leave268.releaseResult();
      source239?.caption266();
      $('#cmp47').disabled = false;
      $('#test47').replaceChildren();
      $('#msg47').replaceChildren();
    };
    function eligibility69() {
      const groups = choice69({
        donors: meta.donors,
        rows: meta.rows.filter(row => selected.includes(row.group))
      });
      $('#cmp47').disabled = !groups.first;
      if (!groups.first) $('#msg47').textContent = groups.test;
      return !!groups.first;
    }
    const switchGroup = a.onchange;
    a.onchange = b.onchange = ev => {
      switchGroup(ev);
      eligibility69();
    };
    $('#swap47').onclick = () => {
      selected.reverse();
      model = null;
      leave268.releaseResult();
      source239?.caption266();
      a.value = selected[0];
      b.value = selected[1];
      if (eligibility69()) calc();
    };
    a.value = selected[0];
    b.value = selected[1];
    $('#cmp47').onclick = calc;
    if (eligibility69()) calc();
  }
  function scoreReason180(o, r, j) {
    if (Number.isFinite(r.values[j])) return 'Scored';
    const why = [];
    if (o.observed[j] < 100) why.push(fmt(o.observed[j]) + ' measured genes (minimum 100)');
    if (o.flat99?.[j]) why.push('No expression variation');
    if (r.coverage[j] * 5 < r.total * 4) why.push(r.coverage[j] + '/' + r.total + ' program genes (minimum ' + Math.ceil(.8 * r.total) + ')');
    return why.join(' · ') || 'Not scored';
  }
  let request180 = 0;
  function trace180(data, meta, m, groups, program, r, d) {
    const units = [d.first, d.second],
      counts = [0, 0],
      observations = [0, 0],
      means = [[], []],
      perColumn = [];
    const valid = Number.isFinite;
    for (const [arm, indices] of [m.one, m.two].entries()) {
      for (const [i, columns] of indices.entries()) {
        const avg = units[arm][i],
          usable = valid(avg) && (!m.paired || valid(units[1 - arm][i]));
        if (usable) {
          means[arm].push(avg);
          counts[arm]++;
        }
        for (const j of columns) {
          const available = usable && valid(d.values[j]);
          if (available) observations[arm]++;
          perColumn[j] = {
            avg,
            available,
            order: m.paired ? i * 2 + arm : arm * data.samples.length + i
          };
        }
      }
    }
    const mean = arr => arr.reduce((a, b) => a + b, 0) / arr.length;
    if (counts[0] !== r.na || counts[1] !== r.nb || observations[0] !== (r.samples_a ?? r.na) || observations[1] !== (r.samples_b ?? r.nb) || !r.code && (mean(means[0]) !== r.a || mean(means[1]) !== r.b)) throw Error('Sample counts or means do not match this row. Run the comparison again.');
    const score = program ? data.scores[d.index] : null;
    return meta.rows.map(({
      sample,
      group,
      donor
    }, j) => {
      const part = perColumn[j],
        value = d.values[j];
      const measurement = valid(value) ? '' : program ? scoreReason180(data, score, j) : 'Missing value';
      const arm = groups.indexOf(group) + 1;
      const state = !arm ? 'Outside comparison' : !part ? 'Unmatched donor' : measurement ? program ? 'Score unavailable' : 'Missing value' : !part.available ? program ? 'No score in paired group' : 'Missing paired value' : r.code ? 'Available · no test' : 'Included';
      return {
        sample,
        group,
        arm,
        donor: meta.donors ? donor : '',
        value,
        measurement,
        mean: part?.avg,
        order: part?.order ?? (arm ? 1e6 : 2e6) + j,
        state,
        available: !!part?.available,
        in_design: !!part,
        used: !!part?.available && !r.code,
        covered: score?.coverage[j],
        total: score?.total
      };
    }).sort((a, b) => a.order - b.order);
  }
  function open180(root, r, m, program, untested) {
    const w = worker,
      data = stored,
      meta = data.annotation,
      groups = selected.slice();
    const request = ++request180;
    const index = program ? data.scores.findIndex(s => s.name === r.feature) : data.genes.indexOf(r.feature);
    const dialog = document.createElement('dialog');
    dialog.id = 'profile180';
    dialog.setAttribute('aria-labelledby', 'heading180');
    dialog.innerHTML = '<header><h3 id="heading180">' + e(r.feature) + ' · Sample details</h3><button type="button" autofocus>Close</button></header><div class="body180" role="status">Checking samples…</div>';
    const body = dialog.lastElementChild;
    const valueUnit = program ? 'Program score' : data.unit;
    const measured = m.paired ? r.na + ' of ' + m.n1 + ' donor pairs' : r.na + ' of ' + m.n1 + ' vs ' + r.nb + ' of ' + m.n2 + (m.donors ? ' donors' : ' samples');
    function render(rows) {
      const available = rows.filter(x => x.available).length;
      const yes = untested ? 'Available' : 'Included',
        no = untested ? 'Unavailable' : 'Excluded';
      body.removeAttribute('role');
      body.innerHTML = '<p>' + e(groups.join(' − ')) + ' · ' + e(measured) + (untested ? ' available · <b>Not tested</b> · ' + e(untested) : ' used') + '</p>' + '<div class="tools180"><select aria-label="Sample status"><option value="all">All samples (' + rows.length + ')</option><option value="yes">' + yes + ' (' + available + ')</option><option value="no">' + no + ' (' + (rows.length - available) + ')</option></select>' + '<input type="search" aria-label="Filter sample details" placeholder="Sample, group or donor" autocomplete="off" spellcheck="false"><button type="button">All samples TSV ↓</button></div>' + '<div class="list180"></div><footer><span role="status"></span><div></div></footer>';
      const [filter, query, save] = body.querySelector('.tools180').children;
      const list = body.querySelector('.list180'),
        [status, nav] = body.querySelector('footer').children;
      const headers = ['Sample', 'Group', ...(m.donors ? ['Donor'] : []), valueUnit, ...(m.donors ? ['Donor mean'] : []), 'Status'];
      const number = x => Number.isFinite(x) ? e(disp(x)) : '—';
      let page = 0,
        filtered = rows;
      function show() {
        const first = page * 10;
        const row = x => {
          const values = [e(x.sample), e(x.group), ...(m.donors ? [e(x.donor)] : []), number(x.value), ...(m.donors ? [number(x.mean)] : []), '<span class="' + (x.available ? 'used180' : 'loss180') + '">' + e(x.state) + '</span>' + (program && x.measurement ? '<div>' + e(x.measurement) + '</div>' : '')];
          return '<tr>' + values.map((v, i) => '<td data-name="' + e(headers[i]) + '">' + v + '</td>').join('') + '</tr>';
        };
        list.innerHTML = filtered.length ? '<table class="grid30"><thead><tr>' + headers.map(h => '<th scope="col">' + e(h) + '</th>').join('') + '</tr></thead><tbody>' + filtered.slice(first, first + 10).map(row).join('') + '</tbody></table>' : 'No matching samples.';
        list.scrollTop = 0;
        status.textContent = filtered.length ? first + 1 + '–' + Math.min(first + 10, filtered.length) + ' of ' + filtered.length : '0 samples';
        nav.innerHTML = pager30(filtered.length, page, 10);
        for (const b of nav.querySelectorAll('[data-page]')) b.onclick = () => {
          page = Number(b.dataset.page);
          show();
        };
      }
      filter.onchange = query.oninput = () => {
        const q = query.value.trim().toLowerCase();
        filtered = rows.filter(x => (filter.value === 'all' || x.available === (filter.value === 'yes')) && (!q || [x.sample, x.group, x.donor, x.state, x.measurement].some(v => v.toLowerCase().includes(q))));
        page = 0;
        show();
      };
      save.onclick = () => saveRows('HiMOHub_sample_details', rows.map(x => ({
        family: program ? 'program' : 'feature',
        name: r.feature,
        sample: x.sample,
        group: x.group,
        donor: x.donor,
        group_1: groups[0],
        group_2: groups[1],
        arm: x.arm || '',
        test: m.paired ? 'paired t' : 'Welch t',
        design_1: m.n1,
        design_2: m.n2,
        available_1: r.na,
        available_2: r.nb,
        test_status: untested || 'Tested',
        in_design: x.in_design,
        available: x.available,
        in_test: x.used,
        unit: valueUnit,
        value: x.value,
        donor_mean: m.donors ? x.mean : null,
        program_genes_measured: x.covered,
        program_genes_total: x.total,
        status: x.state,
        missing_reason: x.measurement
      })));
      show();
    }
    function stop() {
      w.removeEventListener('message', receive);
      clearTimeout(wait);
    }
    function receive({
      data: d
    }) {
      if (d.cmd !== 'profile180' || d.request !== request) return;
      stop();
      if (!dialog.isConnected || !dialog.open || w !== worker || d.ticket !== ticket || d.index !== index || d.program !== program) return;
      try {
        if (d.error) throw Error(d.error);
        render(trace180(data, meta, m, groups, program, r, d));
      } catch (err) {
        body.textContent = err.message;
      }
    }
    const wait = setTimeout(() => {
      stop();
      body.textContent = 'Sample details are unavailable. Reload the workspace to retry.';
    }, 10000);
    w.addEventListener('message', receive);
    dialog.onclose = () => {
      stop();
      dialog.remove();
    };
    dialog.querySelector('header button').onclick = () => dialog.close();
    root.append(dialog);
    dialog.showModal();
    w.postMessage({
      cmd: 'profile180',
      request,
      ticket,
      index,
      program
    });
  }
  function summary176(rows, omitted, m) {
    const samples_a = m.one.reduce((n, x) => n + x.length, 0),
      samples_b = m.two.reduce((n, x) => n + x.length, 0);
    let first = m.n1,
      second = m.n2,
      reduced = 0,
      fewerSamples = 0,
      low = 0,
      flat = 0;
    for (const r of rows) {
      if (r.na < m.n1 || r.nb < m.n2) reduced++;
      if ((r.samples_a ?? r.na) < samples_a || (r.samples_b ?? r.nb) < samples_b) fewerSamples++;
      first = Math.min(first, r.na);
      second = Math.min(second, r.nb);
    }
    for (let k = 0; k < omitted.length; k += 5) {
      if (omitted[k] === 1) low++;
      if (omitted[k] === 2) flat++;
    }
    return {
      unit: m.paired ? 'paired donors' : m.donors ? 'donors' : 'samples',
      tested: rows.length,
      with_fewer_units: reduced,
      design_samples_1: samples_a,
      design_samples_2: samples_b,
      with_fewer_samples: fewerSamples,
      minimum_tested_n1: rows.length ? first : null,
      minimum_tested_n2: rows.length ? second : null,
      untested_too_few: low,
      untested_variance_or_df: flat
    };
  }
  // Status masks: 1 and 2 mark the available rows. Only design members enter denominators.
  function overlap189(m, groups, picks, traces) {
    const [left, right] = traces;
    const invalid = () => {
      throw Error('The two rows do not match this comparison. Run it again.');
    };
    if (left.length !== right.length) invalid();
    const design = [],
      outside = [],
      units = [],
      byArm = [new Map(), new Map()];
    for (let j = 0; j < left.length; j++) {
      const a = left[j],
        b = right[j];
      if (a.sample !== b.sample || a.arm !== b.arm || a.group !== b.group || a.donor !== b.donor || a.in_design !== b.in_design) invalid();
      const row = {
        a,
        b,
        id: a.sample,
        group: a.group,
        arm: a.arm,
        mask: Number(a.available) + 2 * Number(b.available)
      };
      if (!a.in_design) {
        outside.push(row);
        continue;
      }
      if (!a.arm) invalid();
      design.push(row);
      const map = byArm[m.paired ? 0 : a.arm - 1],
        id = m.donors ? a.donor : a.sample;
      if (!map.has(id)) {
        const unit = {
          id,
          group: m.paired ? 'Paired' : a.group,
          arm: m.paired ? 0 : a.arm,
          flags: [0, 0],
          mask: 0
        };
        map.set(id, unit);
        units.push(unit);
      }
      const unit = row.unit = map.get(id);
      unit.flags[a.arm - 1] |= row.mask;
      unit.mask |= row.mask;
    }
    if (m.paired && units.some(u => u.flags[0] !== u.flags[1])) invalid();
    const tally = set => [0, 1, 2, 3].map(mask => set.filter(x => x.mask === mask).length);
    const counts = byArm.slice(0, m.paired ? 1 : 2).map((map, i) => {
      const rows = [...map.values()],
        bins = tally(rows);
      if (map.size !== (i ? m.n2 : m.n1) || picks.some(({
        r
      }, k) => (i ? r.nb : r.na) !== bins[k + 1] + bins[3])) invalid();
      return {
        label: m.paired ? 'Donor pairs' : groups[i],
        n: map.size,
        bins
      };
    });
    return {
      units,
      design,
      outside,
      counts,
      tally
    };
  }
  function attach189(root, menu, state, m, program, reason) {
    const toggle = document.createElement('button'),
      line = document.createElement('div');
    toggle.type = 'button';
    toggle.className = 'pick189';
    line.className = 'selection189';
    line.setAttribute('aria-live', 'polite');
    menu.append(toggle, line);
    const list = state.items;
    let boxes = [];
    const match = (item, r) => item.program === program && item.r.feature === r.feature;
    const open = () => inspect189(root, m, list.slice());
    function refresh() {
      toggle.textContent = state.active ? 'Cancel selection' : 'Sample overlap';
      toggle.setAttribute('aria-pressed', String(state.active));
      line.hidden = !state.active;
      if (state.active) {
        line.innerHTML = list.map(({
          r
        }, i) => '<button type="button" aria-label="Remove ' + e(r.feature) + '">' + (i + 1) + ' · ' + e(r.feature) + ' ×</button>').join('');
        [...line.children].forEach((el, i) => el.onclick = () => {
          list.splice(i, 1);
          refresh();
        });
        if (list.length < 2) line.append(list.length ? 'Select one more row' : 'Select two rows, including across pages');else {
          const view = document.createElement('button');
          view.type = 'button';
          view.className = 'primary';
          view.textContent = 'View overlap';
          view.onclick = open;
          line.append(view);
        }
      } else line.replaceChildren();
      for (const {
        box,
        r
      } of boxes) {
        box.hidden = !state.active;
        box.checked = list.some(item => match(item, r));
        box.disabled = !box.checked && list.length === 2;
      }
    }
    toggle.onclick = () => {
      state.active = !state.active;
      list.length = 0;
      refresh();
    };
    return (out, visible) => {
      boxes = [...out.querySelectorAll('.sample180')].map((button, i) => {
        const box = document.createElement('input'),
          r = visible[i];
        box.type = 'checkbox';
        box.className = 'choice189';
        box.setAttribute('aria-label', 'Select ' + r.feature + ' for sample overlap');
        box.onchange = () => {
          const ix = list.findIndex(item => match(item, r));
          if (box.checked && ix < 0 && list.length < 2) list.push({
            r,
            program,
            reason: r.code ? reason(r) : ''
          });
          if (!box.checked && ix >= 0) list.splice(ix, 1);
          refresh();
          if (list.length === 2) open();
        };
        button.before(box);
        return {
          box,
          r
        };
      });
      refresh();
    };
  }
  function inspect189(root, m, picks) {
    const w = worker,
      seq = ticket,
      data = stored,
      meta = data.annotation,
      groups = selected.slice();
    const dialog = document.createElement('dialog');
    dialog.id = 'profile180';
    dialog.className = 'overlap189';
    dialog.setAttribute('aria-labelledby', 'heading189');
    dialog.innerHTML = '<header><h3 id="heading189">Sample overlap</h3><button type="button" autofocus>Close</button></header><div class="body180" role="status">Checking rows…</div>';
    const body = dialog.lastElementChild,
      traces = [],
      requests = new Map();
    for (const [i, {
      r,
      program
    }] of picks.entries()) {
      const index = program ? data.scores.findIndex(s => s.name === r.feature) : data.genes.indexOf(r.feature);
      requests.set(++request180, {
        i,
        index,
        program
      });
    }
    function stop() {
      clearTimeout(timer);
      w.removeEventListener('message', receive);
    }
    function receive({
      data: d
    }) {
      if (d.cmd !== 'profile180' || !requests.has(d.request)) return;
      const {
        i,
        index,
        program
      } = requests.get(d.request);
      requests.delete(d.request);
      if (!dialog.isConnected || !dialog.open) {
        stop();
        return;
      }
      try {
        if (w !== worker || d.ticket !== seq || seq !== ticket || d.index !== index || d.program !== program) throw Error('Run the current comparison again.');
        if (d.error) throw Error(d.error);
        traces[i] = trace180(data, meta, m, groups, program, picks[i].r, d);
        if (!requests.size) {
          stop();
          render189(body, m, groups, picks, overlap189(m, groups, picks, traces));
        }
      } catch (err) {
        stop();
        body.textContent = err.message;
      }
    }
    const timer = setTimeout(() => {
      stop();
      body.textContent = 'Rows unavailable. Reload the workspace to retry.';
    }, 10000);
    w.addEventListener('message', receive);
    dialog.onclose = () => {
      stop();
      dialog.remove();
    };
    dialog.querySelector('header button').onclick = () => dialog.close();
    root.append(dialog);
    dialog.showModal();
    for (const [request, {
      index,
      program
    }] of requests) w.postMessage({
      cmd: 'profile180',
      request,
      ticket: seq,
      index,
      program
    });
  }
  // Contrast on the original processed scale. No re-normalization or inferential test.
  function effects191(m, groups, picks, sets, unit) {
    if (picks.length !== 2 || picks.some(({
      program,
      r
    }) => program || r.code || ![r.a, r.b, r.effect].every(Number.isFinite))) return null;
    const mean = xs => xs.reduce((s, v) => s + v, 0) / xs.length;
    const repeated = m.donors && [...m.one, ...m.two].some(ix => ix.length > 1);
    const names = m.paired ? 'pairs' : m.donors ? 'donors' : 'samples';
    const scopes = ['original', m.donors ? 'shared donors' : 'shared samples', ...(repeated ? ['shared samples'] : [])];
    const records = [];
    const designSamples = [m.one, m.two].map(arm => arm.reduce((s, ix) => s + ix.length, 0));
    for (const [index, {
      r
    }] of picks.entries()) {
      const key = index ? 'b' : 'a';
      for (const scope of scopes) {
        const original = scope === 'original',
          strict = scope === 'shared samples';
        // S189 gives each donor one unit object, shared across both arms for paired designs.
        const arms = [new Map(), new Map()];
        for (const row of sets.design) {
          if (!row[key].used || !original && (row.unit.mask !== 3 || strict && row.mask !== 3)) continue;
          const map = arms[row.arm - 1];
          if (!map.has(row.unit)) map.set(row.unit, []);
          map.get(row.unit).push(row[key].value);
        }
        // Even a shared column cannot contribute if the partner has no common measurement.
        if (m.paired) arms.forEach((map, k) => {
          for (const id of map.keys()) if (!arms[1 - k].has(id)) map.delete(id);
        });
        const n = arms.map(map => map.size);
        const samples = arms.map(map => [...map.values()].reduce((s, vs) => s + vs.length, 0));
        const enough = Math.min(...n) >= 3;
        const means = arms.map(map => enough ? mean([...map.values()].map(mean)) : null);
        const effect = enough ? means[0] - means[1] : null;
        if (original && (n[0] !== r.na || n[1] !== r.nb || samples[0] !== (r.samples_a ?? r.na) || samples[1] !== (r.samples_b ?? r.nb) || means[0] !== r.a || means[1] !== r.b || effect !== r.effect)) throw Error('The original effect did not match the sample trace.');
        if (enough && ![...means, effect].every(Number.isFinite)) throw Error('The group means are outside the supported numeric range.');
        records.push({
          row: index + 1,
          feature: r.feature,
          other_feature: picks[1 - index].r.feature,
          scope,
          group_1: groups[0],
          group_2: groups[1],
          unit,
          analysis_unit: m.paired ? 'donor pair' : m.donors ? 'donor' : 'sample',
          design_n1: m.n1,
          design_n2: m.n2,
          design_samples_1: designSamples[0],
          design_samples_2: designSamples[1],
          n1: n[0],
          n2: n[1],
          samples_1: samples[0],
          samples_2: samples[1],
          mean_1: means[0],
          mean_2: means[1],
          effect_1_minus_2: effect,
          change_from_original: enough ? effect - r.effect : null,
          status: original ? 'Original' : enough ? 'Descriptive' : m.paired ? 'Fewer than 3 complete pairs' : 'Fewer than 3 ' + names + ' in a group'
        });
      }
    }
    return {
      records,
      scopes,
      names,
      repeated
    };
  }
  function show191(body, m, groups, picks, sets, unit) {
    const slot = document.createElement('details');
    slot.className = 'effects191';
    let check;
    try {
      check = effects191(m, groups, picks, sets, unit);
    } catch (err) {
      const note = document.createElement('p');
      note.textContent = err.message;
      body.querySelector('.tools180').before(note);
      return;
    }
    if (!check) return;
    const {
      records,
      scopes,
      names,
      repeated
    } = check;
    const counts = (a, b) => m.paired ? String(a) : a + ' vs ' + b;
    const n = r => counts(r.n1, r.n2);
    const signed = x => x === null ? '—' : e(disp(x));
    const first = records[1],
      last = records[scopes.length - 1];
    const shared = n(first) + ' shared ' + (m.paired && first.n1 === 1 ? 'pair' : names);
    const aligned = repeated && n(first) !== n(last) ? ' · ' + n(last) + ' with matched columns' : '';
    const cell = r => '<td><b>' + signed(r.effect_1_minus_2) + '</b><br>n = ' + n(r) + '</td>';
    const labels = {
      original: 'Original',
      'shared donors': m.paired ? 'Shared pairs' : 'Shared donors',
      'shared samples': 'Shared samples'
    };
    const lines = picks.map((_, i) => '<tr><th scope="row">' + (i + 1) + '</th>' + records.filter(r => r.row === i + 1).map(cell).join('') + '</tr>');
    const low = records.some(r => r.effect_1_minus_2 === null);
    const warning = low ? '<div>— Fewer than 3 ' + (m.paired ? 'complete pairs' : names + ' in a group') + '.</div>' : '';
    const guidance = repeated ? '<div>Shared ' + names + ' retain each row’s measured samples. Shared samples use the same columns for both rows' + (m.paired ? ' and require both groups for each pair' : '') + '.</div>' : '';
    slot.innerHTML = '<summary>Effect check · ' + shared + aligned + '</summary>' + '<div>Descriptive mean difference · ' + e(groups.join(' − ')) + ' · ' + e(unit) + '</div>' + '<table><thead><tr><th>Row</th>' + scopes.map(scope => '<th>' + labels[scope] + '</th>').join('') + '</tr></thead><tbody>' + lines.join('') + '</tbody></table>' + '<div>Design · ' + counts(m.n1, m.n2) + ' ' + names + '</div>' + warning + guidance + '<button type="button">Effects TSV ↓</button>';
    slot.querySelector('button').onclick = () => saveRows('HiMOHub_shared_effects', records);
    body.querySelector('.tools180').before(slot);
    return check;
  }

  // The raw overlap can contain columns from a donor missing its partner after column matching.
  function pairs195(m, groups, sets, check) {
    if (!m.paired || !check?.repeated) return null;
    const shared = new Map();
    for (const u of sets.units) if (u.mask === 3) shared.set(u, {
      counts: [0, 0],
      partial: false
    });
    for (const row of sets.design) {
      const item = shared.get(row.unit);
      if (!item) continue;
      if (row.mask === 3) item.counts[row.arm - 1]++;else if (row.mask === 1 || row.mask === 2) item.partial = true;
    }
    let excluded = 0,
      partial = 0,
      unpaired = 0;
    const kept = [0, 0];
    for (const p of shared.values()) {
      const [a, b] = p.counts;
      p.keep = !!(a && b);
      if (!p.keep) {
        excluded++;
        unpaired += a + b;
        p.status = 'Excluded · no shared sample in ' + (!a && !b ? 'either group' : groups[a ? 1 : 0]);
      } else {
        kept[0] += a;
        kept[1] += b;
        if (p.partial) partial++;
        p.status = p.partial ? 'Eligible · fewer repeats' : 'Eligible';
      }
    }
    const rows = check.records.filter(t => t.scope === 'shared samples'),
      n = shared.size - excluded;
    if (rows.length !== 2 || rows.some(r => r.n1 !== n || r.n2 !== n || r.samples_1 !== kept[0] || r.samples_2 !== kept[1])) throw Error('Shared columns do not match the paired effect counts.');
    if (!excluded && !partial) return null;
    return {
      shared,
      excluded,
      partial,
      unpaired,
      estimated: rows.every(r => Number.isFinite(r.effect_1_minus_2))
    };
  }
  function annotate195(report, unit, mask) {
    if (!report) return {};
    const pair = report.shared.get(unit);
    return {
      shared_pair_status: pair?.status ?? (unit ? 'Not in both tests' : 'Outside design'),
      shared_columns_before_matching_1: pair?.counts[0],
      shared_columns_before_matching_2: pair?.counts[1],
      pair_has_shared_columns_in_both_groups: pair?.keep,
      eligible_shared_column: !!pair?.keep && mask === 3,
      shared_column_effect_estimated: report.estimated
    };
  }
  function specify195(report, row, detail) {
    const pair = report.shared.get(detail ? row.unit : row);
    if (!pair) return '—';
    if (!detail) return pair.status;
    return row.mask !== 3 ? 'Not shared' : pair.keep ? 'Eligible' : 'Excluded · partner missing';
  }
  function render189(body, m, groups, picks, sets) {
    const {
      units,
      design,
      outside,
      counts,
      tally
    } = sets;
    const labels = ['Neither', 'Only 1', 'Only 2', 'Both'],
      order = [3, 1, 2, 0];
    const unit = m.paired ? 'Donor pairs' : m.donors ? 'Donors' : 'Samples';
    const tested = picks.every(x => !x.r.code);
    const basis = tested ? 'Included in both tests' : 'Available for both rows';
    const matched = counts.map(x => x.bins[3] + ' of ' + x.n + (m.paired ? ' donor pairs' : ' in ' + x.label)).join(' · ');
    const rowNames = picks.map(({
      r,
      program,
      reason
    }, i) => '<div>' + (i + 1) + ' · <b>' + e(r.feature) + '</b>' + (program ? ' (program)' : '') + (reason ? ' · <strong class="loss180">Not tested</strong> · ' + e(reason) : '') + '</div>');
    const suffix = m.excluded ? ' · ' + m.excluded + ' unmatched donor' + (m.excluded === 1 ? '' : 's') + ' excluded' : '';
    const samples = m.donors ? ' · ' + tally(design)[3] + ' of ' + design.length + ' design samples in common' : '';
    body.removeAttribute('role');
    body.innerHTML = '<div class="names189">' + rowNames.join('') + '</div>' + '<p>' + e(groups.join(' − ')) + e(suffix) + '<br><b>' + basis + ' · ' + e(matched) + '</b>' + samples + '</p>' + '<table class="counts189"><thead><tr><th>' + (m.paired ? 'Unit' : unit) + '</th><th>Design</th>' + order.map(i => '<th>' + labels[i] + '</th>').join('') + '</tr></thead><tbody>' + counts.map(x => '<tr><th scope="row">' + e(x.label) + '</th><td>' + x.n + '</td>' + order.map(i => '<td>' + x.bins[i] + '</td>').join('') + '</tr>').join('') + '</tbody></table>' + '<div class="tools180"><select aria-label="Overlap level">' + (m.donors ? '<option value="units">' + unit + ' (' + units.length + ')</option>' : '') + '<option value="samples">Design samples (' + design.length + ')</option>' + (outside.length ? '<option value="outside">Outside design (' + outside.length + ')</option>' : '') + '</select>' + '<select aria-label="Overlap membership"></select><button type="button">All samples TSV ↓</button></div>' + '<div class="list180"></div><footer><span role="status"></span><div></div></footer>';
    const [level, filter, save] = body.querySelector('.tools180').children;
    const check195 = show191(body, m, groups, picks, sets, stored.unit);
    let report195 = null;
    try {
      report195 = pairs195(m, groups, sets, check195);
    } catch (err) {
      const note = document.createElement('p');
      note.textContent = err.message;
      level.parentElement.before(note);
    }
    const list = body.querySelector('.list180'),
      [status, nav] = body.querySelector('footer').children;
    const rows = () => level.value === 'outside' ? outside : level.value === 'units' ? units : design;
    let page = 0;
    function show() {
      const detail = level.value !== 'units',
        skip = level.value === 'outside';
      const all = rows(),
        filtered = skip || filter.value === 'all' ? all : all.filter(x => {
          if (filter.value === 'lost') return report195?.shared.get(x)?.keep === false;
          if (filter.value === 'partial') {
            const pair = report195?.shared.get(x);
            return pair?.keep && pair.partial;
          }
          if (filter.value === 'unpaired') return x.mask === 3 && report195?.shared.get(x.unit)?.keep === false;
          return x.mask === Number(filter.value);
        });
      const names = detail ? ['Sample', ...(m.donors ? ['Donor'] : []), 'Group', 'Row 1', 'Row 2'] : ['Donor', ...(m.paired ? [] : ['Group']), tested ? 'Used in' : 'Available for'];
      const previous195 = row => detail ? [row.id, ...(m.donors ? [row.a.donor] : []), row.group, row.a.state, row.b.state] : [row.id, ...(m.paired ? [] : [row.group]), labels[row.mask]];
      const add195 = report195 && !skip;
      if (add195) names.push(detail ? 'Matched column' : 'Shared samples');
      const fields = row => add195 ? [...previous195(row), specify195(report195, row, detail)] : previous195(row);
      const first = page * 10;
      list.innerHTML = '<table class="grid30"><thead><tr>' + names.map(h => '<th scope="col">' + h + '</th>').join('') + '</tr></thead><tbody>' + filtered.slice(first, first + 10).map(row => '<tr>' + fields(row).map((v, i) => '<td data-name="' + names[i] + '">' + e(v) + '</td>').join('') + '</tr>').join('') + '</tbody></table>';
      list.scrollTop = 0;
      status.textContent = first + 1 + '–' + Math.min(first + 10, filtered.length) + ' of ' + filtered.length;
      nav.innerHTML = pager30(filtered.length, page, 10);
      for (const b of nav.querySelectorAll('[data-page]')) b.onclick = () => {
        page = Number(b.dataset.page);
        show();
      };
    }
    function update() {
      filter.hidden = level.value === 'outside';
      const bins = tally(rows());
      filter.innerHTML = '<option value="all">All</option>' + order.map(i => '<option value="' + i + '" ' + (!bins[i] ? 'disabled' : '') + '>' + labels[i] + ' (' + bins[i] + ')</option>').join('');
      if (report195 && !filter.hidden) {
        const add = (key, name, n) => {
          if (n) filter.add(new Option(name + ' (' + n + ')', key));
        };
        if (level.value === 'units') {
          add('lost', 'Excluded pairs', report195.excluded);
          add('partial', 'Fewer repeats', report195.partial);
        } else add('unpaired', 'Partner missing', report195.unpaired);
      }
      page = 0;
      show();
    }
    level.onchange = update;
    filter.onchange = () => {
      page = 0;
      show();
    };
    save.onclick = () => {
      const info = {};
      for (const [i, {
        r,
        program,
        reason
      }] of picks.entries()) {
        const key = 'row_' + (i + 1) + '_';
        info[key + 'family'] = program ? 'program' : 'feature';
        info[key + 'name'] = r.feature;
        info[key + 'test'] = reason || 'Tested';
        info[key + 'available_n1'] = r.na;
        info[key + 'available_n2'] = r.nb;
      }
      const membership = x => x == null ? 'Outside design' : labels[x];
      saveRows('HiMOHub_sample_overlap', [...design, ...outside].map(({
        a,
        b,
        unit: u,
        mask
      }) => ({
        sample: a.sample,
        donor: a.donor,
        group: a.group,
        in_design: a.in_design,
        group_1: groups[0],
        group_2: groups[1],
        unit: m.paired ? 'donor pair' : m.donors ? 'donor' : 'sample',
        design_n1: m.n1,
        design_n2: m.n2,
        ...info,
        unit_availability: membership(u?.mask),
        sample_availability: membership(u ? mask : null),
        row_1_available: a.available,
        row_2_available: b.available,
        row_1_in_test: a.used,
        row_2_in_test: b.used,
        row_1_status: a.state,
        row_2_status: b.state,
        row_1_missing: a.measurement,
        row_2_missing: b.measurement,
        ...annotate195(report195, u, mask)
      })));
    };
    update();
  }
  function family194(rows, programs, m) {
    let omissions;
    const missing = programs ? model.scores176 : model.dropped176;
    const stats = summary176(rows, missing, m),
      skipped = stats.untested_too_few + stats.untested_variance_or_df;
    const family = programs ? 'programs' : 'features',
      unit = m.paired ? 'pairs' : m.donors ? 'donors' : 'samples';
    const heading = programs ? 'Program' : 'Feature',
      file = 'HiMOHub_' + family;
    const reason = r => r.code === 1 ? m.paired ? 'Fewer than 3 complete pairs' : 'Fewer than 3 ' + unit + ' in a group' : 'Zero variance or invalid standard error / df';
    const fewer = r => r.na < m.n1 || r.nb < m.n2;
    const s1 = stats.design_samples_1,
      s2 = stats.design_samples_2;
    const samples = s1 > m.n1 || s2 > m.n2 ? {
      samples_a: 'Samples 1',
      samples_b: 'Samples 2'
    } : null;
    const reducedSamples = r => (r.samples_a ?? r.na) < s1 || (r.samples_b ?? r.nb) < s2;
    function absent() {
      if (omissions) return omissions;
      omissions = [];
      for (let p = 0; p < missing.length; p += 5) if (missing[p]) {
        const i = p / 5;
        omissions.push({
          feature: programs ? stored.scores[i].name : stored.genes[i],
          code: missing[p],
          na: missing[p + 1],
          nb: missing[p + 2],
          samples_a: missing[p + 3],
          samples_b: missing[p + 4]
        });
      }
      return omissions;
    }
    function exportRow(r) {
      const ok = !r.code;
      return {
        feature: r.feature,
        effect: r.effect,
        p: r.p,
        q: r.q,
        a: r.a,
        b: r.b,
        na: ok ? r.na : null,
        nb: ok ? r.nb : null,
        group_1: selected[0],
        group_2: selected[1],
        unit: m.donors ? 'donor' : 'sample',
        test: m.paired ? 'paired t' : 'Welch t',
        design_n1: m.n1,
        design_n2: m.n2,
        design_samples_1: s1,
        design_samples_2: s2,
        unmatched_donors: m.excluded,
        available_n1: r.na,
        available_n2: r.nb,
        available_samples_1: r.samples_a ?? r.na,
        available_samples_2: r.samples_b ?? r.nb,
        contributing_samples_1: ok ? r.samples_a ?? r.na : null,
        contributing_samples_2: ok ? r.samples_b ?? r.nb : null,
        tested_pairs: ok && m.paired ? r.na : null,
        bh_family_size: rows.length,
        status: ok ? fewer(r) ? 'Tested with fewer units' : reducedSamples(r) ? 'Tested with fewer samples' : 'Tested' : 'Not tested',
        reason: ok ? '' : reason(r)
      };
    }
    return {
      stats,
      skipped,
      family,
      unit,
      heading,
      file,
      reason,
      fewer,
      s1,
      s2,
      samples,
      reducedSamples,
      absent,
      exportRow
    };
  }
  // Browser-only ZIP32 with stored UTF-8 entries, bounded by workspace import limits.
  function archive194() {
    const crc = Uint32Array.from({
      length: 256
    }, (_, i) => {
      for (let j = 0; j < 8; j++) i = i & 1 ? i >>> 1 ^ 0xedb88320 : i >>> 1;
      return i;
    });
    const encoder = new TextEncoder(),
      parts = [],
      index = [];
    let offset = 0;
    function header(...fields) {
      const data = new Uint8Array(fields.reduce((n, v) => n + (Array.isArray(v) ? 4 : 2), 0));
      const view = new DataView(data.buffer);
      let j = 0;
      for (const v of fields) {
        if (Array.isArray(v)) {
          view.setUint32(j, v[0], true);
          j += 4;
        } else {
          view.setUint16(j, v, true);
          j += 2;
        }
      }
      return data;
    }
    function file(name) {
      const text = encoder.encode(name),
        start = offset,
        blocks = [];
      let checksum = -1,
        length = 0;
      return {
        push(str) {
          const bytes = encoder.encode(str);
          if (start + length + bytes.length > 256 * 1024 * 1024) throw Error('Size limit');
          length += bytes.length;
          for (let i = 0; i < bytes.length; i++) checksum = checksum >>> 8 ^ crc[(checksum ^ bytes[i]) & 255];
          blocks.push(bytes);
        },
        end() {
          const shared = [20, 2048, 0, 0, 33, [~checksum], [length], [length], text.length, 0];
          const local = header([0x04034b50], ...shared);
          const central = header([0x02014b50], 20, ...shared, 0, 0, 0, [0], [start]);
          parts.push(local, text, ...blocks);
          index.push(central, text);
          offset += local.length + text.length + length;
        }
      };
    }
    function finish() {
      const size = index.reduce((sum, item) => sum + item.length, 0),
        count = index.length / 2;
      const end = header([0x06054b50], 0, 0, count, count, [size], [offset], 0);
      return new Blob([...parts, ...index, end], {
        type: 'application/zip'
      });
    }
    return {
      file,
      finish
    };
  }
  function cell272(v) {
    if (typeof v !== 'string') return v ?? '';
    const s = v.replace(/[\t\r\n]/g, ' ').replace(/^(\s*[=+@-])/, "'$1");
    return s.includes('"') ? '"' + s.replaceAll('"', '""') + '"' : s;
  }
  // Keep row-level dispersion in the browser. The companion has only numeric
  // columns and a family key, and refers to physical TSV rows including header.
  async function statistics317(zip, current, m, progress, valid) {
    const bad = reason => {
      throw Error(reason);
    };
    function lgamma(z) {
      const c = [676.5203681218851, -1259.1392167224028, 771.3234287776531, -176.61502916214059, 12.507343278686905, -0.13857109526572012, 9.984369578019572e-6, 1.5056327351493116e-7];
      let r = .9999999999998099;
      for (let i = 0; i < c.length; i++) r += c[i] / (z + i);
      const x = z + 6.5;
      return .9189385332046727 + (z - .5) * Math.log(x) - x + Math.log(r);
    }
    function betaCF(a, b, x) {
      const nz = v => Math.abs(v) < 1e-295 ? 1e-295 : v;
      let c = 1,
        d = 1 / nz(1 - (a + b) * x / (a + 1)),
        h = d;
      for (let m = 1; m < 500; m++) {
        const t = a + 2 * m;
        for (const r of [m * (b - m) * x / ((t - 1) * t), -(a + m) * (a + b + m) * x / (t * (t + 1))]) {
          d = 1 / nz(1 + r * d);
          c = nz(1 + r / c);
          h *= d * c;
        }
        if (Math.abs(c * d - 1) < 3e-14) return h;
      }
      bad('Could not evaluate a test. Check the scale of your input.');
    }
    function pvalue(t, df) {
      const a = df / 2,
        b = .5,
        x = df / (df + t * t);
      if (x === 0 || x === 1) return x;
      const term = Math.exp(lgamma(a + b) - lgamma(a) - lgamma(b) + a * Math.log(x) + b * Math.log1p(-x));
      return Math.min(1, Math.max(0, x < (a + 1) / (a + b + 2) ? term * betaCF(a, b, x) / a : 1 - term * betaCF(b, a, 1 - x) / b));
    }
    const integerQuantiles = [];
    function critical(df) {
      if (Number.isInteger(df) && integerQuantiles[df]) return integerQuantiles[df];
      // Cornish–Fisher start, then solve the two-sided t tail for 0.05.
      const z = 1.959963984540054;
      let x = z + (z ** 3 + z) / (4 * df) + (5 * z ** 5 + 16 * z ** 3 + 3 * z) / (96 * df * df);
      const norm = lgamma((df + 1) / 2) - lgamma(df / 2) - Math.log(df * Math.PI) / 2;
      for (let i = 0; i < 12; i++) {
        const err = pvalue(x, df) - .05;
        if (Math.abs(err) < 1e-13) {
          if (Number.isInteger(df)) integerQuantiles[df] = x;
          return x;
        }
        x += err / (2 * Math.exp(norm - (df + 1) / 2 * Math.log1p(x * x / df)));
      }
      bad('Unable to evaluate a confidence limit.');
    }
    const file = zip.file('test_statistics.tsv');
    file.push('family\ttsv_row\tn1\tn2\teffect\tvariance_1\tvariance_2\tvariance_diff\tse\tdf\tt_critical_95\tci_low_95\tci_high_95\n');
    for (const [k, results] of [current.rows, current.programs].entries()) {
      if (!results.length) continue;
      const family = k ? 'programs' : 'features',
        names = k ? stored.scores.map(s => s.name) : stored.genes;
      const ix = new Map(),
        moments = current.variances317[k];
      for (let i = 0; i < names.length; i++) ix.set(names[i], i);
      if (ix.size !== names.length || moments.length !== 2 * names.length) bad('Incomplete variance table');
      for (let i = 0; i < results.length; i += 750) {
        const lines = [],
          end = Math.min(i + 750, results.length);
        for (let j = i; j < end; j++) {
          const r = results[j],
            offset = 2 * ix.get(r.feature);
          const left = moments[offset],
            right = moments[offset + 1],
            a = left / r.na,
            b = right / r.nb;
          const v = m.paired ? a : a + b;
          const df = m.paired ? r.na - 1 : v * v / (a * a / (r.na - 1) + b * b / (r.nb - 1));
          const se = Math.sqrt(v);
          if (!(se > 0 && Number.isFinite(se) && df > 0 && Number.isFinite(df))) bad('Invalid test details');
          const q = critical(df),
            half = q * se;
          lines.push([family, j + 2, r.na, r.nb, r.effect, m.paired ? '' : left, m.paired ? '' : right, m.paired ? left : '', se, df, q, r.effect - half, r.effect + half].join('\t'));
        }
        file.push(lines.join('\n') + '\n');
        if (end < results.length) {
          progress.textContent = fmt(end) + ' / ' + fmt(results.length) + ' confidence intervals';
          await new Promise(resolve => setTimeout(resolve, 0));
          if (!valid()) return;
        }
      }
    }
    file.end();
  }
  // The design is separate from aggregate results and contains personal labels.
  // Use the exact worker plan for this result, never the initial default pair.
  function confirm323(row, m) {
    const current = model,
      annotation = stored.annotation,
      plan = current.plan323;
    if (!plan || plan.reason || !annotation || plan.details.length !== annotation.rows.length) return;
    const trigger = el('button', 'Save design…'),
      box = document.createElement('section');
    trigger.type = 'button';
    trigger.id = 'save323';
    trigger.setAttribute('aria-controls', 'confirm323');
    trigger.setAttribute('aria-expanded', 'false');
    box.id = 'confirm323';
    box.hidden = true;
    box.className = 'manual47';
    box.setAttribute('aria-label', 'Save this comparison design');
    box.style.overflowWrap = 'anywhere';
    row.append(trigger);
    row.after(box);
    const valid = () => trigger.isConnected && box.isConnected && current === model && m === model.model && ticket === current.ticket && stored.annotation === annotation && plan.pair.every((g, i) => selected?.[i] === g) && plan.arms[0].used === m.n1 && plan.arms[1].used === m.n2;
    function close() {
      box.hidden = true;
      box.replaceChildren();
      trigger.setAttribute('aria-expanded', 'false');
      trigger.focus({
        preventScroll: true
      });
    }
    box.onkeydown = ev => {
      if (ev.key === 'Escape') {
        ev.preventDefault();
        close();
      }
    };
    trigger.onclick = () => {
      if (!box.hidden) {
        close();
        return;
      }
      if (!valid()) return;
      const size = m.paired ? m.n1 + ' donor pairs' : m.n1 + ' vs ' + m.n2 + ' ' + plan.units;
      const counts = [plan.pair.join(' − '), size];
      if (plan.excluded) counts.push(plan.excluded + (plan.excluded === 1 ? ' unmatched donor' : ' unmatched donors'));
      if (plan.outside) counts.push(plan.outside + (plan.outside === 1 ? ' sample in other groups' : ' samples in other groups'));
      const ids = annotation.donors ? 'sample IDs, donor IDs and group labels' : 'sample IDs and group labels';
      const escaped = annotation.rows.some(r => [r.sample, r.group, r.donor].some(v => /^'?[=+@-]/.test(v)));
      const note = 'This TSV contains ' + ids + ' for all ' + annotation.rows.length + ' samples. Keep it private. ' + (escaped ? 'Spreadsheet-escaped labels require the original group table for reanalysis.' : 'Reload it with the same matrix to repeat this comparison.');
      const controls = el('div', '', 'bar30'),
        download = el('button', 'Download design TSV'),
        cancel = el('button', 'Cancel');
      download.type = cancel.type = 'button';
      download.id = 'download323';
      cancel.id = 'cancel323';
      cancel.onclick = close;
      download.onclick = () => {
        if (!box.hidden && download.isConnected && valid()) download173(plan, annotation);
        close();
      };
      controls.append(download, cancel);
      const title = document.createElement('strong');
      title.textContent = counts.join(' · ');
      box.append(title, el('p', note), controls);
      box.hidden = false;
      trigger.setAttribute('aria-expanded', 'true');
    };
  }
  function attach194(host, m) {
    const pack = el('button', 'All results ZIP');
    pack.type = 'button';
    pack.id = 'pack194';
    pack.title = 'All rows, group names, settings and an optional Python checker. No sample or donor ID columns.';
    const progress = el('span');
    progress.setAttribute('role', 'status');
    const row = host.querySelector(':scope > .bar30') || el('div', '', 'bar30');
    if (!row.parentElement) host.prepend(row);
    row.append(pack, progress);
    confirm323(row, m);
    const safe = cell272;
    pack.onclick = async () => {
      const current = model;
      const valid = () => pack.isConnected && current === model && current.ticket === ticket && m === model.model;
      if (pack.disabled || !valid()) return;
      pack.disabled = true;
      try {
        const zip = archive194(),
          record = analysis194(true);
        record.files = [];
        for (const scores of [false, true]) {
          if (scores && !record.programs) continue;
          const list = scores ? current.programs : current.rows;
          const {
            absent,
            exportRow,
            family
          } = family194(list, scores, m);
          const skipped = absent();
          const n = list.length + skipped.length;
          if (!n || n !== (scores ? record.programs.count : record.input.features)) throw Error('Incomplete data');
          const name = family + '.tsv',
            table = zip.file(name);
          record.files.push({
            name,
            rows: n,
            tested: list.length,
            untested: skipped.length
          });
          const keys = Object.keys(exportRow(list[0] || skipped[0]));
          table.push(keys.join('\t') + '\n');
          for (let i = 0; i < n; i += 1000) {
            const end = Math.min(n, i + 1000),
              lines = [];
            for (let j = i; j < end; j++) {
              const r = exportRow(j < list.length ? list[j] : skipped[j - list.length]);
              lines.push(keys.map(k => safe(r[k])).join('\t'));
            }
            table.push(lines.join('\n') + '\n');
            if (end < n) {
              progress.textContent = fmt(end) + ' / ' + fmt(n) + ' ' + family;
              await new Promise(resolve => setTimeout(resolve, 0));
              if (!valid()) return;
            }
          }
          table.end();
        }
        await statistics317(zip, current, m, progress, valid);
        if (!valid()) return;
        const meta = zip.file('analysis.json');
        meta.push(JSON.stringify(record, null, 2) + '\n');
        meta.end();
        const checker = zip.file('verify_results.py');
        checker.push("#!/usr/bin/env python3\n\"\"\"Check a HiMOHub matrix summary locally. No extraction, network or raw measurements.\"\"\"\nimport argparse\nimport csv\nimport io\nimport json\nimport math\nimport re\nimport sys\nimport zipfile\nimport zlib\nfrom contextlib import contextmanager, nullcontext\nfrom pathlib import Path\n\nCOLUMNS = \"\"\"feature effect p q a b na nb group_1 group_2 unit test design_n1 design_n2\ndesign_samples_1 design_samples_2 unmatched_donors available_n1 available_n2\navailable_samples_1 available_samples_2 contributing_samples_1 contributing_samples_2\ntested_pairs bh_family_size status reason\"\"\".split()\nNUMBER = re.compile(r\"[+-]?(?:[0-9]+(?:\\.[0-9]*)?|\\.[0-9]+)(?:[eE][+-]?[0-9]+)?\")\nFAMILIES = (\"features\", \"programs\")\nPAIRED = \"Two-sided paired t test\"\n\n\nclass Invalid(Exception):\n    pass\n\n\ndef require(ok, message):\n    if not ok:\n        raise Invalid(message)\n\n\ndef integer(x, minimum=0):\n    return type(x) is int and x >= minimum\n\n\ndef safe(s):\n    \"\"\"Reproduce neutralization of spreadsheet formula prefixes only for text.\"\"\"\n    return \"'\" + s if re.match(r\"\\s*[=+@-]\", s) else s\n\n\ndef unique(pairs):\n    out = dict(pairs)\n    require(len(out) == len(pairs), \"analysis.json has duplicate keys\")\n    return out\n\n\n@contextmanager\ndef read(bundle, name):\n    limit = (8 if name == \"analysis.json\" else 512) * 1024**2\n    if isinstance(bundle, Path):\n        path = bundle / name\n        require(not path.is_symlink() and path.is_file(), name + \" missing or not a regular file\")\n        require(path.stat().st_size <= limit, name + \" exceeds the size limit\")\n        raw = path.open(\"rb\")\n    else:\n        entries = [x for x in bundle.infolist() if x.filename == name]\n        require(len(entries) == 1, name + \" missing or duplicated in archive root\")\n        require(entries[0].file_size <= limit, name + \" exceeds the size limit\")\n        raw = bundle.open(entries[0])\n    with raw, io.TextIOWrapper(raw, encoding=\"utf-8-sig\", newline=\"\") as text:\n        yield text\n\n\ndef metadata(doc):\n    require(type(doc[\"schema\"]) is int and doc[\"schema\"] == 1, \"analysis.json unsupported schema\")\n    require(not {\"profiles\", \"donor_column\", \"public_comparison\"}.intersection(doc),\n            \"analysis.json contains fields outside the redacted export\")\n    c, inp = doc[\"comparison\"], doc[\"input\"]\n    require(integer(inp[\"samples\"], 1) and integer(inp[\"features\"], 1) and\n            inp[\"samples\"] <= 500 and inp[\"features\"] <= 100000, \"invalid matrix dimensions\")\n    require(c[\"direction\"] == \"first minus second\" and c[\"correction\"] == \"BH separately within each test family\",\n            \"invalid comparison direction or correction\")\n    require(all(isinstance(c[k], str) and c[k] for k in (\"first\", \"second\")) and\n            c[\"first\"] != c[\"second\"], \"invalid comparison groups\")\n    paired = c[\"test\"] == PAIRED\n    require(c[\"unit\"] in (\"sample\", \"donor\") and c[\"test\"] in (PAIRED, \"Two-sided Welch t test\"),\n            \"unknown test or analysis unit\")\n    require(all(integer(c[k], 3) for k in (\"n1\", \"n2\")) and integer(c[\"unmatched\"]), \"invalid design counts\")\n    require((c[\"n1\"] == c[\"n2\"] and c[\"unit\"] == \"donor\") if paired else not c[\"unmatched\"],\n            \"inconsistent matching design\")\n    sizes = doc[\"test_sizes\"][\"features\"]\n    s1, s2 = sizes[\"design_samples_1\"], sizes[\"design_samples_2\"]\n    require(integer(s1, c[\"n1\"]) and integer(s2, c[\"n2\"]) and\n            s1 + s2 + c[\"unmatched\"] <= inp[\"samples\"] and\n            (c[\"unit\"] == \"donor\" or (s1, s2) == (c[\"n1\"], c[\"n2\"])), \"invalid design sample counts\")\n    d = c.get(\"display\")\n    if d is not None:\n        require(d[\"family\"] in FAMILIES and d[\"color_by\"] in (\"Raw P\", \"BH q\") and\n                type(d[\"cutoff\"]) in (float, int) and 0 < d[\"cutoff\"] <= 1 and integer(d[\"passing\"]),\n                \"invalid display rule\")\n    programs = {}\n    p = doc[\"programs\"]\n    if p is not None:\n        for x in p[\"details\"]:\n            key = safe(x[\"name\"])\n            require(key and key not in programs and integer(x[\"scored_samples\"]) and\n                    x[\"scored_samples\"] <= inp[\"samples\"] and integer(x[\"genes\"], 1) and\n                    integer(x[\"minimum_present\"]) and integer(x[\"maximum_present\"]) and\n                    x[\"minimum_present\"] <= x[\"maximum_present\"] <= x[\"genes\"], \"invalid program details\")\n            programs[key] = x[\"scored_samples\"]\n        require(integer(p[\"count\"]) and p[\"count\"] == len(programs) and integer(p[\"scored\"]) and\n                p[\"scored\"] == sum(v > 0 for v in programs.values()), \"program totals disagree\")\n    require(programs or not d or d[\"family\"] != \"programs\", \"display refers to absent program family\")\n    return programs\n\n\nSTATISTICS = \"\"\"family tsv_row n1 n2 effect variance_1 variance_2 variance_diff\nse df t_critical_95 ci_low_95 ci_high_95\"\"\".split()\n\n\ndef beta_fraction(a, b, x):\n    \"\"\"Modified Lentz continued fraction for the regularized incomplete beta.\"\"\"\n    def nz(z):\n        return z if abs(z) > 1e-295 else 1e-295\n    c = 1.0\n    d = 1.0 / nz(1.0 - (a + b) * x / (a + 1))\n    value = d\n    for i in range(1, 500):\n        u = a + 2 * i\n        for factor in (i * (b - i) * x / (u * (u - 1)),\n                       -(a + i) * (a + b + i) * x / (u * (u + 1))):\n            c = nz(1.0 + factor / c)\n            d = 1.0 / nz(1.0 + factor * d)\n            value *= c * d\n        if abs(c * d - 1.0) < 5e-15:\n            return value\n    raise Invalid(\"incomplete beta did not converge\")\n\n\ndef probability(t, df):\n    \"\"\"Two-sided Student probability. Uses only the standard library.\"\"\"\n    a, b = df / 2.0, 0.5\n    z = df / (df + t * t)\n    if z == 0.0 or z == 1.0:\n        return z\n    area = math.exp(math.lgamma(a + b) - math.lgamma(a) - math.lgamma(b)\n                    + a * math.log(z) + b * math.log1p(-z))\n    if z < (a + 1.0) / (a + b + 2.0):\n        value = area * beta_fraction(a, b, z) / a\n    else:\n        value = 1.0 - area * beta_fraction(b, a, 1.0 - z) / b\n    return min(max(0.0, value), 1.0)\n\n\ndef recheck(reader, family, line, paired, n, m, effect, reported_p):\n    at = f\"test_statistics.tsv for {family}.tsv row {line} \"\n    fields = next(reader, ())\n    require(len(fields) == len(STATISTICS), at + \"missing row or invalid column count\")\n    require(fields[:4] == [family, str(line), str(n), str(m)], at + \"family, row or n mismatch\")\n    values = dict(zip(STATISTICS, fields))\n\n    def number(name):\n        x = values[name]\n        require(NUMBER.fullmatch(x) and math.isfinite(float(x)), at + name + \" must be finite\")\n        return float(x)\n\n    require(number(\"effect\") == effect, at + \"signed effect differs\")\n    if paired:\n        var = number(\"variance_diff\")\n        require(not (values[\"variance_1\"] or values[\"variance_2\"]) and var > 0, at + \"paired variance invalid\")\n        v = var / n\n        df = n - 1\n    else:\n        left = number(\"variance_1\") / n\n        right = number(\"variance_2\") / m\n        require(not values[\"variance_diff\"] and min(left, right) >= 0, at + \"Welch variance invalid\")\n        v = left + right\n        divisor = left * left / (n - 1) + right * right / (m - 1)\n        require(divisor > 0 and math.isfinite(divisor), at + \"invalid Welch df\")\n        df = v * v / divisor\n    se = math.sqrt(v)\n    require(0 < se < math.inf and math.isclose(number(\"se\"), se, rel_tol=1e-12), at + \"SE mismatch\")\n    require(0 < df < math.inf and math.isclose(number(\"df\"), df, rel_tol=1e-12), at + \"df mismatch\")\n    probability_p = probability(effect / se, df)\n    require(math.isclose(reported_p, probability_p, rel_tol=5e-10, abs_tol=1e-320), at + \"two-sided P mismatch\")\n    critical = number(\"t_critical_95\")\n    require(critical > 0 and abs(probability(critical, df) - 0.05) < 5e-12, at + \"95% t quantile mismatch\")\n    half = critical * se\n    for key, expected in ((\"ci_low_95\", effect - half), (\"ci_high_95\", effect + half)):\n        require(math.isclose(number(key), expected, rel_tol=1e-12), at + key + \" mismatch\")\n    return probability_p\n\n\ndef table(stream, family, doc, programs, statistics):\n    c, stats = doc[\"comparison\"], doc[\"test_sizes\"]\n    unit, paired = c[\"unit\"], c[\"test\"] == PAIRED\n    n1, n2 = c[\"n1\"], c[\"n2\"]\n    s1, s2 = (stats[\"features\"][\"design_samples_\" + k] for k in \"12\")\n    total = len(programs) if family == \"programs\" else doc[\"input\"][\"features\"]\n    count = c[family + \"_tested\"]\n    require(integer(count) and count <= total, family + \" invalid tested count\")\n    if \"files\" in doc:\n        entries = [x for x in doc[\"files\"] if x.get(\"name\") == family + \".tsv\"]\n        require(len(entries) == int(total > 0), family + \" missing or duplicated in analysis.json files\")\n        for entry in entries:\n            for field, value in ((\"rows\", total), (\"tested\", count), (\"untested\", total - count)):\n                require(integer(entry[field]) and entry[field] == value, f\"files {family} {field} mismatch\")\n    common = dict(group_1=safe(c[\"first\"]), group_2=safe(c[\"second\"]), unit=unit,\n                  test=\"paired t\" if paired else \"Welch t\", design_n1=str(n1), design_n2=str(n2),\n                  design_samples_1=str(s1), design_samples_2=str(s2), unmatched_donors=str(c[\"unmatched\"]),\n                  bh_family_size=str(count))\n    display = c.get(\"display\")\n    show = display and display[\"family\"] == family\n    reader = csv.reader(stream, delimiter=\"\\t\", strict=True)\n    if total:\n        require(next(reader, None) == COLUMNS, family + \".tsv invalid column names or order\")\n    seen, tests, recomputed = set(), [], []\n    few = variance = reduced = partial = passing = 0\n    lo1, lo2 = n1, n2\n    for line, values in enumerate(reader, 2):\n        at = f\"{family}.tsv row {line} \"\n        require(line <= total + 1 and len(values) == len(COLUMNS), at + \"extra row or wrong field count\")\n        r = dict(zip(COLUMNS, values))\n        key = r[\"feature\"]\n        require(key and key == safe(key) and key not in seen, at + \"missing, duplicate or unsafe feature label\")\n        seen.add(key)\n        for field, value in common.items():\n            require(r[field] == value, at + field + \" disagrees with design or BH family\")\n        numbers = []\n        for field in (\"available_n1\", \"available_n2\", \"available_samples_1\", \"available_samples_2\"):\n            require(re.fullmatch(\"[0-9]{1,3}\", r[field]), at + field + \" must be a count\")\n            numbers.append(int(r[field]))\n        a, b, x, y = numbers\n        for n, s, planned, columns in ((a, x, n1, s1), (b, y, n2, s2)):\n            require(n <= planned and n <= s <= columns - (planned - n) and bool(n) == bool(s),\n                    at + \"inconsistent available units and samples\")\n        require(not paired or a == b, at + \"unequal paired counts\")\n        if family == \"programs\":\n            require(key in programs and x + y <= programs[key], at + \"inconsistent program scoring coverage\")\n        if r[\"status\"] == \"Not tested\":\n            require(not any(r[k] for k in (\"effect\", \"p\", \"q\", \"a\", \"b\", \"na\", \"nb\", \"tested_pairs\",\n                    \"contributing_samples_1\", \"contributing_samples_2\")), at + \"untested row carries test results\")\n            if min(a, b) < 3:\n                reason = \"Fewer than 3 complete pairs\" if paired else \"Fewer than 3 \" + unit + \"s in a group\"\n                few += 1\n            else:\n                reason = \"Zero variance or invalid standard error / df\"\n                variance += 1\n            require(r[\"reason\"] == reason, at + \"untested reason inconsistent with counts\")\n            continue\n        less, fewer = a < n1 or b < n2, x < s1 or y < s2\n        status = \"Tested with fewer units\" if less else \"Tested with fewer samples\" if fewer else \"Tested\"\n        require(min(a, b) >= 3 and r[\"status\"] == status and not r[\"reason\"], at + \"invalid test status\")\n        require([r[k] for k in (\"na\", \"nb\", \"contributing_samples_1\", \"contributing_samples_2\",\n                \"tested_pairs\")] == [str(a), str(b), str(x), str(y), str(a) if paired else \"\"],\n                at + \"test counts disagree with available counts\")\n        vals = []\n        for field in (\"effect\", \"a\", \"b\", \"p\", \"q\"):\n            text = r[field]\n            require(NUMBER.fullmatch(text) and math.isfinite(float(text)), at + field + \" must be finite\")\n            vals.append(float(text))\n        effect, first, second, p, q = vals\n        require(math.isclose(effect, first - second, rel_tol=1e-12), at + \"effect differs from a minus b\")\n        require(0 <= p <= 1 and 0 <= q <= 1, at + \"P or q outside [0, 1]\")\n        tests.append((p, q, line))\n        recalculated = recheck(statistics, family, line, paired, a, b, first - second, p)\n        recomputed.append((recalculated, q, line))\n        reduced += less\n        partial += fewer\n        lo1, lo2 = min(lo1, a), min(lo2, b)\n        if show:\n            passing += (p if display[\"color_by\"] == \"Raw P\" else q) < display[\"cutoff\"]\n    require(len(seen) == total and len(tests) == count, family + \" row count or tested count mismatch\")\n    expected = dict(unit=\"paired donors\" if paired else unit + \"s\", tested=count, with_fewer_units=reduced,\n                    design_samples_1=s1, design_samples_2=s2, with_fewer_samples=partial,\n                    minimum_tested_n1=lo1 if count else None, minimum_tested_n2=lo2 if count else None,\n                    untested_too_few=few, untested_variance_or_df=variance)\n    for k, v in expected.items():\n        item = stats[family].get(k)\n        require(k in stats[family] and type(item) is type(v) and item == v, f\"test_sizes.{family}.{k} mismatch\")\n    tests.sort()\n    best = 1.0\n    for i in range(count - 1, -1, -1):\n        p, q, line = tests[i]\n        best = min(best, p * count / (i + 1))\n        require(math.isclose(q, best, rel_tol=1e-12), f\"{family}.tsv row {line} BH q mismatch\")\n    recomputed.sort()\n    best = 1.0\n    for i in range(count - 1, -1, -1):\n        p, q, line = recomputed[i]\n        best = min(best, p * count / (i + 1))\n        require(math.isclose(q, best, rel_tol=5e-10, abs_tol=1e-315),\n                f\"{family}.tsv row {line} recomputed BH q mismatch\")\n    if show:\n        require(display[\"passing\"] == passing, family + \" display.passing differs from strict cutoff count\")\n    return f\"{family} {count}/{total} tested, {few} too few, {variance} variance/df\"\n\n\ndef check(path):\n    path = Path(path)\n    with nullcontext(path) if path.is_dir() else zipfile.ZipFile(path, \"r\") as bundle:\n        with read(bundle, \"analysis.json\") as stream:\n            doc = json.load(stream, object_pairs_hook=unique)\n        programs = metadata(doc)\n        result = []\n        with read(bundle, \"test_statistics.tsv\") as data:\n            statistics = csv.reader(data, delimiter=\"\\t\", strict=True)\n            require(next(statistics, None) == STATISTICS, \"test_statistics.tsv header mismatch\")\n            for family in FAMILIES:\n                name = family + \".tsv\"\n                if family == \"programs\" and not programs:\n                    exists = (bundle / name).exists() if isinstance(bundle, Path) else name in bundle.namelist()\n                    require(not exists, \"programs.tsv present without program metadata\")\n                    stream = nullcontext(())\n                else:\n                    stream = read(bundle, name)\n                with stream as f:\n                    result.append(table(f, family, doc, programs, statistics))\n            require(next(statistics, None) is None, \"test_statistics.tsv extra rows\")\n        display = doc[\"comparison\"].get(\"display\")\n        if display:\n            result.append(f\"{display['family']} passing display cutoff {display['passing']}\")\n        return result\n\n\ndef main():\n    parser = argparse.ArgumentParser(description=__doc__)\n    parser.add_argument(\"package\", help=\"summary ZIP or directory containing analysis.json\")\n    try:\n        result = check(parser.parse_args().package)\n    except Invalid as err:\n        print(\"FAIL\", err, file=sys.stderr)\n        return 1\n    except (json.JSONDecodeError, AttributeError, IndexError, KeyError, TypeError):\n        print(\"FAIL invalid analysis.json or missing schema-1 fields\", file=sys.stderr)\n        return 1\n    except (OSError, EOFError, RuntimeError, zipfile.BadZipFile, zlib.error, csv.Error, UnicodeError,\n            ArithmeticError, ValueError):\n        print(\"FAIL unreadable ZIP or malformed UTF-8, TSV or JSON\", file=sys.stderr)\n        return 1\n    print(\"PASS\", *result, sep=\" | \")\n    print(\"Aggregate checks include signed effects, n, SE, df, P, BH q and 95% t limits. Raw data and donor pairing were not verified.\")\n    return 0\n\n\nif __name__ == \"__main__\":\n    sys.exit(main())\n");
        checker.end();
        const methods = zip.file('README.txt');
        const d = record.comparison;
        methods.push(['HiMOHub | Matrix comparison', 'Group 1: ' + d.first, 'Group 2: ' + d.second, 'Effect = mean of group 1 minus mean of group 2. Columns a and b give the respective means.', record.assay + ' | ' + record.transform + ' | ' + record.scale, d.test + ' | ' + d.unit + ' | ' + d.n1 + ' vs ' + d.n2, m.donors ? 'Available repeats were averaged within each donor and group before testing.' : 'Each sample was treated as one independent unit.', m.paired ? 'Only complete donor pairs contribute to each test.' : 'Each group needs at least three independent units.', 'Each table includes all rows regardless of the active search, pagination and plot cutoff.', 'P is two-sided. BH q is adjusted separately within each table over tested rows only.', 'Untested rows report availability and a reason. Blank test results are not zeros.', 'See analysis.json for the active display settings, design and test counts.', 'TSV text starting with a spreadsheet formula character is prefixed with an apostrophe.', 'Optional check with Python 3.8 or newer, using only the standard library.', 'After extraction, open this directory in a terminal and run', 'python3 verify_results.py .', 'Or run python3 verify_results.py path/to/HiMOHub_comparison.zip', 'test_statistics.tsv links each tested row by family and TSV line number, counting the header as line 1.', 'n1 and n2 count tested units. Variances are sample variances of those units after any repeat averaging.', 'Paired SE is sqrt(variance_diff / n1) for complete paired differences, with df = n1 minus 1.', 'Welch SE is sqrt(variance_1 / n1 + variance_2 / n2) with Welch-Satterthwaite df.', 'The two-sided 95% t limits are effect plus or minus t_critical_95 times SE, without multiplicity adjustment.', 'PASS checks the counts and recomputes the effect, SE, df, P, BH q and interval from aggregate statistics.', 'Summary data cannot establish original measurements, participant identities, pairing or true assignment.', 'FAIL identifies a table, row or setting to inspect. The first row contains column names.', 'The archive includes group and feature names. It omits the matrix and individual sample and donor fields.'].join('\n') + '\n');
        methods.end();
        if (!valid()) return;
        const url = URL.createObjectURL(zip.finish());
        const a = document.createElement('a');
        a.href = url;
        a.download = 'HiMOHub_comparison.zip';
        a.click();
        leave268.releaseResult();
        setTimeout(() => URL.revokeObjectURL(url), 30000);
        progress.textContent = '';
      } catch {
        progress.textContent = 'Could not build the ZIP. Download each table as TSV.';
      } finally {
        pack.disabled = false;
      }
    };
  }
  function counts176(root, rows, programs, m, query, pick189) {
    const tally = root.querySelector(':scope>span[aria-live=polite]');
    if (tally) tally.before(document.createTextNode('All tests · '));
    const {
      stats,
      skipped,
      family,
      unit,
      heading,
      file,
      reason,
      fewer,
      s1,
      s2,
      samples,
      reducedSamples,
      absent,
      exportRow
    } = family194(rows, programs, m);
    const column = m.paired ? {
      na: 'Pairs'
    } : m.donors ? {
      na: 'Donors 1',
      nb: 'Donors 2'
    } : {
      na: 'Samples 1',
      nb: 'Samples 2'
    };
    const effect = programs ? 'Δ score' : 'Δ ' + stored.unit;
    let table = root.querySelector('.table44');
    if (!table) {
      table = document.createElement('div');
      table.className = 'table44';
      root.innerHTML = '<h3>' + e(selected.join(' − ')) + '</h3>';
      root.append(table);
    }
    const choices = [['tested', 'Tested', rows.length], ['reduced', 'Fewer ' + unit, stats.with_fewer_units], ...(samples ? [['measured', 'Fewer samples', stats.with_fewer_samples]] : []), ['skipped', 'Not tested', skipped]];
    table.innerHTML = '<div class="counts176"><label>Table <select aria-label="Test size filter">' + choices.map(([k, label, n]) => '<option value="' + k + '" ' + (!n ? 'disabled' : '') + '>' + label + ' (' + fmt(n) + ')</option>').join('') + '</select></label><span role="status"></span></div>' + '<div class="bar30"><input type="search" aria-label="Filter results" placeholder="Filter results" autocomplete="off"><span></span><div class="end30"></div><button type="button">Download TSV</button></div><div class="rows176"></div>';
    const [menu, tools, out] = table.children,
      [term, total, pager, save] = tools.children;
    const filter = menu.querySelector('select'),
      summary = menu.lastElementChild;
    const setup189 = attach189(root, menu, pick189, m, programs, reason);
    let exporting214 = false;
    const size = 9;
    let list = rows,
      filtered,
      page,
      key,
      sign;
    const ratio = (r, k, n) => {
      const value = r[k] + ' / ' + n;
      return r[k] < n ? '<strong>' + value + '</strong>' : value;
    };
    function pageView() {
      const unavailable = filter.value === 'skipped';
      const names = unavailable ? {
        feature: heading,
        code: 'Reason',
        ...column,
        ...samples
      } : {
        feature: heading,
        ...column,
        effect,
        p: 'P',
        q: 'BH q',
        ...samples,
        a: 'Mean 1',
        b: 'Mean 2'
      };
      const render = {
        feature: r => '<button type="button" class="sample180" aria-haspopup="dialog" aria-label="Sample details for ' + e(r.feature) + '" title="Sample details · ' + e(r.feature) + '">' + e(tip30(r.feature, 26)) + '</button>',
        na: r => ratio(r, 'na', m.n1),
        nb: r => ratio(r, 'nb', m.n2),
        samples_a: r => ratio(r, 'samples_a', s1),
        samples_b: r => ratio(r, 'samples_b', s2),
        p: r => pval(r.p),
        q: r => pval(r.q),
        effect: r => '<b style="color:' + (r.effect < 0 ? '#236ba2' : '#ba4231') + '">' + e(disp(r.effect)) + '</b>',
        code: r => '<span class="why176">' + e(reason(r)) + '</span>'
      };
      save.disabled = exporting214 || !filtered.length;
      total.textContent = fmt(filtered.length) + (filtered.length === 1 ? ' row' : ' rows');
      pager.innerHTML = pager30(filtered.length, page, size);
      const visible = filtered.slice(size * page, size * (page + 1));
      out.innerHTML = table30(names, visible, render, true);
      out.querySelectorAll('.sample180').forEach((button, i) => {
        const r = visible[i];
        button.onclick = () => open180(root, r, m, programs, r.code ? reason(r) : '');
      });
      setup189(out, visible);
      for (const button of out.querySelectorAll('[data-key]')) button.onclick = () => {
        sign = key === button.dataset.key ? -sign : 1;
        key = button.dataset.key;
        show();
      };
      for (const button of pager.querySelectorAll('[data-page]')) button.onclick = () => {
        page = Number(button.dataset.page);
        pageView();
      };
    }
    function show() {
      const q = term.value.trim().toLowerCase();
      page = 0;
      // Only feature and omission reason contain non-numeric text. Preserve
      // numeric substring searches, including scientific notation.
      const numeric = q && (!/[^0-9e.+-]/.test(q) || '-infinity'.includes(q) || 'nan'.includes(q));
      filtered = q ? list.filter(r => (numeric ? Object.values(r).some(v => String(v ?? '').toLowerCase().includes(q)) : r.feature.toLowerCase().includes(q)) || r.code && reason(r).toLowerCase().includes(q)) : list;
      if (key) {
        if (filtered === list) filtered = list.slice();
        filtered.sort((a, b) => sign * (typeof a[key] === 'number' ? a[key] - b[key] : a[key].localeCompare(b[key])));
      }
      pageView();
    }
    function update() {
      key = '';
      sign = 1;
      list = filter.value === 'skipped' ? absent() : filter.value === 'reduced' ? rows.filter(fewer) : filter.value === 'measured' ? rows.filter(reducedSamples) : rows;
      const info = filter.value === 'skipped' ? 'Available / design · excluded from BH' : (stats.with_fewer_units ? fmt(stats.with_fewer_units) + ' with fewer ' + unit + ' · ' : stats.with_fewer_samples ? fmt(stats.with_fewer_samples) + ' with fewer samples · ' : '') + 'Used / design';
      summary.textContent = info + (filter.value !== 'skipped' && skipped ? ' · ' + fmt(skipped) + ' not tested' : '');
      show();
    }
    // Yield between encoded blocks. A detached table or changed comparison must
    // not finish a stale download. Paging alone preserves the complete selection.
    save.onclick = async () => {
      const current = model,
        source = filtered,
        mode = filter.value;
      const valid = () => save.isConnected && model === current && current?.ticket === ticket && current?.model === m && filtered === source && filter.value === mode;
      if (exporting214 || !source.length || !valid()) return;
      exporting214 = true;
      save.disabled = true;
      save.setAttribute('aria-busy', 'true');
      const label = 'Download TSV';
      let failed = false;
      try {
        const keys = Object.keys(exportRow(source[0]));
        const safe = cell272;
        // Group names and test descriptors often repeat across all features.
        const previous = [],
          escaped = [],
          fields = [];
        const parts = [keys.join('\t') + '\n'];
        const n = source.length;
        let i = 0,
          percent = -1;
        while (i < n) {
          // Queue the next browser task before encoding so timer clamping is
          // absorbed by the current block. Input and painting can run in between.
          const turn = new Promise(resolve => setTimeout(resolve, 0));
          const stop = performance.now() + 8,
            lines = [];
          do {
            const row = exportRow(source[i++]);
            for (let j = 0; j < keys.length; j++) {
              const v = row[keys[j]];
              if (typeof v !== 'string') {
                fields[j] = v;
                continue;
              }
              if (v !== previous[j]) {
                previous[j] = v;
                escaped[j] = safe(v);
              }
              fields[j] = escaped[j];
            }
            lines.push(fields.join('\t'));
          } while (i < n && lines.length < 2048 && (lines.length % 64 !== 0 || performance.now() < stop));
          parts.push(lines.join('\n') + '\n');
          if (i < n) {
            const step = Math.floor(i * 4 / n);
            if (step !== percent) {
              percent = step;
              save.textContent = 'TSV · ' + Math.floor(100 * i / n) + '%';
            }
            await turn;
            if (!valid()) return;
          }
        }
        if (valid()) {
          dl(file + (mode === 'tested' ? '' : '_' + mode) + '.tsv', new Blob(parts));
          if (mode === 'tested' && source.length === rows.length && (!programs || !current.rows.length)) leave268.releaseResult();
        }
      } catch {
        failed = true;
        save.textContent = 'Retry TSV';
      } finally {
        exporting214 = false;
        save.removeAttribute('aria-busy');
        if (!failed) save.textContent = label;
        save.disabled = !filtered.length;
      }
    };
    term.value = query;
    term.oninput = ev => {
      if (!ev.isTrusted && filter.value !== 'tested' && rows.some(r => r.feature === term.value)) {
        filter.value = 'tested';
        update();
      } else show();
    };
    filter.onchange = update;
    filter.value = rows.length ? 'tested' : 'skipped';
    update();
  }

  // A compact copy of the public expression-model manifest. Never follow file-supplied URLs.
  function localRef233() {
    const metadata = 'study_id project contrast_key model_key level population tissue modality design group_1 group_2 model_n_1 model_n_2 model_donors model_profiles tested_genes effect_unit effect_direction orientation path'.split(' ');
    const fields = 'gene effect lo hi p q mean t'.split(' ');
    const header = fields.concat(metadata).join('\t');
    const next = () => new Promise(resolve => setTimeout(resolve, 0));
    const guard = valid => {
      if (!valid()) throw Error('Comparison changed.');
    };
    const check = (ok, reason) => {
      if (!ok) throw Error(reason);
    };
    const number = /^[+-]?(?:\d+\.?\d*|\.\d+)(?:e[+-]?\d+)?$/i;
    async function catalog() {
      check(typeof DecompressionStream === 'function', 'Open this tool in a browser with DecompressionStream support.');
      const packed = Uint8Array.from(atob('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'), c => c.charCodeAt(0));
      const stream = new Blob([packed]).stream().pipeThrough(new DecompressionStream('deflate'));
      return new Response(stream).json();
    }
    function validate([contrasts, pops, models], parts) {
      const [,, contrast, key] = parts;
      const ci = contrasts.findIndex(c => c[2] === contrast);
      const pi = pops.findIndex(p => contrast + '__' + p[0] === key);
      const match = models.find(([i, j]) => i === ci && j === pi);
      check(match, 'Unknown model. Download the full TSV for a single saved donor model.');
      const [id, project,, tissue, modality, design, a, b] = contrasts[ci];
      const [, level, pop] = pops[pi],
        [,, x, y, profiles, n] = match;
      const rev = parts[18] === 'reverse';
      const expected = [id, project, contrast, key, level, pop, tissue, modality, design, rev ? b : a, rev ? a : b, rev ? y : x, rev ? x : y, design === 'paired' ? x : x + y, profiles, n, 'log2_fold_change', 'group_1_minus_group_2', rev ? 'reverse' : 'forward', '/study?' + new URLSearchParams({
        id,
        tab: 'genes',
        model: key,
        reverse71: rev ? '1' : '0'
      })];
      check(parts.length === metadata.length && expected.every((v, j) => String(v) === parts[j]), 'Model details or direction do not match. Clear the gene filter and export the complete saved model.');
      return Object.fromEntries(metadata.map((k, j) => [k, expected[j]]));
    }
    function collect239(data, names, id, vals) {
      check(id && id.trim() === id && !/[\u0000-\u001f\ufffd]/.test(id) && id.length <= 256 && vals.length === 7, 'Malformed row in donor model TSV.');
      check(!names.has(id), 'Repeated gene in model. Use a single complete TSV.');
      names.add(id);
      const [effect, lo, hi, p, q, mean, t] = vals.map((x, k) => {
        if (!k && !x) return null;
        check(number.test(x) && Number.isFinite(+x), 'Invalid numeric value in donor model TSV.');
        return +x;
      });
      check(lo <= hi && p >= 0 && p <= 1 && q >= 0 && q <= 1 && q + 1e-12 >= p, 'Invalid interval, P or BH q in donor model TSV.');
      check(effect == null || effect >= lo && effect <= hi && (!effect || !t || Math.sign(effect) === Math.sign(t)), 'Inconsistent reference effect, interval or direction.');
      // Detach gene strings from the potentially large original TSV.
      data.push({
        gene: id.split('').join(''),
        effect,
        lo,
        hi,
        p,
        q,
        mean,
        t
      });
    }
    // Consume only the non-executable payload included in the initial workspace response.
    async function publicModel(key, reverse, packed, signal) {
      const valid = () => !signal.aborted;
      guard(valid);
      check(packed && packed.length < 24 * 1024 ** 2, 'Unavailable reference.');
      await next();
      guard(valid);
      const binary = atob(packed),
        bytes = new Uint8Array(binary.length);
      for (let i = 0; i < binary.length; i++) bytes[i] = binary.charCodeAt(i);
      const stream = new Blob([bytes]).stream().pipeThrough(new DecompressionStream('deflate'));
      const [parts, rows] = await new Response(stream).json();
      const meta = validate(await catalog(), parts);
      guard(valid);
      check(meta.model_key === key && meta.orientation === (reverse === '1' ? 'reverse' : 'forward') && Array.isArray(rows) && rows.length === meta.tested_genes, 'Incomplete reference.');
      const data = [],
        names = new Set();
      for (let i = 0; i < rows.length; i++) {
        if (i && i % 2048 === 0) {
          await next();
          guard(valid);
        }
        const [gene, ...vals] = rows[i];
        check(typeof gene === 'string' && vals.length === 7 && vals.every(Number.isFinite), 'Invalid public model values.');
        collect239(data, names, gene, vals);
      }
      return {
        meta,
        data
      };
    }
    async function parse(file, valid = () => true) {
      check(file && file.size && file.size <= 24 * 1024 ** 2, 'Choose a single complete donor model TSV (up to 24 MB).');
      const src = await file.text();
      guard(valid);
      // Avoid materializing an array of lines for arbitrary input. Only the first row needs its metadata split.
      let pos = src.charCodeAt(0) === 0xfeff ? 1 : 0;
      function line() {
        const stop = src.indexOf('\n', pos),
          end = stop < 0 ? src.length : stop;
        check(end - pos <= 4096, 'Expected the original tab-separated donor model file.');
        const text = src.slice(pos, end - (src.charCodeAt(end - 1) === 13 ? 1 : 0));
        pos = end + 1;
        return text;
      }
      check(line() === header && pos < src.length, 'Use Download TSV on an unfiltered saved donor expression model.');
      const first = line(),
        tail = first.split('\t').slice(fields.length);
      const meta = validate(await catalog(), tail);
      guard(valid);
      const suffix = '\t' + tail.join('\t'),
        data = [],
        names = new Set();
      for (let i = 0; i < meta.tested_genes; i++) {
        if (i && i % 2048 === 0) {
          await next();
          guard(valid);
        }
        check(!i || pos < src.length, 'Incomplete model. Clear all filters and export the full TSV.');
        const row = i ? line() : first;
        check(row.endsWith(suffix), 'Mixed model details or directions. Use one complete TSV.');
        const vals = row.slice(0, -suffix.length).split('\t');
        const id = vals.shift().replace(/^'(?=[=+@-])/, '');
        collect239(data, names, id, vals);
      }
      check(pos >= src.length, 'Extra rows found. Use a single complete TSV.');
      return {
        meta,
        data
      };
    }
    function ranks(group, key) {
      const order = Array.from(group, (_, i) => i).sort((i, j) => group[i][key] - group[j][key]);
      const r = new Float64Array(group.length);
      for (let i = 0, j = 0; i < order.length; i = j) {
        while (j < order.length && group[order[j]][key] === group[order[i]][key]) j++;
        for (let k = i; k < j; k++) r[order[k]] = (i + 1 + j) / 2;
      }
      return r;
    }
    function summary(group) {
      const n = group.length,
        m = (n + 1) / 2,
        X = ranks(group, 'x'),
        Y = ranks(group, 'y');
      let xx = 0,
        yy = 0,
        xy = 0,
        same = 0,
        zero = 0;
      for (let j = 0; j < n; j++) {
        const a = X[j] - m,
          b = Y[j] - m;
        xx += a * a;
        yy += b * b;
        xy += a * b;
        if (!group[j].sign) zero++;else if (group[j].sign > 0) same++;
      }
      return {
        n,
        same,
        opposite: n - same - zero,
        zero,
        rho: xx && yy ? xy / Math.sqrt(xx * yy) : null
      };
    }
    function compare(local, data) {
      // Only tested genes, once each after the workspace's RNA case normalization.
      const lookup = new Map(),
        hits = new Map();
      let missing = 0;
      for (const r of data) {
        const key = r.gene.toUpperCase();
        lookup.set(key, lookup.has(key) ? null : r);
      }
      for (const row of local) {
        const key = row.feature.toUpperCase();
        if (lookup.has(key)) hits.set(key, hits.has(key) ? null : row);
      }
      const pairs = [];
      let ambiguous = 0;
      for (const [gene, l] of hits) {
        const r = lookup.get(gene);
        if (!r || !l) {
          ambiguous++;
          continue;
        }
        const x = l.effect,
          y = r.effect;
        if (!Number.isFinite(x) || !Number.isFinite(y)) {
          missing++;
          continue;
        }
        pairs.push({
          l,
          r,
          x,
          y,
          sign: Math.sign(x) * Math.sign(y)
        });
      }
      return {
        pairs,
        missing,
        ambiguous,
        all: summary(pairs),
        subset: summary(pairs.filter(a => a.r.q < 0.05))
      };
    }
    function direction(stats, flip) {
      if (!flip) return stats;
      return {
        ...stats,
        same: stats.opposite,
        opposite: stats.same,
        rho: stats.rho === null ? null : -stats.rho
      };
    }
    const safe = x => {
      if (x == null) return '';
      if (typeof x === 'number') return String(x);
      const v = String(x).replace(/^[\s\u0000-\u001f]*[=+\-@]/, "'$&");
      return /["\t\n\r]/.test(v) ? '"' + v.replaceAll('"', '""') + '"' : v;
    };
    async function download({
      pairs,
      missing,
      ambiguous
    }, meta, flip, local, unit, valid) {
      const row = values => values.map(safe).join('\t');
      const order = flip ? [2, 1] : [1, 2];
      const orientation = flip ? meta.orientation === 'reverse' ? 'forward' : 'reverse' : meta.orientation;
      const fixed = [...Object.values(meta), orientation, ...order.map(i => meta['group_' + i]), ...order.map(i => meta['model_n_' + i]), unit, pairs.length, missing, ambiguous];
      const fixedTail = '\t' + row(fixed) + '\r\n';
      const head = Object.keys(local(pairs[0].l)).map(x => 'local_' + x).concat([...fields, ...metadata].map(x => 'ref_file_' + x));
      const cols = ['ref_used_orientation', 'ref_used_group_1', 'ref_used_group_2', 'ref_used_n_1', 'ref_used_n_2', 'local_effect_unit', 'shared_genes', 'excluded_missing_effect', 'excluded_ambiguous_name'];
      const parts = [row(['direction', 'ref_used_effect', 'ref_bh_q_lt_0.05', ...head, ...cols]) + '\r\n'];
      let block = '';
      for (let i = 0; i < pairs.length; i++) {
        if (i % 512 === 0) {
          if (i) {
            parts.push(block);
            block = '';
            await next();
          }
          guard(valid);
        }
        const {
          l,
          r,
          sign,
          y
        } = pairs[i];
        const s = flip ? -sign : sign;
        block += row([!s ? 'zero' : s > 0 ? 'same' : 'opposite', flip ? -y : y, r.q < 0.05, ...Object.values(local(l)), ...Object.values(r)]) + fixedTail;
      }
      parts.push(block);
      return new Blob(parts, {
        type: 'text/tab-separated-values;charset=utf-8'
      });
    }
    return {
      catalog,
      validate,
      parse,
      compare,
      direction,
      download,
      publicModel
    };
  }
  // Read one complete public reference before enabling the local workflow.
  function open239() {
    const payload = document.querySelector('template#model239');
    const query = location.search;
    if (!query.startsWith('?rna239=') && !payload) return;
    const link = !location.hash && /^\?rna239=([A-Za-z0-9_.-]{1,190})&reverse71=([01])$/.exec(query);
    let packed = payload?.content.textContent;
    payload?.remove();
    history.replaceState(history.state, '', location.pathname);
    const section = form.closest('.import47');
    const pane = document.createElement('section');
    pane.id = 'source239';
    pane.style.cssText = 'padding:13px 15px;margin:0 0 16px;border:1px solid #c8dced;background:#f3f8fc;overflow-wrap:anywhere';
    pane.innerHTML = '<div role="status" aria-live="polite"><strong>Loading the full donor model…</strong><span></span></div>' + '<div class="bar30" style="display:flex;flex-wrap:wrap;gap:8px;margin:8px 0 0"><button type="button" id="remove239">Cancel</button></div>';
    section.before(pane);
    const head = pane.querySelector('strong'),
      caption = pane.querySelector('span'),
      button = pane.querySelector('#remove239');
    const controller = new AbortController();
    let pending = true,
      locked = true,
      timer;
    const state = {
      ready: null,
      discard,
      caption266
    };
    function caption266() {
      if (!state.ready) return;
      const {
        meta: m,
        views
      } = state.ready;
      const reversed = model?.ticket === ticket && views.get(model)?.flip;
      const [a, b] = reversed ? [2, 1] : [1, 2];
      const sizes = m.design === 'paired' ? fmt(m.model_n_1) + ' donor pairs' : fmt(m['model_n_' + a]) + ' vs ' + fmt(m['model_n_' + b]) + ' donors';
      caption.textContent = ' · ' + m['group_' + a] + ' − ' + m['group_' + b] + ' · ' + sizes + ' · ' + fmt(m.tested_genes) + ' genes';
    }
    const block = ev => {
      ev.preventDefault();
      ev.stopImmediatePropagation();
      if (ev.target?.type === 'file') ev.target.value = '';
    };
    const events = ['change', 'click', 'drop', 'submit'];
    // File controls remain out of reach until the initial public model has been checked or cancelled.
    section.style.display = 'none';
    inp.disabled = meta.disabled = true;
    events.forEach(name => section.addEventListener(name, block, true));
    function unlock() {
      if (!locked) return;
      locked = false;
      events.forEach(name => section.removeEventListener(name, block, true));
      section.style.removeProperty('display');
      inp.disabled = meta.disabled = false;
    }
    function detach() {
      clearTimeout(timer);
      controller.abort();
      pending = false;
      removeEventListener('pagehide', leaving);
      unlock();
    }
    function discard() {
      if (!pane.isConnected) return;
      state.ready = null;
      detach();
      pane.remove();
    }
    function remove() {
      const active = !!state.ready;
      discard();
      if (active) $('#clear233')?.click();
    }
    function leaving() {
      if (pending) discard();
    }
    function fail() {
      if (!pending) return;
      detach();
      head.textContent = 'Public reference unavailable.';
      caption.textContent = ' You can still import a complete donor TSV after an RNA comparison.';
      button.textContent = 'Dismiss';
    }
    function show(source) {
      if (!pending) return;
      clearTimeout(timer);
      pending = false;
      state.ready = source;
      const m = source.meta;
      head.textContent = 'RNA reference · ' + m.project + ' · ' + m.tissue + ' · ' + m.population;
      source.views = new WeakMap();
      caption266();
      button.textContent = 'Remove reference';
      const prompt = document.createElement('strong');
      prompt.textContent = 'Select your RNA input';
      prompt.style.flexBasis = '100%';
      button.before(prompt);
      for (const [key, title] of [['bulk', 'Normalized log expression'], ['counts', 'Raw counts']]) {
        const item = document.createElement('button');
        item.type = 'button';
        item.className = 'primary';
        item.textContent = title;
        item.dataset.input239 = key;
        item.onclick = () => {
          if (!state.ready || !locked) return;
          unlock();
          type201(key);
          for (const b of pane.querySelectorAll('[data-input239]')) b.remove();
          prompt.remove();
          kind.focus({
            preventScroll: true
          });
        };
        button.before(item);
      }
    }
    button.onclick = remove;
    if (!link || !packed || inp.files.length || meta.files.length || stored || worker) {
      packed = '';
      fail();
      return state;
    }
    addEventListener('pagehide', leaving);
    timer = setTimeout(fail, 25000);
    localRef233().publicModel(link[1], link[2], packed, controller.signal).then(show, fail);
    packed = '';
    return state;
  }
  function attach233(target, current) {
    const box = document.createElement('details');
    box.id = 'ref233';
    box.className = 'manual47';
    box.style.overflowWrap = 'anywhere';
    box.innerHTML = '<summary>Compare gene directions with a saved donor model</summary>' + '<p>From a study, open one saved donor expression model, clear gene filters and use Download TSV. Compare all tested genes locally in this browser.</p>' + '<div class="bar30"><button type="button" id="open233">Choose donor TSV</button><input hidden type="file" id="file233" accept=".tsv,.txt" aria-label="Complete donor TSV">' + '<button type="button" id="clear233" hidden>Remove reference</button><span role="status"></span></div><div id="output233"></div>';
    target.before(box);
    const get = s => box.querySelector(s);
    const input = get('#file233'),
      remove = get('#clear233'),
      msg = get('[role=status]'),
      out = get('#output233');
    let rev = 0;
    const clear = () => {
      ++rev;
      out.replaceChildren();
      msg.textContent = '';
      input.value = '';
      remove.hidden = true;
    };
    const intro = box.querySelector('p'),
      original = intro.textContent;
    remove.onclick = () => {
      source239?.discard();
      clear();
      intro.textContent = original;
    };
    get('#open233').onclick = () => input.click();
    input.onchange = () => {
      const file = input.files[0];
      if (!file) return;
      display(file);
    };
    if (source239?.ready) {
      intro.textContent = 'Using the complete public model. Choose a donor TSV to replace it.';
      box.open = true;
      display(null);
    }
    function retry266(view, valid) {
      msg.textContent = 'Public reference not replaced. ' + view.issue;
      const restore = document.createElement('button');
      restore.type = 'button';
      restore.id = 'restore266';
      restore.textContent = 'Use previous public reference';
      restore.onclick = () => {
        if (!valid() || !source239?.ready) return;
        delete view.issue;
        display(null);
      };
      out.replaceChildren(restore);
    }
    async function display(file) {
      clear();
      const id = rev,
        valid = () => id === rev && box.isConnected && model === current && ticket === current.ticket;
      remove.hidden = false;
      const view = source239?.ready?.views.get(current);
      if (!file && view?.issue) return retry266(view, valid);
      msg.textContent = 'Checking the full reference…';
      try {
        const tools = localRef233();
        const {
          meta,
          data
        } = file ? await tools.parse(file, valid) : source239.ready;
        if (!valid()) return;
        const match = !file && view?.match || tools.compare(current.rows, data);
        const m = current.model,
          paired = m.paired,
          unit = stored.unit;
        const local = family194(current.rows, false, m).exportRow;
        const refNames = [meta.group_1, meta.group_2],
          sizes = [meta.model_n_1, meta.model_n_2];
        const title = (i, names, ns, pair, u) => names[i] + ' − ' + names[1 - i] + ' (' + (pair ? fmt(ns[0]) + ' pairs' : fmt(ns[i]) + ' vs ' + fmt(ns[1 - i]) + ' ' + u) + ')';
        const study = file ? null : view || {
          match,
          flip: false
        };
        if (study && !view) source239.ready.views.set(current, study);
        let flip = !!study?.flip;
        msg.textContent = fmt(meta.tested_genes) + ' reference tests · ' + fmt(current.rows.length) + ' local tests';
        out.innerHTML = '<p><strong>Local</strong> <span id="local233"></span><br><strong id="project233"></strong> <span id="reference233"></span></p>' + '<div class="bar30"><button type="button" id="flip233">Reverse reference</button><button type="button" id="save233">Shared genes TSV ↓</button></div>' + '<div class="scroll30" style="max-width:570px"><table class="grid30" style="width:100%;table-layout:fixed" aria-label="Gene direction agreement"><thead><tr><th scope="col">Measure</th><th scope="col">All tested</th><th scope="col" style="white-space:normal">Ref. BH q &lt; 0.05</th></tr></thead><tbody></tbody></table></div>' + '<p id="notes233"></p>';
        get('#local233').textContent = title(0, selected, [m.n1, m.n2], paired, m.donors ? 'donors' : 'samples') + ' · Δ ' + unit + ' · design counts';
        get('#project233').textContent = meta.project + ' · ' + meta.tissue + ' · ' + meta.population;
        const reverse = get('#flip233'),
          save = get('#save233');
        const exclusions = [match.ambiguous && fmt(match.ambiguous) + ' ambiguous names', match.missing && fmt(match.missing) + ' missing effects'].filter(Boolean);
        const notes = [!match.all.n && 'No unique shared gene with two finite effects.', exclusions.length && 'Excluded matches: ' + exclusions.join(' and ') + '.', 'Unique gene symbols, ignoring case. Zero means either effect is zero.', (match.all.rho == null || match.subset.rho == null) && 'ρ needs two or more genes and variation on both sides.', file ? 'Descriptive only. File consistency checked. Cohort overlap unknown.' : 'Descriptive only. Cohort overlap unknown.'];
        get('#notes233').textContent = notes.filter(Boolean).join(' ');
        save.hidden = !match.all.n;
        const paint = () => {
          get('#reference233').textContent = ' · ' + title(+flip, refNames, sizes, meta.design === 'paired', 'donors') + ' · log₂ fold change · ' + (file ? flip ? 'reversed from file' : 'as exported' : flip ? 'reversed from study' : 'as selected in study');
          reverse.textContent = flip ? file ? 'Restore file direction' : 'Restore study direction' : 'Reverse reference';
          const cols = [match.all, match.subset].map(s => tools.direction(s, flip));
          const labels = {
            n: 'Shared',
            same: 'Same',
            opposite: 'Opposite',
            zero: 'Zero',
            rho: 'Spearman ρ'
          };
          get('tbody').innerHTML = Object.entries(labels).map(([k, name]) => {
            const render = x => k !== 'rho' ? fmt(x) : x === null ? '—' : x.toFixed(3);
            return '<tr><th scope="row">' + name + '</th>' + cols.map(s => '<td>' + render(s[k]) + '</td>').join('') + '</tr>';
          }).join('');
        };
        paint();
        if (file) {
          source239?.discard();
          intro.textContent = original;
        }
        reverse.onclick = () => {
          if (!valid()) return;
          flip = !flip;
          if (study) {
            study.flip = flip;
            source239.caption266();
          }
          paint();
        };
        save.onclick = async () => {
          if (!valid() || save.disabled || !match.all.n) return;
          reverse.disabled = save.disabled = true;
          save.textContent = 'Preparing TSV…';
          try {
            const blob = await tools.download(match, meta, flip, local, unit, valid);
            if (valid()) dl('HiMOHub_gene_directions.tsv', blob);
          } catch {
            if (valid()) msg.textContent = 'Could not prepare the TSV. Try again.';
          } finally {
            reverse.disabled = save.disabled = false;
            save.textContent = 'Shared genes TSV ↓';
          }
        };
      } catch (err) {
        if (valid()) {
          out.replaceChildren();
          const problem = err.name === 'Error' ? err.message : 'Could not read this donor TSV. Choose the original complete file.';
          if (file && view && source239?.ready) {
            view.issue = problem;
            retry266(view, valid);
          } else msg.textContent = problem;
        }
      }
    }
  }
  function result() {
    const {
        rows,
        programs,
        model: m
      } = model,
      pick189 = {
        active: false,
        items: []
      };
    $('#cmp47').disabled = false;
    $('#msg47').textContent = 'Design · ' + (stored.annotation?.donor_column ? 'Donor IDs from ' + stored.annotation.donor_column + ' · ' : '') + (m.paired ? m.n1 + ' complete pairs · paired t test' : m.n1 + ' vs ' + m.n2 + (m.donors ? ' donors' : ' samples') + ' · Welch t test') + (m.excluded ? ' · ' + m.excluded + ' unmatched excluded' : '');
    const t = $('#test47');
    const showPrograms176 = programs.length || model.scores176?.length;
    t.innerHTML = (showPrograms176 ? '<div class="bar30">' + sel('type47', 'Test', options([['rows', 'Features'], ['scores', 'Programs']])) + '</div>' : '') + '<div id="diff47"></div>';
    if (model.dropped176) attach194(t, m);
    function render() {
      const set = $('[name=type47]')?.value === 'scores',
        r = set ? programs : rows;
      const target = set && programView99 && programState99?.target;
      const query = target && programs.some(row => row.feature === target) ? target : '';
      $('#noTest99')?.remove();
      if (target && !query) {
        const note = document.createElement('p');
        note.id = 'noTest99';
        note.setAttribute('role', 'status');
        note.textContent = target + ' was not testable for this contrast. Showing all testable programs.';
        $('#diff47').before(note);
      }
      $('#bridge143')?.remove();
      $('#ref233')?.remove();
      if (!set && r.length && model.dropped176 && ['bulk', 'counts'].includes(stored.kind)) attach233($('#diff47'), model);
      if (set && programs.length) attach143(t, programs, m, query);
      window.renderComparison44($('#diff47'), {
        query,
        context: 'upload/' + uploadId + '/' + (set ? 'programs' : 'features'),
        title: selected[0] + ' − ' + selected[1],
        unit: set ? 'Δ score' : 'Δ ' + stored.unit,
        rows: r,
        file: 'HiMOHub_' + (set ? 'programs' : 'features')
      });
      if (model.dropped176) counts176($('#diff47'), r, set, m, query, pick189);
    }
    if (showPrograms176) {
      const family = $('[name=type47]');
      if (programView99) family.value = 'scores';
      family.onchange = () => {
        programView99 = family.value === 'scores';
        render();
      };
    } else if (programView99) {
      $('#msg47').textContent += ' · No testable programs. Showing features.';
    }
    render();
  }
  let source239;
  update();
  const example309 = !location.search && kinds.find(([key]) => location.hash === '#example=' + key);
  source239 = open239();
  if (example309 && !source239 && !local309()) {
    history.replaceState(history.state, '', location.pathname);
    begin(example309[0]);
  }
})();
(() => {
  const nav = document.querySelector('.switch51');
  if (!nav) return;
  nav.classList.add('location69');
  nav.setAttribute('aria-label', 'Upload and analysis modes');
  for (const [route, description] of [['/workspace', 'CSV, TSV · In this browser'], ['/mapping', 'H5AD, Seurat, 10x · On the server']]) {
    const link = nav.querySelector('a[href="' + route + '"]');
    if (!link) continue;
    const note = document.createElement('span');
    link.setAttribute('aria-label', link.textContent.trim());
    note.id = route === '/workspace' ? 'browserMode69' : 'serverMode69';
    link.setAttribute('aria-describedby', note.id);
    note.textContent = description;
    link.append(note);
  }
})();
