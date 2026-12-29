'use strict';

window.signature30 = async function (root, par) {
  const id = Number(par.get('id') || 137),
    f = await scget(id, 'info'),
    ext = await get('/api/sc30?view=donorinfo&id=' + id);
  const fields = {
      ...f.fields,
      ...ext.fields,
      general: []
    },
    example = 'STAT1, ISG15, MX1';
  root.innerHTML = '<h2>Custom gene signature</h2><form><label>Gene symbols<textarea name="gene" rows="3" maxlength="12000" style="display:block;width:100%;padding:9px;margin:6px 0;font:16px Arial;color:#112440;border:1px solid #a2b9d1">' + e(par.get('gene') || example) + '</textarea></label><div class="bar30"><label class="grow30">Read a local gene list<input type="file" accept=".txt,.tsv,.csv,text/plain"></label>' + group30(fields, 'group') + sel('method', 'Across genes', opts([['mean', 'Mean'], ['median', 'Median']])) + '<button class="primary">Score signature</button></div></form><p>Enter up to 128 symbols separated by spaces, commas or newlines. The file stays on your device. Only symbols are sent to HiMOHub.</p><div data-results aria-live="polite"></div>';
  const form = root.querySelector('form'),
    out = root.querySelector('[data-results]'),
    file = form.querySelector('[type=file]');
  for (const k of ['group', 'method']) if ([...form.elements[k].options].some(o => o.value === par.get(k))) form.elements[k].value = par.get(k);
  const parse = s => {
    const names = [...new Set(s.trim().split(/[\s,;]+/).filter(Boolean).map(x => x.toUpperCase()))];
    if (!names.length || names.length > 128) throw Error('Enter 1 to 128 distinct gene symbols.');
    if (names.some(x => !/^[A-Z0-9_.-]{1,60}$/.test(x))) throw Error('Use gene symbols only. Remove headers, comments and extra columns.');
    return names.join(',');
  };
  file.onchange = async () => {
    const f = file.files[0];
    if (!f) return;
    try {
      if (f.size > 65536) throw Error('Choose a plain text list smaller than 64 KB.');
      let txt = (await f.text()).replace(/^\s*(gene(?:[ _]symbol)?s?|symbol)\s*\r?\n/i, '');
      form.gene.value = parse(txt).replaceAll(',', ', ');
      out.textContent = 'List loaded. Select Score signature to submit the symbols.';
    } catch (ex) {
      err30(out, ex);
    }
    file.value = '';
  };
  let token = 0;
  async function run() {
    const seq = ++token;
    try {
      const args = {
        id,
        gene: parse(form.gene.value),
        group: form.group.value,
        method: form.elements.method.value
      };
      const url = ur('/api/signature30/download', args);
      if (url.length > 4400) throw Error('This list is too long for a single request. Shorten it and retry.');
      out.textContent = 'Scoring profiles…';
      const a = await get(ur('/api/signature30', args));
      if (seq !== token) return;
      const complete = a.coverage.filter(g => g.status === 'Complete'),
        present = a.coverage.filter(g => g.measured);
      out.innerHTML = '<div class="spread"><h3>' + fmt(a.measured) + ' of ' + fmt(a.n) + ' profiles scored</h3>' + (a.measured ? b30(url, 'Download profile scores') : '') + '</div><p>' + present.length + ' of ' + a.coverage.length + ' genes measured in this project. Each score uses the ' + e(args.method) + ' of log expression across all requested genes in one profile. Measured zeros count. Missing genes give an unavailable score.</p><details ' + (complete.length < a.coverage.length ? 'open' : '') + '><summary>Gene coverage</summary>' + table30({
        symbol: 'Gene',
        measured: 'Measured profiles',
        status: 'Coverage'
      }, a.coverage, {
        symbol: r => geneLink(r.symbol)
      }) + '</details>';
      if (present.length < a.coverage.length && present.length || !a.measured && complete.length) {
        const keep = present.length < a.coverage.length ? present : complete;
        const btn = el('button', 'Score only ' + keep.length + ' ' + (keep === present ? 'measured' : 'fully covered') + ' genes');
        btn.onclick = () => {
          form.gene.value = keep.map(g => g.symbol).join(', ');
          run();
        };
        out.append(btn);
      }
      if (!a.measured) {
        out.append(el('p', 'No profiles have all requested genes. Check the coverage table.'));
        return;
      }
      const map = el('div'),
        vio = el('div'),
        tbl = el('div');
      out.append(map, el('h3', 'Distribution by ' + e(form.group.selectedOptions[0].text)), vio, tbl);
      map30(map, a.map, fields[args.group]);
      if (a.measured < a.n) map.append(el('p', 'Tan points indicate profiles without a complete gene panel.'));
      if (!a.rows.some(t => t.mean > 0)) vio.append(el('p', 'All measured scores are zero.'));
      const chart = el('div'),
        view = el('div', '', 'bar30');
      if (a.rows.length > 16) {
        view.innerHTML = sel('page', 'Groups', options(Array.from({
          length: Math.ceil(a.rows.length / 16)
        }, (_, j) => [j, j * 16 + 1 + ' – ' + Math.min(a.rows.length, (j + 1) * 16)])));
        vio.append(view);
      }
      vio.append(chart);
      function draw() {
        const start = 16 * Number(view.querySelector('select')?.value || 0);
        violin30(chart, {
          id,
          maximum: a.maximum,
          rows: a.rows.slice(start, start + 16)
        }, a.map.gene);
      }
      view.onchange = draw;
      draw();
      pages30(tbl, a.rows.map(({
        hist,
        ...stats
      }) => stats), {
        label: 'Group',
        profiles: 'Profiles',
        n: 'Scored',
        mean: 'Mean',
        q25: 'Q1',
        q50: 'Median',
        q75: 'Q3'
      }, {}, 'HiMOHub_' + id + '_signature_groups');
      if (args.method === 'mean') {
        const btn = el('button', 'Compare signature means by tissue and cell type'),
          other = el('div');
        out.append(btn, other);
        btn.onclick = async () => {
          try {
            btn.disabled = true;
            const t = await get(ur('/api/signature30', {
              ...args,
              view: 'compare'
            }));
            other.innerHTML = '<p>Each row represents a cell type from a single-tissue project with complete gene coverage in that group. Means are calculated across profiles. Use the filter to select a tissue or cell type.</p>';
            const body = el('div');
            other.append(body);
            pages30(body, t.rows, {
              project: 'Study',
              tissue: 'Tissue',
              lineage: 'Cell type',
              n: 'Profiles',
              score: 'Mean score'
            }, {
              project: r => studyLink(r.id, {
                tab: 'signature',
                gene: args.gene
              })
            }, 'HiMOHub_signature_tissues');
          } catch (ex) {
            err30(other, ex);
            btn.disabled = false;
          }
        };
      }
    } catch (ex) {
      if (token === seq) err30(out, ex);
    }
  }
  form.onsubmit = ev => {
    ev.preventDefault();
    run();
  };
  await run();
};
