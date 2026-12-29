window.clean48 = v => ({
  healthy_label: 'Healthy',
  control_label: 'Control',
  case_untyped: 'Case (unspecified)',
  case: 'Case'
})[v] || v;
window.replicated48 = ["ArrayExpress/E-MTAB-14039", "ArrayExpress/E-MTAB-8322", "CELLxGENE/0e5c75da-7bc9-4a2c-83fc-ef1e378bd5f9", "CELLxGENE/0f4865d5-8000-4f68-8ac7-f5efea9e5e70", "CELLxGENE/19053a82-9c89-4fb8-bd19-d7b1800b0b7b", "CELLxGENE/1e5bd3b8-6a0e-4959-8d69-cafed30fe814", "CELLxGENE/218acb0f-9f2f-4f76-b90b-15a4b7c7f629", "CELLxGENE/2dc198e1-e0a6-4e88-b7a3-4b66be7e4a4a", "CELLxGENE/37a17b78-4864-4a42-b67b-31c00962795a", "CELLxGENE/3d8d8c97-9c3b-4743-881d-40a5f42fa560", "CELLxGENE/4b6af54a-4a21-46e0-bc8d-673c0561a836", "CELLxGENE/5c97eeeb-7e52-44b3-b010-b832b1f5424c", "CELLxGENE/5e9d9956-b1f8-4b59-9c67-91d13b47c8bd", "CELLxGENE/789ad837-9bf5-436c-9b60-9f1153546e4c", "CELLxGENE/8e47ed12-c658-4252-b126-381df8d52a3d", "CELLxGENE/8fbed309-d3d4-441b-b3ff-e2dcbcec2d35", "CELLxGENE/9bfecd44-e6b5-4072-9b64-cb7f0a117f88", "CELLxGENE/9f222629-9e39-47d0-b83f-e08d610c7479", "CELLxGENE/9fcb0b73-c734-40a5-be9c-ace7eea401c9", "CELLxGENE/a199ca73-035d-44e2-9893-4c493151db21", "CELLxGENE/a37f857c-779f-464e-9310-3db43a1811e7", "CELLxGENE/b0ef440b-e303-4ad2-ada8-ce13336280ba", "CELLxGENE/b61a921b-7fa3-4b42-b455-aaaf32447920", "CELLxGENE/b796f27e-e191-4f2d-b40c-e6ac58163b4e", "CELLxGENE/d18736c3-6292-4379-919a-d6d973204c87", "CELLxGENE/df1edb87-e512-43ae-b5f4-cb179cfc2bb4", "CELLxGENE/e365d9c0-f30c-48b5-9839-f93ee12f9013", "CELLxGENE/ee782eb7-51c5-4742-ad1c-fb52ebea9719", "CELLxGENE/f2b69d9b-9f75-4a76-8c50-e44774680a7d", "CELLxGENE/fe4b89d5-461e-440c-a5a8-621b37b122c0", "CELLxGENE/fe7aae33-6f7c-41a5-8d29-9996a9ddf1ab", "DDBJ GEA/E-GEAD-872", "GSE103027", "GSE104087", "GSE104471", "GSE106648", "GSE107143", "GSE109446", "GSE110607", "GSE111396", "GSE111942", "GSE117929", "GSE118468", "GSE119078", "GSE121192", "GSE123003", "GSE130491", "GSE133028", "GSE135905", "GSE136831", "GSE137716", "GSE138653", "GSE146116", "GSE148000", "GSE149759", "GSE151017", "GSE151278", "GSE152084", "GSE157651", "GSE159354", "GSE161485", "GSE164468", "GSE166207", "GSE166373", "GSE167363", "GSE168191", "GSE169136", "GSE171213", "GSE173081", "GSE173706", "GSE175453", "GSE179801", "GSE180759", "GSE182608", "GSE194078", "GSE198972", "GSE200376", "GSE202379", "GSE207633", "GSE209635", "GSE212837", "GSE213849", "GSE214088", "GSE217124", "GSE217235", "GSE227781", "GSE228421", "GSE229173", "GSE231794", "GSE231993", "GSE233844", "GSE234713", "GSE241366", "GSE244515", "GSE247524", "GSE249793", "GSE253568", "GSE266616", "GSE267033", "GSE267170", "GSE268626", "GSE270667", "GSE277276", "GSE278330", "GSE279570", "GSE282122", "GSE283625", "GSE292979", "GSE296117", "GSE298578", "GSE302339", "GSE303481", "GSE307297", "GSE309906", "GSE314158", "GSE315728", "GSE32146", "GSE32148", "GSE335789", "GSE335977", "GSE342074", "GSE345981", "GSE354519", "GSE40360", "GSE40576", "GSE42861", "GSE42921", "GSE46394", "GSE46650", "GSE48325", "GSE52074", "GSE53849", "GSE56553", "GSE59250", "GSE61257", "GSE61258", "GSE61259", "GSE63315", "GSE63704", "GSE72364", "GSE73894", "GSE75679", "GSE82218", "GSE84743", "GSE87095", "HCA/2b81ecc4-6ee0-438f-8c5b-c10b2464069e", "HCA/5bd01deb-01ee-4611-8efd-cf0ec5f56ac4", "HCA/cdabcf0b-7602-4abf-9afb-3b410e545703"];
window.programEvidence48 = async function (title) {
  const z = await get('/replication/evidence.json'),
    root = '/replication',
    query = new URLSearchParams(location.search),
    project = query.get('project') || '';
  const tabs = {
    rna: 'Donor RNA',
    meth: 'Promoter methylation',
    cross: 'Matched gene panels',
    spatial: 'Spatial RNA & protein',
    catalog: 'All 85 programs'
  };
  const short = p => p.startsWith('CELLxGENE/') ? 'CELLxGENE ' + p.slice(10, 18) : p;
  function render(key, term) {
    if (key === 'catalog') return catalog();
    const props = {
      rna: ['Myeloid weight across 42 sources', 'S100 had a higher relative myeloid weight than interferon (IFN) in all 42 sources. Both scores increased in cases. The difference in weights changed little between cases and controls.', 'The weight is the monocyte and macrophage score divided by its sum with the T cell score. The gap is S100 minus IFN. Each estimate gives the two groups equal weight. A dash marks a contrast outside the matched two-lineage analysis.', 'Change in mean log₂(CPM + 1)', z.effects.filter(r => /_[MT]$/.test(r.endpoint)).map(r => [r.endpoint.replace('_M', ' · Monocytes / macrophages').replace('_T', ' · T cells'), r.mean, r.lo, r.hi, r.q])],
      meth: ['Relative promoter methylation', 'The IFN–S100 difference was lower in lupus B cells and higher in ulcerative colitis mucosa. No matched compartment interaction passed correction.', 'Case minus reference for the IFN score relative to S100, after matching background genes by promoter probe coverage and CpG island context. Models retain the original scale. Adjusted P values cover 93 tests.', 'Change in β (IFN minus S100)', z.meth.filter(r => r.focus).map(r => [r.project + (r.tissue.toLowerCase().includes('colon') ? ' · UC mucosa' : ' · SLE B cells'), r.effect, r.ci_low, r.ci_high, r.q])],
      cross: ['RNA in the same 41 genes', 'Both lupus B cell studies showed a relative increase in IFN expression. The estimates for colonic tissue were less precise.', 'We compared the same 22 IFN and 19 S100 genes across independent assay datasets. Individuals were not paired across assays. The two GSE231993 estimates share donors.', 'Change in IFN minus S100 RNA score', z.cross.map(r => [short(r.project) + ' · ' + (r.cluster === 'Total' ? 'Colon' : r.cluster === 'B' ? 'B cells' : 'Epithelium'), r.delta, r.lo, r.hi, r.q])],
      spatial: ['S100A8 and S100A9 in protein-defined compartments', 'Relative to nine other S100 program transcripts, S100A8 and S100A9 were enriched in the PanCK-high compartment in skin and in the CD45-high compartment in colectomy tissue.', 'Each estimate compares RNA counts in PanCK-high, CD45-low cells with the reciprocal gate in the same field. Antibody staining defines compartments. The mixed colon study uses specimens as units. The other two use participants.', 'Transcript odds ratio', z.spatial.filter(r => r.test === 'pair').map(r => [r.tissue + ' · ' + r.project, r.odds_ratio, r.odds_ratio_lo, r.odds_ratio_hi, r.q])]
    };
    const [headline, summary, detail, axis, points] = props[key],
      ratio = key === 'spatial';
    const f = x => x == null ? '—' : Math.abs(x) > 0 && Math.abs(x) < .001 ? x.toExponential(2) : x.toFixed(3);
    const b = Math.max(...points.flatMap(r => r.slice(2, 4).map(t => Math.abs(ratio ? Math.log2(t) : t)))) * 1.07;
    const pct = t => (50 + 48 * (ratio ? Math.log2(t) : t) / b).toFixed(2) + '%';
    const ci = points.map(([label, v, l, h, q]) => '<div class="est48"><b>' + e(label) + '</b><div class="interval48"><i style="left:' + pct(l) + ';right:' + pct(ratio ? 1 / h : -h) + '"></i><span style="left:' + pct(v) + ';background:' + (v > (ratio ? 1 : 0) ? '#c94634' : '#226698') + '"></span></div><span>' + f(v) + ' (' + f(l) + ', ' + f(h) + ')</span><span>' + f(q) + '</span></div>').join('');
    const notice = '<section class="headline48"><h2>' + headline + '</h2><p>' + summary + '</p><div class="scroll48"><div class="est48 head48"><b>Comparison</b><b>' + axis + '</b><b>Estimate (95% CI)</b><b>BH q</b></div>' + ci + '</div><details><summary>How to read these estimates</summary><p>' + detail + ' The vertical line marks ' + (ratio ? 'an odds ratio of 1 on a log scale.' : 'zero.') + '</p></details></section>';
    const opts = Object.entries(tabs).map(([k, v]) => '<button type="button" data-key="' + k + '" aria-pressed="' + (k === key) + '">' + v + '</button>').join('');
    title('Program evidence', 'replication', '', '<div id="rep48"><nav>' + opts + '</nav>' + notice + '<div class="tools48"><input type="search" id="q48" value="' + e(term) + '" placeholder="Filter studies" aria-label="Filter studies"><strong id="count48"></strong>' + b30(root + '/Program_evidence.xlsx', 'All results · XLSX') + '</div><div class="scroll48" id="table48"></div></div>');
    const box = document.getElementById('q48');
    function update() {
      const rows = z[key].filter(r => [r.project, r.tissue, r.case, r.reference, r.context, r.test, r.cluster].join(' ').toLowerCase().includes(box.value.trim().toLowerCase()));
      const cols = {
        rna: ['Tissue', 'Contrast', 'Donors', 'Matched donors', 'Weight gap', 'Change in gap', 'IFN change', 'S100 change'],
        meth: ['Material', 'Contrast', 'n', 'Scale', 'Difference', '95% CI', 'BH q'],
        cross: ['Material', 'Population', 'Donors', 'Difference', '95% CI', 'BH q'],
        spatial: ['Material', 'RNA', 'Units', 'Odds ratio', '95% CI', 'BH q']
      }[key];
      const t = rows.map(r => {
        const values = key === 'rna' ? [r.tissue, r.case + ' vs ' + r.reference, r.case_donors + ' / ' + r.reference_donors, r.n1 ? r.n1 + ' / ' + r.n2 : '—', f(r.average_gap), f(r.gap), f(r.IFN_intensity), f(r.S100_intensity)] : key === 'meth' ? [r.tissue, r.case + ' vs ' + r.reference, r.n_case + ' / ' + r.n_ref, r.scale, f(r.effect), f(r.ci_low) + ' to ' + f(r.ci_high), f(r.q)] : key === 'cross' ? [r.context, r.cluster, r.n_case + ' / ' + r.n_ref, f(r.delta), f(r.lo) + ' to ' + f(r.hi), f(r.q)] : [r.tissue, r.test === 'pair' ? 'S100A8 + S100A9' : r.test, r.n, f(r.odds_ratio), f(r.odds_ratio_lo) + ' to ' + f(r.odds_ratio_hi), f(r.q)];
        return '<tr><td>' + a30(r.url, short(r.project)) + '</td>' + values.map(v => '<td>' + e(String(v)) + '</td>').join('') + '</tr>';
      }).join('');
      document.getElementById('count48').textContent = rows.length + (rows.length === 1 ? ' result' : ' results');
      document.getElementById('table48').innerHTML = t ? '<table><thead><tr><th>Study</th>' + cols.map(v => '<th>' + v + '</th>').join('') + '</tr></thead><tbody>' + t + '</tbody></table>' : '<p>No matching studies.</p>';
    }
    box.oninput = update;
    update();
    document.querySelectorAll('#rep48 [data-key]').forEach(t => t.onclick = () => {
      history.replaceState(null, '', root + '?tab=' + t.dataset.key);
      render(t.dataset.key, '');
    });
  }
  function catalog() {
    const selector = '<section class="tools48"><label>Gene or program <input id="gene48" type="search" placeholder="e.g. CXCL9"></label><label>Program <select id="set48"></select></label>' + b30(root + '/Program_evidence.xlsx', 'All results · XLSX') + '</section>';
    const nav = Object.entries(tabs).map(([k, v]) => '<button type="button" data-key="' + k + '" aria-pressed="' + (k === 'catalog') + '">' + v + '</button>').join('');
    title('Program evidence', 'replication', '', '<div id="rep48"><nav>' + nav + '</nav><br>' + selector + '<div id="setOut48"></div></div>');
    const f = document.getElementById('gene48'),
      select = document.getElementById('set48'),
      output = document.getElementById('setOut48');
    const num = x => x == null ? '—' : Math.abs(x) < .001 && x !== 0 ? x.toExponential(2) : x.toFixed(3);
    const line = (x, y) => '<tr><td>' + x + '</td>' + y.map(n => '<td>' + e(String(n)) + '</td>').join('') + '</tr>';
    const table = (cols, rows) => '<div class="scroll48"><table><thead><tr>' + cols.map(c => '<th>' + c + '</th>').join('') + '</tr></thead><tbody>' + rows.join('') + '</tbody></table></div>';
    function draw() {
      const t = z.catalog.find(s => s.name === select.value);
      if (!t) {
        output.textContent = 'No matching program.';
        return;
      }
      const labels = {
        Total: 'All captured populations',
        MonoMac: 'Monocytes / macrophages',
        T: 'T cells',
        B: 'B cells',
        DC: 'Dendritic cells',
        NK: 'Natural killer cells',
        ILC: 'Innate lymphoid cells',
        OPC: 'Oligodendrocyte precursors'
      };
      const key69 = new Map(Object.entries({
        "Interferon response": "PF004",
        "Mitotic cell cycle": "PF006",
        "S100 inflammatory response": "PF011",
        "Vascular inflammatory response": "PF068",
        "Cellular stress response": "PF021",
        "Immediate early inflammatory response": "PF001",
        "OSM and HBEGF expression": "PF075",
        "CHI3L2-associated response": "PF036",
        "Cytotoxic lymphocyte activity": "PF009",
        "IL4I1 and IDO1 expression": "PF085",
        "Scavenger receptor expression": "PF071",
        "Lymphoid chemokine expression": "PF045",
        "Complement and matrix remodeling": "PF014",
        "GPNMB-associated lipid remodeling": "PF070",
        "Hyaluronan turnover": "PF079",
        "Epithelial stress response": "PF007",
        "IL1R2-associated myeloid response": "PF016",
        "PLVAP-associated vascular identity": "PF084",
        "PKHD1L1-associated vascular identity": "PF039",
        "VEGFA and AREG expression": "PF081",
        "BRIP1 and CENPK expression": "PF065",
        "FOLR2-associated macrophage identity": "PF077",
        "Chitinase and metalloproteinase expression": "PF078",
        "CHI3L1-associated matrix turnover": "PF019",
        "CXCL13 and IL21 expression": "PF017",
        "H2AC11-associated histone expression": "PF040",
        "MLPH and FER1L6 expression": "PF055",
        "Fibrillar collagen expression": "PF074",
        "UTY and LRRN3 expression": "PF035",
        "IGF1 and FGF10 expression": "PF034",
        "HLA-DQA2 and FIBCD1 expression": "PF033",
        "FYB1 and LTB expression": "PF032",
        "UTY and ZFY expression": "PF010",
        "Plasmacytoid dendritic cell identity": "PF020",
        "Motile cilia assembly": "PF022",
        "Intestinal epithelial secretion": "PF002",
        "Intestinal nutrient absorption": "PF024",
        "Enteroendocrine secretion": "PF025",
        "L1TD1 and CA2 expression": "PF026",
        "CPVL and NRG3 expression": "PF023",
        "DPEP2 and RADIL expression": "PF072",
        "SDR16C5 and PERP expression": "PF069",
        "HMGA2-AS1 and VEGFC expression": "PF063",
        "LINC00463 and SIM2 expression": "PF066",
        "CPAMD8 and CYP4F12 expression": "PF057",
        "Mural cell contractility": "PF059",
        "Perivascular matrix organization": "PF060",
        "EYA4 and MCOLN2 expression": "PF061",
        "FABP4-associated lipid handling": "PF056",
        "NXPH4 and HRK expression": "PF054",
        "TOX2 and SLCO4C1 expression": "PF053",
        "Lymphatic endothelial identity": "PF048",
        "SLC4A10 and IL23R expression": "PF049",
        "TMIGD2 and LRRN3 expression": "PF050",
        "Hair keratin expression": "PF051",
        "ABCA6 and ADTRP expression": "PF052",
        "CD1 antigen presentation": "PF037",
        "Glandular secretion": "PF043",
        "ITLN2 and ANKRD1 expression": "PF042",
        "IgG4 and IgE expression": "PF038",
        "LGR6 and KCNJ16 expression": "PF046",
        "CRH and SST neuropeptide expression": "PF047",
        "CST6 and PDLIM3 expression": "PF044",
        "CES1 and LAG3 expression": "PF027",
        "ADAM12 and IL23R expression": "PF028",
        "Epidermal cornification": "PF029",
        "RFLNB-associated epithelial identity": "PF030",
        "Tuft cell differentiation": "PF031",
        "H3C2-associated histone expression": "PF076",
        "HLA-DQA2 and DSP expression": "PF073",
        "AFF3 and SHISA3 expression": "PF083",
        "Heat shock response": "PF080",
        "Colonic epithelial identity": "PF082",
        "EEF1G and NME2 expression": "PF008",
        "USP9Y and UTY expression": "PF005",
        "Platelet granule expression": "PF012",
        "Immunoglobulin expression": "PF003"
      })).get(t.name);
      output.innerHTML = '<h2>' + e(t.name) + '</h2>' + (key69 ? a30(ur('/program-compare', {
        program: key69
      }), 'Compare across diseases') : '') + '<p>' + t.genes.map(g => a30(ur('/gene', {
        gene: g
      }), g)).join(' · ') + '</p><h3>RNA expression by cell population</h3><p>Case minus study control in mean log₂(CPM + 1). Each source has equal weight.</p>' + table(['Population', 'Sources', 'Difference', '95% CI', 'BH q'], t.rna.map(r => line(e(labels[r.cluster] || r.cluster), [r.sources, num(r.mean), num(r.lo) + ' to ' + num(r.hi), num(r.q)]))) + '<h3>Promoter methylation</h3>' + (t.dna.length ? '<p>Case minus reference after matching promoter probe coverage and CpG island context. Compare effect sizes within each assay scale.</p>' + table(['Study', 'Material', 'Contrast', 'Group sizes', 'Genes', 'Scale', 'Difference', '95% CI', 'BH q'], t.dna.map(r => line(a30(r.url, r.gse), [r.tissue, r.case + ' vs ' + r.reference, r.n_case + ' / ' + r.n_ref, r.covered_genes, r.scale, num(r.effect), num(r.ci_low) + ' to ' + num(r.ci_high), num(r.q)]))) : '<p>Fewer than five genes or less than half the program had eligible promoter probes.</p>');
      history.replaceState(null, '', root + '?' + new URLSearchParams({
        tab: 'catalog',
        program: t.name
      }));
    }
    function choose(name) {
      const word = f.value.trim().toUpperCase();
      const found = z.catalog.filter(t => !word || [t.name, ...t.genes].some(n => n.toUpperCase().includes(word)));
      select.replaceChildren(...found.map(t => new Option(t.name, t.name)));
      select.disabled = !found.length;
      if (found.some(x => x.name === name)) select.value = name;
      draw();
    }
    f.oninput = () => choose(null);
    select.onchange = draw;
    choose(query.get('program'));
    document.querySelectorAll('#rep48 [data-key]').forEach(t => t.onclick = () => {
      history.replaceState(null, '', root + '?tab=' + t.dataset.key);
      render(t.dataset.key, '');
    });
  }
  const initial = Object.keys(tabs).find(k => k === query.get('tab')) || Object.keys(tabs).find(k => k !== 'catalog' && z[k].some(r => r.project === project)) || 'rna';
  render(initial, project);
};
