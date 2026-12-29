// Resolve displayed study names to catalogue keys before querying the atlas.
function query37(question) {
  return question.replace(/\bCELLxGENE[ /]([0-9a-f]{8})\b(?!-)|\bHI(\d{5})\b/gi, (literal, prefix, number) => {
    const candidates = number ? [cat?.byId?.[Number(number) - 1]].filter(Boolean) : cat.rows.filter(r => r.project.toLowerCase().startsWith('cellxgene/' + prefix.toLowerCase()));
    const keys = [...new Set(candidates.map(r => r.project))];
    if (keys.length !== 1) throw Error('Use the full study accession for ' + literal + '.');
    return keys[0];
  });
}
'use strict';
async function inventory31(root) {
  const c = await get('/api/mx31?view=inventory');
  text30('#why', 'Select a matrix to inspect its units. The inventory includes source and subset matrices, assay features, published summaries and technical QC. Check the scope before comparing groups.');
  const open = t => ur('/assay', {
    idx: t.idx,
    [t.api === 'bk31' ? 'key' : 'matrix']: t.key
  });
  pages30(root, c, {
    project: 'Project',
    assay: 'Assay',
    title: 'Matrix',
    type: 'Scope',
    m: 'Rows',
    n: 'Columns',
    scale: 'Measure',
    key: 'Downloads'
  }, {
    project: t => a30(open(t), shortid(t.project)),
    title: t => a30(open(t), t.title),
    key: t => ['matrix', t.api === 'bk31' ? 'samples' : 'qc'].map((view, i) => a30(ur('/api/' + t.api + '/download', {
      view,
      idx: t.idx,
      key: t.key
    }), i ? 'Metadata' : 'Matrix')).join(' · ')
  }, 'HiMOHub_matrix_index', 20);
}
async function ask31(node, question, live, compact) {
  const query37key = new Set(query37(question).toLowerCase().match(/[a-z0-9._-]+(?:\/[a-z0-9._-]+)+/g) || []);
  const tokens = question.toLowerCase().match(/[a-z0-9][a-z0-9._-]*/g) || [],
    exactID = cat.rows.filter(r => tokens.includes(shortid(r.project).toLowerCase()) || query37key.has(r.project.toLowerCase()) || tokens.includes('hi' + String(r.idx + 1).padStart(5, '0')));
  const s = question.toLowerCase().trim(),
    matches = exactID.length ? exactID : cat.rows.filter(r => (r.project + ' ' + r.assay + ' ' + r.title + ' ' + dnames(r)).toLowerCase().includes(s));
  if (!matches.length) {
    if (live()) node.innerHTML = '<p>No project matches this question. Try a study accession or choose ' + a30('/analysis', 'an assay') + '.</p>';
    return;
  }
  const c = await get('/api/mx31?view=coverage');
  if (!live()) return;
  node.innerHTML = '<h2>Available study results</h2><div id="mxAnswers"></div>';
  const ans = matches.map(r => {
    let i = r.idx,
      x = c.status[i],
      t = c.mx[i] || [],
      id = r.sc,
      sc = id != null ? cat.studies[id] : null;
    return {
      idx: i,
      project: r.project,
      assay: r.assay,
      scope: x.status,
      details: [sc ? fmt(sc.n) + ' profiles · ' + fmt(sc.measured) + ' genes · ' + c.sc[id].label : '', x.status === 'Spatial maps' ? c.sp[r.project].n + ' spatial fields' : '', c.bk[i]?.label || '', t.slice(0, 5).map(v => v.title + ' (' + fmt(v.m) + ' × ' + fmt(v.n) + ')').join(', '), r.tables.length ? r.tables.length + ' linked results' : '', x.note].filter(Boolean).join('. '),
      url: x.url
    };
  });
  if (compact) return compact(ans);
  pages30($('#mxAnswers'), ans, {
    project: 'Project',
    assay: 'Assay',
    scope: 'Product',
    details: 'Evidence',
    url: 'Tools'
  }, {
    project: t => a30(t.url, shortid(t.project)),
    url: t => {
      let r = cat.byId[t.idx],
        u = [a30(t.url, 'Open study')];
      if (r.sc != null) u.push(a30(studyURL(r.sc, {
        tab: 'markerplots'
      }), 'Marker atlas'), a30(studyURL(r.sc, {
        tab: 'networks'
      }), 'Networks'));
      if (t.scope === 'Spatial maps' && products31[t.idx]?.mx) u.push(a30(ur('/assay', {
        idx: t.idx
      }), 'Matrices'));
      if (ssrc(r)) u.push(ssrc(r));
      return u.join('<br>');
    }
  }, 'HiMOHub_availability', 12);
}
