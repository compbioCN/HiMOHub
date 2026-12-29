'use strict';

// Dedicated worker. No remote queries, persistent storage or user-supplied scripts.
if (typeof importScripts === 'function') importScripts('/v30/metrics50.js');
const metrics50 = typeof module === 'undefined' ? {
  measurements50,
  variable50
} : require('../../HiMOHub_step226/public/metrics50.js');
const finite = Number.isFinite;
const bad = reason => {
  throw new Error(reason);
};
const safeLabel = s => s.length > 0 && s.length <= 200 && !/[\x00-\x1f]/.test(s);
const kinds = {
  bulk: 'log expression',
  counts: 'log₂ CPM',
  cluster: 'cluster means',
  protein: 'log₂ abundance',
  metabolite: 'log₂ abundance',
  beta: 'methylation β',
  microbe: 'log₂ CLR',
  other: 'input scale'
};
function split(line, sep) {
  if (!line.includes('"')) {
    const fields = line.split(sep);
    for (let i = 0; i < fields.length; i++) fields[i] = fields[i].trim();
    return fields;
  }
  const cols = [];
  let v = '',
    q = false,
    closed = false;
  for (let i = 0; i < line.length; i++) {
    if (line[i] === '"') {
      if (q && line[i + 1] === '"') {
        v += '"';
        i++;
      } else if (q) {
        q = false;
        closed = true;
      } else if (closed || v.trim()) bad('Unexpected quote in a field.');else q = true;
    } else if (line[i] === sep && !q) {
      cols.push(v.trim());
      v = '';
      closed = false;
    } else if (closed && line[i].trim()) bad('Unexpected text after a quoted field.');else v += line[i];
  }
  if (q) bad('Unclosed quotation mark. Use one record per line.');
  cols.push(v.trim());
  return cols;
}
function table(t, max) {
  const lines = t.replace(/^\ufeff/, '').split(/\r\n|\n|\r/);
  const numbers = [];
  for (let i = 0; i < lines.length; i++) if (lines[i].trim()) numbers.push(i + 1);
  const filled = lines.filter(v => v.trim());
  if (filled.length < 2 || filled.length > max + 1) bad('Include a header and 1–' + max.toLocaleString('en-US') + ' data rows.');
  const sep = filled[0].includes('\t') ? '\t' : ',';
  const header = split(filled.shift(), sep);
  return {
    header,
    lines: filled,
    sep,
    numbers: numbers.slice(1)
  };
}
function row69(line, sep, n) {
  try {
    return split(line, sep);
  } catch (err) {
    bad('Row ' + n + ' · ' + err.message);
  }
}
// A retained substring can keep a much larger source string alive. Copy
// ordinary IDs and short preview fields without materializing long fields
// as character arrays. Very short strings already copy cheaply in V8.
function own229(s) {
  return s.length > 12 && s.length <= 512 ? s.split('').join('') : s;
}
function parse(text, kind) {
  if (!Object.hasOwn(kinds, kind)) bad('Select an assay.');
  const {
      header,
      lines,
      sep,
      numbers
    } = table(text, 100000),
    samples = header.slice(1).map(own229),
    n = samples.length;
  if (n < 1 || n > 500 || n * lines.length > 4000000) bad('Use features in rows and 1–500 sample columns, up to 4 million values.');
  for (const [j, name] of samples.entries()) {
    if (!safeLabel(name)) bad('Check the sample ID at column ' + (j + 2) + '. Use 1–200 characters.');
    const first = samples.indexOf(name);
    if (first !== j) bad('Duplicate sample “' + name + '” in columns ' + (first + 2) + ' and ' + (j + 2) + '.');
  }
  const preview = [header.slice(0, 5).map(own229)];
  const genes = [],
    seen = new Map(),
    mat = [],
    observed = new Uint32Array(n),
    totals = new Float64Array(n);
  const transcript = ['bulk', 'counts', 'cluster'].includes(kind),
    count = kind === 'counts' || kind === 'microbe';
  let block229;
  let missing = 0,
    whole201 = kind === 'cluster' || kind === 'bulk',
    large201 = false;
  for (let i = 0; i < lines.length; i++) {
    const row = row69(lines[i], sep, numbers[i]),
      id = transcript ? row[0].toUpperCase() : row[0];
    lines[i] = null;
    if (row.length !== n + 1) bad('Wrong number of values at row ' + numbers[i] + '. Expected ' + n + ' measurements.');
    if (!safeLabel(id)) bad('Check the feature ID in row ' + numbers[i] + '. Use 1–200 characters.');
    if (seen.has(id)) bad('Duplicate feature “' + id + '” in rows ' + seen.get(id) + ' and ' + numbers[i] + '.');
    const label = own229(id);
    seen.set(label, numbers[i]);
    genes.push(label);
    if (i < 4) preview.push(row.slice(0, 5).map(own229));
    // Row views never overlap. Allocate at most 512 rows per backing store
    // so a malformed first row never allocates the entire declared matrix.
    if (i % 512 === 0) block229 = new Float64Array(Math.min(512, lines.length - i) * n);
    const start = i % 512 * n,
      values = block229.subarray(start, start + n);
    const problem = (j, reason) => bad('Row ' + numbers[i] + ', column ' + (j + 2) + ' · ' + id + ' / ' + samples[j] + ' · ' + reason);
    for (let j = 0; j < n; j++) {
      const str = row[j + 1];
      if (/^(|NA|NaN|N\/A|null)$/i.test(str)) {
        if (count) problem(j, 'Missing count. Count matrices must be complete.');
        missing++;
        values[j] = NaN;
        continue;
      }
      const v = Number(str);
      if (!/^[+-]?(?:\d+\.?\d*|\.\d+)(e[+-]?\d+)?$/i.test(str) || !finite(v) || Math.abs(v) > 1e15) problem(j, 'Invalid number “' + str.slice(0, 50) + '”.');
      if (count && (v < 0 || !Number.isSafeInteger(v))) problem(j, 'Expected a nonnegative integer, found “' + str.slice(0, 50) + '”. Check the data type.');
      if (kind === 'beta' && (v < 0 || v > 1)) problem(j, 'Expected a β value in [0, 1], found ' + v + '.');
      if (whole201) {
        if (!Number.isSafeInteger(v) || v < 0) whole201 = false;else if (v >= 100) large201 = true;
      }
      observed[j]++;
      totals[j] += v;
      values[j] = v;
    }
    mat.push(values);
  }
  const empty = samples.filter((_, i) => !observed[i] || count && !totals[i]);
  if (empty.length) bad('Empty samples or zero counts · ' + empty.slice(0, 5).join(', '));
  const metrics = metrics50.measurements50(mat, kind, observed, totals);
  if (kind === 'counts') for (let row of mat) for (let i = 0; i < n; i++) row[i] = Math.log2(1 + 1e6 * row[i] / totals[i]);
  if (kind === 'microbe') {
    if (mat.length < 2) bad('CLR requires at least two taxa.');
    const center = new Float64Array(n);
    for (let row of mat) for (let i = 0; i < n; i++) center[i] += (row[i] = Math.log2(row[i] + 0.5)) / mat.length;
    for (let row of mat) for (let i = 0; i < n; i++) row[i] -= center[i];
  }
  return {
    samples,
    genes,
    mat,
    kind,
    metrics,
    preview,
    missing,
    countLike201: whole201 && large201,
    observed: [...observed],
    unit: kinds[kind]
  };
}
function rows319(plan, annotation) {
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
  return annotation.rows.map(row);
}
// Recognize a complete exported design by its structure, never its filename.
// Rebuild all counts, arm assignments and test eligibility using the ordinary
// annotation parser. In particular, empty donor fields are only permissible
// in a fully verified sample-only design.
function restore319(header, lines, sep, numbers, samples, donorPattern) {
  const invalid = () => bad('The saved design does not match its groups. Use the unedited Design TSV or a plain group table with sample, group and optionally donor.');
  const needed = ['sample', 'group', 'donor', 'unit', 'donor_column', 'group_1', 'group_2'];
  if (!needed.every(k => header.includes(k))) invalid();
  const positions = needed.map(k => header.indexOf(k));
  const raw = lines.map((line, i) => row69(line, sep, numbers[i]));
  const [ix, iy, iz, unit, col, left, right] = positions;
  const first = raw[0];
  const donors = first[unit] === 'donor';
  if (!donors && first[unit] !== 'sample') invalid();
  if (donors && !donorPattern.test((first[col] || '').toLowerCase())) invalid();
  const pair = [first[left], first[right]].filter(Boolean);
  if (!pair.length || !first[left]) invalid();
  const quote = v => '"' + v.replaceAll('"', '""') + '"';
  const assignments = [['sample', 'group', ...(donors ? [first[col]] : [])]];
  for (const entry of raw) {
    if (entry.length !== header.length) invalid();
    // A leading apostrophe may be a spreadsheet guard or part of the ID.
    if ([ix, iy, iz].some(i => /^'?[=+@-]/.test(entry[i]))) bad('The saved design has a spreadsheet-escaped label. Use the original group table to keep the exact labels.');
    assignments.push([entry[ix], entry[iy], ...(donors ? [entry[iz]] : [])]);
  }
  const plain = assignments.map(row => row.map(quote).join('\t')).join('\n');
  const annotation = groups(plain, samples);
  const plan = review173(annotation, pair.length === 2 ? pair : undefined);
  const expected = rows319(plan, annotation);
  const keys = Object.keys(expected[0]);
  if (keys.length !== header.length || keys.some((key, i) => key !== header[i])) invalid();
  const byId = new Map(expected.map(row => [row.sample, row]));
  for (const entry of raw) {
    const r = byId.get(entry[ix]);
    if (!r || keys.some((key, i) => String(r[key] ?? '') !== entry[i])) invalid();
  }
  return {
    ...annotation,
    restored319: plan.pair
  };
}
function groups(t, samples) {
  if (!t.trim()) return null;
  if (t.includes('\u0000') || t.includes('\ufffd')) bad('Save the group table as UTF-8 CSV or TSV. Some IDs could not be read.');
  const {
      header,
      lines,
      sep,
      numbers
    } = table(t, 500),
    keys = header.map(x => x.toLowerCase()),
    ix = keys.indexOf('sample'),
    iy = keys.indexOf('group');
  if (ix < 0 || iy < 0 || new Set(keys).size !== keys.length) bad('Use unique headers sample, group and optionally donor.');
  // A donor label must explicitly describe a donor ID. Other plausible IDs are
  // never substituted for donors or silently discarded as unrelated columns.
  const donor171 = /^donor(?:(?:\s+|[_-])?(?:id|uuid))?$/;
  const compact209 = s => s.normalize('NFKC').toLowerCase().replace(/[\s._#:/()\[\]\u200b\u2060‐‑–—-]+/g, '');
  if (keys.some(k => /^(?:group_[12]|paired_donors|samples_in_unit_and_group|(?:included|unmatched)_units_[12])$/.test(k))) return restore319(header, lines, sep, numbers, samples, donor171);
  const identifier171 = /^(?:(?:(?:original|source|study|unique|anonymized|coded|biological|matched|linked|deidentified|pseudo)?(?:donor|donour|doner|donnor|patient|subject|participant|person|individual|pair|paired|match|matched|matching|biologicalunit|biounit)|(?:id|uuid|code)(?:donor|patient|subject|participant|person|individual|pair))(?:id|uuid|guid|identifier|code|key|name|number|num|no|barcode|accession|label|ref|identity|index|link|linkage)?\d*|id|uuid|(?:供者|供体|捐赠者|患者|病人|受试者|配对|个体|受试人)(?:编号|代码|id|uuid|编码)?)$/;
  const repeat209 = /^(?:(?:technical|tech|biological|bio|sample|library|sequencing|pcr)?(?:rep|replicate|repeat|duplicate|replication)s?|repeated(?:measurements?|samples?|measures?)|visit|timepoint|longitudinal|specimenid|biospecimenid|aliquot|技术重复|生物学重复|生物重复|重复|访视|随访|时间点)(?:id|uuid|number|num|no|index|code|group|编号|编码)?\d*$/;
  const candidates = [],
    hints = [];
  keys.forEach((key, i) => {
    const name = compact209(key);
    if (donor171.test(key) || identifier171.test(name)) candidates.push(i);else if (repeat209.test(name)) hints.push(i);
  });
  if (candidates.length > 1) bad('Multiple ID columns (' + candidates.slice(0, 4).map(i => header[i].slice(0, 40)).join(', ') + '). Keep one donor column and remove the other ID columns.');
  const iz = candidates[0] ?? -1;
  const blank209 = keys.indexOf('');
  if (iz < 0 && hints.length) bad('“' + header[hints[0]].slice(0, 60) + '” may mark repeated measurements. Add donor IDs in a donor column for repeats or pairs. Remove this field only for independent samples.');
  const missing209 = v => /^(?:na|nan|<na>|null|none|unknown(?:donor|id|donorid)?|missing(?:id|donor|donorid)?|undefined|notavailable|notapplicable|notassigned|notrecorded|notprovided|notreported|notcollected|notknown|unassigned|unlinked|unmatched|undetermined|unspecified|nodata|unk|缺失|未知|不详|无|未提供|未记录|未分配|未匹配|不适用|[?]*)$/.test(compact209(v));
  if (iz >= 0 && !donor171.test(keys[iz])) bad('Is “' + header[iz].slice(0, 60) + '” the donor ID? Rename the column to donor if it identifies individual donors, or remove it.');
  // Use metadata only to detect contradictory donor scopes. Do not infer
  // identifiers or strata from sample names, tissues, sites or batches.
  const study312 = /^(?:(?:source)?(?:study|project|dataset|geoseries|gse|bioproject)(?:id|uuid|name|accession|code)?|seriesaccession|cohortid|(?:研究|项目|数据集)(?:编号|代码|id|编码)?)$/;
  const fields312 = keys.flatMap((name, i) => study312.test(compact209(name)) ? [i] : []);
  const first312 = new Map();
  function check312(v, line) {
    const label = v[iy];
    if (/[\u200b\u2060\ufeff]/u.test(label) || /^[\s\p{Default_Ignorable_Code_Point}]+$/u.test(label)) bad('Group table row ' + line + ' · remove invisible characters and use a visible group name.');
    if (/^(?:#?n\/?a|<na>|nan|null|undefined|缺失)$/i.test(label.normalize('NFKC'))) bad('Group table row ' + line + ' · this group looks like a missing value. Enter the group or spell out its name if this is a real category.');
    if (iz < 0 || !fields312.length) return;
    const donor = v[iz],
      first = first312.get(donor);
    if (!first) {
      first312.set(donor, {
        v,
        line
      });
      return;
    }
    const conflict = fields312.find(i => first.v[i] !== v[i]);
    if (conflict !== undefined) bad('Group table rows ' + first.line + ' and ' + line + ' · one donor ID has different “' + header[conflict].slice(0, 45) + '” entries. Check both rows. Use distinct IDs for different donors. For verified shared donors, use global donor IDs and remove this study column.');
  }
  const result = new Map();
  for (const [i, row] of lines.entries()) {
    const v = row69(row, sep, numbers[i]),
      sample = v[ix],
      group = v[iy],
      donor = iz < 0 ? sample : v[iz];
    if (v.length !== keys.length || ![sample, group, donor].every(safeLabel)) bad('Group table row ' + numbers[i] + ' · fill in each column, including donor if present.');
    if (blank209 >= 0 && v[blank209]) bad('Column ' + (blank209 + 1) + ' has no header. Use donor for donor IDs or remove this column.');
    if (iz >= 0 && missing209(donor)) bad('Group table row ' + numbers[i] + ' · replace the missing donor ID with a valid code. Omit the donor column only for independent samples.');
    if (iz >= 0 && /[\u200b\u2060\ufeff]/u.test(donor)) bad('Group table row ' + numbers[i] + ' · remove invisible characters from the donor ID.');
    if (result.has(sample)) bad('Duplicate sample “' + sample + '” in group table row ' + numbers[i] + '.');
    check312(v, numbers[i]);
    result.set(sample, {
      sample,
      group,
      donor
    });
  }
  const missing = samples.filter(s => !result.has(s)),
    more = [...result.keys()].filter(s => !samples.includes(s));
  const list = v => v.slice(0, 5).join(', ') + (v.length > 5 ? ' +' + (v.length - 5) : '');
  if (missing.length || more.length) bad([missing.length ? 'Missing from groups · ' + list(missing) : '', more.length ? 'Absent from matrix · ' + list(more) : ''].filter(Boolean).join(' / '));
  return {
    donors: iz >= 0,
    ...(fields312.length ? {
      edit312: t
    } : {}),
    ...(iz >= 0 && keys[iz] !== 'donor' ? {
      donor_column: header[iz]
    } : {}),
    rows: samples.map(s => result.get(s))
  };
}
// Student t two-sided probability via the regularized incomplete beta.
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
function mean(x) {
  return x.reduce((a, b) => a + b, 0) / x.length;
}
function maxabs(x) {
  return x.reduce((m, z) => Math.max(m, Math.abs(z)), 0);
}
function variance(x, scale = maxabs(x)) {
  if (x.every(v => Math.abs(v - x[0]) <= 32 * Number.EPSILON * scale)) return 0;
  const m = mean(x);
  return x.reduce((s, u) => s + (u - m) ** 2, 0) / (x.length - 1);
}
// There is only one inferential design. The preview calls it with the same rows.
function review173(annotation, requested) {
  if (!requested && annotation.restored319?.length === 2) requested = annotation.restored319.slice();
  const rows = annotation.rows,
    groups = new Map();
  rows.forEach((r, i) => {
    if (!groups.has(r.group)) groups.set(r.group, new Map());
    const index = groups.get(r.group);
    if (!index.has(r.donor)) index.set(r.donor, []);
    index.get(r.donor).push(i);
  });
  const levels = [...groups.keys()];
  const assess = (a, b) => {
    if (b == null) return {
      reason: 'One group. Add another to compare.'
    };
    try {
      return {
        model: design(annotation, a, b)
      };
    } catch (err) {
      return {
        reason: err.message
      };
    }
  };
  function first() {
    // Preserve input order, skipping groups below the existing minimum.
    const eligible = levels.filter(g => groups.get(g).size >= 3);
    for (let i = 0; i < eligible.length; i++) for (let j = i + 1; j < eligible.length; j++) {
      const pair = [eligible[i], eligible[j]],
        result = assess(...pair);
      if (result.model) return {
        pair,
        ...result
      };
    }
    const pair = levels.slice(0, 2);
    return {
      pair,
      ...assess(...pair)
    };
  }
  if (requested && (!Array.isArray(requested) || requested.length !== 2 || requested[0] === requested[1] || !requested.every(g => groups.has(g)))) bad('Choose two different groups in this table.');
  const {
    pair,
    model,
    reason
  } = requested ? {
    pair: requested,
    ...assess(...requested)
  } : first();
  const units = model?.donors || annotation.donors ? 'donors' : 'samples';
  const selectedRows = new Set(model ? [...model.one, ...model.two].flat() : []);
  const arms = pair.map((label, k) => {
    const perDonor = groups.get(label);
    const samples = [...perDonor.values()].reduce((n, v) => n + v.length, 0);
    const retained = model ? k ? model.n2 : model.n1 : null;
    return {
      label,
      samples,
      units: perDonor.size,
      used: retained,
      excluded: model ? perDonor.size - retained : null
    };
  });
  const details = rows.map((r, i) => ({
    arm: pair.indexOf(r.group) + 1,
    replicates: groups.get(r.group).get(r.donor).length,
    status: !pair.includes(r.group) ? 'Outside comparison' : !model ? 'Unavailable' : selectedRows.has(i) ? 'Included' : 'Unmatched donor'
  }));
  const test = model ? model.paired ? 'paired t test' : 'Welch t test' : 'Unavailable';
  return {
    levels,
    pair,
    arms,
    details,
    units,
    test,
    reason: reason || '',
    outside: details.filter(r => !r.arm).length,
    pairs: model?.paired ? model.n1 : null,
    excluded: model ? model.excluded : null
  };
}
function mean180(row, ix) {
  return ix.length === 1 ? finite(row[ix[0]]) ? row[ix[0]] : NaN : mean(ix.map(k => row[k]).filter(finite));
}
// Return one processed feature or one program score, using the current comparison.
function profile180(live, d) {
  const {
    o,
    result,
    design180
  } = live;
  if (!design180 || design180.ticket !== d.ticket) bad('Select the current comparison again.');
  const index = d.index,
    m = design180.model;
  if (!Number.isInteger(index) || index < 0) bad('Select a row from the comparison.');
  const row = d.program ? result.scores[index]?.values : o.mat[index];
  if (!row || row.length !== o.samples.length) bad('This row is unavailable.');
  const value = v => finite(v) ? v : null;
  const means = arm => arm.map(ix => value(mean180(row, ix)));
  return {
    values: Array.from(row, value),
    first: means(m.one),
    second: means(m.two)
  };
}
function design(meta, a, b) {
  if (!meta || a === b) bad('Select two different groups.');
  const arm = g => {
    const set = new Map();
    meta.rows.forEach((v, i) => {
      if (v.group === g) {
        if (!set.has(v.donor)) set.set(v.donor, []);
        set.get(v.donor).push(i);
      }
    });
    return set;
  };
  const x = arm(a),
    y = arm(b),
    pairs = [...x.keys()].filter(s => y.has(s));
  if (pairs.length && pairs.length < 3) bad('Fewer than three matched donors. Partly paired groups cannot be treated as independent.');
  const one = pairs.length ? pairs.map(s => x.get(s)) : [...x.values()],
    two = pairs.length ? pairs.map(s => y.get(s)) : [...y.values()];
  if (Math.min(one.length, two.length) < 3) bad('At least three independent observations are required per group.');
  return {
    one,
    two,
    paired: pairs.length > 0,
    n1: one.length,
    n2: two.length,
    excluded: x.size + y.size - one.length - two.length,
    donors: meta.donors
  };
}
// Keep the tested row order and original names. Transfer the numeric fields
// as doubles to avoid cloning a large array of objects on the browser thread.
function pack218(rows) {
  const repeated = rows[0].samples_a != null;
  const values = new Float64Array(rows.length * (repeated ? 9 : 7));
  let j = 0;
  for (const r of rows) {
    values[j++] = r.effect;
    values[j++] = r.p;
    values[j++] = r.q;
    values[j++] = r.a;
    values[j++] = r.b;
    values[j++] = r.na;
    values[j++] = r.nb;
    if (repeated) {
      values[j++] = r.samples_a;
      values[j++] = r.samples_b;
    }
  }
  return {
    values,
    repeated,
    features: rows.map(r => r.feature)
  };
}
function tests(names, mat, d, counts176, moments317) {
  const repeated176 = !!counts176 && (d.one.some(ix => ix.length > 1) || d.two.some(ix => ix.length > 1));
  // The same finite donor means used in the test determine which measured columns contributed.
  function samples176(row, indices, means, other) {
    let n = 0;
    for (let j = 0; j < indices.length; j++) {
      if (!finite(means[j]) || d.paired && !finite(other[j])) continue;
      const ix = indices[j];
      if (ix.length === 1) n++;else for (const k of ix) if (finite(row[k])) n++;
    }
    return n;
  }
  const res = [];
  for (let i = 0; i < names.length; i++) {
    const row = mat[i],
      avg = ix => mean180(row, ix);
    let x = d.one.map(avg),
      y = d.two.map(avg),
      v,
      df;
    const sA = repeated176 ? samples176(row, d.one, x, y) : null;
    const sB = repeated176 ? samples176(row, d.two, y, x) : null;
    function unavailable176(reason) {
      if (!counts176) return;
      const p = 5 * i;
      counts176[p] = reason;
      counts176[p + 1] = x.length;
      counts176[p + 2] = y.length;
      counts176[p + 3] = sA ?? x.length;
      counts176[p + 4] = sB ?? y.length;
    }
    if (d.paired) {
      let diff = x.map((u, j) => u - y[j]);
      x = x.filter((u, j) => finite(diff[j]));
      y = y.filter((u, j) => finite(diff[j]));
      if (x.length < 3) {
        unavailable176(1);
        continue;
      }
      const varianceDiff = variance(diff.filter(finite), Math.max(maxabs(x), maxabs(y)));
      if (moments317) moments317[2 * i] = varianceDiff;
      v = varianceDiff / x.length;
      df = x.length - 1;
    } else {
      x = x.filter(finite);
      y = y.filter(finite);
      if (x.length < 3 || y.length < 3) {
        unavailable176(1);
        continue;
      }
      const left = variance(x),
        right = variance(y);
      if (moments317) {
        moments317[2 * i] = left;
        moments317[2 * i + 1] = right;
      }
      const u = left / x.length,
        w = right / y.length;
      v = u + w;
      df = v * v / (u * u / (x.length - 1) + w * w / (y.length - 1));
    }
    if (!(v > 0 && finite(df) && df > 0)) {
      unavailable176(2);
      continue;
    }
    const a = mean(x),
      b = mean(y),
      effect = a - b,
      p = pvalue(effect / Math.sqrt(v), df);
    const result = {
      feature: names[i],
      effect,
      p,
      q: 1,
      a,
      b,
      na: x.length,
      nb: y.length
    };
    if (repeated176) {
      result.samples_a = sA;
      result.samples_b = sB;
    }
    res.push(result);
  }
  res.sort((a, b) => a.p - b.p);
  let q = 1;
  for (let i = res.length - 1; i >= 0; i--) res[i].q = q = Math.min(q, res[i].p * res.length / (i + 1));
  return res;
}
// Sample-space PCA with two orthogonal power iterations on centered expression.
function pca(o) {
  const n = o.samples.length;
  if (n < 3) return null;
  const list = o.mat.map((r, i) => [i, r.every(finite) ? variance(r) : 0]).filter(r => r[1] > 0).sort((a, b) => b[1] - a[1]).slice(0, 1000);
  if (list.length < 2) return null;
  const mat = list.map(([i]) => {
    let m = mean(o.mat[i]);
    return o.mat[i].map(x => x - m);
  });
  const total = list.reduce((s, [i, v]) => s + (n - 1) * v, 0),
    vec = [],
    eig = [];
  const dot = (u, v) => {
    let r = 0;
    for (let j = 0; j < n; j++) r += u[j] * v[j];
    return r;
  };
  for (let k = 1; k < 3; k++) {
    let v = Float64Array.from(o.samples, (_, i) => Math.sin((i + 1) * k * 2.39)),
      lambda;
    for (let it = 0; it < 180; it++) {
      const y = new Float64Array(n);
      for (let r of mat) {
        let t = dot(v, r);
        for (let j = 0; j < n; j++) y[j] += t * r[j];
      }
      if (vec.length) {
        const t = dot(vec[0], y);
        for (let j = 0; j < n; j++) y[j] -= t * vec[0][j];
      }
      lambda = Math.sqrt(dot(y, y));
      if (lambda < 1e-13 * total) return null;
      for (let j = 0; j < n; j++) y[j] /= lambda;
      const change = 1 - Math.abs(dot(v, y));
      v = y;
      if (it > 0 && change < 1e-11) break;
      if (it === 179) return null;
    }
    vec.push(v);
    eig.push(lambda);
  }
  return {
    points: o.samples.map((s, j) => vec.map((v, k) => v[j] * Math.sqrt(eig[k]))),
    pct: eig.map(v => 100 * v / total),
    used: list.length
  };
}
function rankProfile277(o, j, genes) {
  const selected = new Map(genes.map(g => [g.toUpperCase(), null]));
  const v = [];
  for (let i = 0; i < o.mat.length; i++) {
    const value = o.mat[i][j],
      key = o.genes[i];
    if (finite(value)) v.push(value);
    if (selected.has(key)) selected.set(key, finite(value) ? value : NaN);
  }
  v.sort((x, y) => x - y);
  const bound = (x, upper) => {
    let lo = 0,
      hi = v.length;
    while (lo < hi) {
      const mid = lo + hi >>> 1;
      if (v[mid] < x || upper && v[mid] === x) lo = mid + 1;else hi = mid;
    }
    return lo;
  };
  return {
    selected,
    twice: value => bound(value, false) + bound(value, true) + 1,
    n: v.length
  };
}
// One sort per profile, including all measured genes in the rank background.
// Return doubled one-based midranks. -1 = absent gene, 0 = missing measurement.
function ranks277(live, d) {
  const {
      o,
      result
    } = live,
    ref = globalThis.RefData47;
  const start = d.start;
  if (!Number.isInteger(start) || start < 0 || start >= o.samples.length || !d.keys?.length || d.keys.length > ref.programs.length) throw Error();
  const definitions = d.keys.map(k => {
    const p = ref.programs[k];
    if (!p || !Number.isInteger(k) || p.name !== result.scores[k]?.name) throw Error();
    return {
      name: p.name,
      theme: p.theme,
      genes: p.genes
    };
  });
  const genes = Array.from(new Set(definitions.flatMap(p => p.genes)));
  const end = Math.min(o.samples.length, start + Math.max(1, Math.min(12, Math.floor(80000 / o.genes.length))));
  const ranks = new Int32Array((end - start) * genes.length);
  let i = 0;
  for (let j = start; j < end; j++) {
    const {
      selected,
      twice,
      n
    } = rankProfile277(o, j, genes);
    if (n !== o.observed[j]) throw Error();
    for (const g of genes) {
      const value = selected.get(g.toUpperCase());
      ranks[i++] = finite(value) ? twice(value) : value === null ? -1 : 0;
    }
  }
  return {
    start,
    end,
    ranks,
    definitions: start === 0 ? definitions : undefined,
    version: ref.version
  };
}

// Explain only the requested sample/program. No raw matrix copy leaves the worker.
function members99(live, k, j) {
  const {
      o,
      result
    } = live,
    program = globalThis.RefData47.programs[k],
    score = result.scores[k];
  if (!Number.isInteger(k) || !Number.isInteger(j) || j < 0 || j >= o.samples.length || !program || program.name !== score?.name) throw new Error('Select a program and a profile.');
  const {
    selected,
    twice,
    n: measured
  } = rankProfile277(o, j, program.genes);
  let sum = 0,
    n = 0;
  const members = program.genes.map(gene => {
    const value = selected.get(gene.toUpperCase());
    if (!finite(value)) return {
      gene,
      measured: value === null ? 'Not in matrix' : 'Missing value',
      value: null,
      centered_rank: null
    };
    // Same zero-based centered midrank as score47.js, including tied zeroes.
    const centered_rank = (twice(value) - 1 - measured) / Math.max(1, measured - 1);
    sum += centered_rank;
    n++;
    return {
      gene,
      measured: 'Measured',
      value,
      centered_rank
    };
  });
  if (n !== score.coverage[j] || measured !== o.observed[j] || finite(score.values[j]) && (!n || Math.abs(score.values[j] - sum / n) > 1e-10)) throw new Error('The selected values do not match the stored score. Run this matrix again.');
  return members;
}
function analyze(o) {
  const p = pca(o),
    matches = [],
    scores = [],
    flat99 = [];
  if (['bulk', 'counts', 'cluster'].includes(o.kind)) {
    if (!globalThis.RefData47) importScripts('/v30/refdata47.js');
    importScripts('/v30/score47.js');
    const scorer = globalThis.HimoRef47.prepare(globalThis.RefData47, o.genes);
    for (let j = 0; j < o.samples.length; j++) {
      const column = o.mat.map(z => z[j]);
      const first = column.find(finite);
      flat99.push(!column.some(x => finite(x) && x !== first));
      const r = scorer.score(column, o.kind === 'cluster');
      if (o.kind === 'cluster') matches.push({
        sample: o.samples[j],
        status: r.status,
        shared: r.shared,
        top: r.matches
      });
      r.programs.forEach((x, i) => {
        if (!j) scores.push({
          name: x.name,
          total: x.total,
          values: [],
          coverage: [],
          theme: globalThis.RefData47.programs[i].theme
        });
        scores[i].values.push(finite(x.score) ? x.score : null);
        scores[i].coverage.push(x.matched);
      });
    }
  }
  return {
    pca: p,
    scores,
    matches,
    flat99
  };
}
if (typeof self !== 'undefined') {
  let live,
    checked69,
    revision69 = 0;
  self.onmessage = async ({
    data: d
  }) => {
    try {
      if (d.cmd === 'inspect69' || d.cmd === 'repair69') {
        const revision = ++revision69;
        let o, coverage;
        if (d.cmd === 'repair69') {
          if (!checked69) bad('Select the matrix again.');
          ({
            o,
            coverage
          } = checked69);
        } else {
          self.postMessage({
            cmd: 'reading69'
          });
          if (!d.file || d.file.size > 50 * 1024 * 1024) bad('Use a matrix up to 50 MB.');
          const t = await d.file.text();
          if (!t.trim()) bad('The matrix is empty. Choose a CSV or TSV file.');
          if (t.includes('\u0000') || t.includes('\ufffd')) bad('Save the matrix as UTF-8 CSV or TSV.');
          o = parse(t, d.kind);
          if (['cluster', 'counts', 'bulk'].includes(o.kind)) {
            if (!globalThis.RefData47) importScripts('/v30/refdata47.js');
            const ref = globalThis.RefData47,
              names = new Set(o.genes);
            const count = a => a.reduce((n, g) => n + Number(names.has(g.toUpperCase())), 0);
            const active = ref.programs.filter(x => 5 * count(x.genes) >= 4 * x.genes.length).length;
            coverage = {
              markers: count(ref.genes),
              total: ref.programs.length,
              active,
              ensembl: o.genes.filter(g => /^ENSG\d+/.test(g)).length
            };
          }
        }
        const info = {
          countLike201: o.countLike201,
          coverage,
          kind: o.kind,
          samples: o.samples,
          features: o.genes.length,
          missing: o.missing,
          preview: o.preview,
          unit: o.unit
        };
        let annotation = null,
          issue = '';
        if (d.labels) {
          try {
            if (d.labels.size > 1024 * 1024) bad('Use a group table up to 1 MB.');
            annotation = groups(await d.labels.text(), o.samples);
            if (!annotation) bad('The group table is empty.');
          } catch (err) {
            issue = err.message;
          }
        }
        if (revision !== revision69) return;
        checked69 = {
          o,
          annotation,
          issue,
          coverage
        };
        const plan173 = annotation && !issue ? review173(annotation) : null;
        self.postMessage({
          cmd: 'checked69',
          annotation,
          issue,
          ...info,
          plan173
        });
        return;
      }
      if (d.cmd === 'plan173') {
        if (!checked69?.annotation || checked69.issue) bad('Recheck the groups.');
        const plan173 = review173(checked69.annotation, d.pair);
        self.postMessage({
          cmd: 'plan173',
          ticket: d.ticket,
          plan173
        });
        return;
      }
      if (d.cmd === 'load') {
        let o, annotation;
        if (d.reuse69) {
          if (!checked69 || checked69.issue || d.kind !== checked69.o.kind) bad('Select the matrix again.');
          ({
            o,
            annotation
          } = checked69);
          checked69 = null;
        } else {
          let matrix,
            meta = '';
          if (d.demo) {
            const example = d.demo === 'atlas' ? 'cluster' : d.demo;
            if (!Object.hasOwn(kinds, example) || example !== d.kind) bad('Select a matching example.');
            importScripts('/v30/demo50-' + example + '.js');
            matrix = self.demo47.matrix;
            meta = self.demo47.meta || '';
            self.demo47 = null;
          } else {
            if (!d.file || d.file.size > 50 * 1024 * 1024 || d.labels?.size > 1024 * 1024) bad('Use a matrix under 50 MB and a group table under 1 MB.');
            matrix = await d.file.text();
            meta = d.labels ? await d.labels.text() : '';
          }
          o = parse(matrix, d.kind);
          annotation = groups(meta, o.samples);
        }
        const result = analyze(o),
          variable = metrics50.variable50(o);
        live = {
          o,
          annotation,
          result
        };
        self.postMessage({
          cmd: 'done',
          genes: o.genes,
          metrics: o.metrics,
          variable,
          suggested: variable.slice(0, 2).map(r => r.i),
          samples: o.samples,
          features: o.genes.length,
          missing: o.missing,
          unit: o.unit,
          kind: o.kind,
          observed: o.observed,
          annotation,
          ...result
        });
      } else if (d.cmd === 'profile180') {
        const reply = {
          cmd: 'profile180',
          request: d.request,
          ticket: d.ticket,
          index: d.index,
          program: d.program
        };
        try {
          Object.assign(reply, profile180(live, d));
        } catch (err) {
          reply.error = err.message;
        }
        self.postMessage(reply);
      } else if (d.cmd === 'ranks277') {
        const reply = {
          cmd: 'ranks277',
          id: d.id
        };
        try {
          Object.assign(reply, ranks277(live, d));
        } catch {
          reply.failed = true;
        }
        self.postMessage(reply, reply.ranks ? [reply.ranks.buffer] : []);
      } else if (d.cmd === 'members99') {
        const reply = {
          cmd: 'members99',
          request: d.request,
          k: d.k,
          j: d.j
        };
        try {
          reply.members = members99(live, d.k, d.j);
        } catch (err) {
          reply.error = err.message;
        }
        self.postMessage(reply);
      } else if (d.cmd === 'features50') {
        const {
            x,
            y
          } = d,
          vector = i => Number.isInteger(i) && live.o.mat[i] ? Array.from(live.o.mat[i], v => finite(v) ? v : null) : [];
        self.postMessage({
          cmd: 'features50',
          x,
          y,
          vx: vector(x),
          vy: vector(y)
        });
      } else if (d.cmd === 'groups') {
        if (new Blob([d.labels]).size > 1024 * 1024) bad('Use a group table up to 1 MB.');
        const next = groups(d.labels, live.o.samples);
        if (!next) bad('The group table is empty.');
        live.design180 = null;
        live.annotation = next;
        self.postMessage({
          cmd: 'groups',
          annotation: live.annotation,
          ticket: d.ticket,
          labels: d.labels
        });
      } else if (d.cmd === 'diff') {
        if (live.o.kind === 'cluster') bad('Cluster means cannot be used as independent donors.');
        const {
            o,
            annotation,
            result
          } = live,
          model = design(annotation, d.a, d.b);
        const dropped176 = new Uint16Array(o.genes.length * 5),
          scores176 = new Uint16Array(result.scores.length * 5);
        const moments317 = d.audit317 ? [new Float64Array(o.genes.length * 2), new Float64Array(result.scores.length * 2)] : null;
        const rows = tests(o.genes, o.mat, model, dropped176, moments317?.[0]);
        const programs = tests(result.scores.map(r => r.name), result.scores.map(r => r.values), model, scores176, moments317?.[1]);
        live.design180 = {
          model,
          ticket: d.ticket
        };
        const answer = {
          cmd: 'diff',
          ticket: d.ticket,
          model,
          rows,
          programs,
          dropped176,
          scores176
        };
        if (d.plan323) answer.plan323 = review173(annotation, [d.a, d.b]);
        const transfer = [dropped176.buffer, scores176.buffer];
        if (moments317) {
          answer.variances317 = moments317;
          transfer.push(moments317[0].buffer, moments317[1].buffer);
        }
        if (d.pack218 && rows.length >= 4096) {
          answer.packed218 = pack218(rows);
          delete answer.rows;
          transfer.push(answer.packed218.values.buffer);
        }
        self.postMessage(answer, transfer);
      }
    } catch (x) {
      self.postMessage({
        cmd: 'error',
        action: d.cmd,
        ticket: d.ticket,
        message: x.message
      });
    }
  };
}
if (typeof module !== 'undefined') module.exports = {
  parse,
  groups,
  tests,
  pvalue,
  design,
  pca
};
