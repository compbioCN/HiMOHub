'use strict';

/* Each assay keeps its native QC measurements before log-CPM or CLR. */
function measurements50(mat, kind, observed, totals) {
  const n = observed.length,
    N = mat.length;
  const continuous = kind !== 'microbe' && kind !== 'counts';
  // Reuse one numeric column. Only its observed prefix contributes to quantiles.
  const scratch226 = continuous && N >= 1024 ? new Float64Array(N) : null;
  const columns = Array.from({
    length: n
  }, (_, j) => {
    const column = scratch226 || [];
    let used = 0,
      signedZero = false;
    let nz = 0,
      H = 0,
      D = 0,
      low = 0,
      high = 0;
    for (const row of mat) {
      const v = row[j];
      if (!Number.isFinite(v)) continue;
      if (continuous) {
        column[used++] = v;
        if (Object.is(v, -0)) signedZero = true;
      }
      if (v !== 0) nz++;
      if (kind === 'microbe' && v > 0) {
        const p = v / totals[j];
        H -= p * Math.log(p);
        D += p * p;
      }
      if (kind === 'beta') {
        if (v <= .2) low++;
        if (v >= .8) high++;
      }
    }
    if (kind === 'microbe') return {
      reads: totals[j],
      richness: nz,
      shannon: H,
      simpson: 1 - D
    };
    if (kind === 'counts') return {
      reads: totals[j],
      detected: nz,
      zero: 100 * (N - nz) / N
    };
    // Native typed sorting distinguishes -0 from +0. Keep the original
    // stable numeric comparator on columns containing negative zero.
    const values = scratch226 ? column.subarray(0, used) : column;
    if (!scratch226 || signedZero) values.sort((a, b) => a - b);else values.sort();
    const q = p => {
      const k = (values.length - 1) * p,
        i = Math.floor(k);
      return values[i] + (k - i) * (values[Math.ceil(k)] - values[i]);
    };
    const summary = {
      median: q(.5),
      iqr: q(.75) - q(.25),
      coverage: 100 * observed[j] / N
    };
    if (kind === 'beta') return {
      ...summary,
      low: 100 * low / observed[j],
      high: 100 * high / observed[j]
    };
    return summary;
  });
  let taxa = [];
  if (kind === 'microbe') {
    const rel = mat.map((v, i) => [i, v.reduce((sum, x, j) => sum + x / totals[j], 0) / n]).sort((a, b) => b[1] - a[1]).slice(0, 10);
    taxa = rel.map(([i]) => ({
      i,
      p: Array.from(mat[i], (x, j) => 100 * x / totals[j])
    }));
    if (N > 10) taxa.push({
      i: -1,
      p: Array.from(observed, (_, j) => Math.max(0, 100 - taxa.reduce((s, r) => s + r.p[j], 0)))
    });
  }
  return {
    columns,
    taxa
  };
}
// Per-row moments ignore missing measurements. Report the 50 most variable features.
function variable50(o) {
  const order = [];
  for (let i = 0; i < o.mat.length; i++) {
    let count = 0,
      m = 0,
      s = 0;
    for (const v of o.mat[i]) if (Number.isFinite(v)) {
      count++;
      const delta = v - m;
      m += delta / count;
      s += delta * (v - m);
    }
    if (count >= Math.max(2, Math.ceil(.8 * o.samples.length)) && s > 0) order.push({
      i,
      m,
      sd: Math.sqrt(s / (count - 1))
    });
  }
  order.sort((a, b) => b.sd - a.sd);
  return order.slice(0, 50).map(({
    i,
    m,
    sd
  }) => ({
    i,
    m,
    sd,
    values: Array.from(o.mat[i], x => Number.isFinite(x) ? x : null)
  }));
}
if (typeof module !== 'undefined') module.exports = {
  measurements50,
  variable50
};
