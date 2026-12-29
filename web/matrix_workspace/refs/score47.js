// Offline worker library. No file, DOM, network or storage access.
(() => {
  'use strict';

  const key = x => String(x ?? '').trim().toUpperCase();
  // Exact midranks, preserving the ties at zero that are common in RNA data.
  function ranks(v) {
    const ix = [];
    for (let i = 0; i < v.length; ++i) if (Number.isFinite(v[i])) ix.push(i);
    ix.sort((a, b) => v[a] - v[b]);
    const r = new Float64Array(v.length).fill(NaN);
    const n = ix.length;
    let distinct = 0;
    for (let i = 0; i < n;) {
      let j = i + 1;
      while (j < n && v[ix[i]] === v[ix[j]]) ++j;
      const p = (i + j - n) / Math.max(1, n - 1);
      for (let k = i; k < j; ++k) r[ix[k]] = p;
      ++distinct;
      i = j;
    }
    return {
      r,
      n,
      distinct
    };
  }
  function normalize(v) {
    let a = 0;
    for (let i = 0; i < v.length; ++i) a += v[i] * v[i];
    if (a === 0) return null;
    a = Math.sqrt(a);
    for (let i = 0; i < v.length; ++i) v[i] /= a;
    return v;
  }
  // Reference ranks are stored as twice the midrank. Rerank on the actual common panel.
  function subset(centers, mask, size) {
    const bins = new Int32Array(2 * size + 1);
    return centers.map(c => {
      bins.fill(0);
      const u = c.rank,
        n = mask.length;
      for (let j = 0; j < n; ++j) ++bins[u[mask[j]]];
      for (let i = 0, seen = 0; i < bins.length; ++i) {
        const nHere = bins[i];
        bins[i] = 2 * seen + nHere - n;
        seen += nHere;
      }
      const x = new Float64Array(n);
      for (let j = 0; j < n; ++j) x[j] = bins[u[mask[j]]];
      return normalize(x);
    });
  }
  function prepare(ref, symbols) {
    if (!Array.isArray(symbols) || !Array.isArray(ref.programs) || ref.programs.length !== 85 || ref.clusters.length !== 258) throw new Error('Invalid gene labels or reference.');
    const idx = new Map(),
      keep = new Uint8Array(symbols.length);
    // Ignore ambiguous duplicate symbols, including case and whitespace variants.
    for (let i = 0; i < symbols.length; ++i) {
      const g = key(symbols[i]);
      if (g) idx.set(g, idx.has(g) ? -1 : i);
    }
    for (const j of idx.values()) if (j >= 0) keep[j] = 1;
    const sets = ref.programs.map(p => p.genes.map(g => idx.get(key(g))).filter(i => i >= 0));
    const mx = ref.genes.map(g => idx.get(key(g)));
    let prevMask = [],
      cached = null;
    function score(values, map = true) {
      if (values.length !== symbols.length) throw new Error('Gene and value counts do not match.');
      const v = Float64Array.from(values, (x, i) => keep[i] && Number.isFinite(x) ? x : NaN);
      const {
        r,
        n,
        distinct
      } = ranks(v);
      const programs = ref.programs.map((p, k) => {
        let matched = 0,
          sum = 0;
        for (const i of sets[k]) {
          if (Number.isFinite(r[i])) {
            ++matched;
            sum += r[i];
          }
        }
        const total = p.genes.length;
        const valid = n >= 100 && distinct >= 2 && matched * 5 >= total * 4;
        return {
          name: p.name,
          score: valid ? sum / matched : null,
          matched,
          total
        };
      });
      const mask = [],
        raw = [];
      for (let j = 0; j < mx.length; ++j) {
        const i = mx[j];
        if (i >= 0 && Number.isFinite(v[i])) {
          mask.push(j);
          raw.push(v[i]);
        }
      }
      const result = {
        programs,
        matches: [],
        status: map ? 'Insufficient overlap' : 'No mapping',
        shared: mask.length
      };
      if (!map || mask.length < 150) return result;
      const rr = ranks(raw);
      if (rr.distinct < 10 || raw.reduce((n, x) => n + (x !== 0), 0) < 30) return result;
      const x = normalize(rr.r);
      if (!x) return result;
      if (!cached || mask.length !== prevMask.length || mask.some((j, i) => prevMask[i] !== j)) {
        cached = subset(ref.clusters, mask, ref.genes.length);
        prevMask = mask;
      }
      const scored = [];
      for (let i = 0; i < cached.length; ++i) {
        const y = cached[i];
        if (!y) continue;
        let rho = 0;
        for (let j = 0; j < x.length; ++j) rho += x[j] * y[j];
        const {
          type,
          subtype,
          cluster,
          color,
          n
        } = ref.clusters[i];
        scored.push({
          type,
          subtype,
          cluster,
          color,
          n,
          rho: Math.max(-1, Math.min(1, rho))
        });
      }
      scored.sort((a, b) => b.rho - a.rho);
      if (!scored.length) return result;
      result.matches = scored.slice(0, 3);
      const top = scored[0],
        second = scored.find(d => d.type !== top.type),
        sub = scored.find(d => d.type === top.type && d.subtype !== top.subtype);
      result.lineageGap = second ? top.rho - second.rho : null;
      result.subtypeGap = sub ? top.rho - sub.rho : null;
      result.status = top.rho < 0.35 ? 'Low similarity' : second && result.lineageGap < 0.03 ? 'Ambiguous lineage' : sub && result.subtypeGap < 0.03 ? 'Ambiguous subtype' : 'Nearest match';
      return result;
    }
    return Object.freeze({
      score
    });
  }
  globalThis.HimoRef47 = Object.freeze({
    prepare
  });
})();
