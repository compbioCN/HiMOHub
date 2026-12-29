"""Bounded single-seed rankings for the read-only, project-level coexpression matrix."""

from functools import lru_cache, wraps
import os
import numpy as np


def _coefficients(cm, a, i, block):
    """Keep the complete project axis, original arithmetic and missingness per gene."""
    x = cm[a, i].astype("d")
    x2 = x * x
    size = cm.shape[1]
    # This service runs single-threaded OpenBLAS. With other thread counts a
    # split GEMV can alter rounding, so retain the original full-width calls.
    width = max(256, (65536 // len(a) // 64) * 64) if block else size
    n = np.empty(size, dtype=np.intp)
    r = np.empty(size, dtype=np.float64)
    first = 0
    while first < size:
        last = min(first + width, size)
        if size - last < 64:
            last = size
        sl = slice(first, last)
        v = cm[a, sl].astype("d")
        ok = np.isfinite(v)
        v[~ok] = 0
        n[sl] = ok.sum(0)
        den = n[sl].clip(min=1)
        sx = x @ ok
        sy = v.sum(0)
        sxx = x2 @ ok - sx * sx / den
        xy = x @ v
        np.square(v, out=v)
        syy = v.sum(0) - sy * sy / den
        r[sl] = (xy - sx * sy / den) / np.sqrt(
            np.where((sxx > 1e-12) & (syy > 1e-12), sxx * syy, np.nan)
        )
        first = last
    return n, r


def install(b):
    if getattr(b.corr, "seed175", False):
        return b
    base = b.corr
    byclass = {}
    for k, (project, cell) in enumerate(b.cl):
        byclass.setdefault(cell, []).append((k, project))
    block = (
        os.environ.get("OPENBLAS_NUM_THREADS") == "1" and os.environ.get("OMP_NUM_THREADS") == "1"
    )

    # A key includes the parsed seed and ordered matrix rows after all filters.
    # Keep only immutable results, never the arrays or the raw request string.
    @lru_cache(maxsize=128)
    def rank(i, scope):
        candidates = np.asarray(scope, dtype=np.intp)
        a = candidates[np.isfinite(b.cm[candidates, i])]
        if len(a) < 5:
            return len(a), ()
        n, r = _coefficients(b.cm, a, i, block)
        r[i] = np.nan
        js = np.flatnonzero((n >= max(5, len(a) * 0.6)) & np.isfinite(r))
        # Sorting the entire eligible vector is deliberate for tied coefficients.
        js = js[np.argsort(-np.abs(r[js]))]
        return len(a), tuple((int(j), round(float(r[j]), 6), int(n[j])) for j in js[:200])

    @wraps(base)
    def corr(d):
        genes = b.parse(d)
        if len(genes) != 1:
            return base(d)
        allowed = set(b.ids(d))
        cell = d.get("lineage", "")
        if cell and cell not in b.C["lineages"]:
            raise ValueError("Choose a cell type.")
        scope = tuple(k for k, project in byclass.get(cell, ()) if project in allowed)
        projects, rows = rank(genes[0], scope)
        if projects < 5:
            return dict(rows=[], points=[], projects=projects)
        return dict(
            projects=projects,
            points=[],
            rows=[dict(gene=b.sym[j], r=r, projects=n) for j, r, n in rows],
        )

    corr.seed175 = True
    corr.block175 = block
    b._seed175 = rank
    b.corr = corr
    return b
