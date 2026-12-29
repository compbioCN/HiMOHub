"""Opt-in single-study, two-gene Pearson query on the unchanged named profiles."""

from functools import lru_cache, wraps
import numpy as np


def _ordered(values):
    # partners30.cpp adds each column in CSC row order, then adds unit totals.
    return np.add.accumulate(values, dtype=np.float64)[-1] if values.size else 0.0


def _statistics(values, units, keep=None):
    # The two columns returned by sc.values are NaN for unmeasured units and
    # zero for measured sparse absences. Positive counts use the intersection.
    measures = np.isfinite(values[:, 0])
    if keep is not None:
        measures &= keep
    seed_n = int(np.count_nonzero(measures))
    measures &= np.isfinite(values[:, 1])
    n = int(np.count_nonzero(measures))
    sx = sy = xx = yy = xy = 0.0
    nx = ny = both = 0
    for _, start, size in units:
        stop = start + size
        hit = measures[start:stop]
        if not hit.any():
            continue
        x, y = values[start:stop][hit].astype(np.float64, copy=False).T
        px = x > 0
        py = y > 0
        nx += int(np.count_nonzero(px))
        ny += int(np.count_nonzero(py))
        both += int(np.count_nonzero(px & py))
        if n < 20:
            continue
        # The archive contains only positive nonzeros. Skipping exact zeros
        # leaves the ordered float64 accumulation unchanged.
        live = y != 0
        live_x = x[x != 0]
        live_y = y[live]
        sx += _ordered(live_x)
        xx += _ordered(live_x * live_x)
        sy += _ordered(live_y)
        yy += _ordered(live_y * live_y)
        xy += _ordered(x[live] * live_y)
    r = None
    if n >= 20 and nx >= 5 and ny >= 5:
        vx = xx - sx * sx / n
        vy = yy - sy * sy / n
        if vx > 1.0e-10 and vy > 1.0e-10:
            value = np.clip((xy - sx * sy / n) / np.sqrt(vx * vy), -1, 1)
            if np.isfinite(value):
                r = round(float(value), 6)
    return seed_n, n, nx, ny, both, r


def _explain(x, y, n, nx, ny, r):
    if r is not None:
        return ""
    if not n:
        return "No joint measurements"
    if n < 20:
        return "Fewer than 20 joint measurements"
    low = [name for name, count in ((x, nx), (y, ny)) if count < 5]
    if low:
        return "Fewer than 5 positive profiles for " + " and ".join(low)
    return "Insufficient variation"


def install(b):
    if getattr(b, "_within172", False):
        return b
    original = b.partners

    @lru_cache(maxsize=1024)
    def pair(i, x, y, lin):
        keep = None
        if lin:
            if lin not in b.S[i]["lineage"]:
                raise ValueError("Population missing in study")
            with np.load(b.sc.path(i) / "layout.npz") as z:
                keep = z["lineage"] == b.S[i]["lineage"].index(lin)
        values = b.sc.values(i, [x, y])
        n = b.S[i]["n"]
        if values.shape != (n, 2) or (keep is not None and keep.shape != (n,)):
            raise ValueError("Invalid study matrix")
        return _statistics(values, b.sc._UNITS[i], keep)

    @wraps(original)
    def partners(d):
        if str(d.get("pair172", "")) != "1":
            return original(d)
        i = int(d["id"])
        if i not in range(260):
            raise ValueError("Unknown study")
        genes = b.parse(d)
        if len(genes) != 2:
            return original(d)
        x, y = genes
        with b._partner_lock:
            measured, n, nx, ny, both, r = pair(i, x, y, d.get("lineage", ""))
        info = dict(
            measured=n,
            positive_x=nx,
            positive_y=ny,
            both=both,
            reason=_explain(b.sym[x], b.sym[y], n, nx, ny, r),
        )
        # Global partner counts require a full scan. Null is intentional.
        rows = [] if r is None else [dict(gene=b.sym[y], r=r, measured=n, both=both)]
        return dict(id=i, eligible=None, measured=measured, rows=rows, paired172=info)

    b.partners = partners
    b._within172 = pair
    return b
