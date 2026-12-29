"""Correlate both public program scores on identical source columns.

Keep the matrix-wide normalization and signature coverage gates from S288.
Only the columns being averaged into an observation change.
"""

import math
import warnings
from functools import lru_cache
import numpy as np

import leave288, pair275, tissue274, viability281

FIELDS = ("rho", "p", "holm", "trials", "exact", "reason281")


def _reader(svc, d, z, adjusted):
    """Lazy access for retained donors for whom a subset of columns changed."""

    @lru_cache(maxsize=1)
    def original():
        hit = leave288._member(svc, d, z)
        if not hit or hit[0] != adjusted["loo288"]["gene"]:
            raise ValueError("The original score or measured gene does not match.")
        gene, rec, i, reg, k, m, spec = hit
        pos = {row["id"]: j for j, row in enumerate(m["samples"])}
        if len(pos) != len(m["samples"]):
            raise ValueError("Ambiguous matrix column IDs.")
        path = svc.bulk.score_path(k)
        row = np.load(path, mmap_mode="r", allow_pickle=False)[i]
        return pos, row, gene, rec, k, m, path

    @lru_cache(maxsize=1)
    def reduced():
        # Normally the reduced score can only lose complete pairs, so its
        # existing donor means already use the shared columns.
        pos, old, gene, rec, k, m, path = original()
        bulk = svc.bulk
        x, ids, genes = bulk.values(k, m)
        panel = bulk.defs()[rec["term"]][2]
        with warnings.catch_warnings():
            warnings.simplefilter("ignore", RuntimeWarning)
            v = leave288._scores(x, genes, panel, rec, path != bulk.D / (k + ".score.npy"))
            if not np.array_equal(leave288._mean(v), old, equal_nan=True):
                raise ValueError("The original score changed.")
            return leave288._mean(v[[g != gene for g in rec["genes"]]])

    @lru_cache(maxsize=1)
    def measured():
        _, _, _, _, k, m, _ = original()
        return svc.bulk.trace(k, m, d)["series"][1]

    def mean(axis, shared):
        pos, old, *_ = original()
        values = old if axis == 0 else reduced() if axis == 1 else measured()
        if not all(
            c in pos and values[pos[c]] is not None and math.isfinite(values[pos[c]])
            for c in shared
        ):
            raise ValueError("Missing values among shared matrix columns.")
        return tissue274.avg(values, [pos[c] for c in shared])

    return mean


def _statistics(base, field, groups, axis):
    # Re-use only unchanged raw tests. Holm must be recomputed over all
    # estimable groups, including groups with unaltered observations.
    rows = []
    units = []
    xs = []
    ys = []
    for r in base:
        name = r["arm"]
        points = groups[name]
        if len(points) == r["n"] and all(v[3 + axis] for v in points):
            row = {key: r.get(key) for key in ("arm", "n", "rho", "p", "exact", "trials")}
        else:
            row = dict(arm=name, n=len(points), rho=None, p=None)
            row.update(pair275.association([(v[axis], v[2]) for v in points]))
        rows.append(row)
        for v in points:
            units.append({field: name} if field else {})
            xs.append(v[axis])
            ys.append(v[2])
    tissue274.ranks274.adjust(rows)
    return viability281.annotate(
        dict(field274=field, units274=units, series=[xs, ys], by_arm=rows)
    )["by_arm"]


def reconcile(svc, d, z, adjusted):
    """Return flat S288 summary row extensions keyed by original arm."""
    if adjusted.get("reason288"):
        return {}
    field = z["field274"]
    names = [r["arm"] for r in z["by_arm"]]
    n = len(z["units274"])
    if (
        field != adjusted["field274"]
        or field != d.get("field", "")
        or len(names) != len(set(names))
        or names != [r["arm"] for r in adjusted["by_arm"]]
        or n != len(adjusted["units274"])
        or any(
            len(t["series"]) != 2 or any(len(s) != n for s in t["series"]) for t in (z, adjusted)
        )
    ):
        raise ValueError("Inconsistent grouping or analysis units.")
    groups = {g: [] for g in names}
    out = {
        g: dict(before_columns=0, after_columns=0, joint_columns=0, joint_n=0, joint_changed=False)
        for g in names
    }
    mean = _reader(svc, d, z, adjusted)
    for j, (a, b) in enumerate(zip(z["units274"], adjusted["units274"])):
        arm = a[field] if field else "All samples"
        if arm not in out or any(a.get(k) != b.get(k) for k in (field, "unit", "id", "columns")):
            raise ValueError("Changed source observations.")
        left, right = set(a["used"]), set(b["used"])
        if (
            len(left) != len(a["used"])
            or len(right) != len(b["used"])
            or not (left | right) <= set(a["columns"])
        ):
            raise ValueError("Invalid source column membership.")
        shared = [c for c in a["columns"] if c in left and c in right]
        row = out[arm]
        row["before_columns"] += len(left)
        row["after_columns"] += len(right)
        row["joint_columns"] += len(shared)
        row["joint_changed"] |= left != right
        if not shared:
            continue
        row["joint_n"] += 1
        same0 = len(left) == len(shared)
        same1 = len(right) == len(shared)
        old = z["series"][0][j] if same0 else mean(0, shared)
        new = adjusted["series"][0][j] if same1 else mean(1, shared)
        y = z["series"][1][j] if same0 else adjusted["series"][1][j] if same1 else mean(2, shared)
        if (same0 and same1 and y != adjusted["series"][1][j]) or not all(
            v is not None and math.isfinite(v) for v in (old, new, y)
        ):
            raise ValueError("Inconsistent paired values.")
        groups[arm].append((old, new, y, same0, same1))
    changed = any(row["joint_changed"] for row in out.values())
    for axis, (side, t) in enumerate([("before", z), ("after", adjusted)]):
        rows = _statistics(t["by_arm"], field, groups, axis) if changed else t["by_arm"]
        for r in rows:
            row = out[r["arm"]]
            if row["joint_n"] != r["n"]:
                raise ValueError("Complete observation counts do not match.")
            row.update({"joint_" + side + "_" + key: r.get(key) for key in FIELDS})
    return out
