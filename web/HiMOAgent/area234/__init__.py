"""Descriptive, position-level summaries of a region and its disjoint complement."""

import subprocess
from pathlib import Path

D = Path(__file__).resolve().parent


def summary(sp, d):
    import numpy as np

    p, m = sp.get_id(d)
    rect = np.asarray(d.get("box", "").split(","), dtype=float)
    if (
        rect.shape != (4,)
        or not np.isfinite(rect).all()
        or rect[0] >= rect[2]
        or rect[1] >= rect[3]
    ):
        raise ValueError("Select a rectangular region.")
    kind = d.get("layer")
    if kind not in {"gene", "atlas", "native", "domains", "richness", "depth", "mt"}:
        raise ValueError("Choose a section layer.")
    xy, depth, rich, v, labels, title = sp.projection(p, m, d, True)
    a, b, c, e = rect
    mask = (xy[:, 0] >= a) & (xy[:, 0] <= c) & (xy[:, 1] >= b) & (xy[:, 1] <= e)
    if len(v) != len(xy) or not np.isfinite(v).all() or m["n"] != len(v):
        raise ValueError("Inconsistent section.")
    ni = int(mask.sum())
    no = len(v) - ni
    if min(ni, no) < 1:
        raise ValueError("Select part of the section to compare positions.")
    data = dict(
        id=m["id"],
        layer=kind,
        title=title,
        box=rect.tolist(),
        positions=len(v),
        inside=ni,
        outside=no,
        unit=m["unit"],
    )
    if labels:

        def count(vals):
            return np.bincount(vals[vals >= 0], minlength=len(labels)).tolist() + [
                int((vals < 0).sum())
            ]

        x = count(v[mask])
        y = count(v[~mask])
        assert sum(x) == ni and sum(y) == no
        rows = []
        for key, i, j in zip(list(labels) + ["Unassigned"], x, y, strict=True):
            if i + j > 0:
                rows.append(
                    dict(
                        label=str(key),
                        inside_count=i,
                        outside_count=j,
                        inside_pct=100 * i / ni,
                        outside_pct=100 * j / no,
                        delta_pp=100 * (i / ni - j / no),
                    )
                )
        rows.sort(key=lambda r: -abs(r["delta_pp"]))
        return dict(**data, metric="category", rows=rows)

    def describe(vals):
        l, med, h = np.quantile(vals, [0.25, 0.5, 0.75])
        return dict(
            mean=float(vals.mean(dtype=np.float64)),
            median=float(med),
            q1=float(l),
            q3=float(h),
            nonzero=int(np.count_nonzero(vals)),
            nonzero_pct=float(np.count_nonzero(vals) * 100 / len(vals)),
        )

    x, y = describe(v[mask]), describe(v[~mask])
    return dict(**data, metric="continuous", region=x, rest=y, difference=x["mean"] - y["mean"])


def server_patch(src, once):
    call = "     if d.get('view')=='map' and d.get('area227')=='1':\n      import box227"
    return once(
        src,
        call,
        """     if d.get('view')=='region234':
      import area234
      return web69.deliver(self,web69.object_data(web69.encode(area234.summary(sp,d))),'application/json')
"""
        + call,
    )


def build(out, preview=None):
    src = (preview or D.parents[1] / "spatial_previews/public/spatial30.js").read_text()

    def edit(a, b):
        nonlocal src
        if src.count(a) != 1:
            raise ValueError(a)
        src = src.replace(a, b)

    edit(
        " async function map(opt){", (D / "summary.js").read_text() + "\n async function map(opt){"
    )
    edit(
        "     const select=$('box227'),overlayToggle=$('image')",
        """     if(opt.box&&opt.layer!=='pair'&&r.region&&r.region<r.n)summary234(el,p,r)
     const select=$('box227'),overlayToggle=$('image')""",
    )
    subprocess.run(["node", "--check"], input=src, text=True, check=True)
    (out / "spatial30.js").write_text(src)
