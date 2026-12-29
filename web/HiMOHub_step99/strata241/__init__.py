"""Descriptive position-level gene contrasts standardized to the pooled label mix."""

from pathlib import Path
import subprocess, math

D = Path(__file__).resolve().parent


def summarize(sp, d):
    import numpy as np

    p, m = sp.get_id(d)
    factor = d.get("factor")
    if factor not in ("atlas", "domains", "native") or (factor == "native" and not m["native"]):
        raise ValueError("Choose a measured grouping for this section.")
    if not d.get("gene", "").strip():
        raise ValueError("Choose a measured gene.")
    min_n = d.get("min_n", "1")
    if min_n not in {"1", "5", "10", "25"}:
        raise ValueError("Choose a per-group minimum.")
    minimum = int(min_n)
    bounds = np.asarray(d.get("box", "").split(","), float)
    if (
        bounds.shape != (4,)
        or not np.isfinite(bounds).all()
        or bounds[0] >= bounds[2]
        or bounds[1] >= bounds[3]
    ):
        raise ValueError("Choose a nonempty area.")
    x, y, u, w = bounds
    xy, _, _, values, _, gene = sp.projection(p, m, dict(layer="gene", gene=d["gene"]), True)
    refxy, _, _, idx, names, label = sp.projection(p, m, dict(layer=factor), True)
    if (
        not np.array_equal(xy, refxy)
        or len(values) != len(idx)
        or not np.isfinite(values).all()
        or len(idx) != m["n"]
    ):
        raise ValueError("Section coordinates could not be aligned.")
    inside = (xy[:, 0] >= x) & (xy[:, 1] >= y) & (xy[:, 0] <= u) & (xy[:, 1] <= w)
    n = int(inside.sum())
    o = len(idx) - n
    if not n or not o:
        raise ValueError("Choose part of the section.")
    # Every label stays in the output. Keep unassigned positions in the raw totals only.
    keys = [str(k) for k in names] + ["Unassigned"]
    valid = np.asarray(
        [
            bool(k.strip())
            and k.strip().lower() not in ("unassigned", "unknown", "none", "nan", "na", "n/a")
            for k in names
        ]
        + [False],
        dtype=bool,
    )
    code = np.where(idx < 0, len(names), idx).astype(int)
    if code.max() >= len(keys):
        raise ValueError("Unrecognized label.")

    def moments(mask):
        return (
            np.bincount(code[mask], minlength=len(keys)),
            np.bincount(code[mask], weights=values[mask].astype(float), minlength=len(keys)),
        )

    a, s = moments(inside)
    b, t = moments(~inside)
    joint = (a >= minimum) & (b >= minimum) & valid
    shared_n = int(a[joint].sum())
    shared_o = int(b[joint].sum())
    rows = []
    for i in np.flatnonzero(a + b):
        r = int(a[i])
        q = int(b[i])
        paired = bool(joint[i])
        am = float(s[i] / r) if r else None
        bm = float(t[i] / q) if q else None
        rows.append(
            dict(
                label=keys[i],
                region_n=r,
                rest_n=q,
                region_mean=am,
                rest_mean=bm,
                delta=am - bm if r and q else None,
                shared=paired,
                pooled_weight=(r + q) / (shared_n + shared_o) if paired else None,
            )
        )
    rows.sort(key=lambda r: (not r["shared"], -r["region_n"] - r["rest_n"], r["label"]))
    out = dict(
        id=m["id"],
        min_n=minimum,
        box=bounds.tolist(),
        gene=gene,
        factor=factor,
        grouping=label,
        unit=m["unit"],
        n=n,
        other=o,
        common_n=shared_n,
        common_other=shared_o,
        labels=int(joint.sum()),
        rows=rows,
        raw_delta=float(s.sum() / n - t.sum() / o),
        common_delta=None,
        equal_mix_delta=None,
    )
    if shared_n and shared_o:
        out.update(
            common_delta=float(s[joint].sum() / shared_n - t[joint].sum() / shared_o),
            equal_mix_delta=math.fsum(r["pooled_weight"] * r["delta"] for r in rows if r["shared"]),
        )
    return out


def server_patch(src, once):
    anchor = "     if d.get('view')=='region234':"
    return once(
        src,
        anchor,
        """     if d.get('view')=='strata241':
      import strata241
      return web69.deliver(self,web69.object_data(web69.encode(strata241.summarize(sp,d))),'application/json')
"""
        + anchor,
    )


def build(out, base=None):
    src = (base or D.parents[1] / "HiMOHub_step240/public/spatial30.js").read_text()

    def edit(a, b):
        nonlocal src
        if src.count(a) != 1:
            raise ValueError(a)
        src = src.replace(a, b)

    # Consume an explicit deep link once. Subsequent navigation starts from the new map.
    edit(
        " let lastSection231=id,",
        " let within241=params.get('within')||'',minimum241=params.get('min_n')||'1'\n let lastSection231=id,",
    )
    edit(
        "   section.append(title,body);host.append(section)",
        """   section.append(title,body);host.append(section)
   const initial241=within241
   within241=''
   if(record.gene&&['atlas','domains','native'].includes(initial241))section.open=true""",
    )
    edit(
        " function summary234(host,params,record){",
        (D / "layer.js").read_text() + "\n function summary234(host,params,record){",
    )
    anchor = "       body.querySelector('button').onclick=()=>{\n         const path=url.pathname+url.search"
    edit(
        anchor,
        """       if(r.layer==='gene')strata241(section,r,url,initial241)
"""
        + anchor,
    )
    subprocess.run(["node", "--check"], input=src, text=True, check=True)
    (out / "spatial30.js").write_text(src)
