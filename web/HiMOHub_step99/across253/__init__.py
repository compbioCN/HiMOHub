"""Same study, tissue, platform and position unit, full public sections only."""

from pathlib import Path
from functools import lru_cache
import json, subprocess, threading

D = Path(__file__).resolve().parent
INDEX = json.loads((D / "panels.json").read_text())
keyfields = ("project", "tissue", "platform", "unit")
gate = threading.Semaphore(2)


def cohort(m):
    return tuple(m[k] for k in keyfields)


@lru_cache(maxsize=24)
def _many(sp, scope, panel, gene):
    import numpy as np

    rows = []
    names = None
    excluded = 0
    unmeasured = 0
    with np.load(D / "labels.npz") as archive:
        for k, m in sorted(sp.META.items()):
            if cohort(m) != scope:
                continue
            if INDEX[k] != panel:
                excluded += 1
                unmeasured += int(gene.upper() not in sp.features(INDEX[k])[1])
                continue
            p = sp.DATA / k
            ref = sp.read(p / "association.json")["atlas"]["names"]
            if names is None:
                names = ref
            if names != ref:
                raise ValueError("Reference labels differ across these sections.")
            n = m["n"]
            code = archive[k]
            if code.shape != (n,) or code.min() < -1 or code.max() >= len(names):
                raise ValueError("Reference size mismatch.")
            idx = code + 1
            counts = np.bincount(idx, minlength=len(names) + 1)
            row = dict(
                id=k,
                condition=m["condition"],
                n=n,
                unassigned=int(counts[0]),
                counts=counts[1:].tolist(),
                means=None,
                positive=None,
            )
            rows.append(row)
            col = sp.features(INDEX[k])[1].get(gene.upper())
            if col is None:
                continue
            raw = sp.val(p, n, col)
            if (p / "fast.ok").exists():
                depth = np.load(p / "fast_depth.npy", mmap_mode="r")
            else:
                with np.load(p / "map.npz") as f:
                    depth = f["depth"]
            v = np.log1p(raw * 1.0e4 / depth)
            if not np.isfinite(v).all():
                raise ValueError("Invalid position depth.")
            sums = np.bincount(idx, weights=v, minlength=len(names) + 1)
            pos = np.bincount(idx[raw > 0], minlength=len(names) + 1)
            row.update(
                means=[float(a / b) if b else None for a, b in zip(sums[1:], counts[1:])],
                positive=pos[1:].tolist(),
            )
    return dict(
        zip(keyfields, scope),
        names=names,
        rows=rows,
        excluded=excluded,
        unmeasured=unmeasured,
        panel_size=len(sp.features(panel)[0]),
    )


def summarize(sp, d):
    _, m = sp.get_id(d)
    if d.get("box"):
        raise ValueError("Choose full sections for this comparison.")
    k = INDEX[m["id"]]
    title = str(sp.features(k)[0][sp.lookup(k, d.get("gene", ""))])
    with gate:
        return dict(_many(sp, cohort(m), k, title), id=m["id"], gene=title)


def server_patch(src, once):
    anchor = "     if d.get('view')=='strata241':"
    return once(
        src,
        anchor,
        """     if d.get('view')=='across253':
      import across253
      return web69.deliver(self,web69.object_data(web69.encode(across253.summarize(sp,d))),'application/json')
"""
        + anchor,
    )


def build(out):
    src = (D.parents[1] / "HiMOHub_step246/public/spatial30.js").read_text()
    a = " function summary234(host,params,record){"
    b = "     if(opt.box&&opt.layer!=='pair'&&r.region&&r.region<r.n)summary234(el,p,r)"
    assert src.count(a) == src.count(b) == 1
    src = src.replace(a, (D / "sections.js").read_text() + "\n" + a).replace(
        b, b + "\n     if(opt.layer==='gene'&&r.gene)compare253(el,p.id,r.gene)"
    )
    subprocess.run(["node", "--check", "-"], input=src, text=True, check=True)
    (out / "spatial30.js").write_text(src)
