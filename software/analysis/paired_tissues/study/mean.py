"""Within-study donor summaries by stratum and cell population."""

import numpy as np, json, sys, csv, time, os
from pathlib import Path
from multiprocessing import Pool
from perstudy import service as s

D = Path(__file__).resolve().parent / "index"


def aggregate(i):
    folder = D / str(i)
    if (folder / "programs.npz").exists():
        return
    info = s.info(i)
    with np.load(folder / "index.npz") as f:
        ref = np.stack([f["group"], f["unit"], f["subtype"]], axis=1).astype(np.int32)
    mx = info["donors"] + 1
    ncl = len(info["fields"]["subtype"])
    ix = (ref[:, 0] * mx + ref[:, 1] + 1) * ncl + ref[:, 2]
    label, partition, count = np.unique(ix, return_inverse=True, return_counts=True)
    sub = label % ncl
    block = label // ncl
    g = block // mx
    d = block % mx - 1
    assert count.sum() == len(ix)
    programs = s.programs(i)
    use = {}
    for k, v in enumerate(programs.values()):
        for a in v:
            use.setdefault(a, []).append(k)
    y = np.zeros((len(programs), len(label)), dtype="d")
    for unit, offset, n in s._UNITS[i]:
        p = s.path(i) / str(unit)
        ptr, rr, val = [np.load(p / (v + ".npy"), mmap_mode="r") for v in ("ptr", "row", "value")]
        li = partition[offset : offset + n]
        for a in sorted(use):
            lo, hi = ptr[a], ptr[a + 1]
            if lo == hi:
                continue
            x = np.bincount(li[rr[lo:hi]], weights=val[lo:hi], minlength=len(label))
            for k in use[a]:
                y[k] += x
    if programs:
        y /= np.array([len(v) for v in programs.values()])[:, None]
    assert np.isfinite(y).all()
    np.savez_compressed(
        folder / "programs.tmp.npz",
        count=count,
        sub=sub,
        group=g,
        unit=d,
        labels=np.array(list(programs), dtype="U"),
        sums=y.astype("f4"),
    )
    os.replace(folder / "programs.tmp.npz", folder / "programs.npz")
    return (i, info["n"], len(programs), len(label))


if __name__ == "__main__":
    with Pool(5) as pool:
        for j, r in enumerate(
            pool.imap_unordered(aggregate, sorted(range(260), key=lambda i: -s.info(i)["n"]))
        ):
            if j % 20 == 0:
                print(j, r, flush=True)
