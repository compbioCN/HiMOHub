"""Build map leaders using the map31.py criterion and merged marker ranks."""

from build67 import BASE, STATS, DATA, genes, LEVELS, save
import numpy as np, json, os
from multiprocessing import get_context


def leaders(i):
    d = DATA / str(i)
    tag = json.loads((d / "info.json").read_bytes())["fields"]
    result = {}
    for level in LEVELS:
        v = np.load(STATS / f"{i}_{level}.npy", mmap_mode="r")
        assert v.shape == (len(tag[level]), 4, len(genes))
        with np.load(d / (level + "_agg.npz")) as f:
            n, p, s = f["n"], f["p"], f["s"]
        rows = []
        for j, (z, fc, pv, qv) in enumerate(v):
            jj = np.flatnonzero((z > 0) & (qv > 1.30103) & (p[:, j] >= 0.1 * n[:, j]))
            jj = jj[np.argsort(-z[jj], kind="stable")[:6]]
            rows.append(
                [
                    dict(
                        gene=genes[h],
                        z=float(z[h]),
                        logq=float(qv[h]),
                        mean=float(s[h, j] / n[h, j]),
                        pct=float(100.0 * int(p[h, j]) / n[h, j]),
                    )
                    for h in jj
                ]
            )
        result[level] = rows
    save(BASE / "leaders" / f"{i}.json", result)


if __name__ == "__main__":
    os.umask(0o077)
    (BASE / "leaders").mkdir(exist_ok=True)
    with get_context("fork").Pool(8) as p:
        p.map(leaders, range(260))
