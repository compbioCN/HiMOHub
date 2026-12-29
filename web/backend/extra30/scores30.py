"""Hallmark score matrices from indexed project expression. Project rows are already reference atlas selected."""

import sys, json, ctypes as ct, os, numpy as np
from pathlib import Path
from multiprocessing import get_context

H = Path(__file__).resolve().parent
D = H / "data5"
sys.path.insert(0, str(H.parents[1] / "cellular_landscape"))
from perstudy import service as sc

terms = json.loads((D / "sets.json").read_text())["terms"][:50]
assert len(terms) == 50 and all(t.startswith("HALLMARK_") for t, u, g in terms)
lib = ct.CDLL(str(H / "score30.so")).scores
lib.argtypes = [ct.c_int] * 3 + [ct.c_void_p] * 6
lib.restype = None


def one(i):
    f = D / str(i)
    units = sc._UNITS[i]
    n = sc._STUDIES[i]["n"]
    assert sum(rows for u, start, rows in units) == n
    good = sc._COVER[[u for u, start, rows in units]].all(axis=0)
    IDs = [j for j, (name, url, g) in enumerate(terms) if np.mean(good[g]) >= 0.8]
    assert IDs
    selected = [[a for a in terms[j][2] if good[a]] for j in IDs]
    ptr = np.cumsum([0] + list(map(len, selected)), dtype="i4")
    genes = np.concatenate(selected).astype("i4")
    vals = np.zeros((len(IDs), n), "f")
    for u, off, rows in units:
        loc = sc.path(i) / str(u)
        p, ii, v = [np.load(loc / (q + ".npy"), mmap_mode="r") for q in ["ptr", "row", "value"]]
        assert (
            p.dtype == ii.dtype == "int32" and v.dtype == "float32" and p[-1] == len(ii) == len(v)
        )
        lib(len(IDs), n, off, *(z.ctypes.data for z in (p, ii, v, ptr, genes, vals)))
    vals /= np.diff(ptr)[:, None]
    assert np.isfinite(vals).all() and np.min(vals) >= 0
    assert np.allclose(sc.score(i, selected[0]), vals[0], atol=1e-6)
    with (f / "hall.tmp").open("wb") as z:
        np.save(z, vals)
    os.replace(f / "hall.tmp", f / "hall.npy")
    (f / "hall.json").write_text(json.dumps(IDs))
    return i, n, len(IDs), n * len(IDs)


if __name__ == "__main__":
    os.umask(0o077)
    with get_context("fork").Pool(3) as pool:
        for row in pool.imap_unordered(one, range(260)):
            print(*row, flush=True)
