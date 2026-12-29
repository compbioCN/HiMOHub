"""Precompute signed DoRothEA activity proxies and full-profile group summaries."""

import os, numpy as np, json, sys, time, csv, traceback, ctypes as ct
from pathlib import Path
from multiprocessing import get_context
from perstudy import service as sc
from extra30 import extra_service30 as e

H = Path(__file__).resolve().parent
D = H / "data"
levels = ["lineage", "subtype", "local"]


def atomic(p, v):
    q = p.with_suffix(".tmp")
    q.write_text(json.dumps(v, separators=(",", ":"), allow_nan=False))
    q.replace(p)


def network():
    entries = {}
    for r in csv.DictReader((e.P / "cellstate/dorothea_hs.tsv").open(), delimiter="\t"):
        key = r["target"].upper()
        tf = r["tf"]
        tier = r["confidence"]
        if tier not in ("A", "B", "C") or key not in e.GI or key == tf.upper():
            continue
        a = entries.setdefault(tf, {})
        j = e.GI[key]
        sign = int(r["mor"])
        assert sign in {1, -1}
        if j in a:
            assert a[j][0] == sign
        a[j] = [sign, tier]
    return [
        [k, [[int(j), *v[j]] for j in sorted(v)]] for k, v in sorted(entries.items()) if len(v) >= 5
    ]


lib = ct.CDLL(str(e.H / "score30.so")).scores
lib.argtypes = [ct.c_int] * 3 + [ct.c_void_p] * 6
lib.restype = None


def one(i):
    start = time.monotonic()
    f = D / str(i)
    f.mkdir(exist_ok=True)
    if (f / "tf.json").is_file():
        return i, "skipped"
    p = sc.path(i)
    units = sc._UNITS[i]
    n = sc._STUDIES[i]["n"]
    assert sum(k for _, _, k in units) == n == e.study(i)["n"]
    good = sc._COVER[[u for u, _, _ in units]].all(axis=0)
    selected = [[j for j, _, _ in targets if good[j]] for name, targets in net]
    keys = [j for j, s in enumerate(selected) if len(s) >= max(5, 0.8 * len(net[j][1]))]
    active = []
    maps = []
    with np.load(p / "layout.npz") as layout:
        cat = {k: layout[k] for k in levels}
        counts = {k: np.bincount(cat[k]) for k in cat}
        for k in levels:
            assert counts[k].tolist() == e.study(i)["levels"][k]["n"]
    with (f / "activity.tmp").open("wb") as handle:
        for off in range(0, len(keys), 24):
            part = keys[off : off + 24]
            values = np.zeros((len(part), n), "f")
            for sign in [-1, 1]:
                values *= -1
                parts = [[g for g, s, t in net[j][1] if s == sign and good[g]] for j in part]
                ptr = np.cumsum([0] + list(map(len, parts)), dtype="i4")
                genes = np.array(sum(parts, []), "i4")
                if len(genes):
                    for u, k, m in units:
                        loc = p / str(u)
                        row, ii, v = [
                            np.load(loc / (q + ".npy"), mmap_mode="r")
                            for q in ["ptr", "row", "value"]
                        ]
                        assert (
                            row.dtype == ii.dtype == "int32"
                            and v.dtype == "float32"
                            and row[-1] == len(ii) == len(v)
                        )
                        lib(
                            len(part),
                            n,
                            k,
                            *(a.ctypes.data for a in (row, ii, v, ptr, genes, values)),
                        )
            for a, j in enumerate(part):
                z = values[a].astype("d") / len(selected[j])
                mu = z.mean()
                sd = z.std()
                if not np.isfinite(sd):
                    raise ValueError(i)
                if sd < 1e-7:
                    continue
                z = (z - mu) / sd
                sm = {k: (np.bincount(cat[k], weights=z) / counts[k]).astype("f") for k in cat}
                maps.append(sm)
                z.astype("f2").tofile(handle)
                active.append([j, len(selected[j]), mu, sd])
    assert active and (f / "activity.tmp").stat().st_size == 2 * n * len(active)
    (f / "activity.tmp").replace(f / "activity.bin")
    sums = {k: np.stack([v[k] for v in maps]) for k in levels}
    np.savez(f / "means.npz", **sums)
    atomic(f / "tf.json", dict(id=i, n=n, scores=len(active) * n, factors=active))
    return i, n, len(active), len(active) * n, round(time.monotonic() - start, 2)


def worker(i):
    try:
        return one(i)
    except Exception:
        return i, "ERROR", traceback.format_exc()


if __name__ == "__main__":
    os.umask(0o077)
    D.mkdir(exist_ok=True)
    net = network()
    print("network", len(net), sum(len(p) for _, p in net))
    atomic(D / "network.json", net)
    with get_context("fork").Pool(7) as pool:
        for x in pool.imap_unordered(
            worker, sorted(range(260), key=lambda i: -sc._STUDIES[i]["n"])
        ):
            print(*x, flush=True)
