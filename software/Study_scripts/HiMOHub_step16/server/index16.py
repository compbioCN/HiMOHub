"""Build a column index for file-level feature lookups. Keep duplicate labels."""

from pathlib import Path
import hashlib, os, json, zipfile
from multiprocessing import Pool
import numpy as np, pandas as pd

base = Path(__file__).resolve().parent
src = base.parent / "intake"
dst = base / "cache"
items = pd.read_table(src / "metrics.tsv")


def npz(k):
    p = base / "probes" / (k + ".npz")
    return p if p.exists() else src / "detail" / (k + ".npz")


def unpack(k):
    p = npz(k)
    with zipfile.ZipFile(p) as a:
        h = hashlib.sha256(a.read("feature.npy")).hexdigest()
    with np.load(p, allow_pickle=False) as a:
        n = a["n"]
        mu = a["mean"]
        assert len(n) == len(mu) and n.max() < 2**32
        typ = [("n", "u4"), ("mean", "f8")]
        if n.max() > 1:
            typ += [("minimum", "f8"), ("maximum", "f8"), ("sd_population", "f8")]
        v = np.empty(len(n), dtype=typ)
        v["n"] = n
        v["mean"] = mu
        for t in v.dtype.names[2:]:
            v[t] = a[t]
        np.save(dst / (k + ".npy"), v)
    return k, h, len(mu)


def sorter(t):
    name, keys = t
    with np.load(npz(keys[0]), allow_pickle=False) as a:
        labels = a["feature"].astype("U", copy=False)
        y = np.char.upper(labels)
        try:
            b = y.astype("S")
        except UnicodeEncodeError:
            b = np.char.encode(y, "utf8")
        order = np.argsort(b, kind="stable")
        np.save(dst / (name + ".keys.npy"), b[order])
        np.save(dst / (name + ".loc.npy"), order.astype("uint32"))
        np.save(dst / (name + ".labels.npy"), labels)
    return dict(name=name, n=len(labels), keys=keys)


if __name__ == "__main__":
    with Pool(6) as pool:
        sets = {}
        count = 0
        for j, (k, h, n) in enumerate(pool.imap_unordered(unpack, items.key, chunksize=2)):
            sets.setdefault(h, []).append(k)
            count += n
            if j % 250 == 0:
                print("Indexed", j, count, len(sets), flush=True)
        assert count == items.features.sum()
        groups = {}
        for h, ks in sets.items():
            for idx in sorted(set(k.split("_")[0] for k in ks)):
                groups.setdefault(idx, {})[h] = sorted([k for k in ks if k.startswith(idx + "_")])
        for j, v in enumerate(
            pool.imap_unordered(sorter, sorted(sets.items(), key=lambda x: -len(x[1])))
        ):
            if j % 50 == 0:
                print("Sorted", j, flush=True)
        print(len(groups), len(sets), len(items), count)
        (dst / "index.json").write_text(json.dumps(groups))
