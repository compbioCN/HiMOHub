import sys, os, collections, importlib, h5py, numpy as np
from sources import cache

get = importlib.import_module("01_cells").get


def scan(tag, keys):
    with h5py.File(cache / (tag + ".h5ad"), "r") as f:
        o = f["obs"]
        r = f["raw"] if "raw/X" in f else f
        print(tag, dict(r["X"].attrs).get("shape", "?"), flush=True)
        n = (
            o["is_primary_data"].shape[0]
            if isinstance(o["is_primary_data"], h5py.Dataset)
            else len(o["is_primary_data/codes"])
        )
        ds = get(o["donor_id"])
        p = get(o["is_primary_data"])
        d = get(o["disease"])
        t = get(o["tissue"])
        ix = np.arange(n)
        ss = get(o["sex"])
        print("top", collections.Counter(zip(d[::50], t[::50], p[::50])).most_common(14))
        for kk in keys:
            cols = [get(o[k]) for k in kk.split(",")]
            key = collections.defaultdict(set)
            for row in zip(*[v[::8] for v in cols], ds[::8]):
                key[row[:-1]].add(row[-1])
            print(
                kk,
                " | ".join(
                    "/".join(map(str, k)) + ":" + str(len(v))
                    for k, v in sorted(key.items(), key=lambda p: -len(p[1]))[:32]
                ),
            )
        print("cell_type", sorted(set(get(o["cell_type"])[::4])))
        print(
            "vars",
            r["var"].attrs["_index"],
            list(r["var"].keys())[:10],
            f["X"].attrs.get("encoding-type"),
            flush=True,
        )


if __name__ == "__main__":
    scan(sys.argv[1], sys.argv[2:])
