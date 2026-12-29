"""Extract existing within-project local cluster marker evidence, without using class labels."""

from pathlib import Path
from collections import defaultdict
import csv, json, sys, time, multiprocessing as mp
import numpy as np

H = Path(__file__).resolve().parent
ROOT = H.parents[1]
sys.path.insert(0, str(ROOT / "HiMOHub_step46"))
import sc_service30 as sc


def read(p):
    with p.open() as f:
        return list(csv.DictReader(f, delimiter="\t"))


major = read(ROOT / "HiMOHub_step8/names/major.tsv")
panel = sorted(set(g for row in major for g in row["genes"].split("|")))
genes = np.asarray(sc.GENES)
mask = np.isin(genes, panel)
assert mask.sum() == len(set(genes) & set(panel))
expected = defaultdict(dict)
for r in read(ROOT / "HiMOHub_step58/annotation/cluster_summary.tsv"):
    expected[int(r["id"])][r["local"].split()[0]] = int(r["n"])
assert len(expected) == 260 and sum(map(len, expected.values())) == 5210
filtered = np.load(ROOT / "HiMOHub_step8/release/analysis_rows.npy", mmap_mode="r")
units = read(sc.base.H / "units.tsv")


def project(i):
    folder = sc.base.path(i)
    with np.load(folder / "cell.npz") as x:
        ix = x["row"]
    with np.load(folder / "layout.npz") as x:
        local = x["local"]
    assert len(ix) == len(local) == sum(expected[i].values()) == sc.AUDIT[i]["profiles"]
    for unit, offset, size in sc.base._UNITS[i]:
        u = units[unit]
        a, b = int(u["a"]), int(u["b"])
        assert u["project"] == sc.AUDIT[i]["project"] and b - a == size
        assert np.array_equal(ix[offset : offset + size], filtered[a:b])
    labs = sc.base.info(i)["fields"]["local"]
    counts = np.bincount(local)
    assert len(labs) == len(expected[i]) and len(counts) == len(labs)
    out = []
    for j, lab in enumerate(labs):
        code = lab["label"].split()[0]
        assert lab["n"] == counts[j] == expected[i][code]
        meta, arr, order = sc._marker(
            dict(id=i, group="local", index=j, direction="up", sort="score", q=0.05)
        )
        assert meta["ready"] and meta["group_size"] == lab["n"]
        n = arr["n"]
        rest = arr["n_rest"]
        pct = arr["pct"]
        pct2 = arr["pct_rest"]
        covered = (
            (n >= max(5, 0.8 * lab["n"]))
            & (rest >= max(5, 0.8 * (len(ix) - lab["n"])))
            & (~arr["multi_feature"])
        )
        eligible = (
            covered
            & (arr["z"] > 0)
            & (pct >= 5)
            & (pct - pct2 >= 2)
            & (arr["delta"] >= 0.04)
            & (arr["q"] < 0.05)
        )
        selected = order[eligible[order]]
        absolute = {
            str(genes[a]): round(float(pct[a]), 4)
            for a in np.flatnonzero(mask & covered & (pct >= 5))
        }
        hits = []
        for a in selected[mask[selected]]:
            hits.append(
                [
                    sc.GENES[a],
                    *[
                        round(float(arr[col][a]), 7)
                        for col in (
                            "score",
                            "pct",
                            "pct_rest",
                            "delta",
                            "log10q",
                            "mean",
                            "other",
                            "n",
                            "n_rest",
                        )
                    ],
                ]
            )
        out.append(
            dict(
                id=i,
                code=code,
                n=lab["n"],
                tested=meta["tested"],
                covered=int((covered & mask).sum()),
                eligible=len(selected),
                top_markers="|".join(genes[selected[:8]]),
                hits=hits,
                absolute=absolute,
            )
        )
    return out


if __name__ == "__main__":
    print(len(panel), "panel markers", sum(mask), "in atlas", set(panel) - set(genes), flush=True)
    begin = time.time()
    with mp.get_context("fork").Pool(6, maxtasksperchild=20) as pool:
        results = []
        for p, result in enumerate(pool.imap_unordered(project, range(260)), 1):
            results.extend(result)
            if not p % 50:
                print(p, len(results), round(time.time() - begin, 2), flush=True)
    assert len(results) == 5210 and sum(k["n"] for k in results) == 23031807
    results.sort(key=lambda d: (d["id"], int(d["code"][1:])))
    with (H / "evidence.json").open("w") as f:
        json.dump(results, f, allow_nan=False, separators=(",", ":"))
    print("Done", len(results), sum(len(v["hits"]) for v in results), round(time.time() - begin, 2))
