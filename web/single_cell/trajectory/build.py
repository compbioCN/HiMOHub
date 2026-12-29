"""Rebuild exploratory PCA graphs after applying the display-level cell annotation map."""

import csv, json, sys, multiprocessing as mp, collections, time
from pathlib import Path
import numpy as np
from scipy.sparse import csgraph

HERE = Path(__file__).resolve().parent
ROOT = HERE.parents[1]
sys.path[:0] = [
    str(HERE.parent),
    str(ROOT / "cellular_landscape"),
    str(ROOT / "matrix_catalog/analysis"),
]
import groups67 as g, order44 as old
from perstudy import service as sc

OUT = HERE / "paths"
OUT.mkdir(exist_ok=True)
assert sum(r["n"] for r in sc._STUDIES) == 23031807 and len(sc._STUDIES) == 260


def read(i):
    with np.load(sc.path(i) / "layout.npz") as f:
        d = {k: f[k].astype("i4") for k in ("tissue", "modality", "lineage", "local", "subtype")}
        d.update(x=f["x"], y=f["y"])
    n = sc._STUDIES[i]["n"]
    for k in ("lineage", "local", "subtype"):
        a = g.mapping(i, k)[d[k]]
        rows = g.rows(i, k)
        assert len(a) == n and np.array_equal(np.bincount(a), [r["n"] for r in rows]), (i, k)
        d[k] = a
    return d


def candidates(i, d):
    f = sc.info(i)["fields"]
    space = (d["lineage"] * len(f["tissue"]) + d["tissue"]) * len(f["modality"]) + d["modality"]
    menu = []
    for code, n in enumerate(np.bincount(space)):
        if n < 60:
            continue
        mask = space == code
        row = np.argmax(mask)
        p = dict(
            lin=int(d["lineage"][row]), t=int(d["tissue"][row]), m=int(d["modality"][row]), n=int(n)
        )
        # Never split an atlas lineage by conflicting project-level cell types.
        k = "subtype"
        counts = np.bincount(d[k][mask])
        keys = np.flatnonzero(counts >= 12)
        if len(keys) < 2:
            continue
        rows = g.rows(i, k)
        groups = [
            dict(
                index=int(key),
                label=rows[key]["label"],
                color=rows[key]["color"],
                n=int(counts[key]),
            )
            for key in sorted(keys, key=lambda key: -counts[key])
        ]
        assert len(groups) == len({r["label"] for r in groups}), (i, k)
        menu.append(dict(p, level=k, groups=groups))
    return sorted(menu, key=lambda r: -r["n"])


def compute(i, d, p):
    # Reuse matrix catalog graph construction verbatim, but its input labels are the
    # merged annotation classes before sampling, connectivity and rooting.
    old.fields = lambda j: d
    try:
        graph, pc, sub, sel, ok = old.make_graph(i, p)
    except ValueError as e:
        if "connected states" not in str(e):
            raise
        return
    components = csgraph.connected_components(graph, directed=False)[1]
    keep = components == np.bincount(components).argmax()
    out = {"x": d["x"][sel[keep]], "y": d["y"][sel[keep]], "ix": sel[keep], "labels": sub[keep]}
    p["groups"] = [a for a in p["groups"] if a["index"] in ok]
    for group in p["groups"]:
        key = group["index"]
        idx = np.flatnonzero((sub == key) & keep)
        group["connected"] = len_eligible = int(len(idx))
        score = ((pc[idx] - pc[idx].mean(0)) ** 2).sum(axis=1)
        roots = idx[np.argsort(score)[: min(12, max(2, len(idx) // 20))]]
        dist = csgraph.dijkstra(graph, directed=False, indices=roots, min_only=True)
        if not np.array_equal(np.isfinite(dist), keep):
            raise ValueError("Graph component drift")
        raw = dist[keep]
        assert len_eligible >= 8 and raw.max() > 0 and np.all(sub[keep][raw == 0] == key)
        out["t" + str(key)] = (raw / raw.max()).astype("f")
    return out


def run(i):
    d = read(i)
    valid = []
    entries = []
    meta = sc.info(i)
    for p in candidates(i, d):
        arr = compute(i, d, p)
        if arr is None:
            continue
        j = len(valid)
        labels = [
            g.rows(i, "lineage")[p["lin"]]["label"],
            meta["fields"]["tissue"][p["t"]]["label"],
            meta["fields"]["modality"][p["m"]]["label"],
        ]
        np.savez_compressed(OUT / f"{i}-{j}.npz", **arr)
        entries.append(
            [i, meta["project"], j, *labels, p["level"], len(p["groups"]), p["n"], len(arr["ix"])]
        )
        valid.append(p)
    assert len(entries) == len({tuple(r[3:6]) for r in entries}), i
    (OUT / f"{i}.json").write_text(json.dumps(valid, ensure_ascii=False))
    return entries


if __name__ == "__main__":
    start = time.time()
    ids = [30] + [r["id"] for r in sorted(sc._STUDIES, key=lambda t: -t["n"]) if r["id"] != 30]
    rows = []
    with mp.Pool(10) as workers:
        for j, items in enumerate(workers.imap_unordered(run, ids)):
            rows.extend(items)
            if not j % 10:
                print(
                    "ready",
                    j + 1,
                    "panels",
                    len(rows),
                    "elapsed",
                    round(time.time() - start, 1),
                    flush=True,
                )
    with (OUT / "inventory.tsv").open("w") as f:
        w = csv.writer(f, delimiter="\t")
        w.writerow(
            [
                "study",
                "project",
                "panel",
                "lineage",
                "tissue",
                "modality",
                "label",
                "starts",
                "eligible",
                "graph_profiles",
            ]
        )
        w.writerows(sorted(rows))
    print(
        "Complete",
        len(rows),
        collections.Counter(r[6] for r in rows),
        sum(r[7] for r in rows),
        "roots",
        round(time.time() - start, 1),
        "s",
    )
