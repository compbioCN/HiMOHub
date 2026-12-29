"""Expand predefined endpoint membership to whole biological labels, preserving archived models."""

import json, sys, csv, copy, multiprocessing as mp
from collections import Counter
from pathlib import Path
import numpy as np

HERE = Path(__file__).resolve().parent
ROOT = HERE.parents[1]
sys.path[:0] = [str(HERE.parent), str(ROOT / "cellular_landscape/cellstate")]
import trajectory as tr
import groups67 as g

ARCHIVE = tr.DATA
OUT = HERE / "fixed"
OUT.mkdir(exist_ok=True)


def fresh(i):
    dest = OUT / str(i)
    dest.mkdir(exist_ok=True)
    return dest


tr.target = fresh
bykey = {v["key"]: g.name(v["label"]) for s in tr.subtitles for v in s["subtypes"]}
routes = copy.deepcopy(tr.A)
for r in routes.values():
    families = []
    for k in ("roots", "ends", "mid"):
        labels = {bykey[key] for key in r[k]}
        if k == "mid":
            # Stellate.05 and .09 are both ACTA2+ matrix-rich stellate cells.
            # Keep their entire annotation in the named matrix-rich endpoint.
            labels -= set.union(*families)
        families.append(labels)
        r[k] = sorted(key for key, name in bykey.items() if name in labels)
    assert len(set.union(*families)) == sum(map(len, families)), r
changes = [
    (name, k, set(items[k]) ^ set(tr.A[name][k]))
    for name, items in routes.items()
    for k in ("roots", "ends", "mid")
    if set(items[k]) != set(tr.A[name][k])
]
assert changes == [
    ("nk", "ends", {"NK.16"}),
    ("stellate", "ends", {"Stellate.05"}),
    ("stellate", "mid", {"Stellate.05"}),
], changes
# Run preceding routes too to reproduce the original seeded graph landmark stream.

changed = {
    i: {name for name, k, keys in changes if keys & set(x["key"] for x in r["subtypes"])}
    for i, r in enumerate(tr.subtitles)
}
ids = {i for i in changed if changed[i]}


def rebuild(i):
    old = json.loads((ARCHIVE / str(i) / "trajectory.json").read_text())
    out = fresh(i)
    if i in ids:
        last = max(list(routes).index(name) for name in changed[i])
        tr.A = {name: routes[name] for name in list(routes)[: last + 1]}
        tr.run(i)
        revised = json.loads((out / "trajectory.json").read_text())
        for key in ("paths", "audit"):
            old[key] = [r for r in old[key] if r.get("route") not in changed[i]] + [
                r for r in revised[key] if r.get("route") in changed[i]
            ]
            old[key].sort(key=lambda r: list(routes).index(r["route"]) if "route" in r else 100)
        counts = Counter(r["reason"] for r in old["audit"])
        old["reasons"] = [
            dict(reason=k, count=v) for k, v in counts.most_common() if k != "available"
        ]
    old["local_keys"] = [r["key"] for r in old["paths"] if i in ids and r["route"] in changed[i]]
    tr.dump(old, out / "trajectory.json")
    members = set()
    with np.load(tr.P / "data" / str(i) / "layout.npz") as z:
        sub = z["subtype"]
        tissue = z["tissue"]
        modality = z["modality"]
    assert len(sub) == tr.studies[i]["n"]
    codes = [v["key"] for v in tr.subtitles[i]["subtypes"]]
    unique = set()
    for row in old["paths"]:
        key = row["key"]
        item = (row["name"], row["tissue"], row["modality"])
        assert item not in unique
        unique.add(item)
        parent = out if key in old["local_keys"] else ARCHIVE / str(i)
        bins = json.loads((parent / (key + ".json")).read_text())
        assert sum(v["n"] for v in bins) == row["n"]
        assert (
            bins[-1]["start_score"] < bins[0]["start_score"]
            and bins[-1]["end_score"] > bins[0]["end_score"]
        )
        with np.load(parent / (key + ".npz")) as z:
            path = z["row"]
            labels = z["labels"]
            time = z["time"]
            assert len(path) == len(time) == row["n"] and np.array_equal(labels, sub[path])
            assert (
                np.all(np.diff(path) > 0)
                and np.isfinite(time).all()
                and 0 <= time.min() <= time.max() <= 1
            )
            pm = int(key.split("_")[1])
            allowed = routes[row["route"]]
            mask = (tissue == pm // 16) & (modality == pm % 16)
            assert np.all(mask[path])
            assignments = np.zeros(len(codes), dtype="i1")
            for t, part in enumerate(("roots", "ends", "mid"), 1):
                assignments[np.isin(codes, allowed[part])] = t
            assert np.count_nonzero(assignments[sub[mask]]) == row["eligible"]
            assert np.count_nonzero(assignments[labels] == 1) == row["n_root"]
            assert np.count_nonzero(assignments[labels] == 2) == row["n_end"]
            assert np.all(assignments[labels] > 0)
            members.update(path)
    return i, old["paths"], len(members)


if __name__ == "__main__":
    assert ARCHIVE.resolve() != OUT.resolve() and tr.target is fresh
    print("Rebuilding affected axes in", len(ids), "projects")
    with mp.Pool(10) as pool:
        records = pool.map(rebuild, range(260), chunksize=1)
    paths = [
        dict(
            id=i,
            project=tr.studies[i]["project"],
            **{k: ("|".join(v) if isinstance(v, list) else v) for k, v in r.items()},
        )
        for i, rows, n in records
        for r in rows
    ]
    with (OUT / "path_index.tsv").open("w") as f:
        w = csv.DictWriter(f, fieldnames=paths[0].keys(), delimiter="\t")
        w.writeheader()
        w.writerows(paths)
    status = dict(
        projects_with_paths=sum(bool(ps) for i, ps, n in records),
        paths=len(paths),
        unique_trajectory_profiles=sum(n for i, ps, n in records),
        types=dict(Counter(r["name"] for r in paths)),
        **Counter(r["modality"] for r in paths),
    )
    status["axes"] = len(status["types"])
    status.update(counts=[len(ps) for i, ps, n in records], unique=[n for i, ps, n in records])
    tr.dump(status, OUT / "summary.json")
    tr.dump(routes, OUT / "definitions.json")
    print(status["paths"], status["types"], status["unique_trajectory_profiles"])
