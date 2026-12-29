"""Restore cluster identities for repeated biological names without changing score matrices."""

from pathlib import Path
import csv, json, collections, concurrent.futures
import numpy as np

H = Path(__file__).resolve().parent
cats = json.loads((H / "categories.json").read_text())
with open(H.parent / "portal/derived/clusters.tsv") as f:
    clusters = {x["cluster"]: x for x in csv.DictReader(f, delimiter="\t")}
with open(H.parent.parent / "program_catalog/core/data/map_key.tsv") as f:
    classes = {
        x["label"]: x["color"] for x in csv.DictReader(f, delimiter="\t") if x["map"] == "all"
    }
counts = collections.Counter(x["name"] for x in clusters.values())
g = {x: i for i, x in enumerate((H / "genes.txt").read_text().splitlines())}


def build(i):
    d = H / "data" / str(i)
    info = json.loads((d / "info.json").read_text())
    with np.load(d / "cell.npz") as z:
        code = z["cluster"]
    ids, sz = np.unique(code, return_counts=True)
    order = np.argsort(-sz, kind="stable")
    labels = []
    with np.load(d / "layout.npz") as f:
        back = f["subtype"]
        assert np.array_equal(ids[order[back]], code)
    for key, cluster in zip(ids[order], info["fields"]["subtype"], strict=True):
        k = cats["cluster"][key]
        r = clusters[k]
        assert cluster["label"] == r["name"]
        labels.append(
            dict(
                key=k,
                color=r["subcolor"],
                label=r["name"] + (" · " + k if counts[r["name"]] > 1 else ""),
            )
        )
    assert len(set(x["label"] for x in labels)) == len(labels)
    mk = json.loads((d / "markers.json").read_text())["subtype"]
    with np.load(d / "genes.npz") as z:
        meas = z["measured"]
    with np.load(d / "subtype_agg.npz") as z:
        s, n, p = z["s"].astype(float), z["n"], z["p"]
    size = sz[order][None, :]
    # Repeat the original marker eligibility rules so that adjacent identical
    # subtype names are separated even when a group has fewer than 25 markers.
    with np.load(d / "genes.npz") as z:
        tot = z["sum"][:, None]
    other = meas[:, None] - n
    delta = s / np.maximum(n, 1) - (tot - s) / np.maximum(other, 1)
    ok = (
        (n >= 5)
        & (n >= size * 0.8)
        & (other >= 5)
        & (other >= (len(code) - size) * 0.8)
        & (p / np.maximum(n, 1) >= 0.10)
        & (delta > 0)
    )
    num = np.minimum(25, ok.sum(0)).tolist()
    assert sum(num) == len(mk), (i, sum(num), len(mk))
    start = 0
    for j, cnt in enumerate(num):
        for x in mk[start : start + cnt]:
            gn = g[x["gene"]]
            assert (
                x["label"] == info["fields"]["subtype"][j]["label"]
                and n[gn, j] == x["n"]
                and abs(s[gn, j] / n[gn, j] - x["mean"]) < 0.0001
            ), (i, j, x)
        start += cnt
    return dict(subtypes=labels, markers=num)


if __name__ == "__main__":
    projects = json.loads((H / "studies.json").read_text())
    with concurrent.futures.ProcessPoolExecutor(6) as ex:
        items = list(ex.map(build, range(len(projects))))
    record = dict(classes=classes, projects=items)
    temp = H / "subtype_index.json.tmp"
    temp.write_text(json.dumps(record, ensure_ascii=False))
    temp.replace(H / "subtype_index.json")
    print(
        len(items),
        "projects",
        sum(len(x["subtypes"]) for x in items),
        "subtype rows",
        sum(sum(x["markers"]) for x in items),
        "markers verified",
    )
