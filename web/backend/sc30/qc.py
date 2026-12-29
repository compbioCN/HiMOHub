"""Anonymous project-only links to the verified study index. Save QC from the named rows."""

import json, h5py, numpy as np, csv
from pathlib import Path
from concurrent.futures import ThreadPoolExecutor

W = Path(__file__).resolve().parent
H = W.parents[1] / "cellular_landscape"
D = W.parents[1] / "reference_atlas/release"
Q = W / "qc"
Q.mkdir(exist_ok=True)
r = np.load(D / "analysis_rows.npy")
assert len(r) == 23031807
values = {}
with h5py.File(D / "HiMOHub.h5ad") as f:
    for key in ["mt", "ng", "total"]:
        values[key] = f["obs/" + key][:][r]
        assert len(values[key]) == len(r) and np.isfinite(values[key]).all()
    for key in ["project", "reference_class"]:
        values[key] = f["obs/" + key + "/codes"][:][r]
    refs = f["obs/reference_class/categories"].asstr()[:].tolist()


def work(i):
    root = H / "study/index" / str(i)
    f = H / "perstudy/data" / str(i)
    m = json.loads((root / "info.json").read_text())
    ix = np.load(root / "verified.npy")
    assert len(ix) == m["profiles"] and (np.diff(ix.astype("i8")) > 0).all()
    assert (values["project"][ix] == i).all()
    with np.load(f / "cell.npz") as x:
        assert np.array_equal(x["row"], r[ix])
    with np.load(root / "index.npz") as d, np.load(f / "layout.npz") as x:
        assert np.array_equal(x["lineage"], d["lineage"]) and np.array_equal(
            x["subtype"], d["subtype"]
        )
        labels = d["unit"]
        assert (labels >= 0).sum() == m["linked"] and len(np.unique(labels[labels >= 0])) == m[
            "donors"
        ]
        classes = np.array([refs.index(g["reference"]) for g in m["groups"]])
        assert (classes[d["group"]] == values["reference_class"][ix]).all()
        names = ["D%05d" % (j + 1) for j in range(m["donors"])]
        # Code assignments are local and never shared between projects. No original donor identifier is read.
        pseudo = np.random.default_rng(24180 + i).permutation(np.arange(1, m["donors"] + 1))
        did = np.zeros(labels.shape, dtype="i4")
        did[labels >= 0] = pseudo[labels[labels >= 0]]
    data = dict(
        donor=did,
        reference=values["reference_class"][ix],
        mt=values["mt"][ix],
        ng=values["ng"][ix],
        total=values["total"][ix],
    )
    np.savez(Q / f"{i}.npz", **data)
    return dict(
        id=i,
        project=m["project"],
        profiles=m["profiles"],
        linked=m["linked"],
        donor_codes=m["donors"],
        median_detected_genes=float(np.median(data["ng"])),
        median_mt_percent=round(100 * float(np.median(data["mt"])), 4),
        median_source_total=round(float(np.median(data["total"])), 2),
    )


with ThreadPoolExecutor(5) as pool:
    rows = list(pool.map(work, range(260)))
assert sum(x["linked"] for x in rows) == 15801573
with (W / "qc_coverage.tsv").open("w") as f:
    w = csv.DictWriter(f, fieldnames=rows[0].keys(), delimiter="\t", lineterminator="\n")
    w.writeheader()
    w.writerows(rows)
(Q / "labels.json").write_text(json.dumps(refs))
print(
    len(rows),
    sum(x["profiles"] for x in rows),
    sum(x["linked"] for x in rows),
    sum(x["linked"] > 0 for x in rows),
)
