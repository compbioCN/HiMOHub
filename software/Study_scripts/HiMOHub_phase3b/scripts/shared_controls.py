"""Reuse the identical control nucleus profiles from the same H5AD and QC pass."""

import csv, gzip
import numpy as np
from scipy.sparse import load_npz, save_npz, vstack
from sources import ROOT, cache


def include_controls(dest, expected, tab):
    parent = dest.parent / "ADem_cortex"

    def read(p):
        with open(p) as f:
            return list(csv.DictReader(f, delimiter="\t"))

    (summary,) = read(dest / "summary.tsv")
    (old,) = read(parent / "summary.tsv")
    assert (
        old["sha256"] == summary["sha256"]
        and old["genes"] == summary["genes"]
        and old["adjust"] == summary["adjust"]
    )
    with gzip.open(parent / "features.tsv.gz") as a, gzip.open(dest / "features.tsv.gz") as b:
        assert a.read() == b.read()
    qc = read(dest / "qc.tsv")
    ctrl = [r for r in read(parent / "qc.tsv") if r["donor"] in expected]
    assert len(ctrl) == len(expected) and all(
        r["arm"] == "control"
        and int(r["eligible"]) == expected[r["donor"]]
        and 72 <= float(r["age"]) <= 94
        for r in ctrl
    )
    assert all(r["arm"] == "case" for r in qc)
    qc += ctrl
    tab(dest / "qc.tsv", qc)
    for k in ("eligible", "after_doublet", "kept"):
        summary[k] = sum(int(r[k]) for r in qc)
    summary["donors"] = len(qc)
    for name in ("cell_types.tsv", "pseudobulk.tsv"):
        previous = read(parent / name)
        rows = read(dest / name)
        ix = [i for i, r in enumerate(previous) if r["donor"] in expected]
        rows += [previous[i] for i in ix]
        tab(dest / name, rows)
        if name == "cell_types.tsv":
            summary["cell_labels"] = len(set(r["cell_type"] for r in rows))
            summary["lineages"] = len(set(r["lineage"] for r in rows))
    a = vstack((load_npz(dest / "counts.npz"), load_npz(parent / "counts.npz")[ix]), format="csr")
    summary["total_umi"] = int(a.sum())
    assert np.array_equal(a.sum(axis=1).A1, [int(r["umi"]) for r in rows])
    save_npz(dest / "counts.npz", a)
    with open(cache / "Park_cortex.bin", "wb") as f:
        for i in range(0, a.shape[0], 64):
            a[i : i + 64].toarray().astype("<i4").tofile(f)
    tab(dest / "summary.tsv", [summary])
    print("Park_cortex controls shared", len(ctrl), summary["kept"], flush=True)
