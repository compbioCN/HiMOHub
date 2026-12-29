"""Separate the shared atlas reference from the independent local UMAP fit."""

from pathlib import Path
import csv
import numpy as np
import h5py

here = Path(__file__).resolve().parent
release = here.parents[1] / "reference_atlas/release"
idx = np.load(release / "analysis_rows.npy", mmap_mode="r")
assert idx.shape == (23031807,)
with h5py.File(release / "HiMOHub.h5ad", "r") as h:
    obs = h["obs"]
    ref = obs["reference_cell"][:][idx].astype(bool)
    project = obs["project/codes"][:][idx]
    projects = obs["project/categories"].asstr()[:]
    lines = obs["lineage/categories"].asstr()[:]
    line = obs["lineage/codes"][:][idx]
    rare = np.isin(line, np.flatnonzero(np.isin(lines, ["Stellate", "Odontoblast"])))
    vote = obs["subcluster_vote"][:][idx]


def counts(mask):
    return np.bincount(project[mask], minlength=len(projects))


n_ref, n_mapped, n_rare = map(counts, [ref & ~rare, ~ref & ~rare, rare])
assert np.all(vote[~ref & ~rare] >= 0.39999)
with (here / "project_summary.tsv").open() as src, (here / "mapping_counts.tsv").open("w") as out:
    w = csv.writer(out, delimiter="\t", lineterminator="\n")
    w.writerow(
        [
            "id",
            "project",
            "profiles",
            "local_Leiden_fit",
            "local_10NN_extension",
            "atlas_reference_partition",
            "atlas_13NN_vote",
            "atlas_rare_direct_partition",
        ]
    )
    for r in csv.DictReader(src, delimiter="\t"):
        i, n, local = map(int, (r["id"], r["profiles"], r["anchors"]))
        assert projects[i] == r["project"] and n == n_ref[i] + n_mapped[i] + n_rare[i]
        w.writerow([i, projects[i], n, local, n - local, n_ref[i], n_mapped[i], n_rare[i]])
print("Atlas reference partition, mapped, rare direct", n_ref.sum(), n_mapped.sum(), n_rare.sum())
print("GSE266897", n_ref[153], n_mapped[153], n_rare[153])
