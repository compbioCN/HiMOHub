"""Audit same-barcode RNA + ATAC overlap, with no donor or barcode exports.

Use Python with numpy, scipy and h5py. Run from any directory with the source
HDF5 files mounted at the paths in the registry index. All inputs are read-only.
Only filtered joint libraries in the assay comparison register are eligible. The third
healthy GSE277496 library has only the raw barcode matrix and is excluded.
"""

import csv
import io
import sqlite3
import sys
from collections import Counter, defaultdict
from contextlib import closing
from pathlib import Path

import h5py
import numpy as np
from scipy import sparse

HERE = Path(__file__).resolve().parent
STEP = HERE.parent / "reference_atlas"
RELEASE = STEP / "release"
MANIFEST = HERE.parent / "source_registry" / "source_registry.sqlite"
REGISTER = HERE.parent / "assay_comparisons" / "extended" / "tables" / "multiome_atac.tsv"
TARGETS = {"GEO/GSE277496": "MonoMac", "GEO/GSE280714": "T"}
sys.path.insert(0, str(RELEASE))
from figure_selection import figure_mask


def read_tsv(path):
    with path.open() as handle:
        return list(csv.DictReader(handle, delimiter="\t"))


def check(value, message):
    if not value:
        raise ValueError(message)


def joint_matrix(path, info, unit):
    # Read the compressed file once to avoid small random reads over NFS.
    with h5py.File(io.BytesIO(path.read_bytes()), "r") as source:
        m = source["matrix"]
        types = m["features/feature_type"][:]
        check(set(types) == {b"Gene Expression", b"Peaks"}, "Unexpected modalities")
        peaks = types == b"Peaks"
        check(peaks.sum() == int(info["peaks"]), "Peak count mismatch")
        names = m["features/name"].asstr()[:][~peaks]
        genes = [r["gene"] for r in read_tsv((STEP / unit["matrix"]).with_name("genes.tsv"))]
        check(np.array_equal(names, genes), "RNA feature order mismatch")
        barcodes = m["barcodes"][:]
        check(
            len(set(barcodes)) == len(barcodes) == int(info["observed"]), "Barcode count mismatch"
        )
        joint = sparse.csr_matrix(
            (m["data"][:], m["indices"][:], m["indptr"][:]), shape=tuple(m["shape"][:][::-1])
        )
    joint.sum_duplicates()
    joint.eliminate_zeros()
    check(joint.shape == (len(barcodes), len(types)), "Joint matrix size mismatch")
    rna, atac = joint[:, ~peaks], joint[:, peaks]
    # Same criteria as assay_comparisons/extended/multiome.py.
    passed = (rna.sum(1).A1 >= 500) & (np.diff(rna.indptr) >= 200)
    passed &= (atac.sum(1).A1 >= 500) & (np.diff(atac.indptr) >= 200)
    check(passed.sum() == int(info["kept"]), "Joint QC count mismatch")
    check(atac.sum(1).A1[passed].sum() == int(info["counts"]), "ATAC total mismatch")
    return rna, passed


def overlap(info, unit, obs, db):
    check(unit["project"] == info["project"] and unit["scale"] == "counts", "Wrong source")
    start, stop = int(unit["start"]), int(unit["stop"])
    keep = figure_mask("named", start, stop)
    raw_index = obs["row"][start:stop][keep]
    local_index = obs["source_index"][start:stop][keep]
    for field, values in (("row", raw_index), ("source_index", local_index)):
        check((values >= 0).all() and np.unique(values).size == values.size, f"Invalid {field}")
    (path,) = db.execute(
        "SELECT original_path FROM file_index WHERE file_id = ?", (info["file_id"],)
    ).fetchone()
    rna, passed = joint_matrix(Path(path), info, unit)
    # obs/row references the original joint barcode column. Prove it by comparing
    # every retained RNA count with the corresponding reference atlas source matrix row.
    local = sparse.load_npz(STEP / unit["matrix"]).tocsr()[local_index]
    check((rna[raw_index] != local).nnz == 0, "RNA counts disagree with original barcode rows")
    shared = passed[raw_index]
    codes = obs["lineage/codes"][start:stop][keep][shared]
    check((codes >= 0).all(), "Missing lineage on selected cells")
    lineage = obs["lineage/categories"].asstr()[:][codes]
    return Counter(
        matched_libraries=1,
        named_rna=len(raw_index),
        paired_cells=len(lineage),
        paired_focus_cells=int((lineage == TARGETS[info["project"]]).sum()),
    )


def main():
    eligible = [r for r in read_tsv(REGISTER) if r["project"] in TARGETS and r["filtered"] == "1"]
    check(len({r["file_id"] for r in eligible}) == len(eligible), "Repeated joint library")
    units = defaultdict(list)
    for unit in read_tsv(RELEASE / "units.tsv"):
        units[unit["file_id"]].append(unit)
    groups = defaultdict(Counter)
    with (
        closing(sqlite3.connect(MANIFEST.as_uri() + "?mode=ro&immutable=1", uri=True)) as db,
        h5py.File(RELEASE / "HiMOHub.h5ad", "r") as atlas,
    ):
        for info in eligible:
            key = info["project"], info["arm"], info["condition"]
            group = groups[key]
            group.update(filtered_libraries=1, joint_qc_before_atlas=int(info["kept"]))
            matches = units[info["file_id"]]
            if matches:
                check(len(matches) == 1, "Ambiguous reference atlas unit")
                group.update(overlap(info, matches[0], atlas["obs"], db))
    fields = [
        "project",
        "arm",
        "condition",
        "filtered_libraries",
        "joint_qc_before_atlas",
        "matched_libraries",
        "named_rna",
        "paired_cells",
        "focus_lineage",
        "paired_focus_cells",
    ]
    with (HERE / "multiome_pairs.tsv").open("w", newline="") as handle:
        writer = csv.writer(handle, delimiter="\t", lineterminator="\n")
        writer.writerow(fields)
        for key, group in sorted(groups.items()):
            row = [
                *key,
                *(group[k] for k in fields[3:8]),
                TARGETS[key[0]],
                group["paired_focus_cells"],
            ]
            writer.writerow(row)
            print(*row, sep="\t")


if __name__ == "__main__":
    main()
