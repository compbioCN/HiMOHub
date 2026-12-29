"""Portable technical-cell index. No source matrices are required for retrieval."""

import csv, json, sys, argparse
from pathlib import Path
from collections import defaultdict
import numpy as np
from scipy.sparse import load_npz

root = Path(__file__).resolve().parent


def read(p):
    with (root / p).open(encoding="utf-8", newline="") as f:
        return list(csv.DictReader(f, delimiter="\t"))


genes = [v["gene"] for v in read("panel.tsv")]
annotation = read("index.tsv")
index = {r["file_id"]: r for r in annotation}
levels = {r["project"]: r["level"] for r in read("projects.tsv")}


def select(project="", disease="", include_description=False):
    """Each physical shard is returned once, including those linked to more than one accession."""
    for z in annotation:
        aliases = z["project"].split("|")
        if project and project not in aliases:
            continue
        if disease and disease not in z["registered_diseases"].split("|"):
            continue
        if not include_description and z["level"] != "library_qc":
            continue
        yield z


def load(file_id, columns=None):
    """Return matrix, per-row coordinates, and measured-gene flags. Unmeasured columns require masking."""
    meta = index[file_id]
    path = (root / meta["path"]).resolve()
    if root not in path.parents:
        raise ValueError("invalid path")
    X = load_npz(path)
    with np.load(path, allow_pickle=False) as z:
        assert z["file_id"].item() == file_id
        coords = {k: z[k] for k in ("source_column", "total_umi", "features", "mt_umi")}
        measured = z["mapped"]
    if columns is not None:
        j = [genes.index(g) for g in columns]
        return X[:, j], coords, measured[j]
    return X, coords, measured


def cell(file_id, column, gene=None):
    """Input coordinate is the 0-based original barcode column, not the row after filtering."""
    if file_id not in index:
        return {"status": "no_file"}
    if gene and gene not in genes:
        return {"status": "not_in_panel"}
    X, obs, measured = load(file_id)
    j = int(np.searchsorted(obs["source_column"], column))
    if j >= X.shape[0] or obs["source_column"][j] != column:
        return {"status": "not_retained_or_outside"}
    row = X.getrow(j)
    result = dict(
        status="ok",
        file_id=file_id,
        project=index[file_id]["project"],
        row=j,
        **{k: int(v[j]) for k, v in obs.items()},
        markers_available=int(measured.sum()),
    )
    if gene:
        k = genes.index(gene)
        result.update(
            gene=gene,
            count=int(row[0, k]) if measured[k] else None,
            gene_available=bool(measured[k]),
        )
    else:
        result["nonzero"] = {genes[k]: int(v) for k, v in zip(row.indices, row.data)}
    return result


if __name__ == "__main__":
    p = argparse.ArgumentParser(description=__doc__)
    p.add_argument("--project", default="")
    p.add_argument("--disease", default="")
    p.add_argument("--file", default="")
    p.add_argument("--column", type=int)
    p.add_argument("--gene")
    p.add_argument("--include-description", action="store_true")
    p.add_argument("--limit", type=int, default=5)
    a = p.parse_args()
    if a.column is not None:
        if not a.file:
            p.error("--column requires --file")
        r = cell(a.file, a.column, a.gene)
    elif a.file:
        if a.file not in index:
            r = {"status": "no_file"}
        else:
            _, o, m = load(a.file)
            r = dict(
                status="ok",
                file=index[a.file],
                first_column=int(o["source_column"][0]),
                measured=int(m.sum()),
            )
    else:
        y = list(select(a.project, a.disease, a.include_description))
        r = dict(
            status="ok" if y else "no_match",
            n_files=len(y),
            n_barcodes=sum(int(x["retained"]) for x in y),
            records=y[: max(0, a.limit)],
        )
    print(json.dumps(r, indent=2, ensure_ascii=False))
