"""Build comparable de-identified demonstration uploads from the named reference atlas cohort."""

import io
import subprocess
import sys
import zipfile
from pathlib import Path

import anndata as ad
import h5py
import numpy as np
import pandas as pd
import scipy.io
import scipy.sparse as sp

PORTAL = Path(__file__).resolve().parent
ROOT = PORTAL.parents[1]
OUT = PORTAL / "examples51"
sys.path.insert(0, str(ROOT))
from reference_atlas.release.open_atlas import fetch


def get_query():
    base = ROOT / "reference_atlas"
    unit = pd.read_csv(base / "release/units.tsv", sep="\t", nrows=1).iloc[0]
    assert unit.scale == "counts"
    selected = fetch(int(unit.start), int(unit.stop))
    assert set(selected.obs.unit) == {unit.unit}
    assert set(selected.obs.modality) == {"cell"}
    rows = np.random.default_rng(51).choice(selected.n_obs, 120, replace=False)
    obs = selected.obs.iloc[rows]
    path = base / unit.matrix
    counts = sp.load_npz(path)[obs.source_index.to_numpy()].astype("int32")
    source = pd.read_csv(path.with_name("genes.tsv"), sep="\t", keep_default_na=False).gene
    cols, genes = pd.factorize(source, sort=False)
    # Sum repeated symbols on the raw scale before normalization. Retain all measured genes.
    lookup = sp.csr_matrix(
        (np.ones(len(cols), dtype="int32"), (np.arange(len(cols)), cols)),
        shape=(counts.shape[1], len(genes)),
    )
    x = (counts @ lookup).tocsr()
    x.eliminate_zeros()
    x.sort_indices()
    assert x.data.min() >= 0 and np.array_equal(x.sum(1), counts.sum(1))
    assert len(selected.var_names.intersection(genes)) == unit.mapped
    names = pd.Index([f"Demo{i:03d}" for i in range(1, x.shape[0] + 1)])
    check = obs[["lineage", "cluster", "subtype"]].copy()
    check.insert(0, "atlas_id", obs.index)
    check.insert(0, "cell_id", names)
    audit = PORTAL.parent / "audit"
    audit.mkdir(exist_ok=True)
    check.to_csv(audit / "demo51_labels.tsv", sep="\t", index=False)
    print(unit.project, x.shape, x.nnz, check.lineage.value_counts().to_dict(), flush=True)
    return ad.AnnData(x, obs=pd.DataFrame(index=names), var=pd.DataFrame(index=pd.Index(genes)))


def write_examples(a):
    OUT.mkdir(exist_ok=True)
    a.write_h5ad(OUT / "demo.h5ad", compression="gzip")
    x = a.X
    with h5py.File(OUT / "demo.h5", "w") as h:
        m = h.create_group("matrix")
        m.create_dataset("shape", data=x.shape[::-1])
        for key in ("data", "indices", "indptr"):
            m.create_dataset(key, data=getattr(x, key), compression="gzip")
        m.create_dataset("barcodes", data=np.asarray(a.obs_names, dtype="S"))
        f = m.create_group("features")
        for k, labels in {
            "name": a.var_names,
            "id": a.var_names,
            "feature_type": ["Gene Expression"] * a.n_vars,
            "genome": ["human"] * a.n_vars,
            "_all_tag_keys": ["genome"],
        }.items():
            f.create_dataset(k, data=np.asarray(labels, dtype="S"), compression="gzip")
    buf = io.BytesIO()
    scipy.io.mmwrite(buf, x.T, symmetry="general", field="integer")
    with zipfile.ZipFile(OUT / "demo.zip", "w") as z:
        data = {
            "matrix.mtx": buf.getvalue(),
            "barcodes.tsv": "".join(f"{s}\n" for s in a.obs_names),
            "features.tsv": "".join(f"{s}\t{s}\tGene Expression\n" for s in a.var_names),
        }
        for name, body in data.items():
            z.writestr(zipfile.ZipInfo(name), body, compress_type=zipfile.ZIP_DEFLATED)
    subprocess.run(
        [
            "Rscript",
            "--vanilla",
            "-e",
            r"""
        suppressPackageStartupMessages(library(SeuratObject))
        f <- unzip("demo.zip", exdir=tempdir())
        counts <- Matrix::readMM(f[1])
        dimnames(counts) <- list(read.delim(f[3], header=FALSE, colClasses="character")[[2]], readLines(f[2]))
        obj <- CreateSeuratObject(as(counts, "CsparseMatrix"), project="HiMOHubDemo")
        saveRDS(obj, "demo.rds")
    """,
        ],
        cwd=OUT,
        check=True,
    )


if __name__ == "__main__":
    write_examples(get_query())
