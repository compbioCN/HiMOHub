import sys, csv, io, math, gzip, os
import numpy as np, pandas as pd, scipy.stats as st, h5py
from scipy import sparse
from pathlib import Path

H = Path(__file__).resolve().parent
P = H.parents[1]
E = P / "assay_comparisons"
Pr = E / "spatial"
Gr = P / "bulk_contrasts/genetic"
D = H / "data"
D.mkdir(exist_ok=True)
R = P / "reference_atlas/release"


def read(f, **kw):
    return pd.read_csv(f, sep="\t", **kw)


def save(t, n):
    t.to_csv(
        D / (n + ".tsv" + (".gz" if len(t) > 4000 else "")),
        sep="\t",
        index=False,
        float_format="%.9g",
    )


def load(n):
    p = D / (n + ".tsv")
    return read(p if p.exists() else str(p) + ".gz")


def mask(start, stop):
    rows = np.load(R / "analysis_rows.npy", mmap_mode="r")
    return rows[rows.searchsorted(start) : rows.searchsorted(stop)] - start


def paths():
    return read(
        P / "source_registry/tables/manifest.tsv", usecols=["name", "file_id", "path", "projects"]
    )


def ob(o, k, si, ei, m):
    c = o[k + "/codes"][si:ei][m]
    assert c.min() >= 0
    return o[k + "/categories"].asstr()[:][c]


prev = P / "program_discovery/spatial_reg"


def file0(n):
    for p in (D, prev / "data"):
        for ext in (".tsv", ".tsv.gz"):
            if (p / (n + ext)).exists():
                return p / (n + ext)
    raise FileNotFoundError(n)


def load(n):
    return read(file0(n))
