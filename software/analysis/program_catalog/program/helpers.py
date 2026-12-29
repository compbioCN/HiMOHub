from pathlib import Path
import numpy as np, pandas as pd, scipy.stats as st
from statsmodels.stats.multitest import multipletests

here = Path(__file__).resolve().parent
here9 = here.parent.parent / "program_discovery/discovery"
here10 = here.parent.parent / "program_families/atlas"


def read(x, root=here10):
    return pd.read_csv(
        root / x,
        sep="\t",
        dtype={"p": str, "contrast": str, "dx": str, "donor": str},
        low_memory=False,
    )


def put(x, name):
    x.to_csv(here / (name + ".tsv"), sep="\t", index=False, float_format="%.10g")


def bh(v):
    v = np.array(v)
    k = np.isfinite(v)
    u = v.copy()
    u[k] = multipletests(v[k], method="fdr_bh")[1]
    return u


def df(n):
    return read(n + ".tsv", here)
