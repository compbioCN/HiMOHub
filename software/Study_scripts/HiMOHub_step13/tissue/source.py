from pathlib import Path
import numpy as np, pandas as pd, scipy.stats as st
from functools import lru_cache

here = Path(__file__).resolve().parent
base = here.parent.parent
atlas = base / "HiMOHub_step10/atlas"
prev = base / "HiMOHub_step10/spatial"
old = base / "HiMOHub_step9/spatial_reg/data"
clinic = base / "HiMOHub_step9/clinical/derived"


def file0(key):
    for loc in [
        here / "data",
        prev / "data",
        old,
        atlas,
        clinic,
        base / "HiMOHub_step10/clinical/data",
    ]:
        for ext in [".tsv", ".tsv.gz"]:
            if (loc / (key + ext)).exists():
                return loc / (key + ext)
    raise KeyError(key)


def read(f, **k):
    return pd.read_csv(f, sep="\t", low_memory=False, **k)


def load(key):
    return read(file0(key))


def save(t, n):
    d = here / "data"
    d.mkdir(exist_ok=True)
    t.to_csv(
        d / (n + ".tsv" + (".gz" if len(t) > 3000 else "")),
        sep="\t",
        index=False,
        float_format="%.9g",
    )


def bh(t):
    t["q"] = st.false_discovery_control(t.p)
    return t


def summary(a):
    d = np.asarray(a)
    avg = d.mean()
    lo, hi = st.t.interval(0.95, len(d) - 1, loc=avg, scale=st.sem(d))
    return [len(d), avg, lo, hi, st.wilcoxon(d, method="exact").pvalue]
