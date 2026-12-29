"""Read filtered donor strata. Returned features are observed for this unit."""

from pathlib import Path
import pandas as pd, numpy as np, scipy.sparse as sp
from functools import lru_cache

here = Path(__file__).resolve().parent
d = here / "foundation"
prev = here.parents[1] / "program_discovery/discovery"


def read(f):
    return pd.read_csv(
        f, sep="\t", keep_default_na=False, dtype={"unit": str, "diagnosis_code": str}
    )


@lru_cache(None)
def index(level):
    assert level in ("lineage", "cluster")
    r = read(d / f"all_rows_{level}.tsv.gz")
    s = read(d / "strata_clinical.tsv.gz").set_index("uid")
    return (
        r,
        s,
        read(here / "cells/genes.tsv").gene.to_numpy(),
        read(here.parents[1] / "reference_atlas/release/units.tsv"),
        sp.load_npz(here / "cells/measured.npz").tocsr(),
    )


def fetch_counts(uid, level="lineage"):
    r, s, g, units, coverage = index(level)
    meta = s.loc[uid]
    if meta.role != "donor_count":
        raise ValueError("Select a donor_count UID")
    v = r[r.uid == uid].reset_index(drop=True)
    u = meta.unit
    m = units.index[units.unit == u][0]
    mask = coverage.getrow(m).toarray().ravel().astype(bool)
    base = (d / "by_class") if level == "lineage" else (prev / "pseudobulk")
    X = sp.load_npz(base / (u + ".npz"))[v.unit_row.to_numpy()][:, mask]
    assert X.shape[1] == mask.sum() and np.allclose(X.sum(1).A1, v.mapped.values)
    assert np.isclose(v.n.sum(), meta.n)
    return X, g[mask], v, meta


if __name__ == "__main__":
    r, s, _, _, _ = index("lineage")
    for u in s.index[s.role == "donor_count"][::600]:
        a, g, v, t = fetch_counts(u)
        b, h, w, k = fetch_counts(u, "cluster")
        assert np.array_equal(g, h)
        assert np.array_equal(a.sum(0), b.sum(0))
    print("Lineage and subtype sums agree in all sentinel units.")
