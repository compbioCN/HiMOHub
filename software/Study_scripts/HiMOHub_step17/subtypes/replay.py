"""Recompute the ILLUMINATE transfer from public parameters and incoming GPL17586 expression."""

from pathlib import Path
import pandas as pd
import numpy as np

P = Path(__file__).resolve().parent / "public"


def project(array, root=P):
    """Input rows are preprocessed whole blood samples and columns are unique gene symbols."""
    root = Path(root)
    load = lambda k: pd.read_table(root / (k + ".tsv"), keep_default_na=False)
    par = load("calibration")
    weights = load("weights").set_index("feature")

    def apply(q, k):
        p = par[par.step == k].set_index("feature")
        assert set(p.index) <= set(q)
        return (q[p.index] - p["mean"]) / p.sd

    y = apply(array, "RNA")
    assert np.isfinite(y).all().all()
    groups = pd.DataFrame(
        {k: y[[g for g in a.split("|") if g in y]].mean(axis=1) for k, a in weights.genes.items()}
    )
    bal = apply((groups.Treg - groups["MAIT-like"]).to_frame("Balance"), "T ratio")
    expr = apply(groups, "Panel")
    m = apply(
        (expr @ weights[["rna_T", "rna_M"]]).rename(columns={"rna_T": "T", "rna_M": "M"}), "Side"
    )
    z = apply(m.mean(axis=1).to_frame("Joint"), "Axis").join(bal).join(expr.IFN)
    thresholds = load("threshold")
    for k in ["Joint", "Balance"]:
        z[k + "_tertile"] = np.digitize(z[k], thresholds[k]) + 1
    return z


def check():
    x = pd.read_pickle("array88884.pkl")
    z = project(x)
    mask = (
        x.adna_at_baseline.str.endswith(("Positive", "Negative"))
        & x.c3base.isin(["N", "L", "H"])
        & x.c4base.isin(["N", "L", "H"])
    )
    z = z[mask].copy()
    z["trial"] = np.where(x.loc[mask, "batch"] == "ILLUMINATE-1", 1, 2)
    z["active"] = (
        x.adna_at_baseline.str.endswith("Positive") & ((x.c3base == "L") | (x.c4base == "L"))
    ).astype(int)
    b = z.groupby(["trial", "Joint_tertile", "Balance_tertile"]).active.agg(["size", "sum"])
    r = pd.read_table(P / "frozen.tsv")
    assert np.array_equal(b.values, r[["n", "active"]].values)
    print("Replicated all 18 strata from published aggregate parameters.")


if __name__ == "__main__":
    check()
