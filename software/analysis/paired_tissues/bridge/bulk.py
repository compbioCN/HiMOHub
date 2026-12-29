"""Transfer nonoverlapping spatial signatures to external case-series RNA."""

import os, sys, json
from pathlib import Path
from types import SimpleNamespace
import numpy as np, pandas as pd
from scipy import stats as st
from multiprocessing import Pool

W = Path(__file__).resolve().parent
B = W / "public"
sys.path.insert(0, str(W.parents[1] / "program_catalog/discovery"))
import transfer as tx

book = (
    pd.read_table(W.parent / "space/public/genes.tsv").groupby("signal").gene.apply(list).to_dict()
)
tx.genes = [a for v in book.values() for a in v]
assert len(tx.genes) == len(set(tx.genes))
book["C1q"] = ["C1QB", "C1QC"]
book["Stroma"] = ["COL3A1", "LUM", "MGP", "RAMP3"]


def eligible(s):
    if s.compartment in ["Blood", "PBMC", "Leukocytes", "Sputum"]:
        return
    D, Y = tx.design(s)
    ids = D[:, 1] == 1
    X = np.delete(D[ids], 1, axis=1)
    A = Y.iloc[ids]
    d = {}
    for k, genes in book.items():
        keep = A.columns.intersection(genes)
        if len(keep) < (len(genes) if k == "Complement" else max(2, 0.66 * len(genes))):
            return
        d[k] = A[keep].mean(axis=1).values
    d = pd.DataFrame(d)
    q = X @ np.linalg.lstsq(X, d.values, rcond=None)[0]
    Z = st.zscore(d.values - q, axis=0)
    if not np.isfinite(Z).all():
        return
    n = len(d)
    d[:] = Z
    x = d[["M", "T", "E", "F"]].values
    depth = np.linalg.matrix_rank(X)
    df = n - depth
    if df < 13:
        return
    d["Four lineages"] = x.mean(1)
    d["Myeloid and T"] = x[:, :2].mean(1)
    d["Structure"] = x[:, 2:].mean(1)
    vals = []
    for a, b in [
        ("C1q", "Stroma"),
        ("Complement", "Early"),
        ("Complement", "IFN"),
        ("Complement", "S100"),
        ("Early", "S100"),
        ("IFN", "S100"),
        ("Early", "IFN"),
        ("M", "T"),
        ("T", "F"),
        ("M", "F"),
        ("Complement", "Four lineages"),
        ("C1q", "F"),
        ("Stroma", "M"),
    ]:
        for j in range(
            2
            if a in ["C1q", "Stroma", "Early", "Complement", "IFN"]
            and b not in ["Four lineages", "M", "F"]
            else 1
        ):
            t = d[[a, b]].values.copy()
            dof = df - 1
            if j:
                t -= x @ np.linalg.lstsq(x, t, rcond=None)[0]
                dof -= np.linalg.matrix_rank(x)
            r = np.corrcoef(t.T)[0, 1]
            vals.append(
                dict(
                    project=s.project,
                    block=s.block,
                    idx=s.idx,
                    site=s.compartment,
                    disease=s.disease_id,
                    assay=s.assay,
                    n=n,
                    unit=s.unit,
                    feature=a,
                    other=b,
                    model="Lineage adjusted" if j else "Source covariates",
                    r=r,
                    p=2 * st.t.sf(abs(r) * np.sqrt(dof / (1 - r * r)), dof),
                )
            )
    return vals


if __name__ == "__main__":
    T = tx.read(tx.B / "contexts.tsv")
    T = T[(T.n1.astype(int) >= 15) & T.design.eq("case_ref")].copy()
    T["count"] = T.n1.astype(int)
    with Pool(6) as pool:
        z = pool.map(
            eligible,
            [
                SimpleNamespace(**r)
                for r in T.sort_values(["count", "idx"], ascending=[False, True]).to_dict("records")
            ],
        )
    elig = {v[0]["block"]: v for v in z[::-1] if v is not None}
    df = pd.DataFrame([r for v in elig.values() for r in v])
    df["q"] = st.false_discovery_control(df.p)
    df.to_csv(B / "Bulk_associations.tsv", index=False, sep="\t")

    def summarize(d):
        u = np.arctanh(d.r.values)
        v = u.mean()
        n = len(d)
        se = st.sem(u)
        return pd.Series(
            dict(
                sources=n,
                sites=d.site.nunique(),
                diseases=d.disease.nunique(),
                case_units=d.n.sum(),
                r=np.tanh(v),
                lo=np.tanh(v - st.t.ppf(0.975, n - 1) * se),
                hi=np.tanh(v + st.t.ppf(0.975, n - 1) * se),
                p=2 * st.t.sf(abs(v / se), n - 1),
            )
        )

    d = (
        df.groupby(["feature", "other", "model"])
        .apply(summarize, include_groups=False)
        .reset_index()
    )
    d["q"] = st.false_discovery_control(d.p)
    d.to_csv(B / "Bulk_transfer.tsv", index=False, sep="\t")
    print(d.iloc[0, 3:7])
    print(d[["feature", "other", "model", "r", "q"]].round(4).to_string(index=False))
    z = df.pivot(index=["feature", "other", "block"], columns="model", values="r").dropna()
    diff = np.arctanh(z["Lineage adjusted"]) - np.arctanh(z["Source covariates"])

    def means(a):
        lo, hi = st.t.interval(0.95, len(a) - 1, loc=a.mean(), scale=st.sem(a))
        return pd.Series(
            dict(blocks=len(a), delta_z=a.mean(), lower=lo, upper=hi, p=st.ttest_1samp(a, 0).pvalue)
        )

    change = diff.groupby(level=[0, 1]).apply(means).unstack()
    change["q"] = st.false_discovery_control(change.p)
    change.reset_index().to_csv(B / "Bulk_change.tsv", index=False, sep="\t")
    m = np.arctanh(z["Lineage adjusted"])
    compare = m.loc[("Early", "S100")] - m.loc[("Complement", "S100")]
    pd.DataFrame([dict(estimate="Early vs complement-matrix for S100", **means(compare))]).to_csv(
        B / "Bulk_difference.tsv", index=False, sep="\t"
    )
    print(change.round(4), means(compare))
