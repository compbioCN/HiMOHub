"""Equal-person cellular origins, named clusters and paired within-lineage regional changes."""

from matrix import *
import scipy.stats as st

q = pd.read_pickle(Q / "scale.pkl")
qc = pd.DataFrame(
    [
        dict(
            project="GSE282122",
            units=len(q),
            profiles=q.cells.sum(),
            nonzero=q.n.sum(),
            integer_entries=q.exact.sum(),
            multiples=q.fit.sum(),
            fraction=q.fit.sum() / q.n.sum(),
            median_total=q["median"].median(),
            low_total=q["median"].min(),
            high_total=q["median"].max(),
        )
    ]
)
out(qc, "Origin_scale")
x = pd.read_pickle(Q / "linear.pkl")
assert x.cells.sum() == 746981 and x.unit.nunique() == 216
names = ["IL4I1 / IDO1", "Immunoglobulin"]
catalog = catalog.set_index("short")
groups = {g: key for key in names for g in catalog.at[key, "genes"].split("|")}
genes = list(groups)
baseline = x[x.treatment.eq("Pre") & x.arm.eq("case")].copy()
assert (
    baseline.donor.nunique() == 38
    and baseline.unit.nunique() == 104
    and baseline.cells.sum() == 363645
)
ann = pd.read_table(W / "design/public/clusters.tsv").set_index("cluster")
boot = np.random.default_rng(20261221).multinomial(38, np.full(38, 1 / 38), size=4999)
for typ in ["lineage", "cluster"]:
    vals = baseline.groupby(["donor", typ])[genes + ["cells"]].sum()
    den = vals.groupby(level=0)[genes].sum()
    inds = den.index
    valid = den.values > 0
    outputs = []
    for label, t in vals.groupby(level=1):
        t = t.droplevel(1).reindex(inds, fill_value=0)
        cells = t.cells
        a = t[genes].values
        share = np.divide(a, den.values, out=np.zeros_like(a), where=valid)
        m = np.divide(
            share.sum(0), valid.sum(0), out=np.full(len(genes), np.nan), where=valid.sum(0) > 0
        )
        counts = boot @ valid
        samples = np.divide(
            boot @ share, counts, out=np.full_like(counts, np.nan, dtype=float), where=counts > 0
        )
        lo, hi = np.nanquantile(samples, [0.025, 0.975], axis=0)
        eligible = t[cells >= 20]
        cp = eligible[genes].div(eligible.cells, axis=0).mean()
        pooled = t[genes].sum() / cells.sum()
        h = pd.DataFrame(
            {
                "family": list(groups.values()),
                "gene": genes,
                "lineage": label if typ == "lineage" else ann.at[label, "lineage"],
                "n": valid.sum(0),
                "share": m,
                "lo": lo,
                "hi": hi,
                "cells": cells.sum(),
                "eligible": len(eligible),
                "mean_cp10k": cp.values,
                "pooled_cp10k": pooled.values,
                "total": a.sum(0),
            }
        )
        if typ == "cluster":
            h.insert(3, "name", ann.at[label, "name"])
            h.insert(4, "cluster", label)
        outputs.append(h)
    frame = pd.concat(outputs, ignore_index=True)
    frame["pooled_share"] = frame.total / frame.groupby("gene").total.transform("sum")
    frame = frame.drop(columns="total")
    frame.loc[frame.eligible < 3, "mean_cp10k"] = np.nan
    frame.loc[frame.n < 3, ["share", "lo", "hi"]] = np.nan
    assert np.allclose(frame[frame.n >= 3].groupby("gene").share.sum(), 1)
    frame = frame.sort_values(["family", "gene", "share"], ascending=[True, True, False])
    out(frame, "Origin_" + ("lineage" if typ == "lineage" else "subtype"))
    print(
        frame.groupby("gene")
        .head(1)
        .loc[
            :,
            ["gene", "lineage", "n", "share", "eligible", "mean_cp10k"]
            + (["name"] if typ == "cluster" else []),
        ]
        .round(3)
        .to_string(index=False)
    )


# Pair biopsies, compute donor-averaged mean expression across sites in a given status. Require 20 profiles per site.
def paired(typ):
    u = (
        baseline.groupby(["donor", "unit", "inflammation", typ])[genes + ["cells"]]
        .sum()
        .reset_index()
    )
    u = u.loc[u.cells >= 20].copy()
    u[genes] = u[genes].div(u.cells, axis=0)
    rows = []
    for label, d in u.groupby(typ):
        v = d.groupby(["donor", "inflammation"])[genes].mean()
        if len(v.index.levels[1]) < 2:
            continue
        m = v.unstack().dropna()
        if len(m) < 8:
            continue
        hi = m.xs("Inflamed", axis=1, level=1)
        lo = m.xs("Non_Inflamed", axis=1, level=1)
        diff = np.log2(1 + hi) - np.log2(1 + lo)
        est = diff.mean()
        for g in genes:
            if diff[g].std() <= 1e-12:
                continue
            test = st.ttest_1samp(diff[g], 0)
            lower, upper = test.confidence_interval()
            row = dict(
                family=groups[g],
                gene=g,
                lineage=label if typ == "lineage" else ann.at[label, "lineage"],
                n=len(diff),
                inflamed_cp10k=hi[g].mean(),
                other_cp10k=lo[g].mean(),
                beta=est[g],
                lo=lower,
                hi=upper,
                p=test.pvalue,
            )
            if typ == "cluster":
                row.update(cluster=label, name=ann.at[label, "name"])
            rows.append(row)
    y = pd.DataFrame(rows)
    if len(y) == 0:
        return
    y["q"] = st.false_discovery_control(y.p)
    out(y.sort_values("p"), "Origin_paired_" + ("lineage" if typ == "lineage" else "subtype"))
    print(typ, len(y), "q<.05", y.q.lt(0.05).sum())
    print(y.sort_values("p").head(10).round(5).to_string(index=False))


paired("lineage")
paired("cluster")
