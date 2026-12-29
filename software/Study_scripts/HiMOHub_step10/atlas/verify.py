from lib import *
from expand import allx

V = df("foundation/strata_clinical.tsv.gz")
assert V.n.sum() == len(ix) and V.n[V.role == "donor_count"].sum() == 15742936
assert (
    V.n[V.donor != ""].sum() == 15801573 and V.project.nunique() == 260 and V.block.nunique() == 240
)
assert V.groupby("modality").n.sum().to_dict() == {"cell": 18770949, "nucleus": 4260858}
assert df("qc_all.tsv").n.sum() == len(ix)
G = V[V.role == "donor_count"].set_index("uid")
S = df("foundation/samples.tsv").set_index("sid")
assert S.fitted.sum() == 2112 and S.donor[S.fitted].nunique() == 2055
for name in ["lineage", "cluster"]:
    y = df(f"foundation/all_rows_{name}.tsv.gz")
    assert np.array_equal(y.groupby("uid").n.sum().values, G.n.values)
    frac = df(f"foundation/donor_fraction_{name}.tsv.gz").set_index("sid")
    assert np.allclose(frac.sum(1), 1) and "Total" not in frac
    totals = df(f"foundation/composition_{name}.tsv.gz").set_index("uid")
    assert np.array_equal(totals.sum(1).values, V.n.values)
    print(name, len(y), totals.shape, frac.shape)
d0 = eligible(allx())
sz = d0.groupby(["p", "cluster"]).size()
fit = df("catalog.tsv")
assert (sz[sz >= 15].reset_index().cluster != "Total").sum() == 980
assert (fit.groupby(["p", "cluster"]).size() == fit.groupby(["p", "cluster"]).k.first()).all()
idx = pd.MultiIndex.from_frame(d0[["p", "cluster"]]).isin(
    pd.MultiIndex.from_frame(fit[["p", "cluster"]])
)
used = d0[idx]
assert not used.duplicated(["p", "cluster", "donor"]).any()
q = used.groupby("donor").block.nunique()
print("donor NMF", len(q), sum(q > 1))
assert len(q) == 2950
print("50%-95% quantiles for family sizes", df("families.tsv").blocks.quantile([0.5, 0.95]))
x = df("family_effects.tsv.gz")
print(x.groupby("split").q.agg(["size", lambda v: sum(v < 0.05)]))
a = x[x.split == "source"]
assert len(a) == 15904 and (a.q < 0.05).sum() == 860
assert len(df("coupled.tsv")) == 59 and len(df("refit.tsv")) == 2760
assert df("cluster_score.tsv").shape == (258, 86)
assert sum(df("family_patterns.tsv").replicated_at_fixed_dx) == 0
print("verified")
