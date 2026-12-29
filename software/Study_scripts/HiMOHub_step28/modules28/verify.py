"""Recalculate source and subtype tests directly from public study tables."""

import numpy as np, pandas as pd
from pathlib import Path
from scipy import stats

D = Path(__file__).resolve().parent
O = D / "public"


def read(n):
    return pd.read_table(O / f"Module28_{n}.tsv", keep_default_na=False)


def near(x, y):
    np.testing.assert_allclose(x, y, atol=2e-8)


x = read("index")
assert len(x) == 44 == x.block.nunique() == x.project.nunique()
assert (x.cases + x.controls + x.other == x.n).all()
assert set(x[x.fold == "Discovery"].block).isdisjoint(x[x.fold == "Held out"].block)
assert x.groupby("fold").n.sum().tolist() == [1200, 136]
arms = read("arms")
for _, a in arms.groupby("code"):
    z = "|".join(a.genes).split("|")
    assert len(z) == len(set(z))
y = read("study")
near(y[["T_MonoMac", "T_partner", "MonoMac_partner"]].mean(axis=1), y.mean_r)
s = read("screen")
v = s.query('partition=="Validation"')
assert len(v) == 53 and sum(v.q < 0.05) == 15 and (v.weakest_q > 0.05).all()
for key, t in s.groupby("partition"):
    near(t.q, stats.false_discovery_control(t.p))
    near(t.weakest_q, stats.false_discovery_control(t.weakest_p))
    for r in t.itertuples():
        d = y[y.fold.eq("Discovery" if key == "Discovery" else "Held out") & y.code.eq(r.code)]
        assert len(d) == d.block.nunique() == r.sources and d.n.sum() == r.n
        near(stats.ttest_1samp(d.mean_r, 0).pvalue, r.p)
z = read("subtypes")
p = read("subtype_studies")
for fold, t in z.groupby("fold"):
    near(t.q, stats.false_discovery_control(t.p))
    g = (
        p[(p.fold == fold) & (p.scope == "Subtype")]
        .groupby(["T_id", "MonoMac_id", "first", "second"])
        .r
    )
    b = g.agg(["mean", "std", "size"])
    e = t.merge(b.reset_index(), on=["T_id", "MonoMac_id", "first", "second"])
    assert len(t) == len(e)
    near(e["mean"], e.mean_r)
    near(stats.t.sf(abs(e.mean_r / e["std"] * np.sqrt(e["size"])), e["size"] - 1) * 2, e.p)
assert len(z[z.fold == "Held out"]) == 66 and len(z[z.fold == "Discovery"]) == 624
res = read("comparison_studies")
h = read("subtype_studies")
h = h.query('T_id=="T.09" and MonoMac_id=="MonoMac.01" and first=="IFN" and second=="IFN"')
g = res.merge(h, on="source")
assert len(g) == 13
near(g.r, g.target)
g = (
    read("visit_pairs")
    .query('phase=="both"')
    .merge(
        read("subtype_studies").query('source=="GSE296117" and first==second'),
        left_on=["T_id", "MonoMac_id", "arm"],
        right_on=["T_id", "MonoMac_id", "first"],
    )
)
assert len(g) == 5
near(g.r_x.astype(float), g.r_y)
for t in O.glob("*.tsv"):
    f = pd.read_table(t)
    assert not set(f.columns) & {"uid", "donor", "unit", "name"}
print(
    "Verified source splits, donor counts, arm separation, coordination, subtype tests, BH corrections, comparator counts and joint-fluid visit reconstruction."
)
