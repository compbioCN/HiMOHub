"""Score transfer to held-out datasets, matched earlier profiles, and later activity."""

from analysis import *
from sklearn.metrics import roc_auc_score
import itertools

d, cols, genes, sig = pd.read_pickle(Q / "joint.pkl")
p = pd.read_table(O / "History25_programs.tsv")
g = pd.read_pickle(Q / "complete.pkl")
dev = "GSE100833"
tests = g[g.contrast == dev]
up = tests[tests.beta > 0].nsmallest(50, "p")
dn = tests[tests.beta < 0].nsmallest(50, "p")
probe = "History signature"
top = pd.concat([up, dn])
save(top, "weights")
d[probe] = d[up.gene].mean(axis=1) - d[dn.gene].mean(axis=1)
ref = d[d.visit == "Baseline"].groupby("study")[probe]
d[probe] = (d[probe] - d.study.map(ref.mean())) / d.study.map(ref.std())
m = d[(d.visit == "Index") & d.prior.notna() & (d.score == 0)].copy()
out = m[m.study != dev]
assert len(out) == 95 and out.pid.nunique() == 61
selected = g[(g.contrast == "All") & (g.q < 0.05)].sort_values("p").gene.tolist()
print("fdr", len(selected))
extra = (
    sig.loc[["Gland repair", "Mucus", "Regenerative keratins", "Epithelial injury"]]
    .genes.str.split("|")
    .sum()
)
save(g[g.gene.isin(selected + extra)], "genes")


def fit(t, signals, group, mode="main"):
    z = model(t, signals, mode)
    z["contrast"] = group
    z["sites"] = len(t)
    z["people"] = t.pid.nunique()
    return z


proj = []
for group, t in [
    ("Other studies", out),
    ("Other bulk", out[out.study != "GSE282122"]),
    ("GSE112366", out[out.study == "GSE112366"]),
    ("GSE282122", out[out.study == "GSE282122"]),
]:
    z = fit(t, [probe], group)
    z["auc"] = roc_auc_score(
        t.prior, t[probe], sample_weight=1 / t.groupby("pid").pid.transform("size")
    )
    proj.append(z)
tr = pd.concat(proj)
tr["q"] = multipletests(tr.p, method="fdr_bh")[1]
print(tr.round(4))
save(tr, "transfer")
# Apply original index visit weights to those same segments at baseline.
v = d.set_index(["study", "who", "site", "visit"])


def visit(t, fields, point):
    new = t.copy()
    idx = pd.MultiIndex.from_frame(t[["study", "who", "site"]].assign(visit=point))
    new.loc[:, fields] = v.loc[idx, fields].to_numpy()
    return new


terms = cols + selected
a = visit(m, terms, "Baseline")
ch = m.copy()
ch.loc[:, terms] = m[terms] - a[terms]
s = []
for name, t in [("Baseline", a), ("Index", m), ("Change", ch)]:
    z = fit(t, terms, name)
    z["family"] = z.feature.map(sig.family).fillna("Selected genes")
    z["q"] = z.groupby("family").p.transform(lambda x: multipletests(x, method="fdr_bh")[1])
    s.append(z)
s = pd.concat(s)
save(s, "trajectory")
print(
    s[
        s.feature.isin(
            [
                "Gland repair",
                "Epithelial injury",
                "CLDN8",
                "SPINK4",
                "S100P",
                "IFN response",
                "Mucus",
                "Collagen",
                "Regenerative keratins",
            ]
        )
    ]
    .round(4)
    .to_string(index=False)
)
# Within-person paired contrast independent of fixed effect estimates.
pair = m[m.groupby("pid").prior.transform("nunique") == 2]
u = pair.groupby(["pid", "prior"])[terms].mean().unstack()
w = u.xs(1, axis=1, level=1) - u.xs(0, axis=1, level=1)
n = len(w)
delta = w.mean()
se = w.sem()
pv = 2 * student.sf(abs(delta / se), n - 1)
z = student.ppf(0.975, n - 1)
paired = (
    pd.DataFrame(
        dict(
            beta=delta,
            lo=delta - z * se,
            hi=delta + z * se,
            p=pv,
            people=n,
            higher=w.gt(0).sum(),
            lower=w.lt(0).sum(),
        )
    )
    .rename_axis("feature")
    .reset_index()
)
paired["family"] = paired.feature.map(sig.family).fillna("Selected genes")
paired["q"] = paired.groupby("family").p.transform(lambda x: multipletests(x, method="fdr_bh")[1])
save(paired, "within")
# Clinical outcome uses only the existing fixed follow-up set.
f = m.dropna(subset=["next"]).copy()
base = pd.read_pickle(W / "core24/private/follow.pkl").dropna(subset=["prior"])
base["study"] = base.study.astype(str).str.replace("GSE", "", regex=False).radd("GSE")
u = f.merge(base, on=["study", "who", "site"], validate="1:1", suffixes=["", "_ref"])
assert len(f) == len(u) == len(base) == 111 and f.pid.nunique() == 70 and f.next.sum() == 18
np.testing.assert_array_equal(u.prior, u.prior_ref)
np.testing.assert_array_equal(u.next, u.event)
for field in ["ind", "maint", "ileum"]:
    np.testing.assert_array_equal(u[field], u[field + "_ref"].fillna(0))
X = design(f, "risk")
stats = []
for var in cols:
    x = np.column_stack([f[var], X])
    r = sm.WLS(f.next * 100, x, weights=1 / f.groupby("pid").pid.transform("size")).fit(
        cov_type="cluster", cov_kwds={"groups": f.pid}, use_t=True
    )
    stats.append(
        dict(
            program=var,
            family=sig.at[var, "family"],
            sites=len(f),
            people=f.pid.nunique(),
            events=int(f.next.sum()),
            beta=r.params.iloc[0],
            lo=r.conf_int().iloc[0, 0],
            hi=r.conf_int().iloc[0, 1],
            p=r.pvalues.iloc[0],
        )
    )
s = pd.DataFrame(stats)
s["q"] = s.groupby("family").p.transform(lambda x: multipletests(x, method="fdr_bh")[1])
save(s, "outcome")
print(s.nsmallest(6, "p").round(4))
print(s.query('program=="Gland repair"'))
pd.to_pickle((m, f, w, a), Q / "matched.pkl")
