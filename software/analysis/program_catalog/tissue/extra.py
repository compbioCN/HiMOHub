"""Additional inferential annotations. Reuse estimates tested at the original unit of analysis."""

from source import *
from itertools import combinations

rng = np.random.default_rng(8926)
# Permute the condition within the only shared batch, restricting this comparison to the shared batch.
x = load("renal_units")[["unit", "batch"]].drop_duplicates()
w = load("niche_fractions").merge(x, on="unit", validate="one_to_one")
v = w.loc[w.batch == 0].copy().reset_index(drop=True)
a = v[[str(i) for i in range(5)]].values
pick = np.asarray(list(combinations(range(len(a)), 6)))


def delta(y):
    return (a.sum(axis=0) - y) / 16 - y / 6


obs = delta(a[v.group == "Cntrl"].sum(axis=0))
null = delta(a[pick].sum(axis=1))
p = (abs(null) >= abs(obs) - 1e-12).mean(axis=0)
t = bh(pd.DataFrame(dict(niche=np.arange(5) + 1, delta=obs, p=p, assignments=len(pick))))
save(t, "niche_stats")
print(t)
# From all 25 donors, compare relative plasma RNA with each of the measured 57 genes.
z = load("gingiva_mapped")
z["plasma"] = z.total * z.lineage.eq("Plasma")
genes = load("gingiva_parts").query('term=="Total"').gene.tolist()
s = z.groupby(["donor", "batch", "arm"])[["plasma", "total"] + genes].sum().reset_index()


def rankstat(x, y, group):
    # Rank each variable within strata to avoid coupling by disease or study.
    group = pd.Series(group)

    def rr(z):
        a = pd.DataFrame(z).groupby(group).rank()
        v = a - a.groupby(group).transform("mean")
        return (v / np.sqrt((v**2).sum())).to_numpy()

    v = rr(x)[:, 0]
    w = rr(y)
    obs = v @ w
    count = 0
    B = 49999
    for j in range(0, B, 1000):
        M = np.tile(v, (min(B - j, 1000), 1))
        for sel in group.groupby(group).groups.values():
            M[:, sel] = rng.permuted(M[:, sel], axis=1)
        count += (abs(M @ w) >= abs(obs) - 1e-12).sum(axis=0)
    return obs, (count + 1) / (B + 1)


r, p = rankstat(s.plasma / s.total, s[genes].div(s.total, axis=0), s.batch + "|" + s.arm)
t = bh(pd.DataFrame(dict(gene=genes, n=len(s), rho=r, p=p)))
save(t, "rna_proxy")
print(t.query('gene=="MZB1"'))
z = load("mz_partial").query('model=="base"').reset_index(drop=True)
r, p = rankstat(z.plasma, z.raw_cpg, z.arm)
t = pd.DataFrame(dict(probe="cg18297349", n=len(z), rho=r, p=p))
save(t, "cpg_proxy")
print(t)
# Test RNA/ATAC associations and TSS dependence with one Spearman coefficient per library.
x = load("atac_correlation")
rows = []
for name, z in x.groupby("lineage"):
    m = z.pivot(index="sample", columns="window", values="rho")
    for q in m.columns:
        rows.append([name, str(q), *summary(m[q])])
    rows.append([name, "500-5000", *summary(m[500] - m[5000])])
t = bh(pd.DataFrame(rows, columns="lineage contrast n mean lo hi p".split()))
save(t, "accessibility_test")
print(t)
# Paired trajectory summaries for S7; entire visits per subject.
v = load("expansion").query('panel=="Cyt"')
out = []
for k, w in v.groupby("cluster"):
    d = w.pivot(index="donor", columns="visit", values="diff").dropna()
    if len(d) < 5:
        continue
    y = d[["Base", "D28", "M3"]].values
    score = st.friedmanchisquare(*y.T)
    out.append([k, len(d), score.statistic, score.pvalue])
t = bh(pd.DataFrame(out, columns="cluster n chi2 p".split()))
save(t, "clonal_visits")
print(t)
q = load("edge_profiles").query('signature in ("PF014","PF019","PF048") and profiles>=10000')
print(
    q.sort_values("mean_score", ascending=False).groupby("signature").head(3).to_string(index=False)
)
# Additional paired comparisons by site: preserve all 25 eligible families and five strata.
x = load("pf_paired")
rows = []
for (k, g), v in x[x.family.isin(load("pf_both").family)].groupby(["family", "cohort"]):
    rows.append([k, g, *summary(v.delta)])
v = bh(pd.DataFrame(rows, columns="family cohort n effect lo hi p".split()))
save(v, "regional_stats")
print(v[v.q < 0.05][["family", "cohort", "q"]])
# Donor permutation of the symmetric expression decomposition within study.
z = load("gingiva_mapped")
genes = load("gingiva_parts").query('term=="Total"').gene.tolist()
rows = []
donors = z[["donor", "batch", "arm"]].drop_duplicates().sort_values("donor").reset_index(drop=True)
lineages = sorted(z.lineage.unique())
obs = (
    z.groupby(["donor", "lineage"])[["total"] + genes]
    .sum()
    .reindex(pd.MultiIndex.from_product([donors.donor, lineages]), fill_value=0)
    .to_numpy()
    .reshape(len(donors), len(lineages), -1)
)
obs = obs / obs[:, :, 0].sum(axis=1)[:, None, None]


def terms(y):
    x1 = (y @ obs.reshape(len(y.T), -1)).reshape(len(y), len(lineages), -1) / 10
    x0 = ((1 - y) @ obs.reshape(len(y.T), -1)).reshape(len(y), len(lineages), -1) / 15
    a = x1[:, :, :1]
    b = x0[:, :, :1]
    A = x1[:, :, 1:] / np.maximum(a, 1e-30)
    B = x0[:, :, 1:] / np.maximum(b, 1e-30)
    A = np.where(a == 0, B, A)
    B = np.where(b == 0, A, B)
    mix = 0.5e6 * (a - b) * (A + B)
    state = 0.5e6 * (a + b) * (A - B)
    return np.concatenate(
        [mix.sum(axis=1, keepdims=True), state.sum(axis=1, keepdims=True), mix, state], axis=1
    )


y = donors.arm.eq("case").to_numpy().astype(float)
obs0 = terms(y[None, :])[0]
total = 19999
cnt = 0
for i in range(0, total, 250):
    mtx = np.tile(y, (min(250, total - i), 1))
    for ix in donors.groupby("batch").groups.values():
        mtx[:, ix] = rng.permuted(mtx[:, ix], axis=1)
    cnt += (abs(terms(mtx)) >= abs(obs0) - 1e-8).sum(axis=0)
labels = ["Composition", "State"] + [k + "_" + v for v in ["mix", "state"] for k in lineages]
for i, k in enumerate(labels):
    for j, g in enumerate(genes):
        rows.append([g, k, obs0[i, j], (cnt[i, j] + 1) / (total + 1)])
t = pd.DataFrame(rows, columns=["gene", "term", "estimate", "p"])
t["family"] = np.where(t.term.isin(["Composition", "State"]), "pooled", "lineage")
t["q"] = t.groupby("family").p.transform(lambda p: st.false_discovery_control(p))
save(t, "oral_parts_test")
u = t.merge(load("gingiva_parts"), on=["gene", "term"])
assert np.allclose(u.estimate, u.effect)
print(t.query("gene in ('MZB1','CLU','CXCL8','IL1B')").nsmallest(14, "p").to_string(index=False))
