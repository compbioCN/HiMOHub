from skin import *

x = read(data / "skin_scores.tsv")
sel = ["GSE201827_Secukinumab_84", "GSE178228_Ixekizumab_28", "GSE268958_Brodalumab_84"]
g = x.query("series in @sel").copy()
f = read(data / "skin_three.tsv")
a = pd.read_csv(atlas / "cluster_score.tsv", sep="\t", index_col=0)
tags = read(top / "reference_atlas/report/Atlas_subtypes_named_key.tsv").set_index("cluster")
c = a[f.program].join(tags[["name", "count"]])
save(c.rename_axis("cluster").reset_index(), "localization")
base = []
for k in f.program:
    for h, z in g[g.program == k].groupby("series"):
        if z.N0.isna().any():
            continue
        base.append([k, h, len(z), *comp(z.L0 - z.N0), *comp(z.Lt - z.N0)])
b = pd.DataFrame(base, columns="program series n gap lo hi p follow flo fhi fp".split())
b["q"] = fdr(b.p)
save(b, "prepost")
v = f.copy()
for h, q in zip([sel[0], sel[2]], ["Sec", "Bro"]):
    w = b[b.series == h].set_index("program")
    v[q + "_gap"] = v.program.map(w.gap)
    v[q + "_p"] = v.program.map(w.p)
v["direction_p"] = np.where(
    (v.Sec_gap * v.Bro_gap > 0) & (v.Sec_gap * v.effect_Ixekizumab < 0),
    v[["Sec_p", "Bro_p", "joint"]].max(1),
    1,
)
v["direction_q"] = fdr(v.direction_p)
save(v, "reversal")
print(v.sort_values("direction_q").round(4).to_string(index=False))
# In-person associations between the three trials' changes remove between-study means.
A = g[g.program.isin(f.program)].set_index(["series", "program"]).copy()
A["i"] = A.groupby(level=[0, 1]).cumcount()
M = A.reset_index().pivot(index=["series", "i"], columns="program", values="dL")
assert M.notna().all().all()
from itertools import combinations

z = []
for l, r in combinations(f.program, 2):
    eff = []
    for h, d in M.groupby("series"):
        rho, p = ss.spearmanr(d[l], d[r])
        eff.append(rho)
    N = M.groupby("series").transform(lambda u: ss.zscore(u.rank()))
    # rank within study, pool and adjust degrees of freedom for study indicators
    C = sm.add_constant(
        pd.get_dummies(N.index.get_level_values("series"), drop_first=True, dtype=float)
    )
    C["x"] = N[l].values
    m = sm.OLS(N[r].values, C).fit(cov_type="HC3", use_t=True)
    z.append([l, r, *eff, m.params.x, *m.conf_int().loc["x"], m.pvalues.x])
d = pd.DataFrame(z, columns="left right ixe sec bro beta lo hi p".split())
d["q"] = fdr(d.p)
print(d.query("q<.05").sort_values("q").head(18).round(3).to_string())
save(d, "coupling")
save(M.reset_index(), "paired_deltas")
r0, r1 = [m.set_index("program") for _, m in b.groupby("series")]
remain = joint(r0.fp, r1.fp, r0.follow, r1.follow)
tests = pd.DataFrame(
    dict(
        sec=r0.follow,
        sec_lo=r0.flo,
        sec_hi=r0.fhi,
        bro=r1.follow,
        bro_lo=r1.flo,
        bro_hi=r1.fhi,
        p=remain,
        q=fdr(remain),
    )
)
save(tests.reset_index(), "reference_persistence")
