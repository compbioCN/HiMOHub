"""Additional panel-level estimates for clinical figures, no patient IDs."""

from analyses import *

v = get("verse")
w = read(data / "verse_folds.tsv")
rng = np.random.default_rng(101874)
rows = []
for r in rd("verse_gap").itertuples():
    g = v.loc[v.same.astype(bool)] if r.subset.startswith("Matched") else v
    assert len(g) == r.n
    x = g[["IFN_" + r.blood + "_blood", "IFN_MonoMac_ileum", "IFN_Epithelial_ileum"]].values.T

    def delta(a):
        b = ss.zscore(ss.rankdata(a, axis=-1), axis=-1)
        return np.mean(b[0] * (b[1] - b[2]), axis=-1)

    assert np.isclose(delta(x), r.diff)
    boot = np.concatenate(
        [delta(x[:, rng.integers(0, len(g), size=(1000, len(g)))]) for i in range(20)]
    )
    p = ((np.abs(boot - r.diff) >= abs(r.diff)).sum() + 1) / (1 + len(boot))
    rows.append([r.blood, r.subset, len(g), r.diff, r.lo, r.hi, p])
df = pd.DataFrame(rows, columns="blood subset n diff lo hi p".split())
df["q"] = fdr(df.p)
save(df, "gap_test")
print(df)
rows = []
for key, g, x, y in [
    ("F6A", v, "IFN_MonoMac_blood", "IFN_MonoMac_ileum"),
    ("F6B", v, "IFN_MonoMac_blood", "IFN_Epithelial_ileum"),
    ("S9D", v, "IFN_T_blood", "IFN_MonoMac_ileum"),
    ("F6E", w, "PF016_MonoMac_blood", "PF016_MonoMac_ileum"),
    ("F6F", w, "PF021_T_blood", "PF021_T_ileum"),
] + [
    ("S9" + letter, rd("endoscopy").query("dx==@d"), "IPSS", y)
    for letter, (d, y) in zip(
        "EFGH", [(d, y) for d in ["CD", "UC"] for y in ["pathology", "endoscopy"]]
    )
]:
    rows.append([key, x, y, len(g), *ss.spearmanr(g[x], g[y])])
T = pd.DataFrame(rows, columns="panel x y n rho p".split())
save(T, "paired_correlations")
e = read(data / "external_effects.tsv").query("target=='active'")
rows = []
for (program, model), g in e.groupby(["program", "model"]):
    g = g.set_index("dx")
    delta = g.loc["UC", "beta"] - g.loc["CD", "beta"]
    se = np.linalg.norm(g.se)
    df = min(g.n) - (8 if model == "immune" else 2)
    hw = ss.t.ppf(0.975, df) * se
    rows.append([program, model, delta, delta - hw, delta + hw, 2 * ss.t.sf(abs(delta / se), df)])
Z = pd.DataFrame(rows, columns="program model difference lo hi p".split())
Z["q"] = fdr(Z.p)
save(Z, "activity_difference")
print(Z)
l = rd("long_skin")
z = []
for wk in ["12", "52"]:
    diff = l["current" + wk] - l["baseline" + wk]
    test = ss.ttest_1samp(diff, 0)
    z.append([wk, len(l), diff.mean(), *test.confidence_interval(), test.pvalue])
b = pd.DataFrame(z, columns="week n mean lo hi p".split())
b["q"] = fdr(b.p)
save(b, "sk1_time_reference")
print(b)
z = read(data / "ibdome_scores.tsv").query("index_visit")
u = read(data / "ibdome_shared.tsv")
tests = []
for (dx, center), g in z.groupby(["dx", "center"]):
    for k in u.feature:
        tests.append([dx, center, k, len(g), *ss.spearmanr(g[k], g.pathology)])
df = pd.DataFrame(tests, columns="dx center program n rho p".split())
df["q"] = fdr(df.p)
save(df, "center_correlations")
