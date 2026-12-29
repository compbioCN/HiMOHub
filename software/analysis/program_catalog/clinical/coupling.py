"""Joint drug-change tests across three trials, controlling for both baseline scores."""

from analyses import *
from itertools import combinations

series = ["GSE178228_Ixekizumab_28", "GSE201827_Secukinumab_84", "GSE268958_Brodalumab_84"]
genes = read(data / "matched_genes.tsv").set_index("program").genes.str.split("|").to_dict()
pp = read(top / "cohort_inventory/therapy/series_pairs.tsv")
base = {}
change = {}
for experiment in series:
    geo = experiment.split("_")[0][3:]
    x = pd.read_csv(prev / "data" / f"{geo}_rank.tsv.gz", sep="\t", index_col=0).T
    g = pp[pp.series.eq(experiment)]
    assert g.pair.is_unique
    base[geo] = x.loc[g.L0].reset_index(drop=True)
    change[geo] = x.loc[g.Lt].reset_index(drop=True) - base[geo]
rows = []
pts = []
summary = []
for left, right in combinations(sorted(genes), 2):
    a, b = [sorted(set(genes[r]) - set(genes[t])) for r, t in [(left, right), (right, left)]]
    result = []
    mats = []
    for geo in base:
        x, y, bl, br = [
            ss.zscore(ss.rankdata(Z[geo][gs].mean(1))) for Z in [change, base] for gs in [a, b]
        ]
        X = sm.add_constant(np.column_stack([x, bl, br]))
        m = sm.OLS(y, X).fit(cov_type="HC3", use_t=True)
        result.append([geo, m.params[1], m.pvalues[1]])
        rows.append(
            [geo, left, right, len(x), len(a), len(b), m.params[1], *m.conf_int()[1], m.pvalues[1]]
        )
        mats.append(pd.DataFrame(dict(geo=geo, x=x, y=y, left0=bl, right0=br)))
    m = pd.concat(mats, ignore_index=True)
    # Separate baseline adjustment within each study. Fit one slope in pooled analysis.
    B = pd.get_dummies(m.geo, dtype=float)
    C = pd.concat([B, B.mul(m.left0, axis=0), B.mul(m.right0, axis=0)], axis=1).to_numpy()
    fit = sm.OLS(m.y.to_numpy(), np.column_stack([C, m.x])).fit(cov_type="HC3", use_t=True)
    rx = sm.OLS(m.x, C).fit().resid
    ry = sm.OLS(m.y, C).fit().resid
    pts.append(pd.DataFrame(dict(geo=m.geo, left=left, right=right, x=rx, y=ry)))
    mx = max(v[2] for v in result) if len({np.sign(v[1]) for v in result}) == 1 else 1.0
    summary.append([left, right, fit.params[-1], *fit.conf_int()[-1], fit.pvalues[-1], mx])
save(
    pd.DataFrame(rows, columns="geo left right n k_left k_right beta lo hi p".split()),
    "coupling_cohorts",
)
out = pd.DataFrame(summary, columns="left right beta lo hi p p_joint".split())
out["q"] = fdr(out.p)
out["q_joint"] = fdr(out.p_joint)
save(out, "coupling_adjusted")
save(pd.concat(pts), "coupling_points")
print(out.nsmallest(12, "q").to_string())
print(out.nsmallest(4, "q_joint").to_string())
