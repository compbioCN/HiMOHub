from analysis import *

u = pd.read_pickle(Q / "units.pkl")
t = pd.read_pickle(W / "core22/private/measurements.pkl")[1]
m = pd.read_pickle(Q / "matched.pkl")[0]
b = m[m.study.eq("GSE282122")][["who", "pid", "site", "dx", "ind", "prior", "study"]].copy()
s = t.rename_axis("unit").reset_index()
b = b.merge(s[s.week == 1][["who", "site", "unit"]], on=["site", "who"], validate="1:1")
g = pd.read_table(O / "History25_membership.tsv").set_index("program").genes.str.split("|")
sets = ["Gland repair", "Epithelial injury", "Mucus", "Regenerative keratins"]
r = []
for name, y in [
    ("Epithelial", u[u.lineage == "Epithelial"]),
    ("MUC2+ goblet", u[u.name.str.startswith("MUC2+")]),
]:
    v = b.set_index("unit").join(y.groupby("unit").sum(numeric_only=True))
    v = v[v.cells >= 10].copy()
    X = np.column_stack([v.prior, design(v), np.log2(v.depth), np.log2(v.cells)])
    for score in sets:
        for method, obs in [
            ("Average", np.log2(1 + 1e6 * v[g[score]].div(v.depth, axis=0)).mean(axis=1)),
            ("Sum", np.log2(1 + 1e6 * v[g[score]].sum(axis=1) / v.depth)),
        ]:
            z = sm.WLS(obs, X, weights=1 / v.groupby("pid").pid.transform("size")).fit(
                cov_type="cluster", cov_kwds={"groups": v.pid}, use_t=True
            )
            r.append(
                dict(
                    program=score,
                    origin=name,
                    method=method,
                    sites=len(v),
                    people=v.pid.nunique(),
                    beta=z.params.iloc[0],
                    lo=z.conf_int().iloc[0, 0],
                    hi=z.conf_int().iloc[0, 1],
                    p=z.pvalues.iloc[0],
                )
            )
z = pd.DataFrame(r)
z["q"] = multipletests(z.p, method="fdr_bh")[1]
save(z, "depth")
print(z[z.program == "Regenerative keratins"].round(4).to_string(index=False))
