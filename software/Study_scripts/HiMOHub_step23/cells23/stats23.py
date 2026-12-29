"""Patient-level tests, anatomy-adjusted site models, and independent rectal histories."""

from profiles import *


def test(x):
    t = stats.ttest_1samp(x, 0)
    return [np.mean(x), *t.confidence_interval(), t.pvalue]


def frame(rows, cols, by, tag):
    t = pd.DataFrame(rows, columns=cols.split()).dropna(subset=["p"])
    t["q"] = t.groupby(by).p.transform(stats.false_discovery_control)
    return export(t, tag)


def reg(m, y, adj=True):
    m = m.loc[y.index]
    by = ["site", "diagnosis"] if adj else []
    x = pd.get_dummies(m[by], drop_first=True, dtype=float) if by else pd.DataFrame(index=m.index)
    x["group"] = m.history.eq("IN").astype(float)
    x = sm.add_constant(x, has_constant="add")
    if np.linalg.matrix_rank(x) < x.shape[1] or len(x) < x.shape[1] + 4:
        return [np.nan] * 4
    w = 1 / m.groupby("donor").history.transform("size")
    fit = sm.WLS(y, x, weights=w).fit(cov_type="cluster", cov_kwds={"groups": m.donor}, use_t=True)
    return [fit.params.group, *fit.conf_int().loc["group"], fit.pvalues.group]


def analyze():
    rows = []
    models = []
    within = []
    external = []
    for code in ["282122", "278330"]:
        m, sets, units, parts = load(code)
        p = pair(m)
        print(code, p.groupby("history").donor.agg(["size", "nunique"]))
        for group, s in sets.items():
            x, y = extract(p, s)
            for arm, t in p.groupby("history"):
                if t.donor.nunique() < 6:
                    continue
                d = x.loc[t.index].groupby(t.donor).mean()
                e = y.loc[t.index].groupby(t.donor).mean()
                for k in s.columns:
                    v = (e[k] - d[k]).dropna()
                    if len(v) < 6 or v.std() < 1e-12:
                        continue
                    rows.append(
                        [
                            code,
                            arm,
                            group,
                            k,
                            x.loc[t.index, k].count(),
                            len(v),
                            d[k].mean(),
                            e[k].mean(),
                            *test(v),
                        ]
                    )
            if code == "278330":
                continue
            for ref in ["II", "NN"]:
                t = p[p.history.isin(["IN", ref])]
                for k in s.columns:
                    c = t.loc[y.loc[t.index, k].dropna().index]
                    n = c.groupby("history").donor.nunique()
                    if len(n) != 2 or n.min() < 6:
                        continue
                    for period, u in [("Follow", y), ("Change", y - x)]:
                        v = u.loc[c.index, k]
                        if v.std() < 1e-12:
                            continue
                        models.append(
                            [
                                "IN vs " + ref,
                                period,
                                group,
                                k,
                                len(v),
                                c.donor.nunique(),
                                n.IN,
                                n[ref],
                                *reg(c, v),
                            ]
                        )
                        g = v.groupby([c.donor, c.history]).mean().unstack().dropna()
                        if len(g) >= 5:
                            within.append(
                                [
                                    "IN vs " + ref,
                                    period,
                                    group,
                                    k,
                                    len(g),
                                    g.IN.mean(),
                                    g[ref].mean(),
                                    *test(g.IN - g[ref]),
                                ]
                            )
    a = frame(
        rows,
        "study history metric signal pairs people pre follow beta lo hi p",
        ["study", "history", "metric"],
        "changes",
    )
    h = frame(
        models,
        "comparison endpoint metric signal pairs people n_IN n_reference beta lo hi p",
        ["comparison", "endpoint", "metric"],
        "adjusted",
    )
    r = frame(
        within,
        "comparison endpoint metric signal people IN reference beta lo hi p",
        ["comparison", "endpoint", "metric"],
        "within",
    )
    z, s, n, parts = load("290220")
    print(z.groupby(["diagnosis", "state"]).donor.nunique())
    for start, ref in [("R", "U"), ("I", "U"), ("R", "I")]:
        for group, t in s.items():
            for label, idx in [("All", z.index), ("PFD", z[z.diagnosis == "PFD"].index)]:
                a0 = t.loc[idx].loc[z.state == start]
                b0 = t.loc[idx].loc[z.state == ref]
                for k in t:
                    x = a0[k].dropna()
                    y = b0[k].dropna()
                    if min(len(x), len(y)) < 4 or x.std() + y.std() < 1e-12:
                        continue
                    f = stats.ttest_ind(x, y, equal_var=False)
                    external.append(
                        [
                            "GSE290220",
                            start + " vs " + ref,
                            label,
                            group,
                            k,
                            len(x),
                            len(y),
                            x.mean(),
                            y.mean(),
                            x.mean() - y.mean(),
                            *f.confidence_interval(),
                            f.pvalue,
                        ]
                    )
    e = frame(
        external,
        "study comparison population metric signal n1 n2 mean1 mean2 beta lo hi p",
        ["population", "comparison", "metric"],
        "rectum",
    )
    for k, v in [
        ("IN", a[a.history == "IN"]),
        ("Residual", h[(h.comparison == "IN vs NN") & (h.endpoint == "Follow")]),
        ("External", e[(e.population == "All") & (e.comparison == "R vs U")]),
    ]:
        print(k, v[v.q < 0.15].sort_values("q").round(4).to_string(index=False))


if __name__ == "__main__":
    analyze()
