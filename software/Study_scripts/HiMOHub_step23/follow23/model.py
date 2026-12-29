"""Association of index-biopsy RNA with future involvement at the same site."""

from extract import *
from scipy import stats
import statsmodels.api as sm

pairs = {"100833": (6, 22), "112366": (8, 44), "139179": (26, 52)}
balance = {
    "IgG vs IgA": ("IgG", "IgA"),
    "C1Q vs MNP": ("C1Q", "MNP"),
    "Residency vs T17": ("Residency", "T17"),
    "Inflammatory vs stromal": ("Fibroblast inflammation", "Stroma"),
}
classif = {k: "Balance" for k in balance}
classif.update(
    {k: "Component" if k in sum(map(list, balance.values()), []) else "Context" for k in panels}
)
allterms = list(classif)


def export(d, name, group=None):
    if group:
        d["q"] = d.groupby(group).p.transform(stats.false_discovery_control)
    elif "p" in d:
        d["q"] = stats.false_discovery_control(d.p)
    assert len(d) and ("p" not in d or np.isfinite(d.p).all())
    d.to_csv(P / f"Follow23_{name}.tsv", sep="\t", float_format="%.10g", index=False)
    return d


def seq():
    m, g = pd.read_pickle(Q / "sources.pkl")
    use = {k: [a for a in genes if all(a in x for x in g.values())] for k, genes in panels.items()}
    export(
        pd.DataFrame(
            [[k, len(v), "|".join(v)] for k, v in use.items()],
            columns=["marker", "genes", "symbols"],
        ),
        "markers",
    )
    set0 = {}
    allvis = {}
    counts = []
    for code in studies:
        t = m[code].copy()
        t["ileum"] = t.site.str.lower().str.contains("ileum").astype(float)
        wk, fu = pairs[code]
        r = t.week.eq(wk)

        def z(x):
            return (x - x[r].mean()) / x[r].std(ddof=0)

        X = z(g[code])
        s = z(pd.DataFrame({k: X[v].mean(axis=1) for k, v in use.items()}))
        for name, (a, b) in balance.items():
            s[name] = z(g[code].IGHG1 - g[code].IGHA1) if name == "IgG vs IgA" else z(s[a] - s[b])
        assert np.isfinite(s.values).all()
        f = t.join(s).set_index(["who", "site", "week"])
        raw = f.xs(wk, level="week")
        d = raw.join(f.xs(fu, level="week").add_suffix("_later"), how="inner")
        d = d.join(f.xs(0, level="week").add_suffix("_pre"), how="left").reset_index()
        d = d.dropna(subset=["score", "score_later"]).copy()
        if "ind" in d:
            assert d.ind.equals(d.ind_later) and d.maint.equals(d.maint_later)
        d["current"] = (d.score > 0).astype(float)
        d["later"] = (d.score_later > 0).astype(float)
        d["prior"] = (d.score_pre > 0).astype(float).where(d.score_pre.notna())
        d["later_pp"] = d.later * 100
        d["current_pp"] = d.current * 100
        allvis[code] = f
        set0[code] = d
        for name, e in [("All", d), ("Quiet", d[d.current == 0]), ("Active", d[d.current == 1])]:
            for label, u in [
                ("Any", e),
                ("Initially quiet", e[e.prior == 0]),
                ("Initially active", e[e.prior == 1]),
                ("No initial score", e[e.prior.isna()]),
            ]:
                if not len(u):
                    continue
                rate = u.groupby("who").later.mean()
                counts.append(
                    [
                        code,
                        wk,
                        fu,
                        name,
                        label,
                        len(u),
                        len(rate),
                        int(u.later.sum()),
                        int((rate > 0).sum()),
                        u.later.mean(),
                        rate.mean(),
                    ]
                )
    export(
        pd.DataFrame(
            counts,
            columns="study index_week later_week index_status history sites people later_events people_with_events site_rate participant_rate".split(),
        ),
        "counts",
    )
    pd.to_pickle([allvis, set0], Q / "landmarks.pkl")
    return set0


def fit(d, resp, term, covs):
    X = sm.add_constant(d[[term] + covs], has_constant="add")
    assert np.linalg.matrix_rank(X) == X.shape[1]
    y = d[resp]
    w = 1 / d.groupby("who").later.transform("size")
    if len(d) == d.who.nunique():
        r = sm.OLS(y, X).fit(cov_type="HC3", use_t=True)
    else:
        r = sm.WLS(y, X, weights=w).fit(cov_type="cluster", cov_kwds={"groups": d.who}, use_t=True)
    return [r.params[term], *r.conf_int().loc[term], r.pvalues[term]]


def run():
    dsets = seq()
    out = []
    for code, d in dsets.items():
        base = ["ind", "maint"] if code != "139179" else []
        if d.ileum.nunique() > 1:
            base.append("ileum")
        groups = [
            ("Concurrent", d, "current_pp", base),
            ("Future", d, "later_pp", base + ["current"]),
        ]
        if code != "100833":
            groups.append(("Severity", d, "score_later", base + ["score"]))
        if code != "139179":
            groups += [
                ("Quiet", d[d.current == 0], "later_pp", base),
                ("Active", d[d.current == 1], "later_pp", base),
                ("History", d[d.prior.notna()], "later_pp", base + ["current", "prior"]),
            ]
        for scope, e, target, cov in groups:
            for k in allterms:
                out.append(
                    [
                        code,
                        scope,
                        classif[k],
                        k,
                        len(e),
                        e.who.nunique(),
                        e.later.sum(),
                        *fit(e, target, k, cov),
                    ]
                )
    s = pd.DataFrame(
        out, columns="study test panel marker sites people later_events beta lo hi p".split()
    )
    s = export(s, "effects", ["study", "test"])
    print(s.query("panel=='Balance' or q<0.05").round(4).to_string(index=False))
    h = (
        s[s.study.isin(studies[:2])]
        .pivot(index=["test", "marker"], columns="study", values=["beta", "p"])
        .dropna()
    )
    out = []
    for (scope, k), r in h.iterrows():
        a, b = r.beta
        p = np.clip(max(r.p) if a * b > 0 else 1, 0, 1)
        out.append(dict(test=scope, marker=k, site_estimate=a, ileal_estimate=b, p=p))
    z = export(pd.DataFrame(out), "conjunction", ["test"])
    print(z.nsmallest(12, "p").round(4).to_string(index=False))


if __name__ == "__main__":
    run()
