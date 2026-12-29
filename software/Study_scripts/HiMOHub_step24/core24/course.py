"""Test tissue-level counterparts of the functional differences in independent organs."""

from link import *
from vascular import *
from clinical22.measure import pair, tag, scope, dx, visits


def score(y, base):
    ok = y.loc[base].std(ddof=0).gt(0.05) & y.notna().all()
    z = lambda a: (a - a.loc[base].mean()) / a.loc[base].std(ddof=0)
    s = {}
    genes = {}
    for j, gl in panels.items():
        g = [i for i in gl if ok.get(i, False)]
        if len(g) < max(2, len(gl) / 2):
            continue
        genes[j] = "|".join(g)
        s[j] = z(z(y[g]).mean(axis=1))
    for j, (a, b) in diffs.items():
        if a in s and b in s:
            s[j] = s[a] - s[b]
    s = pd.DataFrame(s)
    assert np.isfinite(s.values).all()
    return s, genes


def test(a):
    a = a.dropna()
    r = stats.ttest_1samp(a, 0)
    return [len(a), (a > 0).sum(), a.mean(), *r.confidence_interval(), r.pvalue]


def save(t, k, groups=None):
    return write(t, k, groups, "Course24")


def bulk():
    rows = []
    genes = []
    out = {}
    arm = []
    for file in ["serial", "other"]:
        expr, meta = pd.read_pickle(Q / (file + ".pkl"))
        for k, v in meta.items():
            if scope(k) in ["Nose", "Fat"]:
                continue
            v = v.copy()
            if file == "serial":
                v = v.rename(columns={"week": "visit"})
                v["site"] = "Skin"
                v.loc[v.arm.ne("Placebo"), "arm"] = "Active"
            x = expr[k].loc[v.index]
            w = visits.get(k, 16 if dx(k) == "AD" else 12)
            s, gl = score(x, v.visit.eq(0))
            for label, m in gl.items():
                genes.append(["GSE" + k, label, m])
            t = v.join(s)
            changes = {}
            for tr in ["Active", "Placebo"]:
                if tr not in v.arm.values:
                    continue
                a, b = pair(k, t, w, arm=tr)
                u = (b[s.columns] - a[s.columns]).groupby("who").mean()
                changes[tr] = u
                out[k, tr] = u
                for term in s:
                    rows.append(
                        ["GSE" + k, scope(k), dx(k), tag(k)["visit"], tr, term, *test(u[term])]
                    )
            if "Placebo" in changes:
                for term in s:
                    z = changes["Active"][term]
                    y = changes["Placebo"][term]
                    r = stats.ttest_ind(z, y, equal_var=False)
                    arm.append(
                        [
                            "GSE" + k,
                            scope(k),
                            term,
                            len(z) + len(y),
                            z.mean() - y.mean(),
                            *r.confidence_interval(),
                            r.pvalue,
                        ]
                    )
    pd.to_pickle(out, Q / "bulk.pkl")
    save(pd.DataFrame(genes, columns=["study", "term", "symbols"]), "genes")
    d = save(
        pd.DataFrame(
            rows, columns="study organ disease time arm term people positive beta lo hi p".split()
        ),
        "trials",
        ["arm"],
    )
    c = save(pd.DataFrame(arm, columns="study organ term people beta lo hi p".split()), "placebo")
    q = []
    for label, a in [("Paired", d[d.arm == "Active"]), ("Placebo", c)]:
        for term, t in a.groupby("term"):
            for tissue, b in [("All", t), *t.groupby("organ")]:
                if len(b) < 3:
                    continue
                q.append([label, tissue, term, b.people.sum(), *test(b.beta)])
    h = save(
        pd.DataFrame(q, columns="estimand organ term people studies positive beta lo hi p".split()),
        "pooled",
        ["estimand"],
    )
    print(h[(h.organ == "All") | h.term.str.startswith("Vascular")].round(4).to_string(index=False))


def quiet():
    meta, expr = pd.read_pickle(Q / "sources.pkl")
    frames = []
    charts = []
    genes = []
    for k, m in meta.items():
        s, g = score(expr[k], m.week.eq(0))
        for term, gl in g.items():
            genes.append(["GSE" + k, term, gl])
        y = m.join(s).set_index(["who", "site", "week"])
        for first, last in {
            "100833": [(6, 22)],
            "112366": [(8, 44)],
            "139179": [(26, 52), (26, 106), (52, 106)],
        }[k]:
            a = (
                y.xs(first, level="week")
                .join(y.xs(last, level="week").score.rename("next"))
                .join(y.xs(0, level="week").add_suffix("_pre"))
            )
            t = a[(a.score == 0) & a.next.notna()].copy()
            t["event"] = t.next.gt(0).astype(float)
            t["prior"] = t.score_pre.gt(0).astype(float).where(t.score_pre.notna())
            t["ileum"] = (
                t.index.get_level_values("site").str.lower().str.contains("ileum").astype(int)
            )
            t = t.reset_index()
            for n, b in [
                ("All", t),
                ("Previously active", t[t.prior == 1]),
                ("Always quiet", t[t.prior == 0]),
                ("Unknown", t[t.prior.isna()]),
            ]:
                if len(b):
                    r = b.groupby("who").event.mean()
                    charts.append(
                        [
                            "GSE" + k,
                            first,
                            last,
                            n,
                            len(b),
                            int(b.event.sum()),
                            len(r),
                            int(r.gt(0).sum()),
                            r.mean() * 100,
                        ]
                    )
            if first == 52 or last == 106:
                continue
            t["study"] = "GSE" + k
            t["key"] = t.study + "_" + t.who.astype(str)
            frames.append(t)
    d = pd.concat(frames, ignore_index=True)
    pd.to_pickle(d, Q / "follow.pkl")
    save(pd.DataFrame(genes, columns=["study", "term", "symbols"]), "follow_genes")
    z = save(
        pd.DataFrame(
            charts,
            columns="study index_week next_week history segments events people affected_people mean_risk".split(),
        ),
        "follow_counts",
    )
    print(z.round(3).to_string(index=False))
    # report raw risks, study-stratified and site-adjusted clustered risk differences
    d["event"] = d.event * 100
    out = []
    for label, a in [
        ("All", d),
        ("Additional studies", d[d.study != "GSE100833"]),
        ("GSE100833", d[d.study == "GSE100833"]),
    ]:
        a = a.dropna(subset=["prior"]).copy()
        for cov, cols in [("Study", ["study"]), ("Study and ileum", ["study", "ileum"])]:
            X = sm.add_constant(pd.get_dummies(a[cols], drop_first=True, dtype=float))
            X["prior"] = a.prior
            if np.linalg.matrix_rank(X) < X.shape[1]:
                continue
            r = sm.WLS(a.event, X, weights=1 / a.groupby("key").event.transform("size")).fit(
                cov_type="cluster", cov_kwds={"groups": a.key}, use_t=True
            )
            out.append(
                [
                    label,
                    cov,
                    len(a),
                    a.key.nunique(),
                    r.params.prior,
                    *r.conf_int().loc["prior"],
                    r.pvalues.prior,
                ]
            )
    print(
        save(
            pd.DataFrame(out, columns="series adjustment segments people beta lo hi p".split()),
            "history",
        )
        .round(4)
        .to_string(index=False)
    )
    out = []
    # Contributions of the early biopsy scores beyond observed prior site activity.
    a = d.dropna(subset=["prior"]).copy()
    for term in [*panels, *diffs]:
        if a[term].isna().any():
            continue
        b = a.copy()
        X = sm.add_constant(
            pd.get_dummies(b[["study", "ileum", "prior"]], drop_first=True, dtype=float)
        )
        X["marker"] = b[term]
        r = sm.WLS(b.event, X, weights=1 / b.groupby("key").event.transform("size")).fit(
            cov_type="cluster", cov_kwds={"groups": b.key}, use_t=True
        )
        out.append(
            [
                term,
                len(b),
                b.key.nunique(),
                r.params.marker,
                *r.conf_int().loc["marker"],
                r.pvalues.marker,
            ]
        )
    h = save(pd.DataFrame(out, columns="term segments people beta lo hi p".split()), "quiet")
    print(h.sort_values("p").head(5).round(4).to_string(index=False))


if __name__ == "__main__":
    quiet()
    bulk()
