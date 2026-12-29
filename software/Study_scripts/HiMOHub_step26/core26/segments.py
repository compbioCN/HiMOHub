"""Project coordinates learned in synovium and skin to clinical histories in bowel."""

from model import *


def site_scores():
    d, cols, genes, sig = pd.read_pickle(W / "history25/private/joint.pkl")
    subj = ["pid", "site"]
    L = pd.read_pickle(Q / "model.pkl")[0]["Gut"]
    y = []
    terms = []
    for study, h in d.groupby("study"):
        x = {}
        for s in common + lining + ["Injury", "Enterocyte", "Myeloid stress"]:
            g = [j for j in panels[s] if j in genes]
            assert len(g) >= len(panels[s]) / 2
            t = h[g].mean(axis=1)
            base = t[h.week.eq(0)]
            x[s] = (t - base.mean()) / base.std(ddof=0)
            terms.append(dict(study=study, score=s, genes="|".join(g)))
        v = pd.DataFrame(x)
        proj = project(v, L)
        out = (
            h[
                [
                    "study",
                    "pid",
                    "site",
                    "score",
                    "ind",
                    "maint",
                    "dx",
                    "prior",
                    "visit",
                    "next",
                    "ileum",
                    "week",
                ]
            ]
            .join(proj)
            .join(v)
        )
        y.append(out)
    x = pd.concat(y)
    save(terms, "gut_membership")
    a = x[x.visit == "Baseline"].set_index(subj)
    b = x[x.visit == "Index"].set_index(subj)
    idx = b.index.intersection(a.index)
    assert b.index.is_unique and a.index.is_unique
    a = a.loc[idx]
    b = b.loc[idx]
    f = axes + epi + ["Gland", "Injury", "Enterocyte", "Myeloid stress"] + common
    k = b.copy()
    for p in f:
        k["start " + p] = a[p]
        k["change " + p] = b[p] - a[p]
    k["start score"] = a.score
    print(
        "missing pairs by study",
        k[k.score.isna() | k.prior.isna()].groupby("study").size().to_dict(),
    )
    k = k.dropna(subset=["prior", "score"]).copy()
    assert k.score.notna().all() and k.prior.notna().all()
    k = k.reset_index()
    k["resolved"] = k.score.eq(0) * 1.0
    k["region"] = k.study + ":" + k.site
    k["history"] = np.select(
        [
            (k.prior == 1) & (k.resolved == 1),
            (k.prior == 1) & (k.resolved == 0),
            (k.prior == 0) & (k.resolved == 1),
        ],
        ["Resolved", "Persistent", "Inactive twice"],
        "New activity",
    )
    assert len(k[k.resolved == 1]) == 219
    pd.to_pickle(k, Q / "bowel.pkl")
    return k


def estimate(h, target, x, extra=(), pair=False, terms=None):
    # Use covariates only if estimable. Do not discard a failed focal comparison.
    terms = ["region", "dx"] if terms is None else terms
    r = h.dropna(subset=[target, x] + list(extra))
    if pair:
        r = r[r.groupby("pid")[x].transform("nunique") > 1]
        terms = terms + ["pid"]
    n = r.pid.nunique()
    if n < 6 or r[x].nunique() < 2:
        return
    X = np.ones([len(r), 1])
    for c in [
        *[r[c].values for c in extra],
        *[a for term in terms for a in pd.get_dummies(r[term], dtype=float).to_numpy().T],
    ]:
        z = np.column_stack([X, c])
        if np.linalg.matrix_rank(z) > X.shape[1]:
            X = z
    X = np.column_stack([X, r[x]])
    if np.linalg.matrix_rank(X) != X.shape[1] or len(r) - X.shape[1] < 4:
        return
    z = sm.WLS(
        np.asarray(r[target]), X, weights=1 / r.groupby("pid").pid.transform("size").to_numpy()
    ).fit(cov_type="cluster", cov_kwds={"groups": r.pid.to_numpy()}, use_t=True)
    lo, hi = z.conf_int()[-1]
    return dict(people=n, sites=len(r), beta=z.params[-1], lo=lo, hi=hi, p=z.pvalues[-1])


def test(k):
    ctx = []
    rows = []
    out = []
    trace = []
    path = []
    states = axes + epi + ["Gland", "Injury", "Enterocyte", "Myeloid stress"]
    for study, w in [("All", k), *k.groupby("study")]:
        s = w[w.prior.eq(1)].copy()
        for hist, t in w.groupby("history"):
            ctx.append(dict(study=study, history=hist, people=t.pid.nunique(), sites=len(t)))
            for prog in states:
                for visit, col in [
                    ("Baseline", "start " + prog),
                    ("Follow-up", prog),
                    ("Change", "change " + prog),
                ]:
                    n = t.groupby("pid")[col].mean()
                    if len(n) < 5:
                        continue
                    trace.append(
                        dict(
                            study=study,
                            history=hist,
                            axis=prog,
                            visit=visit,
                            people=len(n),
                            sites=len(t),
                            **summary(n),
                        )
                    )
        for a in states:
            for typ in ["Change", "Baseline adjusted", "Within person"]:
                stats = estimate(
                    s,
                    "change " + a,
                    "resolved",
                    ["ind", "start score"] + (["start " + a] if typ == "Baseline adjusted" else []),
                    typ == "Within person",
                )
                if stats:
                    rows.append(dict(study=study, model=typ, axis=a, **stats))
        h = w[w.resolved == 1].copy()
        for label, controls in [
            ("History", []),
            ("Current axes", axes),
            ("Current axes and injury", axes + ["Injury"]),
            ("Within person", axes),
            ("Trajectory", ["change " + g for g in axes] + axes),
        ]:
            for a in [
                "Gland",
                "Keratin decline",
                "Barrier change",
                "Enterocyte",
                "Injury",
                "Myeloid stress",
            ]:
                if a in controls:
                    continue
                z = estimate(h, a, "prior", ["ind"] + controls, label == "Within person")
                if z:
                    path.append(dict(study=study, model=label, axis=a, **z))
        if study != "All":
            continue
        # Subsequent segment activity. Outcome-blind projection, no predictive claims.
        h = h[h.next.notna()].copy()
        h["renewal"] = h["next"] * 100
        for a in states:
            for change in ["", "change "]:
                u = a + change
                z = estimate(
                    h, "renewal", change + a, ["ind", "maint", "prior", "ileum"], terms=["study"]
                )
                if z:
                    out.append(
                        dict(
                            axis=a,
                            exposure=change.strip() or "current",
                            events=int(h.next.sum()),
                            **z,
                        )
                    )
    save(ctx, "gut_sizes")
    save(trace, "gut_trajectories", ["study", "visit"])
    df = save(rows, "gut_resolution", ["model", "study"])
    g = save(path, "gut_history", ["model", "study"])
    x = save(out, "gut_later")
    print(
        df.query('study=="All" or (model=="Change" and axis in @axes)')
        .round(3)
        .to_string(index=False)
    )
    print(g.query('axis=="Gland" and study=="All"').round(4))
    print(x.nsmallest(2, "p").round(4))


if __name__ == "__main__":
    test(site_scores())
