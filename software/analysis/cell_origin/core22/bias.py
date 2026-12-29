from gut import *
from clinical22.measure import scope, dx, pair, visits

signatures = {
    "Residency": "ITGAE CD69 CXCR6 ZNF683 ITGA1",
    "T17": "IL17A IL17F IL23R CCL20 IL22",
    "T markers": "CD3D CD3E CD3G CD247 CD2 TRBC1 TRBC2 CD7",
    "IFN": "IFI44L OAS1 OAS3 IFIT1 IFIT3 ISG15 MX1 STAT1",
    "Barrier": "LCN2 DUOX2 DUOXA2 IFI27",
    "Chemokine": "CXCL9 CXCL10",
}


def ranges(g, s):
    for k, t in s.items():
        if scope(k) in ["Fat", "Nose"]:
            continue
        skin = scope(k) == "Skin"
        if skin:
            t = t.rename(columns={"week": "visit"})
            t["site"] = "skin"
            t.loc[t.arm != "Placebo", "arm"] = "Active"
        w = (16 if dx(k) == "AD" else 12) if skin else visits[k]
        a = g[k].loc[t.index]
        r = t.visit.eq(0)
        e = z(a, r)
        e = e.loc[:, a.loc[r].std(ddof=0) > 0.05].dropna(axis=1)
        assert e.index.equals(t.index)
        yield k, t, w, e, r


def apply():
    rows = []
    de = []
    meta = []
    links = []
    internal = {}
    for file in ["skin", "external"]:
        g, s = pd.read_pickle(Q / (file + ".pkl"))
        for k, t, w, e, r in ranges(g, s):
            for model in ["Original", "Restricted"]:
                S = t.copy()
                for term, p in signatures.items():
                    v = [
                        a
                        for a in p.split()
                        if a in e and not (model == "Restricted" and a in ["CD69", "CCL20"])
                    ]
                    if len(v) >= max(
                        2,
                        0.6
                        * (
                            len(p.split())
                            - (1 if model == "Restricted" and term in ["Residency", "T17"] else 0)
                        ),
                    ):
                        S[term] = z(e[v].mean(1), r)
                    rows.append(["GSE" + k, scope(k), model, term, len(v), term in S, "|".join(v)])
                if "Residency" not in S or "T17" not in S:
                    continue
                S["Contrast"] = S.Residency - S.T17

                def track(arm):
                    a, b = pair(k, S, w, arm)
                    if scope(k) == "Skin":
                        who = set(S[(S.visit == 0) & S.ref & (S.arm == arm)].who)
                        a = a[a.index.get_level_values(0).isin(who)]
                        b = b.loc[a.index]
                    terms = [c for c in [*signatures, "Contrast"] if c in S]
                    if len(a) == 0:
                        return
                    return (b[terms] - a[terms]).groupby("who").mean(), a[terms].groupby(
                        "who"
                    ).mean()

                d, init = track("Active")
                info = ["GSE" + k, scope(k), dx(k), model]
                for p in ["Residency", "T17", "T markers", "Contrast"]:
                    de.append([*info, p, *tests(d[p])])
                internal[k, model] = d
                if len(d) > 10:
                    for outc in ["IFN", "Chemokine", "Barrier"]:
                        if outc not in d:
                            continue
                        x = sm.add_constant(
                            pd.DataFrame(
                                {
                                    "contrast": d.Contrast,
                                    "T markers": d["T markers"],
                                    "base": init.Contrast,
                                    "pre": init[outc],
                                }
                            )
                        )
                        reg = sm.OLS(d[outc], x).fit(cov_type="HC3", use_t=True)
                        links.append(
                            [
                                *info,
                                outc,
                                len(d),
                                reg.params.contrast,
                                *reg.conf_int().loc["contrast"],
                                reg.pvalues.contrast,
                            ]
                        )
                if "Placebo" in t.arm.unique():
                    b = track("Placebo")
                    if b is None or len(b[0]) < 3:
                        continue
                    p = b[0].Contrast
                    tt = stats.ttest_ind(d.Contrast, p, equal_var=False)
                    meta.append(
                        [
                            *info,
                            len(d),
                            len(p),
                            d.Contrast.mean() - p.mean(),
                            *tt.confidence_interval(),
                            tt.pvalue,
                        ]
                    )
    pd.to_pickle(internal, Q / "profiles.pkl")
    out(rows, "Tcoverage", "study tissue version program measured used genes")
    u = out(
        de, "Tprofiles", "study tissue disease version measure people beta lo hi p", ["version"]
    )
    a = out(
        meta, "Tcontrol", "study tissue disease version treated placebo beta lo hi p", ["version"]
    )
    h = out(
        links, "Tcoupling", "study tissue disease version measure people beta lo hi p", ["version"]
    )
    v = []
    for lab, t in [("Changes", u), ("Placebo", a.assign(measure="Contrast")), ("Joint RNA", h)]:
        for (version, measure), df in t.groupby(["version", "measure"]):
            for tag in ["Skin", "Gut", "Joint", "Skin and gut", "All"]:
                x = (
                    df
                    if tag == "All"
                    else df[df.tissue.isin(["Skin", "Gut"])]
                    if tag == "Skin and gut"
                    else df[df.tissue == tag]
                )
                if len(x) < 3:
                    continue
                v.append(
                    [
                        lab,
                        version,
                        measure,
                        tag,
                        (x.people.sum() if "people" in x else (x.treated + x.placebo).sum()),
                        sum(x.beta > 0),
                        *tests(x.beta),
                    ]
                )
    b = out(
        v,
        "Tsummary",
        "endpoint version measure tissue people positive studies beta lo hi p",
        ["endpoint", "version"],
    )
    print(u[(u.version == "Original") & (u.measure == "Contrast")].round(3).to_string(index=False))
    print(
        b[(b.measure == "Contrast") | ((b.tissue == "All") & (b.version == "Original"))]
        .round(4)
        .to_string(index=False)
    )


if __name__ == "__main__":
    apply()
