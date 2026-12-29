"""Each observed RNA specimen compared with the matching annotation. One row per person in each anatomical-site test."""

from validate import *


def run():
    s = pd.read_pickle(P / "models.pkl")["Full"][0]
    t = s[s.nancy.notna()].copy()
    t["unique_label"] = ~t.duplicated(["pid", "site"], False)
    t["colon"] = t.ileal.eq(0)
    out = []
    for sc, w in [("All", t), ("Remission", t[t.endoremiss.eq(1)])]:
        for k, u in w.groupby("site"):
            v = u[u.unique_label].dropna(subset=["Blood"])
            assert v.pid.is_unique
            y = v.nancy.ge(2).to_numpy()
            if min(y.sum(), (~y).sum()) < 5:
                continue
            x, S = auc(y, v[["Marker", "Blood"]])
            b = x[0] - x[1]
            se = np.sqrt(S[0, 0] + S[1, 1] - 2 * S[1, 0])
            ci = stats.norm.ppf(0.975) * se
            out.append(
                [sc, k, len(v), y.sum(), *x, b, b - ci, b + ci, 2 * stats.norm.sf(abs(b / se))]
            )
    d = pd.DataFrame(out, columns="scope site people active tissue blood gain lo hi p".split())
    d["q"] = stats.false_discovery_control(d.p)
    save(d, "site")
    print(d.round(4).to_string(index=False))
    rows = []
    for sc, w in [("All", t), ("Remission", t[t.endoremiss.eq(1)])]:
        for comp in ["Any distinct", "All colorectal", "All NonI"]:
            v = (
                w
                if comp == "Any distinct"
                else (w[w.colon] if comp == "All colorectal" else w[w.typere == "NonI"])
            )
            probs = []
            for _, u in v.groupby("pid"):
                a = u[u.nancy.ge(2)]
                b = u[u.nancy.lt(2)]
                ok = a.site.to_numpy()[:, None] != b.site.to_numpy()[None, :]
                if not ok.any():
                    continue
                probs.append(
                    (
                        (np.sign(a.Marker.to_numpy()[:, None] - b.Marker.to_numpy()[None, :]) + 1)
                        * 0.5
                    )[ok].mean()
                )
            if len(probs) < 5:
                continue
            x = np.asarray(probs)
            lo, hi = stats.t.interval(0.95, len(x) - 1, loc=x.mean(), scale=stats.sem(x))
            rows.append(
                [
                    sc,
                    comp,
                    len(x),
                    x.mean(),
                    max(lo, 0),
                    min(hi, 1),
                    stats.ttest_1samp(x, 0.5).pvalue,
                ]
            )
    d = pd.DataFrame(rows, columns="scope eligible_pairs people concordance lo hi p".split())
    d["q"] = stats.false_discovery_control(d.p)
    save(d, "within_site")
    print(d.round(5).to_string(index=False))


if __name__ == "__main__":
    run()
