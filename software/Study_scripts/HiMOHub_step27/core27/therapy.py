from atlas import *
from members import family
from clinical22.measure import scope, dx, pair, visits
from comparison import stats2

terms = {
    "Shared": ["S100A8", "S100A9"],
    "Epithelial": [g for g in family("Epithelial stress") if g not in ["S100A8", "S100A9"]],
    "Myeloid": [g for g in family("S100 response") if g not in ["S100A8", "S100A9"]],
}


def run():
    prev = pd.read_pickle(W / "core26/private/paired.pkl")[0]
    rows = []
    features = []
    zstore = {}
    for file in ["serial", "other"]:
        expr, meta = pd.read_pickle(P / (file + ".pkl"))
        for k, v in meta.items():
            if (k, "Active") not in prev:
                continue
            v = v.copy()
            if file == "serial":
                v = v.rename(columns={"week": "visit"})
                v["site"] = "Skin"
                v["drug"] = v.arm
                v.loc[v.arm.ne("Placebo"), "arm"] = "Active"
            y = expr[k].loc[v.index]
            gl = y.columns[(y[v.visit == 0].std(ddof=0) > 0.05) & y.notna().all()]
            z = (y - y[v.visit == 0].mean()) / y[v.visit == 0].std(ddof=0)
            for j, t in terms.items():
                g = [x for x in t if x in gl]
                assert len(g) >= min(2, len(t))
                features.append(["GSE" + k, scope(k), j, len(g), "|".join(g)])
                v[j] = z[g].mean(axis=1)
            for arm in ["Active", "Placebo"]:
                if (k, arm) not in prev:
                    continue
                a, b = pair(k, v, visits.get(k, 16 if dx(k) == "AD" else 12), arm)
                l, h = [x[list(terms)].groupby("who").mean() for x in (a, b)]
                assert h.index.equals(l.index) and l.index.equals(prev[k, arm][2].index)
                for time, r in [("Change", h - l), ("Baseline", l), ("Follow-up", h)]:
                    zstore[k, arm, time] = r
                    u = r.corr(method="spearman").loc["Shared"]
                    rows.append(
                        [
                            "GSE" + k,
                            scope(k),
                            dx(k),
                            arm,
                            time,
                            len(r),
                            u.Epithelial,
                            u.Myeloid,
                            u.Epithelial - u.Myeloid,
                        ]
                    )
    pd.to_pickle(zstore, P / "bulk.pkl")
    v = save(
        pd.DataFrame(
            rows,
            columns="study tissue disease arm time people epithelial myeloid difference".split(),
        ),
        "bulk",
    )
    save(pd.DataFrame(features, columns="study tissue panel measured genes".split()), "bulk_genes")
    print(v.query('arm=="Active" and time=="Change"').round(3).to_string(index=False))
    rows = []
    for time, s in v.query('arm=="Active"').groupby("time"):
        for lab, t in s.groupby("tissue"):
            x = t.difference
            a = stats.ttest_1samp(x, 0)
            lo, hi = a.confidence_interval()
            rows.append([time, lab, len(t), t.people.sum(), x.mean(), lo, hi, a.pvalue])
        for r, t in [("Skin", "Gut"), ("Skin", "Joint"), ("Gut", "Joint")]:
            x = s[s.tissue == r]
            y = s[s.tissue == t]
            rows.append(
                [
                    time,
                    r + " vs " + t,
                    len(x) + len(y),
                    x.people.sum() + y.people.sum(),
                    *stats2(x.difference, y.difference),
                ]
            )
    d = pd.DataFrame(rows, columns="time tissue studies people beta lo hi p".split())
    d["q"] = stats.false_discovery_control(d.p)
    print(save(d, "bulk_effects").round(4).to_string(index=False))


if __name__ == "__main__":
    run()
