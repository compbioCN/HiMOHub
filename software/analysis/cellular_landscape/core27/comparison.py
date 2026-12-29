from atlas import *
from itertools import combinations


def stats2(y, x):
    v1 = np.var(y, axis=0, ddof=1) / len(y)
    v0 = np.var(x, axis=0, ddof=1) / len(x)
    se = np.sqrt(v1 + v0)
    se = np.where(se > 0, se, np.nan)
    df = se**4 / (v1 * v1 / (len(y) - 1) + v0 * v0 / (len(x) - 1))
    delta = np.mean(y, axis=0) - np.mean(x, axis=0)
    r = stats.t.ppf(0.975, df) * se
    return delta, delta - r, delta + r, 2 * stats.t.sf(abs(delta / se), df)


def adjust(d, group):
    d = d.copy()
    d["p"] = d.p.fillna(1)
    d["q"] = d.groupby(group).p.transform(stats.false_discovery_control)
    return d


def calc():
    h, a, b = pd.read_pickle(P / "blocks.pkl")
    alltest = []
    per = []
    pools = {}
    for t1, t2 in [
        ("Epithelial", "MonoMac"),
        ("Epithelial", "Fibroblast"),
        ("Fibroblast", "MonoMac"),
        ("Endothelial", "MonoMac"),
        ("T", "MonoMac"),
    ]:
        pair = t1 + " vs " + t2
        hs = h.reset_index().set_index(["organ", "block"])
        v, w = [hs.query("lineage==@c and count>=100") for c in [t1, t2]]
        z = v.index.intersection(w.index)
        v = v.loc[z]
        w = w.loc[z]
        # restrict to units covering the family in both populations
        a0, b0, a1, b1 = a[v["index"]], b[v["index"]], a[w["index"]], b[w["index"]]
        valid = (b0 >= 100) & (b1 >= 100)
        for case, ok in [
            ("Held out", ~v.in_NMF & ~v.in_previous),
            ("All", np.ones(len(v), bool)),
            ("Discovery", v.in_NMF | v.in_previous),
        ]:
            for model in ["Equal", "Sampled"]:
                den0, den1 = [(np.maximum(i, 1) if model == "Equal" else 1) for i in [b0, b1]]
                u = a0 / den0
                den = u + a1 / den1
                ratios = np.divide(u, den, out=np.full_like(u, np.nan), where=(den > 0) & valid)
                if case == "All":
                    for i, (org, blk) in enumerate(z):
                        per.append(
                            [
                                pair,
                                org,
                                v.iloc[i].projects,
                                model,
                                v.iloc[i].in_NMF,
                                v.iloc[i].in_previous,
                                v.iloc[i]["count"],
                                w.iloc[i]["count"],
                                *ratios[i],
                            ]
                        )
                sel = np.flatnonzero(ok)
                r = pd.DataFrame(ratios[sel], index=z[sel], columns=names)
                pools[case, model, pair] = r
                for g0, g1 in [
                    ("Gut", "Skin"),
                    ("Gut", "Lung"),
                    ("Lung", "Skin"),
                    ("Gut", "Gingiva"),
                    ("Gut", "Nose"),
                    ("Skin", "Gingiva"),
                    ("Skin", "Nose"),
                ]:
                    sets = [r.loc[r.index.get_level_values(0) == g].droplevel(0) for g in [g0, g1]]
                    shared = sets[0].index.intersection(sets[1].index)
                    x, y = [q.drop(shared) for q in sets]
                    if min(len(x), len(y)) < 3:
                        continue
                    for k in names:
                        l = x[k].dropna().to_numpy()
                        r0 = y[k].dropna().to_numpy()
                        if min(len(l), len(r0)) < 3:
                            continue
                        d = stats2(r0, l)
                        alltest.append(
                            [
                                pair,
                                case,
                                model,
                                g0,
                                g1,
                                k,
                                len(l),
                                len(r0),
                                l.mean(),
                                r0.mean(),
                                np.median(l),
                                np.median(r0),
                                sum(l > 0.5),
                                sum(r0 > 0.5),
                                *d,
                            ]
                        )
    out = pd.DataFrame(
        alltest,
        columns="pair split model first second program n1 n2 mean1 mean2 median1 median2 wins1 wins2 beta lo hi p".split(),
    )
    out = adjust(out, ["split", "model"])
    out["q_panel"] = out.groupby(["pair", "split", "model", "first", "second"]).p.transform(
        stats.false_discovery_control
    )
    save(out, "contrasts")
    save(
        pd.DataFrame(
            per,
            columns=["pair", "organ", "projects", "model", "in_nmf", "prior", "cells1", "cells2"]
            + names,
        ),
        "studies",
    )
    pd.to_pickle(pools, P / "pools.pkl")
    a = out.query('split=="Held out" and model=="Equal" and q<0.05')
    print(len(a), "hits")
    k = a[(a.median1 - 0.5) * (a.median2 - 0.5) < 0].sort_values("q")
    print(
        k[["pair", "first", "second", "program", "n1", "n2", "mean1", "mean2", "q"]]
        .round(5)
        .head(22)
        .to_string(index=False)
    )
    print(
        out.query(
            'split=="Held out" and model=="Equal" and pair=="Epithelial vs MonoMac" and first=="Gut" and second=="Skin"'
        )
        .sort_values("q")
        .iloc[:12, [5, 6, 7, 8, 9, 10, 11, 14, 18, 19]]
        .round(5)
        .to_string(index=False)
    )


if __name__ == "__main__":
    calc()
