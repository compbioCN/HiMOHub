from analyses import *
from skin import comp


def transfer():
    t = read(data / "ibdome_scores.tsv").query("index_visit")
    rows = []
    pts = []
    blocks = []
    programs = read(data / "ibdome_shared.tsv").feature.to_list() + ["tissue_score", "E_DUOX"]
    for dx, g0 in t.groupby("dx"):
        g = g0.reset_index(drop=True)
        y = g.pathology.values

        def pred(keys):
            vals = np.zeros(len(g))
            for c in g.center.unique():
                a = g.center.ne(c)
                b = ~a
                X = g[keys]
                X = (X - X[a].mean()) / X[a].std().replace(0, np.nan)
                X = sm.add_constant(X.dropna(axis=1), has_constant="add")
                m = sm.OLS(y[a], X[a]).fit()
                vals[b] = m.predict(X[b])
            return vals

        for model, add in [("IPSS", []), ("Epi29", ["tissue_score"])]:
            keys = ["age", "female", "ileal", "resected", "IPSS"] + add
            ref = pred(keys)
            for k in programs:
                if k in keys:
                    continue
                u = pred(keys + [k])
                err = np.abs(ref - y) - np.abs(u - y)
                rows.append(
                    [
                        dx,
                        model,
                        k,
                        names.get(k, ("Epi29" if k == "tissue_score" else "DUOX")),
                        len(y),
                        np.abs(ref - y).mean(),
                        np.abs(u - y).mean(),
                        *comp(err),
                    ]
                )
                pts.extend(
                    [
                        [dx, model, k, c, i, a, b, d]
                        for i, (c, a, b, d) in enumerate(zip(g.center, y, ref, u))
                    ]
                )
                blocks.extend(
                    [
                        [dx, model, k, c, len(e), *comp(e)]
                        for c in g.center.unique()
                        for e in [err[g.center.eq(c)]]
                    ]
                )
    s = pd.DataFrame(rows, columns="dx model program lead n base full gain lo hi p".split())
    s["q"] = fdr(s.p)
    print(s.query("q<.05").sort_values("q").round(3).to_string())
    save(s, "transfer")
    save(
        pd.DataFrame(pts, columns="dx model program center row pathology base full".split()),
        "transfer_predictions",
    )
    save(
        pd.DataFrame(blocks, columns="dx model program center n gain lo hi p".split()),
        "transfer_centers",
    )


def pair():
    u = read(data / "ibdome_scores.tsv")
    k = rd("all_sites")[["person", "day", "site_idx"]]
    u = u.merge(k, on="site_idx", validate="1:1")
    programs = read(data / "ibdome_shared.tsv").feature.to_list() + ["tissue_score", "E_DUOX"]
    v = rd("pairs")
    rows = []
    raw = []
    for dx, g in v.groupby("dx"):
        d = u[u.dx == dx].merge(g[["person", "day"]], on=["person", "day"])
        # reproduce same site choice as in analyze_ibd.py
        d = (
            d[d.region.isin(["ileum", "colorectum"])]
            .sort_values(["day", "resected", "tissue"])
            .drop_duplicates(["day", "region"])
        )
        A, B = [d[d.region.eq(q)].set_index("day").reindex(g.day) for q in ["colorectum", "ileum"]]
        print("matches", np.allclose(A.pathology - B.pathology, g.pathology.values))
        if not np.allclose(A.pathology - B.pathology, g.pathology.values):
            continue
        for key in programs:
            delta = A[key].values - B[key].values
            raw.extend([[dx, key, i, a, b] for i, (a, b) in enumerate(zip(g.pathology, delta))])
            rows.append([dx, key, len(g), *ss.spearmanr(delta, g.pathology)])
    if not rows:
        return
    x = pd.DataFrame(rows, columns="dx program n rho p".split())
    x["q"] = fdr(x.p)
    print(x.sort_values("q").head(6))
    save(x, "paired_sites")
    save(pd.DataFrame(raw, columns="dx program row d_hist d_score".split()), "paired_points")


if __name__ == "__main__":
    transfer()
    pair()
