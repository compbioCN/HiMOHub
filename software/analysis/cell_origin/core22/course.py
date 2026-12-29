from gut import *
from scipy.special import logit


def trajectories():
    d = pd.read_pickle(Q / "measurements.pkl")[0]
    s = d.set_index(["who", "site", "week"])
    w = d.pivot(index=["who", "site"], columns="week", values="active").dropna().astype(int)
    assert len(w) == 152
    arms = s.sequence.unstack().loc[w.index]
    print("Arm crosswalk", pd.crosstab(arms[6], arms[22]).to_string())
    T = w[[0, 6, 22]].astype(str).agg("".join, axis=1)
    h = {k: s[k].unstack().loc[w.index] for k in names}
    all_means = []
    tests0 = []
    recur = []
    pool = []
    for track, g in w.groupby(T):
        for p, y in h.items():
            t = y.loc[g.index].groupby("who").mean()
            if len(t) < 4:
                continue
            for wk in [0, 6, 22]:
                all_means.append(
                    [track, p, wk, len(g), len(t), t[wk].mean(), t[wk].std() / np.sqrt(len(t))]
                )
            for a, b in [(0, 6), (6, 22), (0, 22)]:
                tests0.append([track, p, a, b, len(g), *tests(t[b] - t[a])])
    for label in ["All", "Exposed", "Colon"]:
        ix = w[6] == 0
        if label == "Exposed":
            ix &= arms[22] == "Ust_Ust"
        if label == "Colon":
            ix &= w.index.get_level_values(1) != "Terminal Ileum"
        for start in [0, 1]:
            t = w[ix & (w[0] == start)]
            z = t.groupby("who")[22].mean()
            pool.append(
                [label, start, len(t), len(z), t[22].sum(), np.sum(z > 0), z.mean(), z.sem()]
            )
    for focus in ["Newly clear", "All clear"]:
        t = w[(w[6] == 0) & ((w[0] == 1) if focus == "Newly clear" else True)]
        x = pd.DataFrame(index=t.index)
        x["ileum"] = (t.index.get_level_values(1) == "Terminal Ileum").astype(float)
        if focus == "All clear":
            x["initial"] = t[0].astype(float)
        x["maintenance"] = arms.loc[t.index, 22].str.endswith("Ust").astype(float)
        x["induction"] = arms.loc[t.index, 6].str.startswith("Ust").astype(float)
        print(focus, x.shape, x.mean().round(2).to_dict())
        for k in names:
            for adj in ["Basic", "Baseline"]:
                xx = sm.add_constant(x.copy())
                if adj == "Baseline":
                    xx["start"] = h[k].loc[t.index, 0]
                xx["test"] = h[k].loc[t.index, 6]
                assert np.linalg.matrix_rank(xx) == xx.shape[1]
                r = sm.WLS(t[22] * 100, xx, weights=1 / t.groupby("who")[0].transform("size")).fit(
                    cov_type="cluster",
                    cov_kwds={"groups": t.index.get_level_values("who")},
                    use_t=True,
                )
                recur.append(
                    [
                        focus,
                        k,
                        adj,
                        len(t),
                        t.index.get_level_values(0).nunique(),
                        int(t[22].sum()),
                        r.params.test,
                        *r.conf_int().loc["test"],
                        r.pvalues.test,
                    ]
                )
    out(all_means, "course", "path program week sites people mean se")
    m = out(tests0, "windows", "path program earlier later sites people beta lo hi p", ["path"])
    r = out(recur, "risk", "scope program model sites people events beta lo hi p", ["model"])
    print(m[m.path.isin(["100", "101"])].sort_values("p").head(7).round(3).to_string(index=False))
    print(r.sort_values("p").head(6).round(3).to_string(index=False))
    print(
        out(pool, "observed", "scope initial sites people involved any_involved rate se").to_string(
            index=False
        )
    )


if __name__ == "__main__":
    trajectories()
