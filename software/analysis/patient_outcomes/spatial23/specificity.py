"""Compartment dependence of the post hoc isotype contrast and matched lineage background."""

from evaluate import *


def run():
    load("isotype")
    contrasts = []
    cases = load("events").query('group=="disease"')
    background = {
        "C1Q": "Myeloid",
        "Residency": "T cell",
        "Fib. inflammation": "Fibroblast",
        "Plasma": "Plasma",
    }
    for (org, idx), z in cases.groupby(["organ", "record"]):
        keys = {frozenset([x.first, x.second]): x.excess for x in z.itertuples()}
        for a, b in combinations(background, 2):
            u = keys.get(frozenset([a, b]))
            v = keys.get(frozenset([background[a], background[b]]))
            if u is None or v is None:
                continue
            contrasts.append([org, idx, a, b, u, v, u - v])
    t = pd.DataFrame(
        contrasts, columns="organ record first second subset lineage difference".split()
    )
    summarize(t, ["organ", "first", "second"], "difference", False, "specificity")
    f = load("fov")
    extra = []
    for i, d in f[f.group == "disease"].groupby("record"):
        y = dict(np.load(Q / f"seg{i}.npz"))
        xy = y["xy"]
        ok = y["ok"]
        field = y["field"]
        near = np.zeros((len(ok), 60), np.int32)
        rel = np.zeros(len(ok))
        for fid in np.unique(field):
            ix = np.flatnonzero(field == fid)
            if len(ix) <= 60:
                continue
            ds, ii = cKDTree(xy[ix]).query(xy[ix], k=61)
            mask = ii != np.arange(len(ix))[:, None]
            mask[:, 60] = ~mask[:, :60].all(1)
            near[ix] = ix[ii[mask].reshape(-1, 60)]
            rad = ds[mask].reshape(-1, 60)[:, 23]
            rel[ix] = rad / np.median(rad)
        q = pd.read_pickle(X / "cosmx" / (d.dx.iloc[0] + "_" + ("abc"[i % 3]) + ".pkl"))
        np.testing.assert_array_equal(q[["CenterX_local_px", "CenterY_local_px"]].values, xy)
        w = np.flatnonzero(y["IgG"] | y["IgA"])
        x = y["IgG"][w].astype(float)
        a = near[w, :24]
        b = near[w, 24:]
        n1 = ok[a].sum(1)
        n2 = ok[b].sum(1)
        valid = (n1 >= 12) & (n2 >= 18)
        z = np.c_[design(field, q.n.values, rel, w), n1, n2]
        y["Epithelium"] = q.subset.eq("epi").values & ok
        y["IgG plasma"] = y["IgG"]
        y["IgA plasma"] = y["IgA"]

        def calc(k):
            return np.stack(
                [100 * y[k][e].sum(1) / np.maximum(n, 1) for e, n in [(a, n1), (b, n2)]], axis=1
            )

        for k in [
            "Fibroblast",
            "Fib. inflammation",
            "Inflam. fibroblasts",
            "Epithelium",
            "Plasma",
            "IgG plasma",
            "IgA plasma",
        ]:
            for tag, zz in [
                ("Base", z),
                ("Conditional", np.c_[z, calc("Plasma"), calc("Epithelium")]),
            ]:
                if tag == "Conditional" and k in [
                    "Plasma",
                    "Epithelium",
                    "IgG plasma",
                    "IgA plasma",
                ]:
                    continue
                h = np.c_[zz, x][valid]
                coef = np.linalg.lstsq(h, calc(k)[valid], rcond=None)[0][-1]
                extra.append([i, d.dx.iat[0], tag, k, valid.sum(), *coef, coef[0] - coef[1]])
    ex = pd.DataFrame(
        extra, columns="record dx model partner centers proximal outer difference".split()
    )
    ex.to_pickle(Q / "conditional.pkl")
    b = ex.melt(
        id_vars=["record", "partner", "model"],
        value_vars=["proximal", "outer", "difference"],
        var_name="region",
        value_name="shift",
    )
    summarize(b, ["model", "partner", "region"], "shift", False, "compartment")


if __name__ == "__main__":
    run()
