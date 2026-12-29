from evaluate import *


def iso():
    f = load("fov")
    keys = [
        "Myeloid",
        "T cell",
        "Fibroblast",
        "C1Q",
        "Residency",
        "Fib. inflammation",
        "Inflam. fibroblasts",
    ]
    h = load("events")
    h = h[h.organ == "Colon"]
    v = []
    for k in keys:
        for iso in ["IgG", "IgA"]:
            z = h[((h["first"] == k) & (h.second == iso)) | ((h.second == k) & (h["first"] == iso))]
            for row in z.itertuples():
                v.append([row.record, row.group, k, iso, row.excess])
    t = (
        pd.DataFrame(v, columns="record group partner iso z".split())
        .pivot(index=["record", "group", "partner"], columns="iso", values="z")
        .reset_index()
    )
    t["Difference"] = t.IgG - t.IgA
    t.to_pickle(Q / "isotype.pkl")
    print(t[t.group == "disease"].groupby("partner")[["IgG", "IgA", "Difference"]].mean())
    u = summarize(t[t.group == "disease"], ["partner"], "Difference", False, "isotype")
    a = t[t.group == "disease"].copy()
    a["partner"] = a.partner.astype(str)
    for k, w in a.groupby("partner"):
        print(k, stats.wilcoxon(w.Difference).pvalue)
    extra = []
    for i, d in f.groupby("record"):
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
        # Within-field contrast on plasma centers. Adjust for central RNA count, neighborhood radius, and edge exposure.
        q = pd.read_pickle(X / "cosmx" / (d.dx.iloc[0] + "_" + ("abc"[i % 3]) + ".pkl"))
        np.testing.assert_array_equal(q[["CenterX_local_px", "CenterY_local_px"]].values, xy)
        w = np.flatnonzero(y["IgG"] | y["IgA"])
        x = y["IgG"][w].astype(float)
        a = near[w, :24]
        b = near[w, 24:]
        n1 = ok[a].sum(1)
        n2 = ok[b].sum(1)
        z = np.c_[design(field, q.n.values, rel, w), n1, n2, x]
        for k in keys:
            fr1 = 100 * y[k][a].sum(1) / np.maximum(n1, 1)
            fr2 = 100 * y[k][b].sum(1) / np.maximum(n2, 1)
            good = (n1 >= 12) & (n2 >= 18)
            coef = np.linalg.lstsq(z[good], np.c_[fr1, fr2, fr1 - fr2][good], rcond=None)[0][-1]
            extra.append([i, d.group.iat[0], k, good.sum(), *coef])
    ex = pd.DataFrame(
        extra, columns="record group partner centers proximal outer difference".split()
    )
    ex.to_pickle(Q / "plasma.pkl")
    b = ex[ex.group == "disease"].melt(
        id_vars=["record", "partner"],
        value_vars=["proximal", "outer", "difference"],
        var_name="region",
        value_name="shift",
    )
    summarize(b, ["partner", "region"], "shift", False, "plasma")


if __name__ == "__main__":
    iso()
