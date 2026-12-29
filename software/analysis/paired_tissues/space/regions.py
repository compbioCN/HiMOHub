"""Independent regional extension. No cell identities are assigned to Visium spots."""

from niche import *


def region():
    scope = []
    act = []
    geo = []
    for f in sorted((V / "intermediate").glob("*.npz")):
        o = dict(np.load(f))
        meta = {k: str(o[k]) for k in ["src", "study", "group", "dx", "donor", "sec"]}
        if meta["src"] not in ("Gland", "Skin I", "Skin II", "Lung"):
            continue
        xy = np.c_[o["col"], np.sqrt(3) * o["row"]] * 0.5
        G = cKDTree(xy).sparse_distance_matrix(cKDTree(xy), 1.01, output_type="coo_matrix").tocsr()
        G.data[:] = 1
        assert np.all(G.diagonal() == 1)
        n = len(xy)
        umi = G @ o["umi"]
        det = G @ o["det"]
        nbr = G.sum(1).A1
        z = pd.DataFrame(np.log1p((G @ o["counts"]) * 1e4 / umi[:, None]), columns=o["genes"])
        depth = np.c_[np.ones(n), np.log(umi), np.log(det), nbr]

        def score(s):
            v = z[s.split()].dropna(axis=1)
            return (
                v.mean(axis=1).values if v.shape[1] >= 0.75 * len(s.split()) else np.full(n, np.nan)
            )

        vals = np.column_stack([score(g) for g in list(markers.values()) + list(P.values())])
        good = nbr >= 4
        prox = vals[:, :4]
        valid = np.isfinite(prox).all() and ((prox[good] > 0).sum(0) >= 10).all()
        scope.append(dict(**meta, spots=n, eligible=good.sum(), complete=valid))
        if not valid:
            continue
        scales = fitres(vals[good], depth[good])
        tt = np.quantile(scales[:, :4], [0.5, 0.25], axis=0)
        m, t, e, fb = ((scales[:, :4] >= np.r_[tt[0, :2], tt[1, 2:]]) & (prox[good] > 0)).T
        ef = e & fb
        a = m & t & ef
        b = ~m & ~t & ef
        if min(a.sum(), b.sum()) < 5:
            continue
        obs = a.sum()
        exp = m[ef].mean() * t[ef].sum()
        geo.append(
            dict(
                **meta,
                n=ef.sum(),
                n_joint=obs,
                n_ref=b.sum(),
                expected=exp,
                log2oe=np.log2((obs + 0.5) / (exp + 0.5)),
            )
        )
        for k, key in enumerate(P):
            y = scales[:, k + 4]
            if np.isfinite(y).all():
                act.append(
                    dict(
                        **meta,
                        signal=key,
                        n_joint=obs,
                        n_ref=b.sum(),
                        effect=y[a].mean() - y[b].mean(),
                    )
                )
        np.savez_compressed(
            I / ("zone" + f.stem + ".npz"), xy=xy[good], joint=a, ref=b, scores=scales
        )
    save(pd.DataFrame(scope), "spot_scope")
    save(pd.DataFrame(geo), "spot_geometry")
    save(pd.DataFrame(act), "spot_activity")


if __name__ == "__main__":
    region()
