from common import *
from scipy.spatial import cKDTree
import scipy.sparse as sp


def residual(x, C):
    r = x - C @ np.linalg.lstsq(C, x, rcond=None)[0]
    return r / np.maximum(1e-10, r.std(0))


def skin():
    t = []
    ctx = []
    maps = []
    for path in sorted((Q / "skin").glob("*.npz")):
        obj = dict(np.load(path))
        meta = {k: str(obj[k]) for k in ["sec", "study", "donor", "group", "dx"]}
        if meta["group"] == "healthy":
            continue
        old = np.load(W / "space25/private/grids" / path.name)
        for k in ["row", "col", "donor", "umi", "group", "det"]:
            np.testing.assert_equal(old[k], obj[k])
        xy = 0.5 * np.c_[obj["col"], np.sqrt(3) * obj["row"]]
        N = len(xy)
        T = cKDTree(xy)
        E = T.sparse_distance_matrix(T, 3.01, output_type="coo_matrix")
        d = E.data

        def band(h):
            A = sp.csr_matrix((np.ones(h.sum()), (E.row[h], E.col[h])), shape=(N, N))
            cov = np.c_[A.sum(1).A1, np.log1p(A @ obj["umi"]), np.log1p(A @ obj["det"])]
            x = pd.DataFrame(
                np.log1p(1e4 * (A @ obj["counts"]) / np.maximum(1, (A @ obj["umi"])[:, None])),
                columns=obj["genes"],
            )
            x = pd.DataFrame(
                {
                    k: panel(x, v)
                    for k, v in (
                        M | {k: v for k, v in globals()["E"].items() if k != "Gland"}
                    ).items()
                }
            )
            assert x.notna().all().all()
            return x, cov

        x, a = band(d == 0)
        y, b = band((d > 0) & (d < 1.01))
        z, c = band((d > 2.5) & (d <= 3.01))
        use = (b[:, 0] >= 3) & (c[:, 0] >= 4)
        assert use.sum() >= 35
        ctx.append(dict(**meta, spots=N, centers=use.sum()))
        cov = np.c_[np.ones(N), a, b, c, x.Keratinocytes, y.Keratinocytes, z.Keratinocytes]
        centers = ["Defense", "S100 pair", "Other defense"]
        names = keys
        j = len(centers)
        l = len(names)
        Z = np.c_[x[centers], y[names], z[names]][use]
        n = (Z > 0).sum(0)
        maps.append((meta, x[centers + ["Skin KRT", "Keratinocytes"] + keys], xy))
        for model, X in [("Basic", cov), ("Adjusted", np.c_[cov, x["Skin KRT"]])]:
            S = residual(Z, X[use])
            R = np.arctanh(np.clip(S[:, :j].T @ S[:, j:] / len(S), -0.999999, 0.999999))
            for u, k in enumerate(centers):
                for h, partner in enumerate(names):
                    if min(n[[u, j + h, j + h + l]]) < 5:
                        continue
                    t.append(
                        dict(
                            **meta,
                            model=model,
                            center=k,
                            partner=partner,
                            Near=R[u, h],
                            Outer=R[u, h + l],
                            Local=R[u, h] - R[u, h + l],
                        )
                    )
    pd.to_pickle(maps, Q / "maps.pkl")
    pd.DataFrame(ctx).to_pickle(Q / "skin_scope.pkl")
    x = pd.DataFrame(t)
    x.to_pickle(Q / "skin_raw.pkl")
    return x


def aggregate():
    x = pd.read_pickle(Q / "skin_raw.pkl")
    ix = ["study", "donor", "center", "partner", "model"]
    bs = ["Near", "Outer", "Local"]
    g = x.groupby(ix + ["group"])[bs].mean().reset_index()
    d = (
        (
            g.query("group=='lesion'").set_index(ix)[bs]
            - g.query("group=='reference'").set_index(ix)[bs]
        )
        .dropna()
        .reset_index()
        .assign(group="paired")
    )
    z = pd.concat([g, d], ignore_index=True)
    z.to_pickle(Q / "skin_pairs.pkl")
    rows = []
    for study, f in [("All", z), *z.groupby("study")]:
        for (k, p, m, g), h in f.groupby(["center", "partner", "model", "group"]):
            if len(h) < 5:
                continue
            for b in bs:
                rows.append(
                    dict(
                        study=study, group=g, center=k, partner=p, model=m, band=b, **summary(h[b])
                    )
                )
    x = write(rows, "skin", ["study", "group", "model", "center", "band"])
    print(
        x.query('study=="All" and band=="Local" and center=="Defense" and model=="Basic"')
        .sort_values("p")
        .head(22)
        .round(4)
        .to_string(index=False)
    )


if __name__ == "__main__":
    skin()
    aggregate()
