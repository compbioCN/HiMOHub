"""Endothelial and adhesion neighborhoods across spatial capture studies."""

from sources import *
from scipy.spatial import cKDTree

anchors = ["Endothelium", "Adhesion", "Chemokine", "CCL2", "CXCL12"]
partners = [
    "T cells",
    "Myeloid",
    "Plasma",
    "B cells",
    "Fibroblasts",
    "C1Q",
    "Effector",
    "Residency",
    "S100",
    "IgG",
    "IgA",
    "Integrin",
]


def calc():
    rows = []
    cnt = []
    for p in sorted(Grid.glob("*.npz")):
        o = dict(np.load(p, allow_pickle=False))
        m = {k: str(o[k]) for k in ["src", "study", "group", "donor", "sec"]}
        xy = 0.5 * np.c_[o["col"], np.sqrt(3) * o["row"]]
        T = cKDTree(xy)
        e = T.sparse_distance_matrix(T, 3.01, output_type="coo_matrix")
        II, JJ, d = e.row, e.col, e.data

        def get(t):
            A = sp.csr_matrix((np.ones(t.sum()), (II[t], JJ[t])), shape=(len(xy), len(xy)))
            ct = A @ o["counts"]
            n = A.sum(1).A1
            um = A @ o["umi"]
            r = A @ o["det"]
            X = np.log1p(1e4 * ct / np.maximum(1, um[:, None]))
            Y = pd.DataFrame(
                {
                    k: X[
                        :,
                        [
                            list(o["genes"]).index(g)
                            for g in v
                            if g not in {"IGHG2", "IGHG4", "ITGAE", "KRT18"}
                        ],
                    ].mean(1)
                    for k, v in G.items()
                    if k in anchors + partners + ["Epithelial"]
                }
            )
            assert np.isfinite(Y.values).all()
            return Y, n, np.c_[n, np.log1p(um), np.log1p(r)]

        x, nx, ax = get(d == 0)
        y, ny, ay = get((d > 0) & (d <= 1.01))
        w, nw, aw = get((d >= 2.5) & (d <= 3.01))
        ok = (ny >= 3) & (nw >= 4)
        if ok.sum() < 35:
            continue
        cnt.append(dict(**m, eligible=ok.sum(), spots=len(ok)))
        nuis = np.c_[np.ones(len(x)), ax, ay, aw, x.Epithelial, y.Epithelial, w.Epithelial]
        for group in [anchors[:1], anchors[1:]]:
            X = nuis[ok] if group == anchors[:1] else np.c_[nuis, x.Endothelium][ok]
            Y = np.c_[x[group], y[partners], w[partners]][ok]
            val = (Y > 0).sum(0)
            S = Y - X @ np.linalg.lstsq(X, Y, rcond=None)[0]
            sd = S.std(0)
            S /= np.maximum(sd, 1e-9)
            for i, a in enumerate(group):
                for j, v in enumerate(partners, start=len(group)):
                    k = j + len(partners)
                    if min(val[[i, j, k]]) < 5 or min(sd[[i, j, k]]) < 1e-8:
                        continue
                    u, b = np.arctanh(np.clip(S[:, i] @ S[:, [j, k]] / len(S), -0.999999, 0.999999))
                    rows.append(dict(**m, anchor=a, partner=v, Adjacent=u, Outer=b, Gap=u - b))
    pd.DataFrame(cnt).to_pickle(Q / "grid_scope.pkl")
    pd.DataFrame(rows).to_pickle(Q / "grid_beta.pkl")


def collect():
    z = pd.read_pickle(Q / "grid_beta.pkl")
    s = pd.read_pickle(Q / "grid_scope.pkl")
    keys = ["study", "src", "group"]
    save(
        s.groupby(keys)
        .agg(
            sections=("sec", "size"),
            units=("donor", "nunique"),
            spots=("spots", "sum"),
            centers=("eligible", "sum"),
        )
        .reset_index(),
        "grids",
    )
    bands = ["Adjacent", "Outer", "Gap"]
    idx = keys + ["anchor", "partner", "donor"]
    g = z.groupby(idx)[bands].mean().reset_index()
    p = (
        g[g.group.eq("lesion")]
        .drop(columns="group")
        .set_index([v for v in idx if v != "group"])[bands]
    )
    q = (
        g[g.group.eq("reference")]
        .drop(columns="group")
        .set_index([v for v in idx if v != "group"])[bands]
    )
    d = (p - q).dropna().reset_index().assign(group="paired")
    pool = d.copy().assign(src="Skin combined", study="GSE206391 + GSE202011")
    x = pd.concat([g, d, pool], ignore_index=True)
    x.to_pickle(Q / "grid_means.pkl")
    desc = keys + ["anchor", "partner"]
    res = []
    for k, b in x.groupby(desc):
        if len(b) < 5:
            continue
        for h in bands:
            res.append([*k, h, *test(b[h])])
    y = pd.DataFrame(res, columns=desc + "band units higher beta lo hi p".split())
    y["analysis"] = np.select(
        [y.src.eq("Skin combined"), y.group.eq("paired"), y.group.isin(["lesion", "disease"])],
        ["Paired pooled", "Paired", "Disease"],
        default="Reference",
    )
    y = save(y, "regions", ["band", "analysis"])
    print(
        y.query('band=="Gap" and q<.05').sort_values("p").head(12).round(4).to_string(index=False)
    )
    print(
        y.query('group=="paired" and src=="Skin combined"')
        .sort_values("p")
        .head(8)
        .round(4)
        .to_string(index=False)
    )


if __name__ == "__main__":
    calc()
    collect()
