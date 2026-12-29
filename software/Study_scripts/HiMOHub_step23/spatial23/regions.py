from segments import *
from scipy.spatial import cKDTree
from scipy import stats

fixed = [
    "IgG",
    "IgA",
    "C1Q",
    "Residency",
    "Fib. inflammation",
    "Plasma",
    "Myeloid",
    "T cell",
    "Fibroblast",
]
markers = {k: [g for g in v if g not in ["IGHG2", "IGHG4", "ITGAE"]] for k, v in programs.items()}
Z = ["B cell", "Myeloid", "T cell", "Fibroblast", "Epithelial", "Endothelial", "Plasma"]


def calc():
    s = []
    cnt = []
    for p in sorted(Q.glob("*.npz")):
        o = dict(np.load(p))
        if "src" not in o:
            continue
        m = {k: str(o[k]) for k in ["src", "study", "dx", "group", "donor", "sec"]}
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
                    k: X[:, [list(o["genes"]).index(g) for g in v]].mean(1)
                    for k, v in markers.items()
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
        loc = dict(**m, eligible=ok.sum(), spots=len(ok))
        cnt.append(loc)
        for cat, names, covars in [
            ("Signature", fixed[:5], Z),
            ("Lineage", fixed[5:], Z[:1] + Z[4:6]),
        ]:
            for band, other, cov in [("Near", y, ay), ("Outer", w, aw)]:
                cond = np.c_[np.ones(len(x)), ax, cov, x[covars], other[covars]][ok]
                scores = resid(np.c_[x[names], other[names]][ok], cond)
                for i, j in combinations(range(len(names)), 2):
                    k, l = names[i], names[j]
                    if (
                        min(
                            (x.loc[ok, k] > 0).sum(),
                            (x.loc[ok, l] > 0).sum(),
                            (other.loc[ok, k] > 0).sum(),
                            (other.loc[ok, l] > 0).sum(),
                        )
                        < 5
                    ):
                        continue
                    if min(scores[:, [i, j, i + len(names), j + len(names)]].std(0)) < 0.9:
                        continue
                    r = np.mean(
                        [
                            scores[:, i] * scores[:, j + len(names)],
                            scores[:, j] * scores[:, i + len(names)],
                        ]
                    )
                    s.append(
                        dict(
                            **m,
                            level=cat,
                            band=band,
                            first=k,
                            second=l,
                            r=r,
                            z=np.arctanh(np.clip(r, -0.999999, 0.999999)),
                        )
                    )
    pd.DataFrame(cnt).to_pickle(Q / "grid_meta.pkl")
    pd.DataFrame(s).to_pickle(Q / "grid_effects.pkl")


if __name__ == "__main__":
    calc()
