"""Fixed radii for endothelial microenvironments in kidney Xenium."""

from fit import *


def calc():
    rows = []
    for file in sorted(Q.glob("graph*.pkl")):
        rec, f, xy, depth, region, a, N, r, dist, m, t = pd.read_pickle(file)
        if rec["organ"] != "Kidney":
            continue
        sets = ["T cells", "C1Q Mac", "Myeloid", "Fibroblasts", "Plasma", "B cells"]
        y = t[sets].values.astype(float)
        R = np.zeros((len(a), 3, len(sets)))
        L = np.zeros((len(a), 3))
        for fid in np.unique(f[a]):
            ix = np.flatnonzero((f == fid) & (depth > 0))
            j = np.flatnonzero(f[a] == fid)
            E = cKDTree(xy[a[j]]).sparse_distance_matrix(
                cKDTree(xy[ix]), 60, output_type="coo_matrix"
            )
            for i in range(3):
                hit = (E.data > i * 20) & (E.data <= (i + 1) * 20)
                M = sp.csr_matrix((np.ones(hit.sum()), (E.row[hit], E.col[hit])), shape=E.shape)
                L[j, i] = M.sum(1).A1
                R[j, i] = 100 * (M @ y[ix]) / np.maximum(1, L[j, i, None])
        keep = (L >= [4, 8, 8]).all(1)
        z = m.loc[keep].gt(0).astype(float)
        ok = z.sum().between(20, len(z) - 20)
        z = z.loc[:, ok]
        if not z.shape[1]:
            continue
        ln = np.log1p(depth[a[keep]])
        X = np.c_[
            np.ones(len(z)), encode(f[a[keep]]), encode(region[a[keep]]), ln, ln**2, np.log(L[keep])
        ]
        U = z.values - X @ np.linalg.lstsq(X, z.values, rcond=None)[0]
        b = (U / np.sum(U**2, axis=0)).T @ R[keep].reshape(len(U), -1)
        b = b.reshape(len(z.columns), 3, -1)
        for i, k in enumerate(z):
            for j, u in enumerate(sets):
                for band, x in zip(
                    ["0-20", "20-40", "40-60", "Gap"], [*b[i, :, j], b[i, 0, j] - b[i, 2, j]]
                ):
                    rows.append([rec["group"], rec["i"], k, u, band, len(z), z[k].sum(), x])
    pd.DataFrame(
        rows, columns="group idx marker partner band centers marked beta".split()
    ).to_pickle(Q / "radii.pkl")


def report():
    d = pd.read_pickle(Q / "radii.pkl")
    rows = []
    for k, v in d.groupby(["group", "marker", "partner", "band"]):
        if len(v) < 5:
            continue
        rows.append([*k, v.centers.sum(), int(v.marked.sum()), *test(v.beta)])
    x = save(
        pd.DataFrame(
            rows,
            columns="group marker partner band centers marked units higher beta lo hi p".split(),
        ),
        "radii",
        ["group", "band"],
    )
    print(
        x.query("band=='Gap' and group=='Disease'")
        .sort_values("p")
        .round(4)
        .head(8)
        .to_string(index=False)
    )


if __name__ == "__main__":
    calc()
    report()
