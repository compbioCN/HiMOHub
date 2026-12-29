from neighbors import *

source = pd.read_table(D / "ColonGenes.tsv").query('program=="Early"').gene.tolist()
rows = []
for f in sorted(C.glob("*.pkl")):
    z = pd.read_pickle(f)
    types = identify(z)
    pos = z[["CenterX_local_px", "CenterY_local_px"]].values
    graph = []
    for fov, ix in z.groupby("fov").indices.items():
        dist, ind = cKDTree(pos[ix]).query(pos[ix], k=41)
        i = np.repeat(ix, 9)
        j = ix[ind[:, :9].flatten()]
        mask = (i != j) & (dist[:, :9].flatten() > 0)
        graph.append(np.c_[i[mask], j[mask]])
    e = np.unique(np.sort(np.concatenate(graph), axis=1), axis=0)
    i, j = e.T
    sel = (types[i] == 0) & (types[j] == 1)
    rev = (types[i] == 1) & (types[j] == 0)
    a, b = np.r_[i[sel], j[rev]], np.r_[j[sel], i[rev]]
    S = np.log1p(z[source].values * 1.0e4 / z.n.values[:, None])
    for lineage in [0, 1]:
        ix = np.flatnonzero(types == lineage)
        u = z.loc[ix]
        K = np.c_[
            np.ones(len(ix)),
            np.log(u.n.values),
            np.log(u.Area.values),
            pd.get_dummies(u.SingleR2, drop_first=True, dtype=float).values,
            pd.get_dummies(u.fov, drop_first=True, dtype=float).values,
        ]
        S[ix] -= K @ (np.linalg.pinv(K) @ S[ix])
    for l, first, other in [("MNP", a, b), ("T", b, a)]:
        for t, g in enumerate(source):
            x = S[first, t]
            y = S[other, (1 - t % 2) :: 2].mean(axis=1)
            if np.std(x) < 1e-9 or np.std(y) < 1e-9:
                continue
            rows.append(
                dict(specimen=f.stem, lineage=l, gene=g, edges=len(a), r=np.corrcoef(x, y)[0, 1])
            )
y = pd.DataFrame(rows)
table(y, "gene_pairs")
m = pd.DataFrame(
    [
        dict(lineage=l, gene=k, **summary(v.r))
        for (l, k), v in y.groupby(["lineage", "gene"])
        if len(v) >= 5
    ]
)
m["q"] = st.false_discovery_control(m.p)
table(m, "GeneTests")
print(m.sort_values("q").round(5).head(13).to_string(index=False))
