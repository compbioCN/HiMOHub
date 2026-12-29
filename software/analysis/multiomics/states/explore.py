from basis import *

U = pd.read_table(V / "mucosa_expression.tsv")
S = pd.read_table(V / "mucosa_serum.tsv")
m = pd.read_table(V / "mucosa_meta.tsv")
W = U.reindex(columns=g["IFN"] + g["S100"])
print(W.columns[W.isna().all()])
print(U.columns[U.isna().any()])
G = {
    k: [v for v in d if v not in ["CXCL9", "S100A12", "CXCL11", "CXCL10", "CXCL8"]]
    for k, d in g.items()
}


def scores(U, G):
    X = U.reindex(columns=sum(G.values(), [])).dropna(axis=1)
    return np.column_stack([X[X.columns.intersection(x)].mean(1) for x in G.values()])


out = []
for dx, d in m.groupby("dx"):
    D = mat(d, ["age", "female", "ileal", "resected", "Berlin", "PTPRC", "EPCAM", "CD68"])
    r = d.index
    J = z(res(D, scores(U.loc[r], G)))
    B = z(J[:, 0] - J[:, 1])
    T = z(J[:, 0] + J[:, 1])
    print(dx, np.corrcoef(J.T))
    Vals = S.loc[r].copy()
    Vals["IPSS"] = d.IPSS
    Vals["Histology"] = d.pathology
    for key, col in Vals.items():
        valid = col.notna().values
        w = col.values[valid]
        if valid.mean() < 0.8:
            continue
        for feat, val, ctrl in [
            ("Balance", B, T),
            ("Sum", T, B),
            ("IFN", J[:, 0], J[:, 1]),
            ("S100", J[:, 1], J[:, 0]),
        ]:
            D0 = np.column_stack([D, ctrl, d.pathology if key != "Histology" else d.IPSS])[valid]
            out.append(
                dict(
                    target=key,
                    dx=dx,
                    feat=feat,
                    **corr(
                        res(D0, val[valid]), res(D0, w), valid.sum() - np.linalg.matrix_rank(D0) - 1
                    ),
                )
            )
d = pd.DataFrame(out)
a = []
for (k, j), M in d.groupby(["target", "feat"]):
    if len(M) < 2:
        continue
    a.append(dict(key=k, feat=j, cd=M.r.iloc[0], uc=M.r.iloc[1], **combine(M)))
x = bh(pd.DataFrame(a))
print(x[x.q < 0.1].sort_values("p").round(5).to_string(index=False))
print(x.query('feat=="Balance"').sort_values("p").head(10).round(4).to_string(index=False))
