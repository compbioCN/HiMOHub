"""External projection with fixed loadings collapsed over the two source lineages."""

from model import *

L = pd.read_table("loadings.tsv")
V = L[axes].values


def proxy(Y, j):
    vals = [score(Y, f, j) for _, f in items]
    if any(x is None for x in vals):
        return None
    return np.column_stack(vals)


m, U = npz("bulk")
v = []
series = []
qc = []
for block, x in m.groupby("block"):
    z = x.iloc[0].to_dict()
    n = len(x)
    A, B, C = [proxy(U.loc[x.index], j) for j in [0, 1, 2]]
    qc.append(dict(**z, n=n, included=(A is not None and B is not None and C is not None)))
    if A is None or B is None or C is None:
        continue
    a, b, c = [zscore(y) @ V for y in (A, B, C)]
    for j, axis in enumerate(axes):
        v.append(
            dict(
                **z,
                n=n,
                axis=axis,
                **{k: t for k, t in rtest(b[:, j], c[:, j], z["df"] - 1).items() if k != "df"},
            )
        )
    for i, (aa, bb, cc) in enumerate(zip(a, b, c)):
        series.append(
            dict(
                block=block,
                unit_index=i,
                **dict(zip(axes, aa)),
                **dict(zip([t + "_A" for t in axes], bb)),
                **dict(zip([t + "_B" for t in axes], cc)),
            )
        )
tab(qc, "bulk_scope")
v = tab(adjust(v), "bulk_signal")
tab(series, "bulk_projection")
print(
    "bulk",
    v.groupby("axis").agg(
        {
            "block": "size",
            "disease_id": "nunique",
            "n": "sum",
            "r": "median",
            "q": lambda t: (t < 0.05).sum(),
        }
    ),
)
print(v.groupby(["axis", "assay"]).r.median())
# Fixed loadings on centered and scaled mucosal expression scores. Adjust within disease.
m = pd.read_table("mucosa_meta.tsv")
Y = pd.read_table("mucosa_expression.tsv")
S = pd.read_table("mucosa_serum.tsv")
A = proxy(Y, 0)
w = []
pts = []
for dx, x in m.groupby("dx"):
    D = x[["age", "female", "ileal", "resected", "Berlin", "PTPRC", "EPCAM", "CD68"]].copy()
    D["const"] = 1.0
    outcomes = {"Histology": x.pathology, "Serum IPSS": x.IPSS}
    outcomes.update({f"Serum {g}": S.loc[x.index, g] for g in S})
    for target, y in outcomes.items():
        keep = y.dropna().index
        if len(keep) < 0.8 * len(x):
            continue
        D1 = D.loc[keep].copy()
        if target == "Histology":
            D1["IPSS"] = x.IPSS.loc[keep]
        else:
            D1["hist"] = x.pathology.loc[keep]
        df = len(keep) - np.linalg.matrix_rank(D1) - 1
        # Standardize within disease, apply SLE weights, and residualize both variables.
        Z = zscore(A[x.index]) @ V
        scores = zscore(residual(D1.values, Z[x.index.get_indexer(keep)]))
        W = zscore(residual(D1.values, y.loc[keep].values))
        for j, axis in enumerate(axes):
            w.append(
                dict(dx=dx, axis=axis, target=target, n=len(keep), **rtest(scores[:, j], W, df))
            )
        for i, a, b in zip(keep, scores, W):
            pts.append(dict(index_visit=i, dx=dx, target=target, value=b, **dict(zip(axes, a))))
tab(pts, "mucosa_values")
w = tab(adjust(w), "mucosa_tests")
a = w[w.dx == "CD"].merge(w[w.dx == "UC"], on=["axis", "target"], suffixes=["_CD", "_UC"])
a["p"] = np.where(a.r_CD * a.r_UC > 0, np.maximum(a.p_CD, a.p_UC), 1)
a = tab(adjust(a.sort_values("p")), "mucosa_joint")
print("Serum and histology", a.shape)
print(
    pd.concat([a.head(6), a[a.target.isin(["Histology", "Serum IPSS"])]])
    .drop_duplicates()[["target", "axis", "n_CD", "n_UC", "r_CD", "r_UC", "p", "q"]]
    .round(6)
    .to_string(index=False)
)
print(w.nsmallest(10, "q").round(5).to_string(index=False))
# Pooled evidence for an average partial correlation, distinct from the same-direction conjunction.
for k in ["CD", "UC"]:
    a["fz_" + k] = np.arctanh(a["r_" + k])
    a["w_" + k] = a["df_" + k] - 1
a["w"] = a.w_CD + a.w_UC
a["z"] = (a.w_CD * a.fz_CD + a.w_UC * a.fz_UC) / a.w
a["r"] = np.tanh(a.z)
a["lo"] = np.tanh(a.z - 1.96 / np.sqrt(a.w))
a["hi"] = np.tanh(a.z + 1.96 / np.sqrt(a.w))
a["p"] = 2 * stats.norm.sf(abs(a.z) * np.sqrt(a.w))
a["p_het"] = 2 * stats.norm.sf(abs(a.fz_CD - a.fz_UC) / np.sqrt(1 / a.w_CD + 1 / a.w_UC))
a["q_het"] = stats.false_discovery_control(a.p_het)
a = tab(adjust(a.sort_values("p")), "mucosa_average")
print(
    a.nsmallest(12, "q")[["target", "axis", "r_CD", "r_UC", "r", "lo", "hi", "p", "q"]]
    .round(6)
    .to_string(index=False)
)
# Separate information carried by the entire score from information in IFN alone.
extras = []
for dx, x in m.groupby("dx"):
    Z = zscore(A[x.index]) @ V
    for match in ["Histology", "Serum IPSS"]:
        D = x[["age", "female", "ileal", "resected", "Berlin", "PTPRC", "EPCAM", "CD68"]].copy()
        D["const"] = 1.0
        D["paired"] = x.IPSS if match == "Histology" else x.pathology
        Y = x.pathology if match == "Histology" else x.IPSS
        for var, control, target in [
            ("IFN alone", None, A[x.index, 0]),
            ("IFN + cycle", None, Z[:, 0]),
            ("IFN + cycle given IFN", A[x.index, 0], Z[:, 0]),
            ("IFN given IFN + cycle", Z[:, 0], A[x.index, 0]),
        ]:
            M = D.copy()
            if control is not None:
                M["score"] = control
            extras.append(
                dict(
                    dx=dx,
                    target=match,
                    variable=var,
                    n=len(x),
                    **rtest(
                        residual(M.values, Y.values),
                        residual(M.values, target),
                        len(x) - np.linalg.matrix_rank(M) - 1,
                    ),
                )
            )
e = tab(adjust(extras), "mucosa_increment")
print(e.round(4).to_string(index=False))
# Residual coordinates of the incremental test.
points = []
for dx, x in m.groupby("dx"):
    Z = zscore(A[x.index]) @ V
    D = x[
        ["age", "female", "ileal", "resected", "Berlin", "PTPRC", "EPCAM", "CD68", "pathology"]
    ].copy()
    D["const"] = 1.0
    D["IFN"] = A[x.index, 0]
    for v, w in zip(zscore(residual(D.values, Z[:, 0])), zscore(residual(D.values, x.IPSS.values))):
        points.append(dict(dx=dx, adjusted_axis=v, adjusted_IPSS=w))
tab(points, "mucosa_IPSS")
