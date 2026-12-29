from design import *

x = pd.read_table("tx_pairs_private.tsv", dtype={"diagnosis_code": str})
a = x[x.status.str.startswith("Inflamed to")].copy()
assert len(a) == 53
m = pd.get_dummies(a.site, prefix="seg", dtype=float)
u = (
    pd.concat([a, m], axis=1)
    .groupby(["donor", "diagnosis_code"])
    .mean(numeric_only=True)
    .reset_index()
)
z = pd.read_table("resolution_private.tsv", dtype={"diagnosis_code": str})
assert list(u.donor) == list(z.donor)
out = []
for f in ["rTreg", "balance", "rMAIT"]:
    for extra in ["none", "ileum", "all"]:
        X = np.column_stack(
            [np.ones(len(z)), z.fraction, z.diagnosis_code.eq("02.02"), z[f + "_pre"]]
        )
        if extra != "none":
            X = np.column_stack(
                [X, u[list(m.columns)[1:] if extra == "all" else ["seg_Terminal_Ileum"]].values]
            )
        assert np.linalg.matrix_rank(X) == X.shape[1]
        y = z[f].values
        P = np.linalg.pinv(X)
        b = P @ y
        residual = y - X @ b
        se = np.sqrt(np.sum((P[1] * residual / (1 - (X * P.T).sum(axis=1))) ** 2))
        df = len(z) - X.shape[1]
        h = stats.t.ppf(0.975, df) * se
        out.append(
            dict(
                metric=f,
                adjust_for=extra,
                n=len(z),
                delta=b[1],
                lo=b[1] - h,
                hi=b[1] + h,
                p=stats.t.sf(abs(b[1] / se), df) * 2,
            )
        )
r = pd.DataFrame(out)
r["q"] = r.groupby("adjust_for").p.transform(lambda v: stats.false_discovery_control(v.values))
print(r.round(4))
write(r, D / "tx_context.tsv")
