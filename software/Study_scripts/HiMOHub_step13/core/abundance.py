from info import *
from scipy.stats import rankdata, t, false_discovery_control
from itertools import combinations

st = read(P / "all_sample_strata.tsv.gz")
z = read(P / "composition_cluster.tsv.gz").set_index("uid")
assert st.n.sum() == 23031807 and (z.sum(1) == st.set_index("uid").n).all()
st = st[
    (st.role == "donor_count")
    & st.reference_class.isin(["control", "case"])
    & st.donor.ne("")
    & (st.n >= 250)
]
st = st.sort_values(["n", "uid"], ascending=[False, True]).drop_duplicates(
    ["block", "project", "modality", "tissue", "donor"]
)
res = []
for (source, study, tech, site), w in st.groupby(["block", "project", "modality", "tissue"]):
    if len(w) < 20:
        continue
    Z = z.loc[w.uid]
    g = Z.T.groupby(Z.columns.str.split(".", regex=False).str[0]).sum().T
    C = pd.get_dummies(
        w[["reference_class", "diagnosis_code", "treatment"]], drop_first=True, dtype=float
    )
    C = np.column_stack([np.ones(len(w)), C.values, np.log(w.n)])
    for a, b in combinations(g.columns, 2):
        sel = ((g[a] >= 30) & (g[b] >= 30)).values
        m = int(sel.sum())
        if m < 20:
            continue
        cols = []
        mats = []
        for k in (a, b):
            u = Z.loc[sel, Z.columns.str.startswith(k + ".")]
            u = u.loc[
                :,
                ((u >= 3).sum() >= max(8, m * 0.15))
                & ((g.loc[sel, k].values[:, None] - u >= 3).sum() >= max(8, m * 0.15)),
            ]
            if not len(u.columns):
                break
            v = (u.values + 0.5) / (g.loc[sel, k].values[:, None] - u.values + 0.5)
            cols.append(list(u.columns))
            mats.append(rankdata(np.log(v), axis=0))
        if len(cols) < 2:
            continue
        X = np.column_stack([C[sel], np.log(g.loc[sel, [a, b]].values)])
        df = m - np.linalg.matrix_rank(X) - 1
        if df < 14:
            continue

        def adjust(H):
            V = H - X @ np.linalg.lstsq(X, H, rcond=None)[0]
            return V / np.maximum(1e-10, np.sqrt((V**2).sum(0)))

        rr = np.clip(adjust(mats[0]).T @ adjust(mats[1]), -0.999999, 0.999999)
        pp = t.sf(np.abs(rr) * np.sqrt(df / (1 - rr**2)), df) * 2
        for i, left in enumerate(cols[0]):
            for j, right in enumerate(cols[1]):
                res.append((source, study, tech, site, m, df, left, right, rr[i, j], pp[i, j]))
x = pd.DataFrame(res, columns="source project modality site n df left right r p".split())
key = ["modality", "left", "right"]
x = x.sort_values(
    ["n", "df", "site", "project"], ascending=[False, False, True, True]
).drop_duplicates(key + ["source"])
save(x, "abundance_by_source.tsv")
s = []
for k, v in x.groupby(key):
    if len(v) < 2:
        continue
    tests = []
    for sign in [1, -1]:
        ps = np.where(v.r * sign > 0, v.p / 2, 1 - v.p / 2)
        tests.append((len(v) - 1) * np.sort(ps)[1])
    s.append(
        (
            *k,
            len(v),
            v.n.sum(),
            v.r.median(),
            1 if tests[0] < tests[1] else -1,
            min(1, 2 * min(tests)),
        )
    )
y = pd.DataFrame(s, columns=key + ["studies", "codes", "median_r", "direction", "p"])
y["q"] = false_discovery_control(y.p)
save(y.sort_values("q"), "abundance_joint.tsv")
print(x.shape, y.shape, (y.q < 0.05).sum(), flush=True)
print(y.sort_values("q").head(8).to_string(index=False))
