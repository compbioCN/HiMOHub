from dispatch import *
from recur import go

os.chdir(here9)
data = ss.data()
m = df("donors")
r = []
for c, d in m.groupby(["p", "cluster", "contrast"]):
    p, cluster, dx = c
    meta = data.query("p==@p and cluster==@cluster")[
        ["sid", "n", "block", "batch", "source", "age_num", "sex"]
    ]
    x = d.merge(meta)
    spec = ss.prep(x, dx)
    if spec is None:
        continue
    z, B, _ = spec
    for k in ["depth", "dn", "w"]:
        B[k] = np.log(z[k])
    rank = np.linalg.matrix_rank(B)
    if len(z) - rank < 9:
        continue
    for a, b in itertools.combinations(
        ["C1Q", "PF011_only", "PF004_only", "PF016_only", "PF014_only", "T_cycle", "PF001"], 2
    ):
        A = z[[a, b]].to_numpy()
        if not np.isfinite(A).all():
            continue
        C = A - B.to_numpy() @ (np.linalg.pinv(B) @ A)
        if min(C.std(0)) < 1e-8:
            continue
        u = np.corrcoef(C.T)[0, 1]
        nu = len(z) - rank - 1
        pv = 2 * st.t.sf(abs(u) * np.sqrt(nu / (1 - u * u)), nu)
        l, h = np.tanh(np.arctanh(u) + np.array([-1.96, 1.96]) / np.sqrt(nu - 1))
        r.append([p, z.block.iloc[0], cluster, dx, a + "__" + b, len(z), u, l, h, pv])
t = pd.DataFrame(r, columns="p block cluster dx program n beta lo hi pval".split())
t["q"] = bh(t.pval)
put(t, "partial")
h = go(t, ["program", "cluster"])
put(h, "partial_pc")
print(h.query("q<.05")[["program", "cluster", "direction", "q"]].head(25).to_string(index=False))
j = read("coupled.tsv").rename(columns={"r": "beta"})
s = go(j, ["pair"])
put(s, "pairs_pc")
print(s[["pair", "pval", "q"]])
v = j[j.pair == 0].sort_values("n", ascending=False).drop_duplicates("block").copy()
v["blood"] = v.p.str.endswith("blood")


def pooled(v):
    z = np.arctanh(v.beta)
    w = v.n - v["rank"] - 2
    mu = (z * w).sum() / w.sum()
    q = np.sum(w * (z - mu) ** 2)
    tau = max(0, (q - len(v) + 1) / (w.sum() - (w * w).sum() / w.sum()))
    W = 1 / (tau + 1 / w)
    M = (z * W).sum() / W.sum()
    se = np.sqrt(max(1, np.sum(W * (z - M) ** 2) / (len(v) - 1)) / W.sum())
    return (
        M,
        se,
        tau,
        np.tanh(M),
        np.tanh(M - st.t.ppf(0.975, len(v) - 1) * se),
        np.tanh(M + st.t.ppf(0.975, len(v) - 1) * se),
    )


meta = pd.DataFrame(
    [["Overall", *pooled(v)], ["Blood", *pooled(v[v.blood])], ["Tissue", *pooled(v[~v.blood])]],
    columns=["site", "z", "se", "tau2", "beta", "lo", "hi"],
)
print(meta)
A = meta.iloc[1]
B = meta.iloc[2]
v1 = A.se**2
v2 = B.se**2
dof = (v1 + v2) ** 2 / (v1 * v1 / (v.blood.sum() - 1) + v2 * v2 / (len(v) - v.blood.sum() - 1))
meta["contrast_p"] = 2 * st.t.sf(abs(A.z - B.z) / np.sqrt(v1 + v2), dof)
print(meta.contrast_p.iloc[0])
put(meta, "ifn_pooled")
put(v, "ifn")
