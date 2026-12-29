"""Equalize recovered counts and depth within selected subtypes, estimate paired and between-history differences."""

from stats23 import *

reps = 200
rng = np.random.default_rng(55023)


def thin(x, depth):
    n = depth.copy()
    tot = x[:, -1].copy()
    out = np.zeros_like(x[:, :-1])
    for j, v in enumerate(x[:, :-1].T):
        assert np.all(tot >= v) and np.all(tot >= n)
        out[:, j] = rng.hypergeometric(v, tot - v, n)
        n -= out[:, j]
        tot -= v
    return np.log2(1 + out * 1e6 / depth[:, None])


def down(a, b):
    n = min(len(a), len(b))
    if n < 20:
        return

    def pseudo(x):
        if len(x) == n:
            return np.tile(x.sum(0), (reps, 1))
        ids = np.array([rng.choice(len(x), n, replace=False) for _ in range(reps)])
        return x[ids].sum(1)

    pre, post = pseudo(a), pseudo(b)
    tot = np.minimum(pre[:, -1], post[:, -1])
    return (thin(post, tot) - thin(pre, tot)).mean(axis=0)


data = []
results = []
contrasts = []
for code in ["282122", "278330"]:
    t, m = read_data(code)
    p = pair(m)
    for k in [
        "CCR6 T",
        "GZMK T",
        "TRDC T",
        "C1Q macrophages",
        "WNT2B fibroblasts",
        "IgA plasma",
        "IgG plasma",
    ]:
        line, pattern = types[k]
        scores = spec[line]
        if code == "278330" and line != "T":
            continue
        y = t[(t.lineage == line) & t.name.str.contains(pattern)]
        features = sum([genesets[u] for u in scores], [])
        features = list(dict.fromkeys(features))
        u = {i: s[features + ["depth"]].to_numpy(dtype="int64") for i, s in y.groupby("key")}
        vals = []
        for j, row in p.iterrows():
            if row.key not in u or row.key_end not in u:
                continue
            delta = down(u[row.key], u[row.key_end])
            if delta is None:
                continue
            raw = pd.Series(delta, index=features)
            a = {v: raw[genesets[v]].mean() for v in scores}
            if line == "T":
                a["Gap"] = a["Residency"] - a["T17"]
            vals.append(dict(idx=j, **a))
        if not vals:
            continue
        w = pd.DataFrame(vals).set_index("idx")
        summary = p.join(w, how="inner")
        data.append((code, k, summary))
        for term in w:
            for history, s in summary.groupby("history"):
                v = s.groupby("donor")[term].mean()
                if len(v) < 6 or v.std() < 1e-12:
                    continue
                results.append([code, history, k, term, len(s), len(v), *test(v)])
            if code == "278330":
                continue
            for ref0 in ["II", "NN"]:
                z = summary[summary.history.isin(["IN", ref0])]
                if len(z.history.unique()) == 2 and z.groupby("history").donor.nunique().min() >= 6:
                    contrasts.append(
                        [
                            code,
                            "IN vs " + ref0,
                            k,
                            term,
                            len(z),
                            z.donor.nunique(),
                            *reg(z, z[term]),
                        ]
                    )
pd.to_pickle(data, Q / "matched.pkl")
r = frame(
    results,
    "study history subtype program pairs people beta lo hi p",
    ["study", "history"],
    "depth",
)
z = frame(
    contrasts,
    "study comparison subtype program pairs people beta lo hi p",
    ["comparison"],
    "contrast",
)
print(r[r.history.isin(["IN", "Skin"])].round(4).to_string(index=False))
print(z[z.q < 0.1].round(4).to_string(index=False))
