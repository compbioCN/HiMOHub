from factors import *
from contrasts import scores
from scipy.stats import spearmanr
from sklearn.linear_model import Ridge
from sklearn.model_selection import KFold
from sklearn.preprocessing import StandardScaler
from statsmodels.stats.multitest import multipletests

focus = [
    ("218acb_blood", "T", 8, "T_IFN"),
    ("218acb_blood", "MonoMac", 3, "M_IFN"),
    ("0e5c75_ileum", "Epithelial", 5, "E_DUOX"),
    ("37a17b_cortex", "Microglia", 2, "G_CCL3"),
    ("37a17b_cortex", "Astrocyte", 2, "A_SOCS"),
]


def repeat(i):
    p, c, j, k = focus[i]
    z = np.load("nmf/" + p + "__" + c + ".npz")
    H = z["H"]
    g = z["G"]
    r = int(z["k"])
    b = z["idx"]
    X, G = mat(p)
    Y = normalize(X[b].toarray())
    goal = set(g[np.argsort(-H[j - 1])[:30]])
    L = []
    for s in range(30):
        rng = np.random.default_rng(100 * s + i + 159)
        ids = rng.integers(0, len(b), size=len(b))
        Z, sub = features(Y, G, ids)
        h, u = fit(Z[ids], r, 4, 9000 + 100 * s + i)
        votes = [len(set(G[sub[np.argsort(-y)[:30]]]) & goal) for y in h]
        L.append([p, c, k, s, max(votes)])
    return L


def subtype(i):
    p, c, j, k = focus[i]
    X, G = mat(p)
    L = []
    for num, (cl, y) in enumerate(
        a[(a.p == p) & a.cluster.str.startswith(c + ".")].groupby("cluster")
    ):
        if len(y) < 50:
            continue
        for f, (tr, te) in enumerate(KFold(n_splits=5, shuffle=True, random_state=5).split(y)):
            line = a[(a.p == p) & (a.cluster == c) & (a.sid.isin(y.iloc[tr].sid))]
            A = normalize(X[line.id.values].toarray())
            B = normalize(X[y.id.values].toarray())
            # HVGs selected only in training subtypes. Evaluate both models in the same feature coordinates.
            z, u = features(B, G, tr)
            norm = B[tr][:, u].std(0) + 0.1
            wt = np.sqrt(B[tr][:, u].std(0) / (1 + B[tr][:, u].mean(0)) ** 0.38)
            ha, _ = fit(
                np.clip((A[:, u] - A[:, u].mean(0)) / (A[:, u].std(0) + 0.1), 0, 4) * wt,
                5,
                6,
                500 + f,
            )
            hb, _ = fit(z[tr], 5, 6, 600 + f)
            L.append([p, c, cl, len(y), f, loss(z[te], ha), loss(z[te], hb)])
    return L


def cortical():
    V = []
    for cl, k in [("Microglia", "G_CCL3"), ("Astrocyte", "A_SOCS")]:
        b = a[
            (a.p == "37a17b_cortex") & (a.cluster == cl) & (a.dx.isin(["04.03", "04.04", "Ref"]))
        ].copy()
        for lim in [0, 70, 80]:
            y = b[b.age_num >= lim].copy()
            y["raw"] = y[k]
            y["state"] = (y.raw - y.raw.mean()) / y.raw.std()
            Z = y[["age_num"]].copy()
            Z["sex"] = y.sex.eq("male").astype(float)
            Z["intercept"] = 1.0
            for kdx, other in [("04.03", "04.04"), ("04.04", "04.03")]:
                v = Z.copy()
                v["target"] = y.dx.eq(kdx).astype(int)
                v["other"] = y.dx.eq(other).astype(int)
                if min(v.target.sum(), v.other.sum()) < 5:
                    continue
                D = v[["intercept", "target", "other", "sex", "age_num"]]
                V.append(
                    [
                        cl,
                        kdx,
                        lim,
                        int(v.target.sum()),
                        y.dx.eq("Ref").sum(),
                        *linear(D, y.state.values),
                    ]
                )
    write(pd.DataFrame(V, columns="cluster dx age cases ref beta lo hi pval".split()), "cortex.tsv")


if __name__ == "__main__":
    a = eligible(scores())
    cortical()
    with get_context("fork").Pool(10) as pool:
        v = pool.map_async(repeat, range(5))
        u = pool.map_async(subtype, range(5))
        write(
            pd.DataFrame(sum(v.get(), []), columns="p cluster signature boot overlap".split()),
            "bootstrap.tsv",
        )
        write(
            pd.DataFrame(sum(u.get(), []), columns="p lineage cluster n fold broad fine".split()),
            "subtype_cv.tsv",
        )
