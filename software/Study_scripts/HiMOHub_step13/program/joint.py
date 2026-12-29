"""Donor bootstrap for same-lineage-set coactivation. Edge and batch correlations are dependent."""

from network import *
from scipy.stats import norm


def cube(p, y, selected, classes):
    X, g = ss.mat(p)
    gi = pd.Index(g).get_indexer(genes)
    ok = gi >= 0
    F = np.array(genes)[ok]
    Y = np.log2(
        1 + X[:, gi[ok]].toarray() * 1e6 / y[y.p == p].sort_values("id").depth.to_numpy()[:, None]
    )
    t = ss.eligible(y[y.p == p])
    ids = sorted(set.intersection(*(set(t.sid[t.cluster == k]) for k in classes)))
    z = t[t.sid.isin(ids) & t.cluster.isin(classes)].copy()
    assert not z[["cluster", "sid"]].duplicated().any()
    z = z.sort_values(["sid", "cluster"])
    a = z[z.cluster == classes[0]]
    A = np.array([Y[z.id[z.cluster == k]] for k in classes]).transpose(1, 0, 2)
    proj = np.array([A[:, :, np.isin(F, G[j][i::2])].mean(2) for j in selected for i in [0, 1]])
    R = np.log(z[["depth", "dn", "n"]].to_numpy()).reshape(len(a), len(classes), 3)
    return a, proj.transpose(1, 2, 0), np.stack([R[:, :, 0], R[:, :, 1] - R[:, :, 2]], 2)


def coactivation(Y, L, B, idx):
    t = Y[idx]
    l = L[idx]
    b = B[idx]
    pairs = list(combinations(range(t.shape[1]), 2))
    D = np.stack([np.c_[b, l[:, i], l[:, j]] for i, j in pairs])
    M = np.stack([np.c_[t[:, i, ::2], t[:, j, 1::2]] for i, j in pairs])
    R = M - D @ (np.linalg.pinv(D) @ M)
    x, y = np.split(R, 2, axis=-1)
    return (x * y).sum(1) / np.sqrt((x * x).sum(1) * (y * y).sum(1))


def score(X):
    return np.tanh(np.arctanh(np.clip(X, -0.999999, 0.999999)).mean(axis=-2))


if __name__ == "__main__":
    os.chdir(here9)
    y = ss.data()
    p = "218acb_blood"
    dx = "01.02"
    classes = ["B", "DC", "MonoMac", "NK", "T"]
    sets = sorted(set.intersection(*(set(sig[k]) for k in classes)))
    print(sets)
    a, Y, L = cube(p, y, sets, classes)
    rng = np.random.default_rng(62381)
    out = []
    for v, ii in [("all", np.ones(len(a), bool)), ("batch4", a.batch.eq("4.0").values)]:
        print(v, a[ii].dx.value_counts())
        z, D, _ = ss.prep(a[ii], dx)
        hs = []
        for name in [dx, "Ref"]:
            idx = np.flatnonzero(z.dx == name)
            tr = coactivation(Y[ii], L[ii], D.to_numpy(), idx)
            boot = np.array(
                [
                    coactivation(Y[ii], L[ii], D.to_numpy(), rng.choice(idx, len(idx)))
                    for _ in range(1000)
                ]
            )
            hs.append((len(idx), score(tr), score(boot)))
        (n1, b1, U1), (n0, b0, U0) = hs
        delta = b1 - b0
        lo, hi = np.quantile(U1 - U0, [0.025, 0.975], axis=0)
        out.append(
            pd.DataFrame(
                dict(
                    batch=v,
                    program=sets,
                    case=n1,
                    ref=n0,
                    r_case=b1,
                    r_ref=b0,
                    delta=delta,
                    lo=lo,
                    hi=hi,
                    pval=2 * norm.sf(abs(delta / np.std(U1 - U0, axis=0, ddof=1))),
                )
            )
        )
    x = pd.concat(out)
    x["q"] = bh(x.pval)
    put(x, "joint")
    print(x.to_string(index=False))
