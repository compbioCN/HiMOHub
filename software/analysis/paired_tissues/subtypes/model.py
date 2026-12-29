from single import *
import statsmodels.api as sm
from sklearn.mixture import GaussianMixture
from sklearn.metrics import adjusted_rand_score, silhouette_score

groups = [k for k in tc if k != "Gamma delta"]
features = groups + list(mo)


def pair(X, Y):
    z = st.pearsonr(X, Y)
    lo, hi = z.confidence_interval()
    return dict(n=len(X), rho=z.statistic, lo=lo, hi=hi, p=z.pvalue)


def partial(X, Y):
    r = np.corrcoef(X, Y)[0, 1]
    n = len(X)
    lo, hi = np.tanh(np.arctanh(r) + np.array([-1.0, 1.0]) * st.norm.ppf(0.975) / np.sqrt(n - 5))
    return dict(
        n=n, rho=r, lo=lo, hi=hi, p=2 * st.t.sf(abs(r) * np.sqrt((n - 4) / (1 - r * r)), n - 4)
    )


def standard(d, X):
    X = np.asarray(X)
    k = np.c_[np.ones(len(d)), np.log(d["T"]), np.log(d.MonoMacDepth / d.M)]
    s = X - k @ np.linalg.pinv(k) @ X
    return np.divide(s, s.std(0, ddof=1), out=np.zeros_like(s), where=s.std(0, ddof=1) > 1.0e-7)


def matrix():
    m = pd.read_pickle("single.pkl")
    out = {}
    for k, v in m.groupby("project"):
        x = np.log2(v[groups] + 0.5)
        x = x.sub(x.mean(1), axis=0)
        mvals = v.filter(regex="^MonoMac_").dropna(axis=1).rename(columns=lambda x: x[8:])
        y = score(mvals, mo)
        z = v.filter(regex="^Total_").dropna(axis=1).rename(columns=lambda x: x[6:])
        assert np.isfinite(y).all().all()
        out[k] = [standard(v, x), standard(v, y), z, v]
    return out


def decompose(mat):
    U, s, V = np.linalg.svd(mat, full_matrices=False)
    U = U.T
    for j in range(len(s)):
        if V[j, np.argmax(abs(V[j]))] < 0:
            U[j] *= -1
            V[j] *= -1
    return U, s, V


def training(data):
    keys = [k for k in data if k not in hold]
    C = {k: d[0].T @ d[1] / (len(d[0]) - 1) for k, d in data.items() if k in keys}
    M = np.mean(list(C.values()), 0)
    U, s, V = decompose(M)
    print(pd.DataFrame(M, index=groups, columns=mo).round(2))
    print(pd.DataFrame(np.c_[U, V], columns=features).round(2).to_string())
    rr = np.random.default_rng(7609)
    # Rotate to residual coordinates for a within-source permutation null, preserving each block Gram matrix.
    reduced = {}
    for k in keys:
        x, y, _, b = data[k]
        design = np.c_[np.ones(len(x)), np.log(b["T"]), np.log(b.MonoMacDepth / b.M)]
        Q = np.linalg.qr(design, mode="complete")[0][:, 3:]
        reduced[k] = (Q.T @ x, Q.T @ y)
        assert np.allclose(reduced[k][0].T @ reduced[k][1], x.T @ y)
    vals = np.array(
        [
            np.linalg.svd(
                np.mean(
                    [
                        reduced[k][0].T @ rr.permutation(reduced[k][1]) / (len(data[k][0]) - 1)
                        for k in keys
                    ],
                    axis=0,
                ),
                compute_uv=False,
            )
            for _ in range(4999)
        ]
    )
    print("spectrum", s, (1 + (vals >= s).sum(0)) / 5000)
    for k, (x, y, z, d) in data.items():
        if k in keys:
            u, _, v = decompose(
                np.mean(
                    [
                        a
                        for b, a in C.items()
                        if b != k and not (k.startswith("RA") and b.startswith("RA"))
                    ],
                    0,
                )
            )
            print(
                k,
                "alignment",
                np.round((u @ U.T + v @ V.T).diagonal()[:2] / 2, 3),
                "correlation",
                np.round([np.corrcoef(x @ u[j], y @ v[j])[0, 1] for j in [0, 1]], 3),
            )
        else:
            print(k, [pair(x @ U[j], y @ V[j]) for j in [0, 1]])
    return U, s, V, C, vals


if __name__ == "__main__":
    A = matrix()
    U, s, V, C, vals = training(A)
