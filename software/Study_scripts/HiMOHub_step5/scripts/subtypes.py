"""Cohort-blocked discovery; decompose activity and pattern. Freeze oral data out."""

from synthesis import *
from scipy.spatial.distance import cdist
from scipy.optimize import linear_sum_assignment

data = [
    r
    for r in rd("atlas/contrasts.tsv")
    if r["design"] == "case_ref"
    and r["compartment"] != "unpooled"
    and r["n_program"] == "8"
    and min(int(r["n0"]), int(r["n1"])) >= 8
    and r["covariates"] != "pair"
]
sel = [min(a, key=order) for a in groups(data, "block").values()]
sel.sort(key=lambda x: x["block"])
D = {r["idx"]: r for r in sel}
P = list(programs)
cases = [x for x in rd("atlas/profiles.tsv.gz") if x["idx"] in D and x["arm"] == "case"]
B = np.array([D[x["idx"]]["block"] for x in cases])
disease = np.array([D[x["idx"]]["disease_id"] for x in cases])
oral = np.array([D[x["idx"]]["disease_id"].startswith("08.") for x in cases])
A = np.array([[float(x[v]) for v in P] for x in cases])
activity = A.mean(1)
Z = A - activity[:, None]
train = ~oral
X = Z[train]
blk = B[train]
ids = sorted(set(blk))
rng = np.random.default_rng(230516)
fold = {b: int(i % 5) for i, b in enumerate(rng.permutation(ids))}
folds = np.array([fold[b] for b in blk])
nb = Counter(blk)
w = np.array([1 / nb[b] for b in blk])
w /= w.sum()


def pca(x, w):
    w = w / w.sum()
    m = w @ x
    L = (x - m) * np.sqrt(w)[:, None]
    e, H = np.linalg.eigh(L.T @ L)
    e = e[::-1]
    V = H[:, ::-1]
    V *= np.sign(V[np.argmax(abs(V), axis=0), np.arange(8)])
    return m, e / e.sum(), V


def fit(x, w, k, seeds, starts=8):
    best = np.inf
    for _ in range(starts):
        C = [x[seeds.choice(len(x), p=w / w.sum())]]
        L = np.inf
        for j in range(1, k):
            L = np.minimum(L, ((x - C[-1]) ** 2).sum(1))
            p = L * w
            C.append(x[seeds.choice(len(x), p=p / p.sum())])
        prev = None
        for j in range(85):
            d = cdist(x, C, "sqeuclidean")
            z = d.argmin(1)
            if np.array_equal(z, prev):
                break
            prev = z
            n = np.bincount(z, w, minlength=k)
            if n.min() <= 0:
                break
            C = np.array([np.bincount(z, w * v, minlength=k) / n for v in x.T]).T
        loss = w @ d.min(1)
        if loss < best and len(np.unique(z)) == k:
            best = loss
            centers = np.array(C)
    return centers


def labels(x, c):
    return cdist(x, c, "sqeuclidean").argmin(1)


def ari(y, z, k):
    h = np.bincount(k * y + z, minlength=k * k).reshape(k, k).astype(float)

    def pairs(n):
        return (n * (n - 1) / 2).sum()

    b, a = pairs(h.sum(0)), pairs(h.sum(1))
    e = a * b / pairs(h.sum())
    return (pairs(h) - e) / (0.5 * (a + b) - e + 1e-12)


def sil(x, y, w, k):
    # inverse-source-size weighted silhouette
    num = np.eye(k)[y] * w[:, None]
    dist = []
    for start in range(0, len(x), 500):
        dist.append(cdist(x[start : start + 500], x) @ num)
    dist = np.vstack(dist)
    den = num.sum(0) - num
    m = dist / np.maximum(den, 1e-12)
    a = m[np.arange(len(y)), y].copy()
    m[np.arange(len(y)), y] = np.inf
    b = m.min(1)
    return np.average((b - a) / np.maximum(a, b), weights=w)


m, e, V = pca(X, w)
proj = (Z - m) @ V
metrics = []
cf = []
points = []
out = []
checks = []
oof = []
print(
    "discovery",
    len(X),
    len(ids),
    len(set(disease[train])),
    "oral",
    oral.sum(),
    len(set(B[oral])),
    flush=True,
)
for j in range(5):
    use = folds != j
    _, _, v = pca(X[use], w[use])
    _, _, v1 = pca(X[~use], w[~use])
    for i in range(4):
        checks.append(
            dict(
                axis=i + 1,
                fold=j,
                vs_full=abs(v[:, i] @ V[:, i]),
                held_versus_train=abs(v[:, i] @ v1[:, i]),
            )
        )
for i in range(4):
    a = [z for z in checks if z["axis"] == i + 1]
    out.append(
        dict(
            axis=i + 1,
            fraction=e[i],
            min_cos=min(z["vs_full"] for z in a),
            median_test_cos=np.median([z["held_versus_train"] for z in a]),
            center=m @ V[:, i],
            **dict(zip(P, V[:, i])),
        )
    )
save("atlas/axes.tsv", out)
save("atlas/axis_folds.tsv", checks)
for a0 in sel:
    a0.update(
        split="oral_holdout" if a0["disease_id"].startswith("08.") else "train",
        fold=fold.get(a0["block"], ""),
    )
save("atlas/strata.tsv", sel)
for i, x in enumerate(cases):
    r = D[x["idx"]]
    points.append(
        dict(
            idx=x["idx"],
            unit_id=x["unit_id"],
            split=r["split"],
            fold=r["fold"],
            activity=activity[i],
            **{"axis" + str(j + 1): proj[i, j] for j in range(4)},
        )
    )
for k in range(2, 7):
    c = fit(X, w, k, rng, 20)
    c = c[(c @ V[:, 0]).argsort()]
    lab = labels(X, c)
    sim = sil(X, lab, w, k)
    testari = []
    agreement = []
    boot = []
    outidx = np.where(train)[0]
    freq = np.zeros((len(Z), k))
    for j in range(5):
        t = folds != j
        test = X[~t]
        fit1 = fit(X[t], w[t], k, rng)
        fit2 = fit(test, w[~t], k, rng)
        l, m0 = labels(test, fit1), labels(test, fit2)
        testari.append(ari(l, m0, k))
        u, v = linear_sum_assignment(cdist(fit1, c))
        oof.extend(
            dict(idx=points[i]["idx"], unit_id=points[i]["unit_id"], fold=j, k=k, state=int(a) + 1)
            for i, a in zip(outidx[~t], v[l])
        )
        agreement.append(np.average(v[l] == lab[~t], weights=w[~t]))
        cf.append(
            dict(
                k=k,
                fold=j,
                held_ari=testari[-1],
                agreement=agreement[-1],
                n_test=len(l),
                n_source=len(set(blk[~t])),
            )
        )
    for j in range(40):
        t = np.isin(blk, rng.choice(ids, int(0.8 * len(ids)), replace=False))
        v = fit(X[t], w[t], k, rng, 4)
        _, perm = linear_sum_assignment(cdist(v, c))
        lz = perm[labels(Z, v)]
        freq[np.arange(len(Z)), lz] += 1 / 40
        boot.append(ari(lab, lz[train], k))
    # within-study centred versus reference-centred sensitivity
    star = X.copy()
    for b0 in ids:
        star[blk == b0] -= X[blk == b0].mean(0)
    within = ari(lab, labels(star, fit(star, w, k, rng)), k)
    metrics.append(
        dict(
            k=k,
            silhouette=sim,
            median_ari=np.median(testari),
            min_ari=min(testari),
            median_sub_ari=np.median(boot),
            median_agreement=np.median(agreement),
            within_ari=within,
            min_mass=np.bincount(lab, w).min(),
        )
    )
    for a0, i in zip(labels(Z, c), range(len(Z))):
        points[i]["k" + str(k)] = int(a0) + 1
        points[i]["consensus" + str(k)] = min(1, freq[i, a0])
    for j, h in enumerate(c):
        y = lab == j
        out0 = dict(
            k=k,
            state=j + 1,
            n_case=int(y.sum()),
            mass=w[y].sum(),
            blocks=len(set(blk[y])),
            diseases=len(set(disease[train][y])),
            **dict(zip(P, h)),
        )
        out0["n_stable"] = int((freq[train][y, j] >= 0.8).sum())
        out0["mean_activity"] = np.average(activity[train][y], weights=w[y])
        out0["oral"] = int((labels(Z[oral], c) == j).sum())
        if "centroids" not in globals():
            centroids = []
        centroids.append(out0)
    print(k, *(round(float(v), 3) for v in list(metrics[-1].values())[1:]), flush=True)
save("atlas/centroids.tsv", centroids)
save("atlas/stability.tsv", metrics)
save("atlas/folds.tsv", cf)
save("atlas/assignments.tsv.gz", points)
save("atlas/heldout.tsv.gz", oof)
