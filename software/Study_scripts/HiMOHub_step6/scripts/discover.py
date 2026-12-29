"""Multi-rank repeated NMF of positive within-lineage expression deviations."""

from base import *
from concurrent.futures import ProcessPoolExecutor
from scipy.spatial.distance import cdist
from scipy.optimize import nnls

exclude = re.compile(
    r"^(MT-|RPL[0-9P]|RPS[0-9A]|IGH[VJDCAGM]|IG[LK][VJC]|TR[ABDG][VJDC]|HBA[12]$|HBB$|XIST$|RPS4Y|KDM5D$|DDX3Y$|UTY$|EIF1AY$|RPS4Y|MALAT1$|NEAT1$|HIST[1-4]|AC[0-9]|AL[0-9]|LOC[0-9]|LINC[0-9]|ENSG|[0-9])"
)


def norm(a):
    return a / np.maximum(np.linalg.norm(a, axis=1, keepdims=True), 1.0e-12)


def hals(x, k, rng, steps=110):
    n, p = x.shape
    W = rng.random((n, k))
    H = norm(rng.random((k, p)))
    old = 1e100
    for it in range(steps):
        A = x @ H.T
        Q = H @ H.T
        for j in range(k):
            W[:, j] = np.maximum(1e-10, W[:, j] + (A[:, j] - W @ Q[:, j]) / max(Q[j, j], 1e-15))
        B = W.T @ x
        R = W.T @ W
        for j in range(k):
            H[j] = np.maximum(1e-10, H[j] + (B[j] - R[j] @ H) / max(R[j, j], 1e-15))
        h = np.linalg.norm(H, axis=1)
        H /= h[:, None]
        W *= h
        if it % 10 == 9:
            loss = np.sum((x - W @ H) ** 2)
            assert loss <= old * (1 + 1e-7)
            if loss > old * (1 - 2e-6):
                break
            old = loss
    return H, 1 - np.sum((x - W @ H) ** 2) / np.sum(x * x), it + 1


def align(models):
    def match(a, b):
        S = a @ b.T
        l, u = linear_sum_assignment(-S)
        return u, S[l, u]

    agree = np.array([[match(a, b)[1].mean() for b in models] for a in models])
    mid = agree.mean(0).argmax()
    m = models[mid]
    for i in range(3):
        stack = np.stack([z[match(m, z)[0]] for z in models])
        m = norm(np.median(stack, 0))
    return m, np.median((stack * m).sum(2), 0)


def mat(r, m, g, X, lib):
    use = (X >= 1).mean(0) >= 0.5
    use &= np.array([not exclude.match(x) for x in g])
    use &= (1e6 * X / lib[:, None]).mean(0) >= 1
    G = np.array(g)[use]
    L = np.log2(1 + 1e6 * X[:, use] / lib[:, None])
    # label-free adjustment for depth and technical covariates in discovery
    q = matrix(m, r["adjust"])
    q = np.c_[q, np.log(lib), np.log([int(x["cells"]) for x in m])]
    y = L - q @ (np.linalg.pinv(q) @ L)
    std = y.std(0, ddof=1)
    valid = std > 1.0e-4
    G = G[valid]
    L = L[:, valid]
    y = y[:, valid]
    std = std[valid]
    rank = np.zeros(len(std))
    for ix in np.array_split(np.argsort(L.mean(0)), 20):
        rank[ix] = std[ix] / np.maximum(np.median(std[ix]), 0.01)
    h = rank.argsort()[::-1][:1200]
    V = np.clip(y[:, h] / std[h], 0, 4)
    return G, G[h], np.ascontiguousarray(V)


def one(task):
    key, j, lin, mode = task
    r, m, g, x, lib = next(z for z in get(j) if z[0]["lineage"] == lin)
    if mode == "reference":
        sub = np.array([i for i, t in enumerate(m) if t["arm"] == "control"])
        m = [m[i] for i in sub]
        x = x[sub]
        lib = lib[sub]
    universe, genes, V = mat(r, m, g, x, lib)
    fit = []
    nodes = []
    H = []
    boots = []
    for k in range(3, 8):
        rng = np.random.default_rng(seed(key + str(k)))
        runs = [hals(V, k, rng) for z in range(10)]
        C, sim = align([w for w, l, i in runs])
        # separate 80% donor subsamples, fixed feature set
        stab = []
        for b in range(12):
            h, _, _ = hals(V[rng.choice(len(V), int(len(V) * 0.8), replace=False)], k, rng)
            a = C @ h.T
            ix, iy = linear_sum_assignment(-a)
            stab.append(a[ix, iy])
        boot = np.median(stab, axis=0)
        for w, l, i in runs:
            fit.append(
                dict(training=key, rank=k, start=len(fit) % 10 + 1, unexplained=1 - l, iterations=i)
            )
        for u, v in enumerate(C):
            H.append(v)
            nodes.append(dict(rank=k, factor=u + 1, seed_cos=sim[u], sample_cos=boot[u]))
    H = np.asarray(H)
    S = H @ H.T
    stable = [i for i, z in enumerate(nodes) if z["seed_cos"] >= 0.85 and z["sample_cos"] >= 0.65]
    # Star matching across resolutions, at most one member from each rank.
    P = []
    use = set()
    log = []
    for i, z in enumerate(nodes):
        log.append(dict(training=key, **z, kept=int(i in stable), program=""))
    while stable:
        proposals = []
        for i in stable:
            ids = []
            for k in range(3, 8):
                eligible = [u for u in stable if nodes[u]["rank"] == k and S[i, u] >= 0.78]
                if eligible:
                    ids.append(max(eligible, key=lambda h: S[i, h]))
            proposals.append((len(ids), np.mean(S[i, ids]), i, ids))
        nn, avg, pivot, ids = max(proposals)
        if nn < 3:
            break
        h = norm(np.mean(H[ids], axis=0, keepdims=True))[0]
        stable = [u for u in stable if u not in ids and h @ H[u] < 0.78]
        if any(h @ a[1] > 0.70 for a in P):
            continue
        name = key + "_" + str(len(P) + 1).zfill(2)
        for u in ids:
            log[u]["program"] = name
        row = dict(
            program=name,
            training=key,
            train_job=j,
            lineage=lin,
            mode=mode,
            donors=len(m),
            detected=len(universe),
            hvg=len(genes),
            ranks=",".join(str(nodes[u]["rank"]) for u in ids),
            n_ranks=nn,
            min_seed=min(nodes[u]["seed_cos"] for u in ids),
            median_boot=np.median([nodes[u]["sample_cos"] for u in ids]),
            rank_cos=avg,
            top30="|".join(genes[np.argsort(-h)[:30]]),
        )
        P.append((row, h))
    weights = [
        dict(program=z["program"], gene=genes[i], loading=w[i], position=a + 1)
        for z, w in P
        for a, i in enumerate(np.argsort(-w))
    ]
    # NNLS coefficients in the training coordinate system only, never pooled between cohorts.
    u = []
    if P:
        H0 = np.stack([w for z, w in P])
        coeff = np.array([nnls(H0.T, v)[0] for v in V])
        for i, (z, w) in enumerate(P):
            for j0, obs in enumerate(m):
                u.append(
                    dict(
                        program=z["program"], donor=obs["donor"], arm=obs["arm"], nnls=coeff[j0, i]
                    )
                )
    print(key, len(m), len(P), flush=True)
    return [z for z, h in P], weights, fit, log, u, [dict(training=key, gene=g) for g in genes]


if __name__ == "__main__":
    tasks = []
    for job, mode, prefix in [
        ("CD_ibdverse", "reference", "IR"),
        ("CD_ibdverse", "pooled", "IM"),
        ("SLE_blood", "pooled", "BM"),
    ]:
        for l in LINS:
            if job == "SLE_blood" and l == "Epithelial":
                continue
            tasks.append((prefix + "_" + l, job, l, mode))
    with ProcessPoolExecutor(6) as pool:
        r = list(pool.map(one, tasks))
    for f, rows in zip(
        [
            "programs.tsv",
            "loadings.tsv.gz",
            "runs.tsv",
            "nodes.tsv",
            "training_usage.tsv.gz",
            "features.tsv.gz",
        ],
        zip(*r),
    ):
        save("atlas/" + f, itertools.chain.from_iterable(rows))
