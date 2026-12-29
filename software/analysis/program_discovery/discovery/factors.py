from common import *
from scipy.optimize import linear_sum_assignment as lsa
from threadpoolctl import threadpool_limits

threadpool_limits(1)


def fit(A, k, R, seed):
    rng = np.random.default_rng(seed)
    w = rng.uniform(0.2, 1.1, size=(R, len(A), k)).astype("f")
    h = rng.uniform(0.2, 1.1, size=(R, k, A.shape[1])).astype("f")
    a = A.astype("f")
    for t in range(85):
        w *= (a @ h.transpose(0, 2, 1)) / (w @ (h @ h.transpose(0, 2, 1)) + 1e-8)
        h *= (w.transpose(0, 2, 1) @ a) / ((w.transpose(0, 2, 1) @ w) @ h + 1e-8)
    h /= np.linalg.norm(h, axis=2, keepdims=True) + 1e-8
    ref = h[0]
    for _ in range(3):
        aligned = np.stack([x[lsa(-ref @ x.T)[1]] for x in h])
        ref = aligned.mean(0)
        ref /= np.linalg.norm(ref, axis=1, keepdims=True) + 1e-8
    sim = (aligned * ref[None]).sum(-1)
    return ref, sim


def loss(A, H):
    W = np.ones((len(A), len(H)))
    for i in range(45):
        W *= (A @ H.T) / (W @ (H @ H.T) + 1e-8)
    return float(np.sum((A - W @ H) ** 2) / (np.sum(A**2) + 1e-9))


def features(Y, G, ids):
    # Variation blind to labels. Exclude mitochondrial, ribosomal, immunoglobulin and sex markers.
    z = Y[ids]
    std = z.std(0)
    m = z.mean(0)
    ok = (z > 0).mean(0) >= 0.35
    ok &= np.array(
        [
            not re.search(
                "^(MT-|RP[SL][0-9]|IG[HKL][VJCD]|TR[ABDG][VJ]|XIST$|RPS4Y|KDM5D|DDX3Y|EIF1AY|MALAT1$|HBA[12]|HBB$)",
                s,
            )
            for s in G
        ]
    )
    rank = std / (1 + m) ** 0.38
    j = np.argsort(-rank * ok)[:350]
    return np.clip((Y[:, j] - m[j]) / (std[j] + 0.1), 0, 4) * rank[j] ** 0.5, j


def do(task):
    i, p, c, idx = task
    f = out / (p + "__" + c + ".npz")
    if f.exists():
        return
    X, G = mat(p)
    A = X[idx].toarray()
    Y = normalize(A)
    rng = np.random.default_rng(410 + i)
    r = rng.permutation(len(idx))
    tr = r[len(idx) // 5 :]
    te = r[: len(idx) // 5]
    Z, j = features(Y, G, tr)
    fine = "." in c
    L = []
    sims = []
    for k in range(2 if fine else 3, min(len(tr) // 3, 8 if fine else 12) + 1):
        H, sim = fit(Z[tr], k, 30, i * 100 + k)
        L.append([k, loss(Z[te], H), sim.mean(), sim.min(), loss(Z[tr], H)])
    grid = np.array(L)
    if not len(grid):
        return
    pen = grid[:, 1] + 0.12 * (1 - grid[:, 2]) + 0.0015 * grid[:, 0]
    k = int(grid[np.argmin(pen), 0])
    Z, j = features(Y, G, np.arange(len(idx)))
    H, sim = fit(Z, k, 30, 1000000 + i)
    np.savez(f, G=G[j].astype(str), H=H, sim=sim, grid=grid, k=k, idx=idx, test=te)
    return 1


out = d / "nmf"
out.mkdir(exist_ok=True)
if __name__ == "__main__":
    x = eligible(data())
    tasks = []
    for (p, c), a in x.groupby(["p", "cluster"]):
        if len(a) < 15 or c == "Total" or a.region.iloc[0] in ["rectum", "respiratory airway"]:
            continue
        if "." in c and not c.startswith(
            (
                "T.",
                "MonoMac.",
                "Epithelial.",
                "Microglia.",
                "Astrocyte.",
                "B.",
                "NK.",
                "Fibroblast.",
                "Endothelial.",
            )
        ):
            continue
        tasks.append((len(tasks), p, c, a.id.to_numpy()))
    print(len(tasks), flush=True)
    with get_context("fork").Pool(28) as pool:
        for i, _ in enumerate(pool.imap_unordered(do, sorted(tasks, key=lambda t: -len(t[3])))):
            if i % 20 == 0:
                print(i, flush=True)
    M = []
    grid = []
    for i, p, c, idx in tasks:
        f = out / (p + "__" + c + ".npz")
        if not f.exists():
            continue
        z = np.load(f)
        K = int(z["k"])
        for j, w in enumerate(z["H"]):
            o = np.argsort(-w)[:30]
            gs = z["G"][o]
            M.append(
                [
                    p,
                    c,
                    len(idx),
                    K,
                    j + 1,
                    z["sim"][:, j].mean(),
                    z["sim"][:, j].min(),
                    gs[0],
                    "|".join(gs),
                    "|".join(map(str, w[o])),
                ]
            )
        for row in z["grid"]:
            grid.append([p, c, len(idx), K, *row])
    write(
        pd.DataFrame(M, columns="p cluster n K j stability worst top members weights".split()),
        "factors.tsv",
    )
    write(
        pd.DataFrame(grid, columns="p cluster n K rank loss stability worst train".split()),
        "grid.tsv",
    )
    print(len(M), len(grid))
