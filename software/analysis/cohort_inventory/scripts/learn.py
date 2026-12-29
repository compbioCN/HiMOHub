from common import *
from concurrent.futures import ProcessPoolExecutor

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


def train(z, m, ix, X, g, lib, seedid):
    ids = np.array(ix)
    ll = lib[ids]
    filt = (X[ids].getnnz(0) >= len(ids) * 0.35) & g[1]
    gi = np.where(filt)[0]
    l = np.log2(1 + 1e6 * X[ids][:, gi].toarray() / ll[:, None])
    genes = g[0][gi]
    if l.shape[1] < 250:
        return [], "low_coverage"
    D = np.c_[np.ones(len(ix)), np.log(ll), np.log([int(m[i]["cells"]) for i in ix])]
    # Keep diagnosis labels out. Remove covariates where group size allows.
    keys = z["adjust"].split("+")
    for k in keys:
        if k in ["none", "paired", "pair"] or k not in m[0]:
            continue
        b = np.array([m[i][k] for i in ix])
        if "" in b or len(set(b)) == 1:
            continue
        add = [b.astype(float)] if k == "age" else levels(b)
        if D.shape[1] + len(add) <= len(ids) // 2:
            D = np.column_stack([D] + add)
    A = l - D @ (np.linalg.pinv(D) @ l)
    sd = A.std(0, ddof=1)
    u = np.zeros(len(sd))
    for h in np.array_split(l.mean(0).argsort(), 15):
        u[h] = sd[h] / max(np.median(sd[h]), 0.05)
    sel = np.argsort(-u)[: min(700, len(sd))]
    Y = np.ascontiguousarray((A[:, sel] / np.maximum(sd[sel], 0.05)).clip(0, 4))
    genes = genes[sel]
    H = []
    stats = []
    ks = []
    rng = np.random.default_rng(seed(seedid))
    for k in (3, 4, 5):
        h, s = align([hals(Y, k, rng, steps=65)[0] for _ in range(5)])
        checks = []
        for b in range(4):
            r = hals(Y[rng.choice(len(ix), int(0.8 * len(ix)), replace=False)], k, rng, steps=65)[0]
            sim = h @ r.T
            row, col = linear_sum_assignment(-sim)
            checks.append(sim[row, col])
        st = np.median(checks, axis=0)
        for i in range(k):
            if s[i] >= 0.82 and st[i] >= 0.57:
                H.append(h[i])
                ks.append(k)
                stats.append((s[i], st[i]))
    if not H:
        return [], "unstable"
    H = np.array(H)
    sim = H @ H.T
    avail = list(range(len(ks)))
    progs = []
    while avail:
        options = []
        for a in avail:
            use = []
            for k in (3, 4, 5):
                hit = [b for b in avail if ks[b] == k and sim[a, b] >= 0.73]
                if hit:
                    use.append(max(hit, key=lambda b: sim[a, b]))
            options.append((len(use), np.mean(sim[a, use]), a, use))
        n, s, piv, comp = max(options)
        if n < 2:
            break
        h = norm(H[comp].mean(0, keepdims=True))[0]
        avail = [a for a in avail if a not in comp and H[a] @ h < 0.70]
        og = np.argsort(-h)[:50]
        progs.append(
            dict(
                component=tag(seedid + "|" + str(len(progs))),
                ranks=",".join(map(str, sorted(ks[i] for i in comp))),
                min_seed=min(stats[i][0] for i in comp),
                median_sub=np.median([stats[i][1] for i in comp]),
                cos=s,
                genes="|".join(genes[og]),
                weights="|".join("%.6g" % v for v in h[og]),
            )
        )
    return progs, ("ok" if progs else "no_repeat")


def process(arg):
    k, j, d = arg
    z, m, qc, g, C = prepare(arg)
    key = pref(k, j)
    bg = [x["gene"] for x in read("matrix/background.tsv")]
    v = {x: i for i, x in enumerate(g)}
    np.savez_compressed(
        "matrix/" + key + ".npz", X=C[:, [v[x] for x in bg]].toarray().astype(np.int32)
    )
    feat = (np.array(g), np.array([not exclude.match(x) for x in g]))
    lib = np.array([float(x["umi"]) for x in m])
    ids = defaultdict(dict)
    for i, x in enumerate(m):
        if int(x["cells"]) < 20 or int(x["umi"]) < 10000 or int(qc[x["donor"]]["kept"]) < 100:
            continue
        subject = x.get("pair") or x.get("subject") or x["donor"]
        # For repeated measures, use one condition per person for factor learning only.
        ids[x["lineage"]].setdefault(subject, []).append(i)
    progs = []
    log = []
    used = []
    for l, v0 in ids.items():
        lin = l.split("|")[0]
        level = "mixed" if lin in mix else "subtype" if k == "fine" else "broad"
        rec = dict(
            dataset=key,
            contrast=j,
            project=z["source"],
            block=block(j, z["source"]),
            disease_id=z["disease_id"],
            tissue=z["tissue"],
            lineage=lin,
            level=level,
            label=l,
            group_name=populations(l),
            n=len(v0),
        )
        ii = [min(ix, key=lambda i: tag(key + "|" + m[i]["donor"])) for ix in v0.values()]
        if k in ["sens", "combat"] or lin in mix:
            why = "pooled_or_sensitivity"
            part = []
        elif len(ii) < 12:
            why = "n_below_12"
            part = []
        else:
            part, why = train(z, m, ii, C, feat, lib, key + "|" + l)
            used.extend(dict(record=key + "_" + str(i), label=l) for i in ii)
        progs.extend(dict(**rec, **q) for q in part)
        log.append(dict(**rec, reason=why, components=len(part)))
    print(key, len(progs), flush=True)
    return progs, log, used


if __name__ == "__main__":
    sources = list(read("matrix/sources.tsv"))
    save(
        "matrix/background.tsv",
        ({"gene": y["gene"]} for y in read("matrix/genes.tsv") if int(y["n"]) == len(sources)),
    )
    with ProcessPoolExecutor(9) as pool:
        res = list(pool.map(process, list(folders()), chunksize=1))
    for fn, tb in zip(["local.tsv.gz", "status.tsv", "training.tsv.gz"], zip(*res)):
        save("modules/" + fn, itertools.chain.from_iterable(tb))
