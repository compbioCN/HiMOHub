from data import *
from scipy.optimize import linear_sum_assignment


def dec(x, n=5):
    return round(float(x), n)


def unit(h):
    return h / np.maximum(np.linalg.norm(h, axis=1, keepdims=True), 1e-15)


def fit(x, k, rng, iters=100):
    w = rng.uniform(size=(k, len(x)))
    h = unit(rng.uniform(size=(k, x.shape[1])))

    def update(a, b, z):
        cov = b @ b.T
        proj = b @ z
        for l in range(k):
            a[l] = np.maximum(1e-12, a[l] + (proj[l] - cov[l] @ a) / max(cov[l, l], 1e-12))

    for _ in range(iters):
        update(w, h, x.T)
        update(h, w, x)
        h = unit(h)
    update(w, h, x.T)
    return np.sum((x - w.T @ h) ** 2) / np.sum(x * x), h


def align(ref, h):
    return h[linear_sum_assignment(-ref @ h.T)[1]]


def cons(x, k, rng, n=12):
    z = [fit(x, k, rng) for _ in range(n)]
    z.sort(key=lambda a: a[0])
    ref = z[0][1]
    for _ in range(2):
        v = np.stack([align(ref, h) for _, h in z])
        ref = unit(v.mean(0))
    return ref, (v * ref).sum(2).mean(0), z[0][0]


def top(h, m=30):
    return np.argsort(-h, axis=-1)[..., :m]


sets = []
for k in train:
    g, x = get(k)
    s = sget(k)
    ix = [j for j, i in enumerate(s) if i["dx"] in ("PSO", "HC")]
    counts = Counter(s[j]["person"] for j in ix)
    weight = np.array([1 / counts[s[j]["person"]] for j in ix])
    weight /= weight.sum()
    sets.append((x[ix], weight))
    assert list(g) == Path("background.txt").read_text().splitlines()
sd = [np.sqrt(w @ (x - w @ x) ** 2) for x, w in sets]
ix = np.argsort(-(sd[0] * sd[1]))[:900]
genes = g[ix]
save("features.tsv", [dict(symbol=g[j], sd14905=dec(sd[0][j]), sd121212=dec(sd[1][j])) for j in ix])


def trans(x, w):
    a, b = np.percentile(x[:, ix], [10, 90], axis=0)
    return np.clip((x[:, ix] - a) / np.maximum(b - a, 1), 0, 1.3) * np.sqrt(w[:, None])


mats = [trans(x, w) for x, w in sets]
pool = np.vstack(mats)
ev = []
programs = []
models = {}
for k in range(2, 8):
    rng = np.random.default_rng(6173 + k)
    h, stab, v = cons(pool, k, rng)
    other = [cons(x, k, rng, n=7)[0] for x in mats]
    a, b = [align(h, t) for t in other]
    sim = (a * b).sum(1)
    ov = [len(set(u) & set(vv)) for u, vv in zip(top(a), top(b))]
    idx = np.argsort(-sim)
    ev.append(
        dict(
            rank=k,
            error=dec(v),
            stability=dec(min(stab)),
            mean_stab=dec(np.mean(stab)),
            mean_pair_cos=dec(np.mean(sim)),
            min_pair_cos=dec(min(sim)),
            median_overlap=dec(np.median(ov)),
            min_overlap=min(ov),
            n_supported=sum((sim >= 0.7) & (np.array(ov) >= 5) & (stab >= 0.9)),
        )
    )
    print(ev[-1], flush=True)
    for j, i in enumerate(idx):
        panel = ",".join(genes[top(h[i])])
        programs.append(
            dict(
                rank=k,
                program="SK" + str(j + 1),
                stability=dec(stab[i]),
                cosine=dec(sim[i]),
                overlap=ov[i],
                panel=panel,
            )
        )
        print("SK" + str(j + 1), round(sim[i], 3), ov[i], panel[:80], flush=True)
    models[k] = h[idx]
    save("sweep.tsv", ev)
    save("candidates.tsv", programs)
np.savez(dk / "models.npz", **{str(k): h for k, h in models.items()})
rank = max(ev, key=lambda e: e["n_supported"])["rank"]
keep = [
    r
    for r in programs
    if r["rank"] == rank and r["stability"] >= 0.90 and r["cosine"] >= 0.70 and r["overlap"] >= 5
]
idx = [int(r["program"][2:]) - 1 for r in keep]
ref = models[rank]
rng = np.random.default_rng(78601)
pid = []
for k in train:
    persons = [r["person"] for r in sget(k) if r["dx"] in ("PSO", "HC")]
    pid.append(np.unique(persons, return_inverse=True)[1])
stab = []
tables = []
for b in range(100):
    xx = []
    for x, z in zip(mats, pid):
        n = len(set(z))
        w = np.bincount(rng.integers(n, size=n), minlength=n)
        xx.append(x * np.sqrt(w[z, None]))
    h = align(ref, fit(np.vstack(xx), rank, rng)[1])
    stab.append(h)
    for i, r in zip(idx, keep):
        tables.append(
            dict(
                draw=b,
                program=r["program"],
                cos=dec(h[i] @ ref[i]),
                overlap=len(set(top(h[i])) & set(top(ref[i]))),
            )
        )
for i, r in zip(idx, keep):
    a = [t for t in tables if t["program"] == r["program"]]
    for key in ["cos", "overlap"]:
        for pr in [10, 50, 90]:
            r[key + "_p" + str(pr)] = dec(np.percentile([t[key] for t in a], pr))
save("programs.tsv", keep)
save("bootstrap.tsv", tables)
save(
    "weights.tsv",
    (
        dict(symbol=g, **{r["program"]: dec(ref[i, j], 8) for i, r in zip(idx, keep)})
        for j, g in enumerate(genes)
    ),
)
