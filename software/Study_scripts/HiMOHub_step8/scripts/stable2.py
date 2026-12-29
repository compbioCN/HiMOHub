from stagefit import *

lib2 = ct.CDLL("scripts/stable.so")


def one(c):
    u = c["unit"]
    r = cache(u)
    if (r / "simple2.npz").exists():
        return
    cols = np.load(r / "genes.npy")
    key = np.r_[keys, np.uint64(0)][cols]
    X = loadx(Path(c["path"]))
    if int(c["scale"]) > 0:
        return
    ptr = X.indptr.astype("i8", copy=False)
    idx = X.indices.astype("i4", copy=False)
    data = X.data.astype("f", copy=False)
    h = np.empty(X.shape[0], "u8")
    n = np.empty(X.shape[0], "i4")
    lib2.simple(len(h), *map(addr, [ptr, idx, data, key, h, n]))
    np.savez(r / "simple2.npz", h=h, ng=n)


def hits():
    H = []
    I = []
    U = []
    for i, c in enumerate(Q):
        r = cache(c["unit"])
        z = r / "simple2.npz"
        if not z.exists():
            continue
        t = np.load(z)
        j = np.load(r / "keep.npy")
        j = j[t["ng"][j] >= 60]
        I.append(j)
        H.append(t["h"][j])
        U.append(np.repeat(np.int32(i), len(j)))
    h = np.concatenate(H)
    ii = np.concatenate(I)
    u = np.concatenate(U)
    s = np.argsort(h, kind="stable")
    v = h[s]
    a = np.flatnonzero(v[1:] == v[:-1]) + 1
    idx = s[a]
    w = s[np.maximum.accumulate(np.where(np.r_[True, v[1:] != v[:-1]], np.arange(len(v)), 0))[a]]
    p = np.array([x["project"] for x in Q])
    q = pd.DataFrame(dict(src=p[u[idx]], dst=p[u[w]], i=u[idx], j=u[w], row=ii[idx], target=ii[w]))
    q.groupby(["src", "dst"]).size().sort_values(ascending=False).reset_index(name="hits").to_csv(
        "meta/shared2_counts.tsv", sep="\t", index=False
    )
    q.to_pickle("meta/shared2.pkl")
    print("hits", len(q))


if __name__ == "__main__":
    Q = active()
    t = Counter(q["project"] for q in Q if q["scale"] == "0")
    votes = np.zeros(len(sid))
    for c in Q:
        if c["scale"] == "0":
            g = np.load(cache(c["unit"]) / "genes.npy")
            votes += np.asarray(np.bincount(g[g >= 0], minlength=len(sid)) == 1) / t[c["project"]]
    mask = (votes / len(t) > 0.975) & np.array([g in common for g in symbols])
    score = np.bincount(sp.load_npz(base / "fit.npz").indices, minlength=len(sid))
    chosen = np.argsort(
        -(score.astype(float) * mask * np.minimum(1, np.exp((votes / len(t) - 0.992) * 100)))
    )[:2000]
    mask[:] = False
    mask[chosen] = True
    keys = np.array([int(tag(g)[:16], 16) for g in symbols], "u8") * mask
    np.save("meta/stable2_genes", symbols[mask])
    print(sum(mask))
    with mp.get_context("fork").Pool(30) as t:
        for a, b in enumerate(t.imap_unordered(one, sorted(Q, key=lambda x: -int(x["n"])))):
            if a % 500 == 0:
                print(a, time.ctime())
    hits()
