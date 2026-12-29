from graph import *
import gc
from scipy.sparse import coo_matrix
from itertools import chain

atlas = Path("atlas")
cs = Path("clusters")
for d in [atlas, cs, cs / "parts"]:
    d.mkdir(exist_ok=True)


def linear(G, V, k, coords=None):
    ix, dist = search(G, V, k)
    w = np.exp(-(dist - dist[:, :1]) / np.maximum(0.004, dist.mean(1, keepdims=True) * 0.42))
    w /= w.sum(1, keepdims=True)
    return ix, w, dist[:, 0]


def setup():
    global D, Z, GN, Broad, Ref, MGN, Part, Temp, refs, cn, map0, models, targets, slots
    D = adj(pd.read_pickle(base / "assigned.pkl"))
    refs = {u: (D.pos.values[j], j) for u, j in D.groupby("unit").indices.items()}
    r = base / "Global"
    model = dict(np.load(r / "model.npz"))
    Z = model["Z"]
    models = {}
    Part = {}
    cn = []
    slots = {}
    targets = {}
    for a in L:
        g = base / a
        if not (g / "partition.tsv").exists():
            if (D.lineage == a).sum() >= 40 and a != "Other":
                raise RuntimeError(a)
            slots[a] = len(cn)
            cn.append(a + ".00")
            continue
        m = dict(np.load(g / "model.npz"))
        cl = pd.read_csv(g / "partition.tsv", sep="\t").cluster.values
        raw = cl.copy()
        tiny = np.flatnonzero(np.bincount(raw) < max(12, round(0.001 * len(cl))))
        cl[np.isin(cl, tiny)] = 0
        slots[a] = len(cn)
        levels = np.unique(np.r_[0, cl])
        cn.extend([a + "." + str(i).zfill(2) for i in levels])
        Part[a] = np.searchsorted(levels, cl)
        models[a] = (m, pickle.load(open(g / "adjust.pkl", "rb")), index(m["Z"], 25), len(levels))
        coords = pd.read_csv(g / "umap.tsv", sep="\t").to_numpy().astype("f")
        targets[a] = coords
    cdf = pd.DataFrame(
        dict(index=np.arange(len(cn)), cluster=cn, lineage=[x.split(".")[0] for x in cn])
    )
    cdf.to_csv(cs / "levels.tsv", sep="\t", index=False)
    print("within indices", len(cn), time.ctime())
    map0 = np.full(len(D), -1, dtype="i4")
    for a, (m, c, n, t) in models.items():
        map0[m["j"]] = np.arange(len(m["j"]))
    j = np.flatnonzero(D.anchor.values)
    label = np.array([mi[v] for v in D.predict.iloc[j]], dtype="i2")
    P = unit(np.load(base / "pc0.npy")[j])
    MGN = np.load(base / "broad.npz")["wt"]
    Broad = (index(P, 28), label)
    print("reference index", len(j), time.ctime())
    GN = (model, pickle.load(open(r / "adjust.pkl", "rb")), index(Z, 26))
    print("global index", Z.shape, time.ctime())
    for a in ["Global"]:
        while "Global graph finished" not in Path("logs/graph_final.log").read_text():
            time.sleep(1)
        time.sleep(1)
        targets[a] = pd.read_csv(base / a / "umap.tsv", sep="\t").to_numpy().astype("f")
    assert len(targets["Global"]) == len(D)
    print("ready", time.ctime())


def label(X, obs, p, P):
    orig = pd.Categorical(obs.origin, categories=L).codes.copy()
    orig[orig < 0] = mi["Other"]
    if p in conflict_projects:
        for (proj, l), q in corrections.items():
            if p == proj:
                orig[obs.label.values == l] = mi[q]
    M, C, A, B, S, mask = score(X, MGN, obs.tissue.to_numpy())
    known = orig != mi["Other"]
    i0 = np.arange(len(P))
    f, lab = Broad
    out = orig.astype("i2")
    prob = np.ones(len(P), "f")
    suspect = (~known) | (
        (A > 1.2) & (C >= 4) & (A > 1.55 * B) & (M != orig) & (S[i0, orig] < 0.28 * A)
    )
    sel = np.flatnonzero(suspect)
    method = np.zeros(len(P), "u1")
    if len(sel):
        ids, ds = search(f, unit(P[sel]), 19)
        v = vote(ids, ds, lab, mask[sel])
        r = np.arange(len(sel))
        a, b, c, m = A[sel], B[sel], C[sel], M[sel]
        strong = (a > 1.18) & (c >= 4) & (a > 1.38 * b)
        y = v.copy()
        y[r, m] += np.minimum(0.75, 0.24 * a) * (a > 1.1 * b) * (c >= 3) + 0.75 * strong
        t = y.argmax(1)
        agree = (t == m) & (c >= 3)
        conf = v[r, t]
        supported = (
            (conf >= 0.51)
            | ((conf >= 0.26) & agree)
            | ((conf >= 0.1) & agree & strong)
            | ((t == m) & strong & (c >= 5) & (a > 1.8 * b))
        )
        new = t.copy()
        new[~supported] = mi["Other"]
        # protect source annotation unless competing marker and neighborhoods agree
        change = ~known[sel] | (supported & agree & (conf >= 0.67))
        out[sel[change]] = new[change]
        prob[sel] = conf
        method[sel[change]] = 1
        method[sel[known[sel] & change]] = 2
    prob[method == 0] = np.nan
    return out, prob, method


conflict_projects = set(q[0] for q in corrections)


def one(c):
    u = c["unit"]
    d = Path(c["path"])
    r = cache(u)
    good = np.load(r / "final.npy")
    cols = np.load(r / "genes.npy")
    meta = pd.read_pickle(r / "obs.pkl").iloc[good].copy()
    if c["mode_fix"]:
        meta["mode"] = c["mode_fix"]
    meta["block"] = c["block"]
    X0 = loadx(d)
    assert len(good) == int(c["final"])
    sizes = len(good)
    p0 = np.full(sizes, -1, "i4")
    if u in refs:
        pos, v = refs[u]
        j = np.searchsorted(good, pos)
        keep = (j < sizes) & (good[np.minimum(j, sizes - 1)] == pos)
        p0[j[keep]] = v[keep]
    G = []
    A = []
    B = []
    K = []
    C = []
    T = []
    V = []
    H = []
    M = []
    N = []
    SS = []
    NN = []
    model, corr, idx = GN
    for lo in range(0, sizes, 16000):
        hi = min(lo + 16000, sizes)
        g = good[lo:hi]
        df = meta.iloc[lo:hi]
        x = norm(X0[g], int(c["scale"]))
        x = limit(x, cols, len(sid))
        pc = pcs(x, model)
        lin, prob, method = label(x, df, c["project"], pc)
        si = p0[lo:hi]
        ref = si >= 0
        lin[ref] = np.array([mi[v] for v in D.lineage.values[si[ref]]], dtype="i2")
        names = L[lin]
        p = encode(pc, df, names, corr)
        z = unit(p)
        ix, w, dist = linear(idx, z, 9)
        uv = (targets["Global"][ix] * w[:, :, None]).sum(1)
        uv[ref] = targets["Global"][si[ref]]
        dxy = np.full_like(uv, np.nan)
        cf = np.zeros(len(x.indptr) - 1, "f")
        cl = np.zeros(len(cf), "i2")
        for k in np.unique(lin):
            a = L[k]
            t = np.where(lin == k)[0]
            cl[t] = slots[a]
            if a not in models:
                continue
            mod, adj0, m, kc = models[a]
            q = pcs(x[t], mod)
            za = unit(encode(q, df.iloc[t], names[t], adj0))
            nb, w, _ = linear(m, za, 13)
            pred = np.zeros((len(t), kc), dtype="f")
            np.add.at(pred, (np.arange(len(t))[:, None], Part[a][nb]), w)
            v = pred.argmax(1)
            cf[t] = pred.max(1)
            v[cf[t] < 0.40] = 0
            cl[t] += v
            dxy[t] = (targets[a][nb] * w[:, :, None]).sum(1)
            tr = t[ref[t]]
            if len(tr):
                j = map0[si[tr]]
                cl[tr] = slots[a] + Part[a][j]
                dxy[tr] = targets[a][j]
        # exact all-profile cluster means
        levels, k = np.unique(cl, return_inverse=True)
        R = csr_matrix((np.ones(len(k), "f"), (k, np.arange(len(k)))), shape=(len(levels), len(k)))
        ss = R @ x
        x.data.fill(1)
        nn = R @ x
        SS.append((levels, ss))
        NN.append((levels, nn))
        G.append(p)
        A.append(uv)
        B.append(dxy)
        K.append(lin)
        C.append(cl)
        T.append(cf)
        V.append(prob)
        H.append(ref)
        M.append(method)
        N.append(dist)
    del X0
    v = dict(
        pc=np.vstack(G).astype("f"),
        umap=np.vstack(A),
        within=np.vstack(B),
        major=np.concatenate(K),
        cluster=np.concatenate(C),
        vote=np.concatenate(T),
        broad_vote=np.concatenate(V),
        train=np.concatenate(H),
        method=np.concatenate(M),
        distance2=np.concatenate(N),
    )
    np.savez(atlas / (u + ".npz"), **v)
    meta["cluster"] = np.concatenate(C)
    tb = (
        meta.groupby(["cluster", "label", "tissue", "mode"], observed=True, dropna=False)
        .size()
        .reset_index(name="cells")
    )
    return SS, NN, tb


def pack(job):
    i, rows = job
    f = cs / "parts" / str(i)
    if (f.with_suffix(".npz")).exists():
        return (i, "ready")
    ss = np.zeros((len(cn), len(sid)), "f")
    nn = np.zeros_like(ss)
    orig = []
    nc = 0
    for c in rows:
        try:
            S, N, tab = one(c)
        except Exception:
            print(c["unit"], traceback.format_exc(), flush=True)
            raise
        for levels, m in S:
            ss[levels] += m.toarray()
        for levels, m in N:
            nn[levels] += m.toarray()
        tab["project"] = c["project"]
        orig.append(tab)
        nc += int(c["final"])
    rr = pd.concat(orig, ignore_index=True)
    rr["lineage"] = L[0]
    rr = (
        rr.groupby(["cluster", "label", "tissue", "mode", "project"], observed=True)
        .cells.sum()
        .reset_index()
    )
    rr.to_csv(f.with_suffix(".tsv.gz"), index=False, sep="\t")
    keep = np.flatnonzero(nn.sum(1) > 0)
    np.savez(f.with_suffix(".tmp.npz"), index=keep, ss=ss[keep], nn=nn[keep])
    f.with_suffix(".tmp.npz").rename(f.with_suffix(".npz"))
    return (i, nc)


def batches(Q):
    n = 125
    sets = [[] for _ in range(n)]
    cnt = [0] * n
    for c in sorted(Q, key=lambda x: -int(x["final"])):
        a = np.argmin(cnt)
        cnt[a] += int(c["final"])
        sets[a].append(c)
    return list(enumerate(sets))


def combine():
    cdf = pd.read_csv(cs / "levels.tsv", sep="\t")
    m = len(cdf)
    S = np.zeros((m, len(sid)))
    N = np.zeros_like(S)
    f = []
    for i in sorted(int(x.stem) for x in (cs / "parts").glob("*.npz") if x.stem.isdigit()):
        x = np.load(cs / "parts" / f"{i}.npz")
        S[x["index"]] += x["ss"]
        N[x["index"]] += x["nn"]
        f.append(pd.read_csv(cs / "parts" / f"{i}.tsv.gz", sep="\t", keep_default_na=False))
    tab = pd.concat(f, ignore_index=True)
    n = np.bincount(tab.cluster, weights=tab.cells, minlength=m)
    ix = n > 0
    names = cdf.cluster.to_numpy().astype(str)
    lineage = cdf.lineage.to_numpy().astype(str)
    assert int(n.sum()) == sum(int(c["final"]) for c in read("core/atlas.tsv"))
    assert (N <= n[:, None] + 0.01).all()
    np.savez(
        cs / "expression.npz",
        symbols=symbols,
        cluster=names[ix],
        lineage=lineage[ix],
        mean=S[ix] / n[ix, None],
        detected=N[ix] / n[ix, None],
        cells=n[ix],
    )
    tab["lineage"] = lineage[tab.cluster.values]
    tab["cluster"] = names[tab.cluster.values]
    tab.to_csv(cs / "original.tsv.gz", sep="\t", index=False)
    print("all", int(n.sum()), "clusters", int(ix.sum()), time.ctime())


def main():
    setup()
    Q = [c for c in read("core/atlas.tsv") if int(c["final"]) > 0]
    print("initializing", len(Q), time.ctime(), flush=True)
    test = next(c for c in Q if 3000 < int(c["final"]) < 8000)
    one(test)
    print("passed", test["unit"], flush=True)
    todo = batches(Q)
    with mp.get_context("fork").Pool(40) as pool:
        for j, z in enumerate(pool.imap_unordered(pack, todo)):
            print(time.ctime(), j + 1, z, flush=True)
    combine()


if __name__ == "__main__":
    main()
