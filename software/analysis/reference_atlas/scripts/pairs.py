from stable2 import *


def task(i):
    from stable2 import lib2

    c, cols = i
    u = c["unit"]
    r = cache(u)
    g = np.load(r / "genes.npy")
    key = np.r_[cols, np.uint64(0)][g]
    X = loadx(Path(c["path"]))
    ptr = X.indptr.astype("i8", copy=False)
    idx = X.indices.astype("i4", copy=False)
    data = X.data.astype("f", copy=False)
    h = np.empty(X.shape[0], "u8")
    n = np.empty(X.shape[0], "i4")
    lib2.simple(len(h), *map(addr, [ptr, idx, data, key, h, n]))
    j = np.load(r / "keep.npy")
    j = j[n[j] >= 100]
    return h[j], j


if __name__ == "__main__":
    Q = active()
    P = defaultdict(list)
    for i, c in enumerate(Q):
        if c["scale"] == "0":
            P[c["project"]].append(i)
    keys = np.array([int(tag(z)[:16], 16) for z in symbols], "u8")
    tested = set()
    rr = []
    with mp.get_context("fork").Pool(20) as t:
        for fn in ["meta/shared_counts.tsv", "meta/shared2_counts.tsv"]:
            while not Path(fn).exists():
                time.sleep(2)
            for x in read(fn):
                a, b = x["src"], x["dst"]
                if a == b or tuple(sorted([a, b])) in tested:
                    continue
                tested.add(tuple(sorted([a, b])))
                if a == "GEO/GSE136831" and "9f2226" in b:
                    continue
                group = P[a] + P[b]
                w = keys.copy()
                for i in group:
                    g = np.load(cache(Q[i]["unit"]) / "genes.npy")
                    w[np.bincount(g[g >= 0], minlength=len(sid)) != 1] = 0
                if (w != 0).sum() < 4000:
                    continue
                arr = t.map(task, [(Q[i], w) for i in group], chunksize=1)

                def df(g, vals):
                    return pd.concat(
                        [pd.DataFrame(dict(unit=i, row=j), index=h) for i, (h, j) in zip(g, vals)],
                        axis=0,
                    )

                aa = df(P[a], arr)
                bb = df(P[b], arr[len(P[a]) :])
                z = aa[~aa.index.duplicated()].join(
                    bb[~bb.index.duplicated()], how="inner", lsuffix="_s", rsuffix="_t"
                )
                print(
                    a[:15], b[:15], len(aa), len(bb), len(z), int(np.count_nonzero(w)), flush=True
                )
                rr.append(pd.DataFrame(dict(i=z.unit_s, j=z.unit_t, row=z.row_s, target=z.row_t)))
    pd.concat(rr, ignore_index=True).to_pickle("meta/pair_hits.pkl")
