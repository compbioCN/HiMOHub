"""Screen protein interactions with all-subunit specificity and same-donor support."""

from build_tf import *
from scipy.stats import hypergeom


def vocab():
    def read(key):
        return csv.DictReader((H / "sources" / (key + ".tsv")).open(), delimiter="\t")

    cx = {r["key"]: [g for k, g in r.items() if k != "key" and g] for r in read("complex")}
    cf = {r["key"]: [g for k, g in r.items() if k != "key" and g] for r in read("cofactor")}
    pairs = []
    genes = set()
    pathways = set()
    discarded = []
    for r in read("interaction"):
        if r["annotation"] == "Non-protein Signaling":
            continue
        a, b = [cx.get(r[k], [r[k]]) for k in ("ligand", "receptor")]
        if not all(g in e.GI for g in a + b):
            discarded.append(r["key"])
            continue
        genes.update(a + b)
        pathways.add(r["pathway_name"])
        cof = {
            k: cf.get(r[k], [r[k]])
            for k in ("agonist", "antagonist", "co_A_receptor", "co_I_receptor")
            if r[k]
        }
        pairs.append(
            dict(
                key=r["key"],
                ligand=a,
                receptor=b,
                path=r["pathway_name"],
                family=r["annotation"],
                evidence=r["evidence"],
                cofactors=cof,
                version=r["version"],
            )
        )
    x = dict(pairs=pairs, genes=sorted(genes), pathways=sorted(pathways), unmapped=discarded)
    atomic(D / "cellchat.json", x)
    return x


lib = ct.CDLL(str(H / "lr31.so"))
lib.collect.argtypes = [ct.c_int] * 5 + [ct.c_void_p] * 6
lib.adjust.argtypes = [ct.c_int] * 2 + [ct.c_void_p] * 10


def arrays(*args):
    for x in args:
        assert x.flags.c_contiguous
        yield x.ctypes.data


def donors(i, dest):
    n = e.study(i)["n"]
    with np.load(H.parent / "sc30/qc" / f"{i}.npz") as f:
        donor = f["donor"].astype("i4")
    assert n == len(donor)
    if donor.max() == 0:
        return {k: 0 for k in levels}
    nd = donor.max() + 1
    labels = {}
    indices = []
    full = []
    offset = 0
    with np.load(sc.path(i) / "layout.npz") as f:
        for level in levels:
            ids = donor + nd * f[level].astype("i4")
            nrows = np.bincount(ids)
            valid = np.flatnonzero((nrows >= 5) & (np.arange(len(nrows)) % nd != 0))
            lookup = np.full(len(nrows), -1, "i4")
            lookup[valid] = np.arange(len(valid)) + offset
            indices.append(lookup[ids])
            full.extend(nrows[valid])
            labels[level] = (valid // nd, valid % nd, offset, offset + len(valid))
            offset += len(valid)
    ix = np.ascontiguousarray(np.stack(indices), dtype="i4")
    det = np.zeros((offset, len(genes)), "i4")
    meas = np.zeros_like(det)
    for u, k, j in sc._UNITS[i]:
        loc = sc.path(i) / str(u)
        ptr, row, val = [
            np.load(loc / (b + ".npy"), mmap_mode="r") for b in ["ptr", "row", "value"]
        ]
        assert ptr.dtype == row.dtype == np.int32 and val.dtype == np.float32
        rc = lib.collect(
            len(genes), len(indices), n, offset, k, *arrays(genes, ptr, row, val, ix, det)
        )
        assert rc == 0
        sizes = np.bincount(ix[:, k : k + j].ravel() + 1, minlength=offset + 1)[1:]
        meas += np.asarray(sizes[:, None] * sc._COVER[u, genes], dtype="i4")
    assert (det <= meas).all()
    res = {}
    for level, (cat, people, a, b) in labels.items():
        ncover = (meas[a:b] >= 0.8 * np.asarray(full[a:b])[:, None]) & (meas[a:b] >= 5)
        positive = ncover & (det[a:b] >= 2) & (det[a:b] * 10 >= meas[a:b])
        np.savez(
            dest / ("linked_" + level + ".npz"),
            cat=cat,
            people=people,
            covered=np.packbits(ncover, axis=1),
            seen=np.packbits(positive, axis=1),
        )
        res[level] = int(len(set(people)))
    return res


def analysis(i, level, dest):
    src = sc.path(i)
    with np.load(src / (level + "_agg.npz")) as f:
        m = f["n"][genes].astype("i4")
        positive = f["p"][genes].astype("i4")
        s = f["s"][genes].astype("d")
    N = np.asarray(e.study(i)["levels"][level]["n"])
    keep = np.flatnonzero(N >= 5)
    n = e.study(i)["n"]
    M = m.sum(axis=1)[:, None]
    J = positive.sum(axis=1)[:, None]
    usable = (m >= 5) & (m >= 0.8 * N[None, :])
    seen = usable & (positive >= 2) & (positive * 10 >= m)
    valid = usable & ((M - m) >= 5) & ((M - m) >= 0.8 * (n - N)[None, :])
    tests = seen & valid
    p = np.where(valid, 1.0, np.nan)
    r, c = np.where(tests)
    if len(r):
        p[r, c] = np.maximum(1e-300, hypergeom.sf(positive[r, c] - 1, M[r, 0], J[r, 0], m[r, c]))
    mean = s / np.maximum(1, m)

    def aggregate(v, style=np.minimum, dtype="f"):
        w = style.reduceat(v[subunits, :][:, keep], ptr, axis=0)
        return [np.ascontiguousarray(w[j::2], dtype=dtype) for j in (0, 1)]

    L, R = aggregate(np.where(seen, mean, 0))
    P, U = aggregate(p, np.maximum, "d")
    tested = (np.isfinite(P).astype("f").T @ np.isfinite(U).astype("f")).astype("i4")
    measured = [x.astype("f") for x in aggregate(usable)]
    measured = (measured[0].T @ measured[1]).astype("i4")
    cnt = ((L > 0).astype("f").T @ (R > 0).astype("f")).astype("i4")
    index = np.cumsum(np.r_[0, cnt.ravel()], dtype="i8")
    ids = np.full(index[-1], -1, "i4")
    pv = np.full(index[-1], np.nan, "d")
    qv = pv.copy()
    sig = np.zeros_like(cnt)
    rc = lib.adjust(
        len(ref["pairs"]), len(keep), *arrays(L, R, P, U, index, tested, ids, pv, qv, sig)
    )
    assert rc == 0 and np.all(ids >= 0)
    np.savez(
        dest / ("cci_" + level + ".npz"),
        keep=keep,
        L=L,
        R=R,
        tested=tested,
        measured=measured,
        count=cnt,
        sig=sig,
        index=index,
        ids=ids.astype("u2"),
        p=pv,
        q=qv,
        sub_n=m[:, keep],
        sub_pos=positive[:, keep],
        sub_mean=mean[:, keep].astype("f"),
        sub_p=p[:, keep],
    )
    npath = len({ref["pairs"][j]["path"] for j in np.unique(ids)})
    return dict(
        groups=len(keep),
        measured=int(measured.sum()),
        tested=int(tested.sum()),
        candidates=len(ids),
        tested_hits=int(np.isfinite(qv).sum()),
        enriched=int(sig.sum()),
        pathways=npath,
    )


def task(i):
    try:
        start = time.monotonic()
        dest = D / str(i)
        if (dest / "lr.json").exists():
            return i, "skip"
        n = donors(i, dest)
        out = {k: dict(donors=n[k], **analysis(i, k, dest)) for k in levels}
        atomic(dest / "lr.json", out)
        return i, round(time.monotonic() - start, 2), sum(r["candidates"] for r in out.values())
    except Exception:
        return i, "ERROR", traceback.format_exc()


if __name__ == "__main__":
    os.umask(0o077)
    ref = vocab()
    print(len(ref["pairs"]), len(ref["pathways"]), len(ref["genes"]))
    genes = np.array([e.GI[g] for g in ref["genes"]], "i4")
    blocks = [p[k] for p in ref["pairs"] for k in ("ligand", "receptor")]
    subunits = np.array([ref["genes"].index(g) for b in blocks for g in b], "i4")
    ptr = np.cumsum([0] + list(map(len, blocks[:-1])))
    with get_context("fork").Pool(13) as pool:
        for row in pool.imap_unordered(
            task, sorted(range(260), key=lambda i: -sc._STUDIES[i]["n"])
        ):
            print(*row, flush=True)
