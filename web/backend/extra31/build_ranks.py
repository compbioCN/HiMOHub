"""Full study rank contrasts. Gene labels are mapped to the cellular landscape symbol index."""

from build_tf import *
from scipy.stats import false_discovery_control
from scipy.special import kolmogorov, ndtr
from scipy.sparse import csr_matrix
from functools import lru_cache

ks = ct.CDLL(str(e.H / "rank30.so")).enrich
ks.restype = None
ks.argtypes = [ct.c_int] * 2 + [ct.c_void_p] * 5


def vocab():
    spans = {}
    terms = []
    ii = []
    jj = []
    selected = {
        "Reactome": "c2.cp.reactome",
        "WikiPathways": "c2.cp.wikipathways",
        "BioCarta": "c2.cp.biocarta",
        "Cell signatures": "c8.all",
    }
    chip = {"ENCODE": "ENCODE_TF_ChIP-seq_2015", "ChEA": "ChEA_2022"}
    for key, src in {**selected, **chip}.items():
        off = len(terms)
        for line in (H / "sources" / (src + ".gmt")).read_text().splitlines():
            name, url, *ids = line.split("\t")
            text = name.lower().split()
            if key == "ENCODE" and "hg19" not in text:
                continue
            if key == "ChEA" and "human" not in text:
                continue
            target = sorted({e.GI[q.upper()] for q in ids if q.upper() in e.GI})
            if len(target) < 15:
                continue
            if key in selected:
                ii.extend(target)
                jj.extend([len(terms)] * len(target))
            terms.append([name, url, target])
        spans[key] = [off, len(terms)]
    hp = spans["ENCODE"][0]
    mk = csr_matrix((np.ones(len(ii), "b"), (ii, jj)), shape=(len(e.G), hp))
    assert mk.indptr.dtype == mk.indices.dtype == np.int32
    rows = []
    cols = []
    v = []
    for j, (label, url, gs) in enumerate(terms[hp:]):
        rows.extend([j] * len(gs))
        cols.extend(gs)
        v.extend([1] * len(gs))
    spans["DoRothEA"] = [len(terms), len(terms) + len(net)]
    for k, ts in net:
        gs = [j for j, s, t in ts]
        rows.extend([len(terms) - hp] * len(gs))
        cols.extend(gs)
        v.extend([s for j, s, t in ts])
        terms.append([k, "", gs])
    sig = csr_matrix((np.array(v, "d"), (rows, cols)), shape=(len(terms) - hp, len(e.G)))
    assert sig.nnz == len(v)
    atomic(D / "terms.json", dict(spans=spans, terms=terms))
    return mk, sig, spans


def fdr(a):
    p = np.asarray(a)
    ok = np.isfinite(p)
    q = np.full(p.shape, np.nan)
    if ok.any():
        q[ok] = false_discovery_control(p[ok])
    return q


def score(i, level):
    ids = e.study(i)["levels"][level]["groups"]
    rank = e.ranked(i, level)[0]
    h = mk.shape[1]
    s = h + sig.shape[0]
    nrows = len(ids)
    K = np.zeros((nrows, s), "u2")
    Z = np.full((nrows, s), np.nan, "f4")
    ES = np.full((nrows, h), np.nan, "f4")
    V = np.zeros((nrows, len(e.G)), "d")
    for k, r in enumerate(rank):
        order = r[r >= 0].astype("i4")
        n = len(order)
        assert n >= 50
        V[k, order] = np.arange(n, 0, -1)
        count = np.zeros(h, "i4")
        es = np.zeros(h, "f4")
        ks(n, h, *(a.ctypes.data for a in (order, mk.indptr, mk.indices, count, es)))
        val = (count >= 15) & (count <= 500) & (count <= n / 2)
        z = np.sqrt(count[val] * (1 - count[val] / n))
        K[k, :h] = count
        Z[k, :h][val] = es[val] * (z + 0.12 + 0.11 / z)
        ES[k, val] = es[val]
    if nrows:
        n = (V > 0).sum(axis=1)[:, None]
        M = (V > 0).astype("d").T.copy()
        sums = (sig @ V.T.copy()).T
        positive = (sig @ M).T
        counts = (abs_sig @ M).T
        K[:, h:] = counts
        numerator = sums - positive * (n + 1) / 2
        # Null mean and variance under permutation of ranks at fixed signed weights.
        variance = (n + 1) / 12 * (n * counts - positive**2)
        ok = (variance > 0) & (counts >= 15) & (n - counts >= 15)
        Z[:, h:][ok] = numerator[ok] / np.sqrt(variance[ok])
    P = np.full(Z.shape, np.nan, "f8")
    P[:, :h] = kolmogorov(np.abs(Z[:, :h].astype("d")))
    P[:, h:] = 2 * ndtr(-np.abs(Z[:, h:].astype("d")))
    Q = np.full(Z.shape, np.nan, "f8")
    summary = {}
    for family, (a, b) in spans.items():
        vals = P[:, a:b]
        for k in range(nrows):
            Q[k, a:b] = fdr(vals[k])
        summary[family] = int(np.isfinite(vals).sum())
        assert np.array_equal(np.isfinite(Q[:, a:b]), np.isfinite(vals))
    np.savez(D / str(i) / (level + ".npz"), k=K, z=Z, es=ES, p=P, q=Q, ids=ids)
    return summary


def task(i):
    try:
        t = time.monotonic()
        dst = D / str(i)
        dst.mkdir(exist_ok=True)
        if (dst / "ranks.json").exists():
            return i, "skip"
        results = {level: score(i, level) for level in levels}
        atomic(dst / "ranks.json", results)
        return i, round(time.monotonic() - t, 2), sum(sum(u.values()) for u in results.values())
    except Exception:
        return i, "ERROR", traceback.format_exc()


if __name__ == "__main__":
    os.umask(0o077)
    net = e.load(D / "network.json")
    mk, sig, spans = vocab()
    abs_sig = abs(sig)
    print(spans, sig.shape, flush=True)
    with get_context("fork").Pool(9) as pool:
        for row in pool.imap_unordered(task, range(260)):
            print(*row, flush=True)
