"""Spatial graph, expression ranking, atlas projection and pair screen for every available section."""

from pathlib import Path
import numpy as np, scipy.sparse as sp, scipy.stats as st
from scipy.spatial import cKDTree
from scipy.cluster.vq import kmeans2
from scipy.spatial.distance import cdist
import multiprocessing as mp, ctypes as ct, sys, csv, json, traceback, re, hashlib, os, functools

H = Path(__file__).resolve().parent
A = H.parents[1] / "cellular_landscape/portal/explorer"
groups = list(csv.DictReader((A / "groups.tsv").open(), delimiter="\t"))
studies = json.loads((A / "studies.json").read_text())
assert (
    sum(int(r["profiles"]) for r in groups if r["project"])
    == 23031807
    == sum(r["n"] for r in studies)
)
sym = np.array((A / "genes.tsv").read_text().splitlines()[1:])
M, N = [np.load(A / (k + ".npy"), mmap_mode="r") for k in ["mean", "measured"]]
pairs = json.loads((H.parent / "extra30/data/pairs.json").read_text())
engine = ct.CDLL(str(H / "sparse30.so")).analyze
engine.restype = None
engine.argtypes = [ct.c_int, ct.c_int] + [ct.c_void_p] * 7 + [ct.c_int, ct.c_void_p, ct.c_void_p]


def ptr(a):
    assert a.flags.c_contiguous
    return ct.c_void_p(a.ctypes.data)


def graph(xy, block, grid):
    n = len(xy)
    if grid == "knn":
        u = []
        v = []
        for f in np.unique(block):
            ids = np.flatnonzero(block == f)
            if len(ids) < 2:
                continue
            dst, ng = cKDTree(xy[ids]).query(xy[ids], k=min(7, len(ids)))
            i, j = np.nonzero(
                (ng != np.arange(len(ids))[:, None]) & (dst <= 1.5 * np.median(dst[:, -1]))
            )
            u.append(ids[i])
            v.append(ids[ng[i, j]])
        i, j = np.concatenate(u), np.concatenate(v)
    else:
        assert len(np.unique(xy, axis=0)) == n
        i, j = cKDTree(xy).query_pairs(1.01, output_type="ndarray").T
    g = sp.csr_matrix((np.ones(len(i), "f"), (i, j)), shape=(n, n))
    g = g.maximum(g.T)
    if g.nnz < 2:
        raise ValueError("no adjacency")
    return g


def fit(p):
    if (p / "result.json").exists():
        return
    m = json.loads((p / "meta.json").read_text())
    n = m["n"]
    o = dict(np.load(p / "map.npz"))
    d = o["depth"].astype("d")
    genes = np.load(p / "genes.npy")
    g = len(genes)
    ix = {s.upper(): i for i, s in enumerate(genes)}
    X = sp.csc_matrix(
        tuple(np.load(p / (k + ".npy"), mmap_mode="r") for k in ("data", "ind", "ptr")),
        shape=(n, g),
    )
    X.sort_indices()
    assert X.has_canonical_format
    G = graph(o["xy"], o["block"], m["grid"])
    sp.save_npz(p / "graph.npz", G, compressed=False)
    combos = []
    pairs0 = []
    freq = np.diff(X.indptr)
    for a, b in pairs:
        r = [sorted([ix.get(s, -1) for s in v.split("_")], key=lambda j: freq[j]) for v in (a, b)]
        if any(j < 0 for v in r for j in v):
            continue
        pairs0.append((a, b))
        combos.append(sum([v + [-1] * (10 - len(v)) for v in r], []))
    combos = np.array(combos, dtype="i4")
    results = np.zeros((len(pairs0), 6), "d")
    ans = np.full((g, 2), np.nan, "d")
    PP = X.indptr.astype("i8")
    for arr in [X.indices, X.data, G.indptr, G.indices]:
        assert arr.dtype == np.int32
    engine(
        n,
        g,
        *[ptr(x) for x in [X.data, X.indices, PP, G.indptr, G.indices, d, ans]],
        len(combos),
        ptr(combos),
        ptr(results),
    )
    S0 = float(G.nnz)
    S1 = S0 * 2
    S2 = 4 * np.sum(np.diff(G.indptr).astype("d") ** 2)
    a = n * ((n * n - 3 * n + 3) * S1 - n * S2 + 3 * S0 * S0)
    b = ans[:, 1] * ((n * n - n) * S1 - 2 * n * S2 + 6 * S0 * S0)
    null = -1 / (n - 1)
    var = (a - b) / ((n - 1) * (n - 2) * (n - 3) * S0**2) - null**2
    z = (ans[:, 0] - null) / np.sqrt(np.where(var > 0, var, np.nan))
    valid = np.flatnonzero(np.isfinite(z))
    pv = st.norm.sf(z[valid])
    qv = st.false_discovery_control(pv) if valid.size else pv
    rank = np.argsort(-ans[valid, 0], kind="stable")
    idx = valid[rank]
    np.savez(p / "svg.npz", index=idx, freq=freq[idx], I=ans[idx, 0], p=pv[rank], q=qv[rank])
    ranks = np.argsort(-results[:, 3])
    idx = ranks[results[ranks, 2] > 0]
    lr = [list(pairs0[k]) + [int(v) for v in results[k, :3]] + results[k, 3:].tolist() for k in idx]
    (p / "lr.json").write_text(json.dumps(lr))
    m.update(
        edges=G.nnz // 2,
        svg=len(idx) * 0 + len(rank),
        fdr=int(np.sum(qv < 0.05)),
        pairs=len(lr),
        assayed_pairs=len(combos),
    )
    project(p, o, X, d, genes, ix, G, m)
    (p / "result.json").write_text(json.dumps(m))
    print(m["id"], n, len(rank), len(lr), m["edges"], flush=True)


REGIONS = {
    "Brain": "brain|cortex|cereb|hippocamp",
    "Oral mucosa": "oral|gingiv",
    "Gingiva": "oral|gingiv",
    "Synovium": "synovium|synovial membrane",
    "Lung": "lung|bronch|alveol",
    "Ileum": "ileum|ileal|small intestine",
    "Ileum and colon": "ileum|ileal|small intestine|colon|rectum",
    "Duodenum": "ileum|ileal|small intestine",
    "Small intestine": "ileum|ileal|small intestine",
    "Colon": "colon|rectum",
    "Kidney": "kidney|renal",
    "Coronary artery": "artery",
    "Skin": "skin",
    "Salivary gland": "salivary|labial",
}


@functools.lru_cache(maxsize=25)
def ref(tissue):
    keys = [
        "B",
        "T",
        "Plasma",
        "NK",
        "MonoMac",
        "DC",
        "Mast",
        "Neutrophil",
        "Endothelial",
        "Fibroblast",
        "Mural",
        "Epithelial",
    ]
    if tissue == "Brain":
        keys = [
            "T",
            "B",
            "MonoMac",
            "Endothelial",
            "Mural",
            "Microglia",
            "Neuron",
            "Oligodendrocyte",
            "OPC",
            "Astrocyte",
        ]
    same = {
        s["project"]
        for s in studies
        if sum(n for k, n in s["tissue"].items() if re.search(REGIONS.get(tissue, "(?!)"), k, re.I))
        >= 0.8 * s["n"]
    }
    med = []
    sources = []
    for k in keys:
        ok = [
            j
            for j, r in enumerate(groups)
            if r["project"] and r["lineage"] == k and int(r["profiles"]) >= 80
        ]
        sub = [j for j in ok if groups[j]["project"] in same]
        use = sub if len(sub) >= 2 else ok
        if not use:
            continue
        num = np.where(N[:, use] >= 50, M[:, use], 0)
        avg = np.sum(num, 1) / np.maximum(np.sum(N[:, use] >= 50, 1), 1)
        med.append(avg)
        sources.append(
            dict(lineage=k, matched=len(sub) >= 2, projects=[groups[j]["project"] for j in use])
        )
    return np.array(med, dtype="f").T, sources


def project(p, o, X, d, genes, ix, G, m):
    raw, refmeta = ref(m["tissue"])
    keep = np.array(
        [ix.get(s, -1) if not re.match("^MT-|^RPS|^RPL|^HLA-|^MALAT1$", s) else -1 for s in sym]
    )
    idx = np.flatnonzero(keep >= 0)
    mu = raw[idx]
    g = keep[idx]
    idx2 = mu.max(1) > 0.015
    mu, g = mu[idx2], g[idx2]
    specificity = mu / np.maximum(0.01, np.sum(mu, axis=1))[:, None]
    fac = specificity * np.sqrt(mu)
    markers = set()
    for j in range(fac.shape[1]):
        markers.update(np.argsort(-fac[:, j])[:25])
    ix2 = sorted(markers)
    B = mu[ix2].copy()
    sel = g[ix2]
    norm = np.linalg.norm(B, axis=0)
    assert np.all(norm > 0)
    B /= norm
    Pd = B.T @ B + 0.03 * np.eye(B.shape[1], dtype="f")
    step = 1 / np.linalg.eigvalsh(Pd).max()
    Z = X[:, sel].tocsr().astype("f")
    Z.data = np.log1p(Z.data * (10000 / d).astype("f").repeat(np.diff(Z.indptr)))
    b = Z @ B
    a = np.zeros_like(b)
    for _ in range(28):
        a += step * (b - a @ Pd)
        np.maximum(a, 0, out=a)
    a /= np.maximum(1.0e-8, np.sum(a, 1))[:, None]
    np.save(p / "weights.npy", a)
    keys = [s["lineage"] for s in refmeta]
    native = bool(len(o["labels"]) and o["labels"][0])

    def assoc(a):
        # Pearson across sites, edge enrichment metric with degree weighted expectation
        sh = G @ a
        obs = (a.T @ sh).astype("d") / G.nnz
        t = (np.diff(G.indptr) @ a) / G.nnz
        expect = np.outer(t, t)
        with np.errstate(divide="ignore", invalid="ignore"):
            r = np.corrcoef(a.T)
            ratio = obs / expect

        def clean(x):
            return [[round(float(v), 6) if np.isfinite(v) else None for v in row] for row in x]

        return dict(r=clean(r), fold=clean(ratio))

    met = assoc(a)
    met["names"] = keys
    met["measured"] = int((a.sum(1) > 0).sum())
    layers = dict(atlas=met)
    if native:
        types, code = np.unique(o["labels"], return_inverse=True)
        active = np.eye(len(types), dtype="f")[code]
        # Within-neighbourhood composition for the correlation, contacts for the fold
        z = assoc(active)
        local = (G @ active) / np.maximum(1, np.diff(G.indptr))[:, None]
        z["r"] = assoc(local)["r"]
        z["names"] = types.tolist()
        z["measured"] = len(a)
        layers["native"] = z
    (p / "association.json").write_text(json.dumps(layers, allow_nan=False))
    (p / "reference.json").write_text(
        json.dumps(dict(markers=genes[sel].tolist(), references=refmeta))
    )
    # Descriptive domains in smoothed reference space
    near = (G @ a) / np.maximum(1, np.diff(G.indptr))[:, None].astype("f")
    y = (a + near) * 0.5
    rng = np.random.default_rng(17)
    chosen = rng.choice(len(a), min(len(a), 6000), replace=False)
    count = min(7, max(2, int(np.sqrt(len(a) / 20))), len(np.unique(y[chosen], axis=0)))
    c, cl = kmeans2(y[chosen], count, iter=25, minit="++", seed=17)
    codes = np.argmin(cdist(y, c), axis=1).astype("i2")
    np.save(p / "domains.npy", codes)
    m.update(domains=len(np.unique(codes)), native=native, markers=len(sel))


def work(p):
    try:
        fit(p)
    except Exception:
        print("FAILED", p.name, flush=True)
        traceback.print_exc()


if __name__ == "__main__":
    ps = sorted(f.parent for f in (H / "data").glob("*/meta.json"))
    if len(sys.argv) > 1:
        ps = [p for p in ps if p.name in sys.argv[1:]]
    with mp.get_context("fork").Pool(5) as pool:
        pool.map(work, ps, chunksize=1)
