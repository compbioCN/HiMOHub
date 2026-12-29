from pathlib import Path
import numpy as np
import json, csv
from scipy import sparse, stats, special
from collections import Counter

W = Path(__file__).resolve().parent
A = W.parents[1]
P = A / "HiMOHub_step14/omics"
V = W.parent
LIB = [
    ("HiMOHub", ""),
    ("Hallmark", "extra30/sources/hall.gmt"),
    ("KEGG", "extra30/sources/c2.cp.kegg_legacy.gmt"),
    ("Reactome", "extra31/sources/c2.cp.reactome.gmt"),
    ("WikiPathways", "extra31/sources/c2.cp.wikipathways.gmt"),
    ("BioCarta", "extra31/sources/c2.cp.biocarta.gmt"),
    ("GO Biological Process", "extra30/sources/c5.go.bp.gmt"),
]


def definitions():
    with (P.parent / "portal/derived/families.tsv").open() as f:
        for d in csv.DictReader(f, delimiter="\t"):
            yield "HiMOHub", d["name"], d["genes"].split("|")
    for lib, file in LIB[1:]:
        for row in (V / file).read_text().splitlines():
            tag, _, *genes = row.rstrip().split("\t")
            name = tag.split("_", 1)[-1].replace("_", " ")
            if 5 <= len(genes) <= 500:
                yield lib, name, list(dict.fromkeys(genes))


defs = list(definitions())


def index():
    symbols = sorted(set(g for _, _, s in defs for g in s))
    idx = {g: i for i, g in enumerate(symbols)}
    rr = []
    cc = []
    for i, (_, _, s) in enumerate(defs):
        rr.extend([i] * len(s))
        cc.extend(idx[g] for g in s)
    return idx, sparse.csr_matrix((np.ones(len(rr)), (rr, cc)), shape=(len(defs), len(symbols)))


IDX, SETS = index()


def enrich(g, b, p, q):
    # Competitive signed ranks and overrepresentation among BH-significant genes.
    g = np.asarray(g, dtype="S64")
    unique, ix, c = np.unique(g, return_index=True, return_counts=True)
    ii = ix[(c == 1) & (unique != b"")]
    ii = ii[np.isfinite(p[ii]) & np.isfinite(b[ii])]
    n = len(ii)
    if n < 10:
        return np.empty((0, 8))
    genes = [s.decode() for s in g[ii]]
    pos = np.array([IDX.get(k, -1) for k in genes])
    observed = pos >= 0
    score = np.sign(b[ii]) * (-np.log10(np.maximum(1e-300, p[ii])))
    rank = stats.rankdata(score) - 0.5 * (n + 1)
    z = np.zeros((len(IDX), 3))
    hits = q[ii] < 0.05
    z[pos[observed], :] = np.column_stack((np.ones(n), rank, hits))[observed, :]
    total = hits.sum()
    m, delta, found = (SETS @ z).T
    use = np.flatnonzero((m >= 5) & (m < n - 3))
    if not len(use) or np.std(rank) == 0:
        return np.empty((0, 8))
    m = m[use]
    delta = delta[use]
    found = found[use]
    se = np.sqrt(m * (n - m) / (n - 1)) * np.std(rank)
    pv = 2 * special.ndtr(-abs(delta / se))
    fdr = stats.false_discovery_control(pv)
    ora = np.ones(len(use))
    use2 = found > 0
    ora[use2] = stats.hypergeom.sf(found[use2] - 1, n, total, m[use2])
    return np.column_stack(
        (use, m, 2 * delta / (m * (n - m)), pv, fdr, found, ora, stats.false_discovery_control(ora))
    )


def run(item):
    i, key = item
    try:
        dst = W / "tests" / (key + ".npy")
        if not dst.exists():
            with np.load(P / "cache" / (key + ".npz")) as a:
                e = enrich(a["gene"], a["effect"], a["p"], a["q"])
                np.save(dst, e)
        return i, key, len(np.load(dst, mmap_mode="r"))
    except Exception as e:
        return i, key, str(e)


if __name__ == "__main__":
    import multiprocessing as mp

    (W / "tests").mkdir(exist_ok=True)
    assert len([v for v in defs if v[0] == "HiMOHub"]) == 85
    print("definitions", Counter(lib for lib, _, _ in defs), flush=True)
    (W / "terms.json").write_text(json.dumps(defs))
    rows = [
        v
        for v in json.loads((V / "index/catalog.json").read_text())["rows"]
        if v["assay"] in ("Microarray", "Bulk RNA")
    ]
    tasks = [(v["idx"], k) for v in rows for k in v["tables"] if k.startswith(("ar", "br", "b"))]
    with mp.get_context("fork").Pool(5) as pool:
        for x in pool.imap_unordered(run, tasks):
            print(*x, sep="\t", flush=True)
