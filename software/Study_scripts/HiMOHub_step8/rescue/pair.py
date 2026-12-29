from cells import *

p = "GEO/GSE137029"
k, j = [k for k in profiles[p] if files[k]["format"] == "mtx"]


def gen(k):
    return [x["gene"] for x in rows(units / k / "genes.tsv")]


def cb(k):
    return set(gzip.open(loc(files[k]["barcode_file"]), "rt").read().splitlines())


genes = [gen(k), gen(j)]
shared = sorted(set.intersection(*[set(v) for v in genes]))
weights = dict(
    zip(shared, np.random.default_rng(41).integers(-(2**59), 2**59, len(shared), dtype="int64"))
)
print("common_genes", len(shared), "common_full_barcodes", len(cb(k) & cb(j)), flush=True)


def fingerprint(k, g):
    X = sp.load_npz(units / k / "X.npz")
    pr = np.array([weights.get(s, 0) for s in g], dtype="int64")
    r = np.zeros(X.shape[0], dtype=np.int64)
    for i in range(0, len(r), 20000):
        r[i : i + 20000] = X[i : i + 20000] @ pr
    print(files[k]["name"], len(r), len(np.unique(r)), flush=True)
    return r


r = fingerprint(k, genes[0])
s = fingerprint(j, genes[1])
print("common_vector_fingerprints", len(np.intersect1d(r, s)), flush=True)
