"""Specificity screen for remaining unfiltered droplets. No inferred donors."""

from dedup import *
import h5py, io
from scipy.special import betainc, betaincinv


def ambient(f):
    v = rows[f]
    if v["format"] != "h5":
        return None
    path = cache / f
    if v["name"].endswith(".gz"):
        path = io.BytesIO(gzip.open(path, "rb").read())
    with h5py.File(path, "r", locking=False) as z:
        if "matrix" in z:
            M = z["matrix"]
            F = M["features"]
            use = (
                F["feature_type"].asstr()[:] == "Gene Expression"
                if "feature_type" in F
                else np.ones(len(F["name"]), bool)
            )
        else:
            M = z[next(k for k in z if k.lower() in ("grch38", "hg19", "hg38", "grch37"))]
            use = np.ones(len(M["gene_names"]), bool)
        ng, nb = map(int, M["shape"][:])
        X = sp.csr_matrix((M["data"][:], M["indices"][:], M["indptr"][:]), shape=(nb, ng))
        if not use.all():
            X = X[:, use]
        U = X.sum(axis=1).A1
        sel = (U >= 10) & (U <= 100)
        vac = X[sel].sum(axis=0).A1.astype("i8")
        if vac.sum() < 10000 or sel.sum() < 200:
            return None
        with np.load(h7 / v["folder"] / v["path"]) as q:
            ix = q["source_column"]
            depth = q["total_umi"]
        Y = X[ix]
        Y.sum_duplicates()
        assert np.array_equal(U[ix], depth)
        p = betaincinv(vac + 1, vac.sum() - vac + 1, 0.99)
        a = np.where(Y.data >= 4)[0]
        b = np.searchsorted(Y.indptr, a, side="right") - 1
        r = Y.data[a].astype("i8")
        w = betainc(r, depth[b] - r + 1, p[Y.indices[a]])
        m = np.bincount(b[w <= 0.01 / len(p)], minlength=Y.shape[0])
        keep = m >= 2
        np.savez_compressed(
            "ambient/" + f + ".npz",
            keep=keep,
            hits=m.astype("i4"),
            barcodes=int(sel.sum()),
            molecules=int(vac.sum()),
        )
        return [v["project"], f, int(sel.sum()), int(vac.sum()), len(keep), int(keep.sum())]


if __name__ == "__main__":
    ex = key("exclusions.tsv")
    Path("ambient").mkdir(exist_ok=True)
    for f, v in rows.items():
        if f in ex or not raw(f):
            continue
        try:
            print(f, json.dumps(ambient(f)), flush=True)
        except Exception as e:
            print(f, str(e), flush=True)
