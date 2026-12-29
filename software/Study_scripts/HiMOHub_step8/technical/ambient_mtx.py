from ambient import *
from scipy.io import mmread
import scipy.io._fast_matrix_market as _fmm

_fmm.PARALLELISM = 1
f = next(f for f, r in rows.items() if primary(r) == "GEO/GSE138266" and raw(f))
with gzip.open(cache / f, "rb") as h:
    X = mmread(h).T.tocsr()
Y = sp.load_npz(out / f / "X.npz")
with np.load(h7 / rows[f]["folder"] / rows[f]["path"]) as q:
    assert (X[q["source_column"]] != Y).nnz == 0
U = X.sum(axis=1).A1
sel = (U >= 10) & (U <= 100)
vac = X[sel].sum(axis=0).A1.astype("i8")
assert vac.sum() >= 10000 and sel.sum() >= 200
depth = Y.sum(axis=1).A1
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
print(f, int(sel.sum()), int(vac.sum()), len(keep), int(keep.sum()))
from publish import pub

print(pub(f))
