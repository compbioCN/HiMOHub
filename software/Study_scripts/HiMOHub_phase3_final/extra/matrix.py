from loc import *
import gzip, numpy as np, scipy.sparse as sp
from scipy.io import mmread
import scipy.io._fast_matrix_market as fmm

fmm.PARALLELISM = 2


def mtx(tag):
    target = cache / (tag + ".npz")
    if not target.exists():
        f = cp(tag)
        with checked_open(f, "rb") as cursor:
            A = mmread(cursor)
        assert (
            A.data.min() >= 0
            and A.data.max() < 2**30
            and (A.dtype.kind in "iu" or np.all(A.data == np.floor(A.data)))
        )
        A.data = A.data.astype(np.int32)
        m = A.T.tocsr()
        m.eliminate_zeros()
        del A
        sp.save_npz(target, m, compressed=False)
    else:
        m = sp.load_npz(target)
    return m


if __name__ == "__main__":
    for t in sys.argv[1:]:
        m = mtx(t)
        print(t, m.shape, m.nnz, flush=True)
        del m
