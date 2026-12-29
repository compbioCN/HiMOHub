from inputs import *
import scipy.sparse as sp
from concurrent.futures import ThreadPoolExecutor

F = R / "reference_atlas"
C = V / "perstudy"
idx = np.load(F / "release/analysis_rows.npy", mmap_mode="r")
assert len(idx) == 23031807
u = pd.read_table(C / "units.tsv")
u = u[u.project == "GEO/GSE282122"]
d = pd.read_pickle(V / "follow/private/gut.pkl")
names = (C / "genes.txt").read_text().splitlines()


def work(r):
    s, e = np.searchsorted(idx, [r.start, r.stop])
    assert (s, e, e - s) == (r.a, r.b, r.keep)
    assert r.scale == "counts"
    U = F / "core/units" / r.unit
    sub = np.load(U / "final.npy")[idx[s:e] - r.start]
    mat = sp.load_npz(F / r.matrix).tocsr()[sub]
    col = np.load(U / "genes.npy")
    assert (mat.data >= 0).all() and (mat.data == np.floor(mat.data)).all()
    f = np.bincount(
        col[col >= 0], weights=mat.sum(axis=0, dtype="int64").A1[col >= 0], minlength=len(names)
    )
    cov = np.bincount(col[col >= 0], minlength=len(names)) > 0
    f[~cov] = np.nan
    return f, int(mat.sum(dtype="int64")), mat.nnz


if __name__ == "__main__":
    with ThreadPoolExecutor(6) as pool:
        results = list(pool.map(work, u.itertuples()))
    raw = pd.DataFrame([v[0] for v in results], index=u.index, columns=names)
    depth = pd.Series([v[1] for v in results], index=u.index)
    data = np.log2(1 + 1e6 * raw.div(depth, axis=0))
    assert len(data) == 216 and u.keep.sum() == 746981
    pd.to_pickle((raw, depth), Q / "sum_counts.pkl")
    data.loc[d.index].to_pickle(Q / "UMI.pkl")
    print("ready", data.shape, depth.sum(), u.keep.sum(), d.keep.sum(), flush=True)
    out(
        pd.DataFrame(
            [
                dict(
                    accession="GSE282122",
                    libraries=len(data),
                    patients_libraries=len(d),
                    retained=u.keep.sum(),
                    patient_profiles=d.keep.sum(),
                    total_umi=depth.sum(),
                    integer_checked=sum(v[2] for v in results),
                )
            ]
        ),
        "Count_audit",
    )
