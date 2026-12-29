"""Independent source-coordinate check on a subset of the archived files. No model fitting."""

from extract import *
from common import save
from scipy.sparse import load_npz
from scipy.io import mmread
import scipy.io._fast_matrix_market as fmm

fmm.PARALLELISM = 1


def get_h5(path, cols):
    with h5py.File(
        io.BytesIO(gzip.open(path, "rb").read()) if path.suffix == ".gz" else path,
        "r",
        locking=False,
    ) as h:
        z = h["matrix"]
        u = z["features"]
        g = flat(u["name"])
        use = (
            flat(u["feature_type"]) == "Gene Expression"
            if "feature_type" in u
            else np.ones(len(g), bool)
        )
        A = csc_matrix((z["data"][:], z["indices"][:], z["indptr"][:]), shape=tuple(z["shape"][:]))
        return A[:, cols].toarray(), g, use


def get_mtx(path, f, cols):
    feat = Path(manifest[mtx[f]["feature_file"]]["path"])
    with (gzip.open if feat.suffix == ".gz" else open)(feat, "rt") as h:
        rows = [line.rstrip("\r\n").replace('"', "").split("\t") for line in h]
    g = np.array([z[min(1, len(z) - 1)] for z in rows])
    use = np.array([len(x) < 3 or x[2] in ("", "Gene Expression") for x in rows])
    with (gzip.open if path.suffix == ".gz" else open)(path, "rb") as h:
        A = mmread(h).tocsc()
    return A[:, cols].toarray(), g, use


out = []
for fmt in ["h5", "mtx"]:
    lookup = sorted(
        [
            r
            for r in targets(fmt)
            if all(pk[p]["level"] == "library_qc" for p in r["project"].split("|"))
            and int(r["pass_barcodes"]) >= 1000
        ],
        key=lambda z: int(manifest[z["file_id"]]["expected_bytes"]),
    )
    check = lookup[:: max(1, int(len(lookup) / 6))][:4]
    if fmt == "mtx":
        check.append(next(x for x in lookup if x["file_id"].startswith("67e8ef4b511")))
    for r in check:
        f = r["file_id"]
        p = Path(manifest[f]["path"])
        mat = Path("shards") / f[:2] / (f + ".npz")
        X = load_npz(mat)
        s = np.linspace(0, X.shape[0] - 1, 31).astype(int)
        with np.load(mat) as h:
            U = h["total_umi"][s]
            cols = h["source_column"][s]
            mapped = h["mapped"]
        source, g, use = get_h5(p, cols) if fmt == "h5" else get_mtx(p, f, cols)
        assert np.array_equal(source[use].sum(axis=0), U)
        C = Counter(g[use] if fmt == "h5" else g)
        expected = np.zeros((len(s), len(genes)), np.int64)
        measured = np.zeros(len(genes), bool)
        for i, n in enumerate(g):
            if use[i] and n in genes and C[n] == 1:
                expected[:, genes[n]] = source[i]
                measured[genes[n]] = True
        assert np.array_equal(measured, mapped) and np.array_equal(expected, X[s, :].toarray())
        out.append(
            dict(
                file_id=f,
                format=fmt,
                sample_rows=len(s),
                gene_positions_checked=len(s) * len(genes),
                max_error=0,
            )
        )
        print(fmt, f[:10], len(s), flush=True)
save("spotcheck.tsv", out)
