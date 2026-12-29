from pathlib import Path
import gzip, os, csv, hashlib, sqlite3, json, re, sys, itertools, ctypes
from collections import Counter, defaultdict

if hasattr(ctypes.CDLL(None), "prctl"):
    ctypes.CDLL(None).prctl(41, 1, 0, 0, 0)
os.environ["NUMPY_MADVISE_HUGEPAGE"] = "0"
os.environ["OPENBLAS_NUM_THREADS"] = "1"
import numpy as np
from scipy import sparse
from scipy.stats import false_discovery_control as bh, t, rankdata, mannwhitneyu

W = Path(__file__).resolve().parent
os.chdir(W)
P = W.parent.parent
A = P / "study_atlas"
B = P / "shared_controls"
F = P / "study_harmonization"
D = P / "assay_comparisons"
S = P / "bulk_contrasts"
I = P / "source_registry"
M = Path(os.environ.get("TMP", W / "work"))


def read(path):
    with (gzip.open if str(path).endswith(".gz") else open)(path, "rt", newline="") as f:
        yield from csv.DictReader(f, delimiter="\t")


def save(file, rows):
    with (gzip.open if str(file).endswith(".gz") else open)(file, "wt", newline="") as f:
        rows = list(rows)
        w = csv.DictWriter(
            f, list(dict.fromkeys(k for r in rows for k in r)), lineterminator="\n", delimiter="\t"
        )
        w.writeheader()
        w.writerows(rows)


def adjust(rows, tag="p", out="q"):
    r = [v for v in rows if v.get(tag, "") != ""]
    if r:
        for v, q in zip(r, bh(np.array([float(v[tag]) for v in r]))):
            v[out] = q


def grp(a, *keys):
    d = defaultdict(list)
    for r in a:
        d[tuple(r[k] for k in keys)].append(r)
    return d


def obj(project):
    (x,) = [
        v for v in read(I / "tables/manifest.tsv") if v["name"] == project + "_series_matrix.txt.gz"
    ]
    return Path(x["path"])


def hashfile(f):
    with open(f, "rb") as h:
        return hashlib.file_digest(h, "sha256").hexdigest()


def cells(job):
    d = F / "fine/analysis" / job
    f = list(read(d / "features.tsv.gz"))
    ids = [i for i, x in enumerate(f) if x["symbol"] == "ROBO2"]
    if not ids:
        return []
    (j,) = ids
    assert f[j]["ensembl"].split(".")[0] == "ENSG00000185008"
    c = sparse.load_npz(d / "counts.npz").tocsr()
    labels = list(read(d / "pseudobulk.tsv"))
    qc = {v["donor"]: v for v in read(d / "qc.tsv")}
    assert c.shape == (len(labels), len(f))
    assert np.allclose(c.sum(1).A1, [int(v["umi"]) for v in labels])
    return [
        dict(
            r,
            job=job,
            cells=int(r["cells"]),
            umi=int(r["umi"]),
            kept=int(qc[r["donor"]]["kept"]),
            lineage=r["lineage"].split("|")[0],
            sub=r["lineage"].partition("|")[2],
            gene=int(c[i, j]),
        )
        for i, r in enumerate(labels)
    ]


def fit(y, x, *cov):
    """OLS with HC3, finite t reference; first covariate after intercept is tested."""
    y = np.asarray(y, dtype=float)
    X = np.column_stack([np.ones(len(y)), x, *cov]).astype(float)
    assert np.isfinite(X).all() and np.isfinite(y).all() and np.linalg.matrix_rank(X) == X.shape[1]
    df = len(y) - X.shape[1]
    pinv = np.linalg.pinv(X)
    b = pinv @ y
    r = y - X @ b
    h = np.sum(pinv.T * X, axis=1)
    assert max(h) < 0.9999 and df > 1
    delta = (pinv[1] * r) / (1 - h)
    se = np.linalg.norm(delta)
    z = t.ppf(0.975, df) * se
    return dict(
        effect=b[1],
        se=se,
        lo=b[1] - z,
        hi=b[1] + z,
        p=2 * t.sf(abs(b[1] / se), df),
        loo_min=min(b[1] - delta),
        loo_max=max(b[1] - delta),
    )


def geo(g, features=None):
    a = []
    meta = {}
    y = {}
    with gzip.open(obj(g), "rt") as f:
        rd = csv.reader(f, delimiter="\t")
        for r in rd:
            if not r:
                continue
            if r[0] == "!Sample_characteristics_ch1":
                a.append(r[1:])
            if r[0] == "!Sample_geo_accession":
                s = r[1:]
            if r[0] == "!series_matrix_table_begin":
                break
        assert next(rd)[1:] == s
        for i, gsm in enumerate(s):
            meta[gsm] = {x[i].partition(": ")[0].lower(): x[i].partition(": ")[2] for x in a}
        for r in rd:
            if not r or r[0].startswith("!"):
                continue
            if features is None or r[0] in features:
                assert r[0] not in y and len(r) == len(s) + 1
                y[r[0]] = np.asarray(r[1:], float)
    return s, meta, y
