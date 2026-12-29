import os, sys, csv, subprocess, collections, gzip, zipfile, io, tempfile, multiprocessing, concurrent.futures, time, json, hashlib, traceback
from pathlib import Path
from collections import Counter

here = Path(__file__).resolve().parent
os.chdir(here)
os.umask(0o077)
sys.path.append(str(here.parent / "inventory"))
from common import manifest, mtx, read, key

os.chdir(here)
import numpy as np
from scipy.sparse import csr_matrix, csc_matrix
import h5py

panel = [r["gene"] for r in read("panel.tsv")]
genes = {s: i for i, s in enumerate(panel)}
assert (
    len(genes) == len(panel) == 1509
    and Path("panel.tsv").read_bytes() == (here.parent / "cells/panel.tsv").read_bytes()
)
pk = key("../inventory/projects.tsv", "project")


def indices(names, use, all_features=False):
    counts = Counter(names) if all_features else Counter(g for g, u in zip(names, use) if u)
    mask = np.array(
        [
            0
            if not u
            else (-1 if g.upper().startswith("MT-") else 1)
            * (genes.get(g, -1) + 2 if counts[g] == 1 else 1)
            for g, u in zip(names, use)
        ],
        np.int32,
    )
    mapped = np.zeros(len(genes), np.bool_)
    mapped[np.abs(mask[np.abs(mask) >= 2]) - 2] = True
    return mask, mapped


def matrix(f):
    m = mtx[f]
    p = Path(manifest[f]["path"])
    n, nb, nn = map(int, (m["matrix_rows"], m["matrix_cols"], m["entries"]))
    feat = Path(manifest[m["feature_file"]]["path"])
    with (gzip.open if feat.suffix == ".gz" else open)(feat, "rt") as h:
        rows = [line.rstrip("\r\n").replace('"', "").split("\t") for line in h]
    assert len(rows) == n
    names = [x[min(1, len(x) - 1)] for x in rows]
    use = [len(x) < 3 or x[2] in ("", "Gene Expression") for x in rows]
    mask, mapped = indices(names, use, all_features=True)
    a = subprocess.run(
        [binary, str(p), str(n), str(nb), str(nn)],
        input=mask.tobytes(),
        capture_output=True,
        timeout=300,
    )
    if a.returncode:
        raise ValueError(a.stderr.decode()[:60] or "signal")
    n0, s = map(int, np.frombuffer(a.stdout, "<i4", 2))
    fields = {}
    pos = 8
    for k, j, d in [
        ("source_column", n0, 4),
        ("total_umi", n0, 4),
        ("mt_umi", n0, 4),
        ("features", n0, 4),
        ("indptr", n0 + 1, 4),
        ("indices", s, 2),
        ("data", s, 2),
    ]:
        fields[k] = np.frombuffer(a.stdout, "<i4" if d == 4 else "<u2", j, pos)
        pos += j * d
    assert pos == len(a.stdout)
    data = csr_matrix(
        (fields.pop("data").astype(np.int32), fields.pop("indices"), fields.pop("indptr")),
        shape=(n0, len(genes)),
    )
    if not data.has_canonical_format:
        data = data.copy()
        data.sum_duplicates()
        data.sort_indices()
    return data, mapped, fields


def write(path, **kw):
    tmp = path.with_suffix(".partial")
    with zipfile.ZipFile(
        tmp, "w", compression=zipfile.ZIP_DEFLATED, compresslevel=1, allowZip64=True
    ) as z:
        for k, v in kw.items():
            with z.open(k + ".npy", "w") as f:
                np.lib.format.write_array(f, np.asanyarray(v), allow_pickle=False)
    os.replace(tmp, path)


def worker(x):
    f = x["file_id"]
    path = Path("shards") / f[:2] / (f + ".npz")
    try:
        if path.exists() and os.environ.get("REFRESH") != f:
            with np.load(path) as z:
                assert z["file_id"].item() == f and len(z["source_column"]) == int(
                    x["pass_barcodes"]
                )
                return ("cached", f)
        data, mapped, fields = (matrix if x["fmt"] == "mtx" else h5)(f)
        n = int(x["pass_barcodes"])
        assert (
            data.shape == (n, len(genes))
            and sum0(fields["total_umi"]) == int(x["kept_umi"])
            and len(fields["source_column"]) == n
        )
        assert np.all(data.sum(axis=1).A1 <= fields["total_umi"]) and np.all(mapped[data.indices])
        path.parent.mkdir(parents=True, exist_ok=True)
        write(
            path,
            format=np.bytes_("csr"),
            shape=np.array(data.shape, np.int64),
            data=data.data.astype(np.int32),
            indices=data.indices.astype(np.int32),
            indptr=data.indptr.astype(np.int32),
            mapped=mapped,
            file_id=f,
            project=x["project"],
            **fields,
        )
        return ("ok", f)
    except Exception as e:
        return ("error", f, traceback.format_exc()[-485:])


def sum0(x):
    return int(np.sum(x, dtype=np.int64))


def targets(fmt):
    z = [
        dict(x, fmt=fmt)
        for x in read("../inventory/" + fmt + "_libraries.tsv")
        if x["status"] == "ok"
    ]
    return sorted(
        z,
        key=lambda x: (
            not any(pk[z]["level"] == "library_qc" for z in x["project"].split("|")),
            -int(manifest[x["file_id"]]["expected_bytes"]),
        ),
    )


def run(fmt, n):
    a = targets(fmt)
    print(fmt, len(a), sum(int(x["pass_barcodes"]) for x in a), time.asctime(), flush=True)
    c = Counter()
    with concurrent.futures.ProcessPoolExecutor(
        n, mp_context=multiprocessing.get_context("fork")
    ) as p:
        for i, r in enumerate(concurrent.futures.as_completed(p.submit(worker, x) for x in a)):
            val = r.result()
            c[val[0]] += 1
            if val[0] == "error":
                print(val, flush=True)
            if i % 50 == 0:
                print(i, c, time.asctime(), flush=True)
    print(c, time.asctime(), flush=True)


if __name__ == "__main__" and sys.argv[1] == "mtx":
    with tempfile.TemporaryDirectory() as d:
        binary = d + "/mtx"
        subprocess.run(["g++", "-O3", "sparse.cpp", "-lz", "-o", binary], check=True)
        run("mtx", int(sys.argv[2]))


def flat(a):
    return np.array([v.decode() if isinstance(v, bytes) else str(v) for v in a[:]])


def h5(f):
    p = Path(manifest[f]["path"])
    meta = {k: [] for k in ["source_column", "total_umi", "mt_umi", "features"]}
    parts = []
    with h5py.File(
        io.BytesIO(gzip.open(p, "rb").read()) if p.suffix == ".gz" else p, "r", locking=False
    ) as z:
        if "matrix" in z:
            M = z["matrix"]
            F = M["features"]
            g = flat(F["name"])
            use = (
                flat(F["feature_type"]) == "Gene Expression"
                if "feature_type" in F
                else np.ones(len(g), bool)
            )
        else:
            first = next(k for k in z if k.lower() in ("grch38", "hg19", "hg38", "grch37"))
            M = z[first]
            g = flat(M["gene_names"])
            use = np.ones(len(g), bool)
        mask, mapped = indices(g, use)
        mt = mask < 0
        proj = np.abs(mask) - 2
        ii = np.where(proj >= 0)[0]
        n, nc = map(int, M["shape"][:])
        assert n == len(g)
        pp = M["indptr"][:]
        for j in range(0, nc, 20000):
            sub = pp[j : j + 20001]
            a = slice(int(sub[0]), int(sub[-1]))
            x = M["data"][a]
            i = M["indices"][a]
            X = csc_matrix((x.astype(np.int32), i, sub - sub[0]), shape=(n, len(sub) - 1))
            X.sum_duplicates()
            X.eliminate_zeros()
            if not use.all():
                X.data[~use[X.indices]] = 0
                X.eliminate_zeros()
            U = X.sum(axis=0).A1
            G = np.diff(X.indptr)
            Y = X[mt].sum(axis=0).A1 if mt.any() else np.zeros(len(U), np.int64)
            keep = (U >= 500) & (G >= 200) & (Y <= U * 0.2)
            z0 = np.where(keep)[0]
            for k, v in zip(meta, [j + z0, U[z0], Y[z0], G[z0]]):
                meta[k].append(v.astype(np.int32))
            if len(z0):
                X = X[:, z0][ii, :].T.tocsr()
                S = csr_matrix((X.data, proj[ii][X.indices], X.indptr), shape=(len(z0), len(genes)))
                S.sort_indices()
                parts.append(S)
    from scipy.sparse import vstack

    return vstack(parts, format="csr"), mapped, {k: np.concatenate(v) for k, v in meta.items()}


if __name__ == "__main__" and sys.argv[1] == "h5":
    run("h5", int(sys.argv[2]))
