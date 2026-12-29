from staging import *
import numpy as np, h5py, io, zipfile, tarfile, ctypes, traceback, multiprocessing, concurrent.futures
from scipy import sparse as sp

C = ctypes.CDLL(str(here / "stream.so"))
C.load.argtypes = [ctypes.c_char_p] + [ctypes.c_int] * 4 + [ctypes.c_void_p] * 5


def op(p):
    with open(p, "rb") as h:
        gz = h.read(2) == b"\x1f\x8b"
    return (gzip.open if gz else open)(p, "rt")


def coord(r, z, path, feat, skip=False):
    with op(path) as h:
        ng, nb, nnz = map(int, next(x for x in h if not x.startswith("%")).split())
    with op(feat) as h:
        if skip:
            next(h)
        raw = [s.rstrip("\n\r").replace('"', "").split("\t") for s in h]
    assert ng == len(raw) and nb == int(r["input_barcodes"])
    names = np.array([v[min(len(v) - 1, 1)].removeprefix("GRCh38_") for v in raw])
    use = np.array([len(v) < 3 or v[2] in ("", "Gene Expression") for v in raw])
    mask = np.full(ng, -1, "i4")
    mask[use] = np.arange(use.sum())
    jj = z["source_column"]
    n = len(jj)
    b = np.full(nb, -1, "i4")
    b[jj] = np.arange(n)
    p = np.r_[0, z["features"].cumsum()].astype("i4")
    i = np.empty(int(p[-1]), "i4")
    d = np.empty_like(i)
    status = C.load(os.fsencode(path), ng, nb, nnz, n, *[q.ctypes.data for q in (mask, b, p, i, d)])
    assert not status, ("coordinate_load", status)
    return sp.csr_matrix((d, i, p), shape=(n, int(use.sum()))), names[use]


def bundle(f, r, z):
    with tempfile.TemporaryDirectory(dir=cache) as d:
        parts = {}
        with gzip.open(cache / f, "rb") as s, tarfile.open(fileobj=s, mode="r|*") as tf:
            for item in tf:
                k = item.name.split("/")[-1].split(".")[0]
                if (
                    not item.isfile()
                    or "/raw/" in item.name.lower()
                    or k not in ("features", "genes", "matrix")
                ):
                    continue
                assert k not in parts and item.size < 2**31
                p = Path(d) / k
                with p.open("wb") as out:
                    shutil.copyfileobj(tf.extractfile(item), out, 1048576)
                parts[k] = p
        return coord(r, z, parts["matrix"], parts.get("features", parts.get("genes")))


def hdf(path, jj):
    with h5py.File(path, "r", locking=False) as z:
        if "matrix" in z:
            M = z["matrix"]
            F = M["features"]
            names = F["name"].asstr()[:].astype(str)
            use = (
                F["feature_type"].asstr()[:] == "Gene Expression"
                if "feature_type" in F
                else np.ones(len(names), bool)
            )
        else:
            M = z[next(k for k in z if k.lower() in ("grch38", "hg19", "hg38", "grch37"))]
            names = M["gene_names"].asstr()[:].astype(str)
            use = np.ones(len(names), bool)
        ng, nb = map(int, M["shape"][:])
        assert len(names) == ng
        d = M["data"][:]
        assert d.min() >= 0 and d.max() < 2**31
        if d.dtype.kind == "f":
            assert np.all(d == np.floor(d))
        x = sp.csr_matrix(
            (d.astype("i4", copy=False), M["indices"][:], M["indptr"][:]), shape=(nb, ng)
        )[jj]
        if not use.all():
            x = x[:, use]
        return x, names[use]


def extract(f, r, z):
    k = r["format"]
    p = cache / f
    if k == "mtx":
        m = mtx[f]
        return coord(
            r, z, p, cache / m["feature_file"], m["partner_rule"] == "allcells_header_removed"
        )
    if k == "mtx_tar":
        return bundle(f, r, z)
    if k == "h5":
        return hdf(
            io.BytesIO(gzip.open(p, "rb").read()) if r["name"].endswith(".gz") else p,
            z["source_column"],
        )
    if k == "h5_zip":
        sdrf = list(read(cache / extra))
        parts = []
        genes = None
        with zipfile.ZipFile(p) as h:
            for a in read(h7 / "additional_cells/member_offsets.tsv"):
                b, e = map(int, (a["start_column"], a["stop_exclusive"]))
                jj = z["source_column"]
                jj = jj[(jj >= b) & (jj < e)] - b
                name = sdrf[int(a["sdrf_row"])]["Derived Array Data File"]
                x, g = hdf(io.BytesIO(h.read(name)), jj)
                if genes is not None:
                    assert np.array_equal(g, genes)
                genes = g
                parts.append(x)
        return sp.vstack(parts, format="csr"), genes


def worker(f):
    try:
        r = rows[f]
        dest = here / "units" / f
        dest.mkdir(exist_ok=True, parents=True)
        with np.load(h7 / r["folder"] / r["path"]) as z:
            x, g = extract(f, r, z)
            x.sum_duplicates()
            x.eliminate_zeros()
            assert x.shape == (int(r["retained"]), len(g))
            assert np.array_equal(np.diff(x.indptr), z["features"])
            assert np.array_equal(x.sum(axis=1).A1, z["total_umi"])
            assert len(g) >= 500 and not any(s.startswith(("mm10_", "GRCm", "mm39_")) for s in g)
            g = np.array([s.removeprefix("GRCh38_").strip() for s in g])
            with open(dest / "genes.tsv", "w") as h:
                h.write("gene\n" + "\n".join(g) + "\n")
            sp.save_npz(dest / "X.npz", x, compressed=False)
            (dest / "CHECKED").touch()
            return [f, "checked", x.shape[0], x.shape[1], x.nnz]
    except Exception as e:
        return [f, "failed", traceback.format_exc()[-650:]]


if __name__ == "__main__":
    jobs = set(f for f in rows if not (here / "units" / f / "CHECKED").is_file())
    running = set()
    n = 0
    start = time.time()
    with (
        concurrent.futures.ProcessPoolExecutor(
            int(os.getenv("WORKERS", 7)), mp_context=multiprocessing.get_context("fork")
        ) as pool,
        open("build.jsonl", "a") as o,
    ):
        while jobs or running:
            if jobs and len(running) < 10:
                avail = {p.name for p in cache.iterdir()}
                ready = [
                    f
                    for f in jobs & avail
                    if rows[f]["format"] != "mtx" or mtx[f]["feature_file"] in avail
                ]
                for f in sorted(ready, key=lambda f: -int(mf[f]["expected_bytes"]))[
                    : 14 - len(running)
                ]:
                    running.add(pool.submit(worker, f))
                    jobs.remove(f)
            if not running:
                if (here / "STAGED").exists():
                    break
                time.sleep(1)
                continue
            done, running = concurrent.futures.wait(
                running, timeout=2, return_when=concurrent.futures.FIRST_COMPLETED
            )
            for t in done:
                r = t.result()
                n += 1
                print(json.dumps(r), file=o, flush=True)
                if r[1] == "failed":
                    print(r, flush=True)
                if n < 10 or n % 25 == 0:
                    print(n, time.asctime(), len(jobs), flush=True)
