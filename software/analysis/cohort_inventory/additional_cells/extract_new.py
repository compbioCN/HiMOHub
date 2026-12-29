"""Read additional public RNA barcodes, keeping original physical file and source column."""

from plan import *

sys.path.append(str(here.parent / "expanded_cells"))
import extract as base
import concurrent.futures, multiprocessing, tempfile, subprocess, traceback, time
import numpy as np

os.chdir(here)


def matrix(f):
    m = mtx[f]
    p = Path(manifest[f]["path"])
    n, nb, nn = map(int, (m["matrix_rows"], m["matrix_cols"], m["entries"]))
    feat = Path(manifest[m["feature_file"]]["path"])
    with (gzip.open if feat.suffix == ".gz" else open)(feat, "rt") as h:
        rows = [line.rstrip("\r\n").replace('"', "").split("\t") for line in h]
    assert len(rows) == n
    names = [x[min(1, len(x) - 1)].removeprefix("GRCh38_") for x in rows]
    use = [len(x) < 3 or x[2] in ("", "Gene Expression") for x in rows]
    mask, mapped = base.indices(names, use, all_features=True)
    a = subprocess.run(
        [base.binary, str(p), str(n), str(nb), str(nn)],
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
        ("data", s, 4),
    ]:
        fields[k] = np.frombuffer(a.stdout, "<i4" if d == 4 else "<u2", j, pos)
        pos += j * d
    assert pos == len(a.stdout)
    data = base.csr_matrix(
        (fields.pop("data").astype(np.int32), fields.pop("indices"), fields.pop("indptr")),
        shape=(n0, len(base.genes)),
    )
    if not data.has_canonical_format:
        data = data.copy()
        data.sum_duplicates()
        data.sort_indices()
    return data, mapped, fields


def digest(path):
    h = hashlib.sha256()
    with path.open("rb") as f:
        for b in iter(lambda: f.read(1048576), b""):
            h.update(b)
    return h.hexdigest()


def proc(x):
    f = x["file_id"]
    p = Path(manifest[f]["path"])
    fmt = "mtx" if x["format"] == "mtx" else "h5"
    try:
        assert f not in exclude and p.stat().st_size == int(x["bytes"])
        sel = sorted(set(x["project"].split("|")) & projects)
        assert len(sel) == 1
        proj = sel[0]
        pk = base.pk[proj]
        assert (x["reference_hint"] == "human" and "Homo sapiens" in pk["species"]) or pk[
            "species"
        ] in ("Homo sapiens", "human", "Human", "")
        path = Path("shards") / f[:2] / (f + ".npz")
        if not path.exists():
            if fmt == "mtx" and mtx[f]["partner_rule"] == "allcells_header_removed":
                gene = manifest[mtx[f]["feature_file"]]
                old = gene["path"]
                with tempfile.NamedTemporaryFile(dir=here) as t:
                    with gzip.open(old, "rb") as h:
                        assert b"Ensembl_GeneID" in next(h)
                        t.write(h.read())
                        t.flush()
                    gene["path"] = t.name
                    try:
                        data, mapped, fields = matrix(f)
                    finally:
                        gene["path"] = old
            else:
                data, mapped, fields = (matrix if fmt == "mtx" else base.h5)(f)
            assert int(mapped.sum()) >= 500, ("mapping", mapped.sum())
            assert len(fields["source_column"]) > 0
            path.parent.mkdir(exist_ok=True, parents=True)
            base.write(
                path,
                format=np.bytes_("csr"),
                shape=np.array(data.shape, np.int64),
                data=data.data.astype(np.int32),
                indices=data.indices.astype(np.int32),
                indptr=data.indptr.astype(np.int32),
                mapped=mapped,
                file_id=f,
                project=proj,
                **fields,
            )
        total = int(mtx[f]["matrix_cols"] if fmt == "mtx" else h5[f]["n_obs"])
        with np.load(path) as z:
            J, U, M, G, V, I, P, A = [
                z[k]
                for k in (
                    "source_column",
                    "total_umi",
                    "mt_umi",
                    "features",
                    "data",
                    "indices",
                    "indptr",
                    "mapped",
                )
            ]
            n = len(U)
            assert z["file_id"].item() == f and z["project"].item() == proj
            assert (
                n
                and np.array_equal(z["shape"], [n, 1509])
                and np.all(np.diff(J) > 0)
                and J[0] >= 0
                and J[-1] < total
            )
            assert all(b.shape == (n,) for b in (J, U, M, G)) and np.all(
                (U >= 500) & (M >= 0) & (M * 5 <= U) & (G >= 200)
            )
            assert (
                A.shape == (1509,)
                and A.sum() >= 500
                and np.all((I >= 0) & (I < 1509) & (V > 0))
                and np.all(A[I])
            )
            C = base.csr_matrix((V, I, P), shape=(n, 1509))
            assert C.has_canonical_format and np.all(C.sum(axis=1).A1 <= U)
            h = hashlib.sha256()
            for b in (A, U, M, G, P, I, V):
                h.update(b)
        return dict(
            file_id=f,
            project=proj,
            level=pk["level"],
            registered_diseases=pk["registered"],
            format=fmt,
            name=x["name"],
            input_barcodes=total,
            retained=n,
            mapped=int(A.sum()),
            panel_nonzero=int((np.diff(P) > 0).sum()),
            nnz=len(V),
            all_umi=int(U.sum()),
            panel_umi=int(V.sum()),
            median_umi=float(np.median(U)),
            median_features=float(np.median(G)),
            mt_features="",
            origin="unspecified",
            barcode_file=mtx.get(f, {}).get("barcode_file", ""),
            path=str(path),
            bytes=path.stat().st_size,
            sha256=digest(path),
            qc="PASS",
            signature=h.hexdigest(),
            status="ok",
        )
    except Exception as e:
        return dict(
            file_id=f, status="failed", reason=traceback.format_exc()[-520:].replace("\n", " ")
        )


def run():
    jobs = sorted(
        (
            x
            for x in a
            if not os.getenv("MISSING")
            or (
                x["file_id"] in mtx
                and int(mtx[x["file_id"]]["matrix_rows"]) > 500
                and not (Path("shards") / x["file_id"][:2] / (x["file_id"] + ".npz")).exists()
            )
        ),
        key=lambda x: -int(x["bytes"]),
    )
    print(len(jobs), time.asctime(), flush=True)
    with tempfile.TemporaryDirectory(dir=here) as d:
        base.binary = d + "/sparse"
        subprocess.run(["g++", "-O3", "wide.cpp", "-lz", "-o", base.binary], check=True)
        with (
            concurrent.futures.ProcessPoolExecutor(
                int(os.getenv("WORKERS", "8")), mp_context=multiprocessing.get_context("fork")
            ) as pool,
            open("fixed.jsonl" if os.getenv("MISSING") else "main.jsonl", "w") as out,
        ):
            for i, task in enumerate(
                concurrent.futures.as_completed(pool.submit(proc, x) for x in jobs)
            ):
                r = task.result()
                print(json.dumps(r), file=out, flush=True)
                if r["status"] == "failed":
                    print(r, flush=True)
                if i % 50 == 0:
                    print(i, time.asctime(), flush=True)
    print("done", time.asctime())


if __name__ == "__main__":
    run()
