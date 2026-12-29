"""Check each technical shard against the earlier whole-library sums, without treating library IDs as people."""

from extract import *
from common import save, union
import time

old = {}
X = {}
for fmt in ("mtx", "h5"):
    k = key("../inventory/" + fmt + "_genes.tsv", "gene")
    indices0 = np.array([int(k[g]["column"]) if g in k else -1 for g in panel])
    a = np.load("../inventory/" + fmt + "_counts.npz")["counts"]
    b = a[:, indices0].copy()
    b[:, indices0 < 0] = -1
    for r, v in zip(read("../inventory/" + fmt + "_libraries.tsv"), b, strict=True):
        if r["status"] == "ok":
            old[r["file_id"]] = dict(r, fmt=fmt)
            X[r["file_id"]] = v
    del a, b
assert len(old) == 1445
progress = {}


def inspect(f):
    r = old[f]
    file = Path("shards") / f[:2] / (f + ".npz")
    with np.load(file, allow_pickle=False) as z:
        assert z["project"].item() == r["project"] and z["file_id"].item() == f
        assert z["format"].item() == b"csr"
        shape = tuple(map(int, z["shape"]))
        idx = z["indices"]
        ptr = z["indptr"]
        v = z["data"]
        mapped = z["mapped"]
        U = z["total_umi"]
        M = z["mt_umi"]
        G = z["features"]
        J = z["source_column"]
    n = int(r["pass_barcodes"])
    assert shape == (n, len(panel)) and all(x.shape == (n,) for x in (U, M, G, J))
    assert (
        len(v) == len(idx) == ptr[-1]
        and ptr[0] == 0
        and len(ptr) == n + 1
        and np.all(np.diff(ptr) >= 0)
    )
    assert (
        np.all(U >= 500)
        and np.all(G >= 200)
        and np.all(M >= 0)
        and np.all(5 * M <= U)
        and np.all(np.diff(J) > 0)
        and J[0] >= 0
        and J[-1] < int(r["barcodes"])
    )
    assert (
        int(U.sum()) == int(r["kept_umi"])
        and np.all(v > 0)
        and np.all(idx >= 0)
        and np.all(idx < len(panel))
        and np.all(mapped[idx])
    )
    a = csr_matrix((v, idx, ptr), shape=shape)
    assert a.has_canonical_format
    obs = a.sum(0).A1
    expect = X[f]
    assert np.array_equal(mapped, expect >= 0), (f, "mapping", int(np.sum(mapped != (expect >= 0))))
    assert np.array_equal(obs, np.maximum(expect, 0)), (
        f,
        "totals",
        int(np.sum(obs != np.maximum(expect, 0))),
    )
    assert np.all(a.sum(1).A1 <= U)
    lev = union(pk[x]["level"] for x in r["project"].split("|"))
    with file.open("rb") as h:
        sha = hashlib.file_digest(h, "sha256").hexdigest()
    return dict(
        file_id=f,
        project=r["project"],
        level=lev,
        registered_diseases=union(
            d for p in r["project"].split("|") for d in pk[p]["registered"].split("|")
        ),
        format=r["fmt"],
        name=r["name"],
        input_barcodes=r["barcodes"],
        retained=n,
        mapped=int(mapped.sum()),
        panel_nonzero=int((np.diff(ptr) > 0).sum()),
        nnz=len(v),
        all_umi=int(U.sum()),
        panel_umi=int(obs.sum()),
        median_umi=float(np.median(U)),
        median_features=float(np.median(G)),
        mt_features=r["mt_features"],
        origin=r["origin"],
        barcode_file=mtx.get(f, {}).get("barcode_file", ""),
        path=str(file),
        bytes=file.stat().st_size,
        sha256=sha,
        qc="PASS",
    )


def summarize(vals):
    ids = {p for x in vals for p in x["project"].split("|")}
    return dict(
        files=len(vals),
        accessions=len(ids),
        file_project_labels=len(set(x["project"] for x in vals)),
        n_registration_blocks=len({pk[p]["block"] for p in ids}),
        n_dx=len({d for p in ids for d in pk[p]["registered"].split("|")}),
        barcodes=sum(x["retained"] for x in vals),
        with_panel_counts=sum(x["panel_nonzero"] for x in vals),
        panel_mapped_min=min([x["mapped"] for x in vals] or [0]),
        panel_mapped_median=float(np.median([x["mapped"] for x in vals])) if vals else None,
        bytes=sum(x["bytes"] for x in vals),
    )


def report(done):
    rows = [done[k] for k in sorted(done)]
    if not rows:
        return
    save("index.tsv", rows)
    v = collections.defaultdict(list)
    for z in rows:
        for p in z["project"].split("|"):
            v[p].append(z)
    save(
        "projects.tsv",
        [
            dict(
                project=p,
                level=pk[p]["level"],
                disease_ids=pk[p]["registered"],
                files=len(r),
                shared_files=sum("|" in x["project"] for x in r),
                observations=sum(x["retained"] for x in r),
                title=pk[p]["title"],
            )
            for p, r in sorted(v.items())
        ],
    )
    result = dict(
        status="PASS" if len(done) == len(old) else "PARTIAL",
        checked_against="inventory whole-library counts, column sums for all 1509 gene positions",
        panel_sha256=hashlib.sha256(Path("panel.tsv").read_bytes()).hexdigest(),
        all_files=summarize(rows),
        new_library_only=summarize([x for x in rows if "library_qc" in x["level"]]),
        existing_description=summarize([x for x in rows if x["level"] == "description"]),
        remaining=len(old) - len(done),
    )
    Path("QA.json").write_text(json.dumps(result, indent=2) + "\n")


if __name__ == "__main__":
    import multiprocessing

    fail = set()
    with concurrent.futures.ProcessPoolExecutor(
        5, mp_context=multiprocessing.get_context("fork")
    ) as ex:
        while True:
            ready = [
                f
                for f in old
                if f not in progress
                and f not in fail
                and (Path("shards") / f[:2] / (f + ".npz")).exists()
            ]
            futures = {ex.submit(inspect, f): f for f in ready}
            for task in concurrent.futures.as_completed(futures):
                try:
                    progress[futures[task]] = task.result()
                except Exception as err:
                    fail.add(futures[task])
                    print("failed", futures[task], traceback.format_exc()[-420:], flush=True)
            if ready:
                print("checked", len(progress), len(fail), time.asctime(), flush=True)
                report(progress)
            if len(progress) + len(fail) == len(old) or "--wait" not in sys.argv:
                break
            time.sleep(4)
    report(progress)
    assert len(progress) == len(old)
