#!/usr/bin/env python3
"""Resumable, bounded, authenticated RDS conversion from the named HiMOHub cell atlas."""

import sys, os, csv, time, traceback, json, subprocess, zipfile, fcntl, shutil, binascii, threading
from pathlib import Path

os.umask(0o077)
for k in (
    "OMP_NUM_THREADS",
    "MKL_NUM_THREADS",
    "OPENBLAS_NUM_THREADS",
    "VECLIB_MAXIMUM_THREADS",
    "BLIS_NUM_THREADS",
    "NUMEXPR_NUM_THREADS",
):
    os.environ[k] = "1"
os.environ["NUMPY_MADVISE_HUGEPAGE"] = "0"
import numpy as np

W = Path(__file__).resolve().parent
os.chdir(W)
sys.path.insert(0, str(W.parent))
import sc_service30 as sc

H = W.parents[2] / "cellular_landscape/perstudy"
S = W / "staging"
R = W / "results"
L = W / "logs"
C = W / "checks"
for d in (S, R, L, C):
    d.mkdir(exist_ok=True)
features = np.load(W.parent / "features_per_unit.npy", mmap_mode="r")
queue = [[] for i in range(260)]
with open(H / "units.tsv") as f:
    for k, row in enumerate(csv.DictReader(f, delimiter="\t")):
        i = int(row["id"])
        n = int(row["keep"])
        if n == 0:
            continue
        d = H / "data" / str(i) / str(k)
        nz = (d / "row.npy").stat().st_size // 4 - 32
        assert sc.AUDIT[i]["project"] == row["project"] and nz >= 0
        queue[i].append(
            dict(
                folder=str(d),
                n=n,
                nz=nz,
                k=k,
                unit="U%04d" % (len(queue[i]) + 1),
                offset=int(row["local"]),
            )
        )


def plan(i):
    blocks = queue[i]
    assert sum(x["n"] for x in blocks) == sc.AUDIT[i]["profiles"]
    assert sum(x["nz"] for x in blocks) == sc.AUDIT[i]["nonzero_values"]
    parts = [[]]
    size = 0
    for u in blocks:
        if size > 0 and size + u["nz"] > 400_000_000:
            parts.append([])
            size = 0
        parts[-1].append(u)
        size += u["nz"]
    return parts


def prepare(i):
    parts = plan(i)
    parts_meta = []
    lines = sc._cell_stream(i, [])
    header = next(lines)
    dest = []
    for j, blocks in enumerate(parts, 1):
        folder = S / f"{i:03d}-{j:03d}"
        folder.mkdir(exist_ok=True)
        n = sum(u["n"] for u in blocks)
        (folder / "meta.txt").write_text(f"{sc.AUDIT[i]['project']}\n{j}/{len(parts)}\n")
        with open(folder / "blocks.tsv", "w") as f:
            w = csv.DictWriter(f, fieldnames=list(blocks[0]), delimiter="\t", lineterminator="\n")
            w.writeheader()
            w.writerows(blocks)
        features[[u["k"] for u in blocks]].tofile(folder / "features.bin")
        dest.append((folder, n))
    count = 0
    buffer = b""
    for folder, n in dest:
        with (folder / "cells.tsv").open("wb") as f:
            f.write(header)
            while n:
                if not buffer:
                    buffer = next(lines)
                k = buffer.count(b"\n")
                if k <= n:
                    f.write(buffer)
                    buffer = b""
                    n -= k
                    count += k
                else:
                    a = buffer.split(b"\n", n)
                    f.write(b"\n".join(a[:-1]) + b"\n")
                    buffer = a[-1]
                    count += n
                    n = 0
    assert not buffer and not next(lines, None) and count == sc.AUDIT[i]["profiles"]
    return [folder for folder, n in dest]


from concurrent.futures import ThreadPoolExecutor, as_completed
import seurat_service30 as service


def atomic(d, obj):
    t = d.with_suffix(".tmp")
    t.write_text(json.dumps(obj, ensure_ascii=False, indent=2) + "\n")
    t.replace(d)


def reserve():
    if shutil.disk_usage(W).free < 1_500_000_000_000:
        raise RuntimeError("not enough space")
    usage = 0
    for p in list(R.iterdir()) + list(S.glob("*/part.rds")):
        try:
            usage += p.stat().st_size
        except FileNotFoundError:
            pass
    if usage > 275_000_000_000:
        raise RuntimeError("disk reserve would be exceeded")


def part(i, j, folder):
    fn = folder / "part.rds"
    check = folder / "check.json"
    log = L / (folder.name + ".log")
    if check.is_file() and fn.is_file():
        meta = json.loads(check.read_text())
        if meta["mtime_ns"] == fn.stat().st_mtime_ns and meta["bytes"] == fn.stat().st_size:
            return meta
    reserve()
    start = time.time()
    with log.open("wb") as o:
        subprocess.run(
            [
                "prlimit",
                "--as=35000000000",
                "--fsize=5800000000",
                "Rscript",
                "--vanilla",
                "convert.R",
                str(folder),
            ],
            stdout=o,
            stderr=o,
            check=True,
        )
    assert "verified " in log.read_text()
    blocks = plan(i)[j]
    meta = dict(
        id=i,
        part=j + 1,
        bytes=fn.stat().st_size,
        mtime_ns=fn.stat().st_mtime_ns,
        n=sum(u["n"] for u in blocks),
        nnz=sum(u["nz"] for u in blocks),
        first=blocks[0]["unit"],
        last=blocks[-1]["unit"],
        elapsed=round(time.time() - start, 2),
        file=f"HiMOHub_{i}_part{j + 1:02d}.rds",
    )
    atomic(check, meta)
    print(time.asctime(), "verified", i, j + 1, meta["elapsed"], meta["bytes"], flush=True)
    return meta


def publish(i, parts, folders):
    assert len(parts) == len(folders) and [p["part"] for p in parts] == list(
        range(1, len(parts) + 1)
    )
    n = sum(x["n"] for x in parts)
    nz = sum(x["nnz"] for x in parts)
    assert n == sc.AUDIT[i]["profiles"] and nz == sc.AUDIT[i]["nonzero_values"]
    for p, d in zip(parts, folders):
        f = d / "part.rds"
        assert f.stat().st_size == p["bytes"] and f.stat().st_mtime_ns == p["mtime_ns"]
    if len(parts) == 1:
        dst = R / f"{i}.rds"
        parts[0]["file"] = dst.name
        (folders[0] / "part.rds").replace(dst)
    else:
        dst = R / f"{i}.zip"
        tmp = R / f"{i}.tmp"
        with zipfile.ZipFile(tmp, "w", compression=zipfile.ZIP_STORED, allowZip64=True) as z:
            z.writestr(
                "README.txt",
                f"HiMOHub {sc.AUDIT[i]['project']}\nUse readRDS() on each part with SeuratObject 5. Parts are disjoint groups of complete source units in study-local cell order. For a normalized Seurat object s, read LayerData(s, assay='RNA', layer='data'). s@misc$HiMOHub$unit_n_source_features identifies unmeasured symbols by zeros per source matrix. The original gene symbol is in s[['RNA']][[]]$symbol. There is no counts layer. UMAP is common to this project. Unit codes are not donor identifiers.\n",
            )
            z.writestr(
                "parts.tsv",
                "file\tfirst_unit\tlast_unit\tprofiles\tnonzero_values\n"
                + "".join(
                    f"{p['file']}\t{p['first']}\t{p['last']}\t{p['n']}\t{p['nnz']}\n" for p in parts
                ),
            )
            for p, d in zip(parts, folders):
                z.write(d / "part.rds", p["file"])
        with zipfile.ZipFile(tmp) as z:
            assert z.testzip() is None
        tmp.replace(dst)
    dat = dict(
        id=i,
        project=sc.AUDIT[i]["project"],
        verified=True,
        profiles=n,
        nnz=nz,
        bytes=dst.stat().st_size,
        mtime_ns=dst.stat().st_mtime_ns,
        parts=parts,
    )
    atomic(C / f"{i}.json", dat)
    assert service.path(i) == dst
    for d in folders:
        for file in ("cells.tsv", "features.bin", "part.rds"):
            (d / file).unlink(missing_ok=True)
    print(time.asctime(), "released", i, n, nz, dst.stat().st_size, flush=True)


def main(workers):
    lock = open(W / "build.lock", "a")
    fcntl.flock(lock, fcntl.LOCK_EX | fcntl.LOCK_NB)
    if not 1 <= workers <= 12:
        raise ValueError(workers)
    # Interleave large jobs with shorter ones, to make the first studies available promptly.
    ids = sorted(
        set(range(260)) - set(map(int, service.status())),
        key=lambda i: sc.AUDIT[i]["nonzero_values"],
    )
    order = [i for i in (137, 0, 81, 180, 1, 102, 100, 24, 20, 16) if i in ids]
    ids = [i for i in ids if i not in order]
    while ids:
        order += ids[:8]
        ids = ids[8:]
        if ids:
            order.append(ids.pop())
    jobs = {}
    dirs = {}
    done = {}
    errors = []
    published = []
    with ThreadPoolExecutor(workers) as pool, ThreadPoolExecutor(1) as pack:

        def finish(job):
            i, j = jobs[job]
            try:
                done[i][j] = job.result()
                if all(done[i]):
                    published.append(pack.submit(publish, i, done[i], dirs[i]))
            except Exception:
                errors.append(i)
                traceback.print_exc()

        for i in order:
            for task in [x for x in jobs if x.done()]:
                finish(task)
                del jobs[task]
            try:
                dirs[i] = prepare(i)
                done[i] = [None] * len(dirs[i])
                for j, d in enumerate(dirs[i]):
                    jobs[pool.submit(part, i, j, d)] = (i, j)
            except Exception:
                errors.append(i)
                traceback.print_exc()
        for job in as_completed(jobs):
            finish(job)
        for job in published:
            try:
                job.result()
            except Exception:
                traceback.print_exc()
    status = service.status()
    print(
        time.asctime(),
        "done",
        len(status),
        sum(status.values()),
        "errors",
        set(errors),
        "pending",
        set(range(260)) - set(map(int, status)),
        flush=True,
    )
    if len(status) != 260:
        sys.exit(1)


if __name__ == "__main__":
    main(int(sys.argv[1]))
