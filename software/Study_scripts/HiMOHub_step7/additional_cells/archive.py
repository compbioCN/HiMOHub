"""Stream intra-archive 10x bundles. Member names are never used as local paths."""

from extract_new import *
import tarfile, zipfile, io, shutil

eligible = {
    "ArrayExpress/E-MTAB-14039",
    "GEO/GSE179590",
    "GEO/GSE182270",
    "GEO/GSE229173",
    "GEO/GSE231794",
}
archives = [
    x
    for x in inputs
    if x["file_id"] not in exclude
    and x["project"] in eligible
    and (x["format"] in ("archive", "gzip+tar") or ".tar" in x["name"])
]


def stream(r):
    f = r["file_id"]
    source = Path(manifest[f]["path"])
    assert source.stat().st_size == int(r["bytes"])
    with tempfile.TemporaryDirectory(dir=here) as d:
        parts = {}
        D = Path(d)
        with gzip.open(source, "rb") as s, tarfile.open(fileobj=s, mode="r|*") as tf:
            for item in tf:
                k = item.name.split("/")[-1].split(".")[0]
                if (
                    not item.isfile()
                    or "/raw/" in item.name.lower()
                    or k not in ("features", "genes", "matrix", "barcodes")
                ):
                    continue
                assert k not in parts and item.size < 2**31
                src = tf.extractfile(item)
                p = D / k
                with p.open("wb") as out:
                    shutil.copyfileobj(src, out, 1048576)
                with p.open("rb") as inp:
                    isgz = inp.read(2) == b"\x1f\x8b"
                if isgz:
                    p = p.rename(p.with_suffix(".gz"))
                parts[k] = p
        feat = parts.get("features", parts.get("genes"))

        def op(p):
            return (gzip.open if p.suffix == ".gz" else open)(p, "rt")

        with op(parts["matrix"]) as a:
            n, m, e = map(int, next(x for x in a if not x.startswith("%")).split())
        with op(parts["barcodes"]) as h:
            b = [v.strip() for v in h]
            assert len(b) == len(set(b)) == m
        key1 = f + "_features"
        manifest[key1] = dict(path=str(feat))
        manifest[f] = dict(path=str(parts["matrix"]))
        mtx[f] = dict(
            matrix_rows=n, matrix_cols=m, entries=e, feature_file=key1, partner_rule="embedded"
        )
        ans = proc(dict(r, format="mtx", bytes=parts["matrix"].stat().st_size))
        if ans["status"] == "ok":
            ans["format"] = "mtx_tar"
        return ans


def wrapper(r):
    try:
        for attempt in range(3):
            try:
                return stream(r)
            except gzip.BadGzipFile:
                if attempt == 2:
                    raise
    except Exception as e:
        return dict(
            file_id=r["file_id"],
            status="failed",
            reason=traceback.format_exc()[-420:].replace("\n", " "),
        )


if __name__ == "__main__":
    if os.getenv("RETRY_CRC"):
        failed = {
            r["file_id"] for r in map(json.loads, open("archive.jsonl")) if r["status"] == "failed"
        }
        archives = [r for r in archives if r["file_id"] in failed]
    print(len(archives), time.asctime(), flush=True)
    with tempfile.TemporaryDirectory(dir=here) as d:
        base.binary = d + "/sparse"
        subprocess.run(["g++", "-O3", "wide.cpp", "-lz", "-o", base.binary], check=True)
        with (
            concurrent.futures.ProcessPoolExecutor(
                5, mp_context=multiprocessing.get_context("fork")
            ) as pool,
            open("retried.jsonl" if os.getenv("RETRY_CRC") else "archive.jsonl", "w") as out,
        ):
            for i, t in enumerate(
                concurrent.futures.as_completed(
                    pool.submit(wrapper, x)
                    for x in sorted(archives, key=lambda x: -int(x["bytes"]))
                )
            ):
                ans = t.result()
                print(json.dumps(ans), file=out, flush=True)
                if ans["status"] != "ok":
                    print(ans, flush=True)
                if i % 25 == 0:
                    print(i, time.asctime(), flush=True)
