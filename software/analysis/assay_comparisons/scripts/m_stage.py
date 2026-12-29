from base import *
import concurrent.futures, shutil

m = {r["file_id"] for r in rows(F / "methyl/summary.tsv")}
prev = {r["file_id"]: r["sha256"] for r in rows(F / "methyl/extract.tsv")}


def fetch(r):
    p = Path(os.environ["SC_CACHE"]) / r["name"]
    if not p.exists():
        shutil.copyfile(r["path"], p.with_suffix(".staging"))
        p.with_suffix(".staging").rename(p)
    assert hashlib.file_digest(p.open("rb"), "sha256").hexdigest() == prev[r["file_id"]]
    print(r["name"], p.stat().st_size, flush=True)


with concurrent.futures.ThreadPoolExecutor(5) as tp:
    list(tp.map(fetch, (r for r in rows(T / "manifest.tsv") if r["file_id"] in m)))
