from pathlib import Path
import sys, os, hashlib, csv, json, time, gzip, collections, shutil, tempfile
from concurrent.futures import ThreadPoolExecutor
from collections import Counter, defaultdict

here = Path(__file__).resolve().parent
os.chdir(here)
project_root = (
    Path(os.environ.get("HIMOHUB_PROJECT_ROOT") or here.parent.parent).expanduser().resolve()
)
h7 = project_root / "cohort_inventory"
p1 = project_root / "source_registry/tables"
cache = here / ".tmp"
cache.mkdir(exist_ok=True)


def read(p):
    with (gzip.open if str(p).endswith("gz") else open)(p, "rt", newline="") as h:
        yield from csv.DictReader(h, delimiter="\t")


def save(p, a):
    with (gzip.open if str(p).endswith("gz") else open)(p, "wt", newline="") as h:
        w = csv.DictWriter(h, list(a[0]), delimiter="\t", lineterminator="\n")
        w.writeheader()
        w.writerows(a)


def key(p, k="file_id"):
    return {a[k]: a for a in read(p)}


mf = key(p1 / "manifest.tsv")
mtx = key(p1 / "mtx_qc.tsv")
rows = {
    x["file_id"]: dict(x, folder=k)
    for k in ["expanded_cells", "additional_cells"]
    for x in read(h7 / k / "index.tsv")
}
extra = next(
    f for f, r in mf.items() if "E-GEAD-872" in r["projects"] and r["name"].endswith(".sdrf.txt")
)
files = set(rows) | {extra}
for f, x in rows.items():
    if x["format"] == "mtx":
        files.add(mtx[f]["feature_file"])


def cp(f):
    if (cache / f).is_file():
        return
    try:
        t = mf[f]
        with tempfile.NamedTemporaryFile(dir=cache, delete=False) as h:
            with open(t["path"], "rb") as g:
                shutil.copyfileobj(g, h, 2**22)
        assert Path(h.name).stat().st_size == int(t["expected_bytes"])
        os.replace(h.name, cache / f)
    except Exception as x:
        print("error", f, x, flush=True)


if __name__ == "__main__":
    print(
        len(files),
        sum(int(mf[f]["expected_bytes"]) for f in files),
        Counter(x["format"] for x in rows.values()),
        flush=True,
    )
    order = sorted(files, key=lambda x: (x in rows, -int(mf[x]["expected_bytes"])))
    with ThreadPoolExecutor(8) as e:
        for i, r in enumerate(e.map(cp, order)):
            if i % 200 == 0:
                print(i, time.asctime(), flush=True)
