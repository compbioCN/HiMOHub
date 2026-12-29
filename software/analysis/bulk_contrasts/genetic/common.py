from collections import defaultdict, Counter
from pathlib import Path
import sqlite3, gzip, hashlib, sys, csv, os, itertools, json, re, zipfile, math, io

root = Path(__file__).resolve().parent
os.chdir(root)
work = Path(os.environ.get("G5", root / "tmp"))
old = root.parent.parent / "study_harmonization"
a = root.parent.parent / "assay_comparisons"
t = root.parent.parent / "source_registry" / "tables"
r2 = root.parent.parent / "discovery_cohort" / "design"


def db(p):
    return sqlite3.connect(p.resolve().as_uri() + "?immutable=1&mode=ro", uri=True)


cx = db(a / "assay_comparisons.sqlite")


def read(name):
    with (gzip.open if str(name).endswith(".gz") else open)(name, "rt", newline="") as f:
        yield from csv.DictReader(f, delimiter="\t")


def write(name, header, rows):
    with (gzip.open if str(name).endswith(".gz") else open)(name, "wt", newline="") as f:
        w = csv.writer(f, delimiter="\t", lineterminator="\n")
        w.writerow(header.split())
        w.writerows(rows)


def asrows(name):
    with (gzip.open if str(name).endswith(".gz") else open)(name, "rt", newline="") as f:
        r = csv.reader(f, delimiter="\t")
        next(r)
        yield from r


def panel():
    g1 = {r[0] for r in cx.execute("select gene from candidate")}
    g2 = {r[0] for r in cx.execute("select gene from kidney where q<0.05")}
    assert len(g1) == 104 and len(g2) == 12
    return g1, g2


g1, g2 = panel()
gp = g1 | g2
m = {
    x["file_id"][:6]: x
    for x in read(t / "manifest.tsv")
    if x["file_id"][:6] in ("ef002d", "8365ae", "a029e1", "255fe6", "6dfbfa", "adebe3")
    or x["name"] in ("base_eQTLs.zip", "interaction_eQTLs.zip")
}
if __name__ == "__main__":
    work.mkdir(exist_ok=True)
    print("candidates", len(gp), sorted(g1 & g2), sorted(g2))
    print("not_window_covered", gp - {x["Symbol"] for x in read(old / "genetics/coordinates.tsv")})
    rows = []
    import shutil

    for k, r in m.items():
        if r["name"].endswith("eQTLs.zip"):
            continue
        p = work / k
        if not p.exists():
            shutil.copyfile(r["path"], p)
        assert p.stat().st_size == int(r["expected_bytes"])
        rows.append(
            [
                r["file_id"],
                r["name"],
                r["projects"],
                r["expected_bytes"],
                hashlib.file_digest(p.open("rb"), "sha256").hexdigest(),
                r["url"],
            ]
        )
    write("source.tsv", "file_id name project bytes sha256 url", rows)
