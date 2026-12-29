from pathlib import Path
import csv, sys, os, gzip, sqlite3, json, hashlib, collections, re
from collections import Counter, defaultdict

root = Path(__file__).resolve().parents[1]
os.chdir(root)


def path(n):
    return Path(os.getenv("HIMO_PHASE" + n.upper(), root.parent / ("HiMOHub_phase" + n)))


P2 = path("2")
F = path("3_final")
S = Path(os.getenv("HIMO_34", root.parent / "HiMOHub_steps34"))
T = path("1") / "tables"
tmp = Path(os.getenv("S5", root / "work"))
source = {
    "bulk3": path("3") / "bulk",
    "bulk3b": path("3b") / "bulk",
    "bulk_final": F / "bulk",
    "steps34": S / "bulk",
}


def rd(f):
    with (gzip.open if str(f).endswith(".gz") else open)(f, "rt", newline="") as h:
        yield from csv.DictReader(h, delimiter="\t", quoting=csv.QUOTE_NONE)


def save(p, data, keys=None):
    it = iter(data)
    one = next(it, None)
    with (gzip.open if str(p).endswith(".gz") else open)(p, "wt", newline="") as h:
        w = csv.DictWriter(
            h, keys or list(one), delimiter="\t", quoting=csv.QUOTE_NONE, lineterminator="\n"
        )
        w.writeheader()
        if one:
            w.writerow(one)
        w.writerows(it)


def db(f):
    a = sqlite3.connect(f.resolve().as_uri() + "?mode=ro&immutable=1", uri=True)
    a.row_factory = sqlite3.Row
    return a


def hashs(p):
    with p.open("rb") as h:
        return hashlib.file_digest(h, "sha256").hexdigest()


def dig(v):
    return hashlib.sha256(v.encode()).hexdigest()[:20]


def atlases():
    return db(F / "HiMOHub_atlas.sqlite"), db(S / "HiMOHub_steps34.sqlite")


def cons():
    for k, d in source.items():
        for r in rd(d / ("summary.tsv" if k == "steps34" else "contrasts.tsv")):
            yield k, r
