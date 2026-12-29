from pathlib import Path
import csv, sys, os, gzip, sqlite3, json, hashlib, collections, re
from collections import Counter, defaultdict

root = Path(__file__).resolve().parents[1]
os.chdir(root)


def path(n):
    inputs = {
        "1": ("HIMO_SOURCE_REGISTRY", "source_registry"),
        "2": ("HIMO_DISCOVERY_COHORT", "discovery_cohort"),
        "3": ("HIMO_STUDY_ATLAS", "study_atlas"),
        "3b": ("HIMO_SHARED_CONTROLS", "shared_controls"),
        "3_final": ("HIMO_STUDY_HARMONIZATION", "study_harmonization"),
    }
    variable, folder = inputs[n]
    return Path(os.environ.get(variable, root.parent / folder))


P2 = path("2")
F = path("3_final")
S = Path(os.getenv("HIMO_ASSAY_COMPARISONS", root.parent / "assay_comparisons"))
T = path("1") / "tables"
tmp = Path(os.getenv("S5", root / "work"))
source = {
    "bulk3": path("3") / "bulk",
    "bulk3b": path("3b") / "bulk",
    "bulk_final": F / "bulk",
    "assay_comparisons": S / "bulk",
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
    return db(F / "HiMOHub_atlas.sqlite"), db(S / "assay_comparisons.sqlite")


def cons():
    for k, d in source.items():
        for r in rd(d / ("summary.tsv" if k == "assay_comparisons" else "contrasts.tsv")):
            yield k, r
