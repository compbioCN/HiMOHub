import sqlite3, collections, sys, os, gzip, csv, json, hashlib, re
from pathlib import Path
from collections import Counter, defaultdict

root = Path(__file__).resolve().parent
os.chdir(root)
s5 = root.parent.parent / "bulk_contrasts"
p1 = root.parent.parent / "source_registry"
p2 = root.parent.parent / "discovery_cohort"
dk = Path(os.environ["DK"])
db = sqlite3.connect((p1 / "source_registry.sqlite").as_uri() + "?mode=ro&immutable=1", uri=True)
db.row_factory = sqlite3.Row


def read(f):
    with (gzip.open if str(f).endswith(".gz") else open)(f, "rt") as h:
        yield from csv.DictReader(h, delimiter="\t", quoting=csv.QUOTE_NONE)


def save(f, data):
    with (gzip.open if str(f).endswith(".gz") else open)(f, "wt") as h:
        itr = iter(data)
        a = next(itr)
        w = csv.DictWriter(h, a.keys(), delimiter="\t", lineterminator="\n", quoting=csv.QUOTE_NONE)
        w.writeheader()
        w.writerow(a)
        w.writerows(itr)


def meta(k):
    for x in db.execute("select * from geo_samples where project=?", ("GEO/GSE" + k,)):
        y = dict(i.split(": ", 1) for i in json.loads(x["characteristics_json"]) if ": " in i)
        yield x["sample_id"], x["title"], y


def digest(v):
    return hashlib.sha256(v.encode()).hexdigest()[:16]


def sha(f):
    with open(f, "rb") as h:
        return hashlib.file_digest(h, "sha256").hexdigest()


cohorts = "14905 121212 182740 201827 268958 117239 137218 137220 69967 154200 178228".split()
ae = "PSO_tx_skin PSO_tx_blood PSO_tx_repeat".split()
