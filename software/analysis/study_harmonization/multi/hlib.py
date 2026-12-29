import csv, os, sqlite3, gzip, collections, itertools, sys, json, hashlib
from pathlib import Path

root = Path(__file__).resolve().parent
p1 = Path(os.environ.get("HIMOHUB_SOURCE_REGISTRY", root.parent.parent / "source_registry")).resolve()
p2 = Path(os.environ.get("HIMOHUB_DISCOVERY_COHORT", root.parent.parent / "discovery_cohort")).resolve()
os.chdir(root)
c = sqlite3.connect((p1 / "source_registry.sqlite").as_uri() + "?mode=ro&immutable=1", uri=True)
c.row_factory = sqlite3.Row


def rows(q, *args):
    return list(c.execute(q, args))


def write(name, fields, items):
    with (gzip.open if name.endswith(".gz") else open)(name, "wt", newline="") as f:
        w = csv.writer(f, delimiter="\t", lineterminator="\n")
        w.writerow(fields.split())
        w.writerows(items)


def read(name):
    with (gzip.open if str(name).endswith(".gz") else open)(name, "rt", newline="") as f:
        return list(csv.DictReader(f, delimiter="\t"))


import re

work = Path(os.environ["B2WORK"])


def geo(code):
    for r in rows(
        "select sample_id,title,characteristics_json from geo_samples where project=? order by sample_id",
        "GEO/" + code,
    ):
        yield r[0], r[1], dict(x.split(": ", 1) for x in json.loads(r[2]) if ": " in x)


def local(n):
    return work / n


source = {r["filename"]: r for r in read("sources.tsv")} if Path("sources.tsv").is_file() else {}
dx = {x[0]: x[1] for x in rows("select disease_id,disease from diseases")}
fields = "gene feature modality project disease_id disease tissue contrast unit n1 n0 effect se lo hi p fdr scale grade file_id"
