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


def asset(name):
    (x,) = rows("select file_id,path,expected_bytes from manifest where name=?", name)
    assert Path(x["path"]).stat().st_size == x["expected_bytes"]
    return x["path"]


def write(name, fields, items):
    with (gzip.open if name.endswith(".gz") else open)(name, "wt", newline="") as f:
        w = csv.writer(f, delimiter="\t", lineterminator="\n")
        w.writerow(fields.split())
        w.writerows(items)


def read(name):
    with (gzip.open if str(name).endswith(".gz") else open)(name, "rt", newline="") as f:
        return list(csv.DictReader(f, delimiter="\t"))
