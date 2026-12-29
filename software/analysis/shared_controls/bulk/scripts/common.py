from pathlib import Path
import sqlite3, gzip, os, csv, hashlib, collections
import numpy as np

p1 = Path(os.getenv("HIMOHUB_SOURCE_REGISTRY", "../../source_registry")).resolve()
p2 = Path(os.getenv("HIMOHUB_DISCOVERY_COHORT", "../../discovery_cohort")).resolve()
c = sqlite3.connect((p1 / "source_registry.sqlite").as_uri() + "?mode=ro&immutable=1", uri=True)
c.row_factory = sqlite3.Row
c.execute(
    "attach database ? as bulk", ((p2 / "HiMOHub_bulk.sqlite").as_uri() + "?mode=ro&immutable=1",)
)


def q(sql, *args):
    return [dict(x) for x in c.execute(sql, args)]


def cols(sql, *args):
    return [x[0] for x in c.execute(sql, args)]


def write(path, rows):
    with open(path, "w") as o:
        w = csv.DictWriter(o, fieldnames=list(rows[0]), delimiter="\t", lineterminator="\n")
        w.writeheader()
        w.writerows(rows)


def read(path):
    with open(path) as f:
        return list(csv.DictReader(f, delimiter="\t"))


def samples(g):
    return q("select * from geo_samples where project=? order by sample_id", "GEO/GSE" + str(g))


def files(g):
    return q(
        "select distinct name,review_path,disposition,file_id,actual_bytes from v_project_files where project=?",
        "GEO/GSE" + str(g),
    )


def digest(p):
    with open(p, "rb") as fp:
        return hashlib.file_digest(fp, "sha256").hexdigest()


p3 = Path(os.getenv("HIMOHUB_STUDY_ATLAS", "../../study_atlas")).resolve()
prev = read(p3 / "bulk/registry.tsv")
