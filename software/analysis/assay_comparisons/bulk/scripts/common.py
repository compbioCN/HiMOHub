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
p3b = Path(os.getenv("HIMOHUB_SHARED_CONTROLS", "../../shared_controls")).resolve()
prev = read(p3b / "bulk/registry.tsv")
remain = {x["project"]: x for x in prev if "modeled" not in x["status"]}
work = Path(os.getenv("HIMO_WORK", "work"))
import re, json
from collections import Counter, defaultdict

bps = {r["project"]: r for r in q("select *from bulk_projects")}
indexed = {
    r["file_id"]: r
    for r in q(
        "select distinct file_id,name,actual_bytes,review_path,disposition from v_project_files"
    )
}


def path_for(fid):
    r = indexed[fid]
    p = Path(r["review_path"])
    return p if p.is_absolute() else p1 / p


def gn(p):
    return int(p[7:])


headers = {
    x["file_id"]: x
    for x in (json.loads(l) for l in gzip.open(p2 / "intake/header_cache.jsonl.gz", "rt"))
}
links = defaultdict(list)
with gzip.open(p2 / "intake/column_links.tsv.gz", "rt") as f:
    for x in csv.DictReader(f, delimiter="\t"):
        if (
            x["project"] in remain
            and x["file_id"] == bps[x["project"]]["best_file"]
            and x["numeric_preview"] == "1"
        ):
            links[x["project"]].append(x)
pf = Path("../../study_harmonization").resolve()
prev = read(pf / "bulk/registry.tsv")
remain = {x["project"]: x for x in prev if "modeled" not in x["status"]}
assert len(remain) == 759
prior = {x["project"]: x for x in read(pf / "bulk/project_disposition.tsv")}
gap = {x["disease_id"] for x in read(pf / "inventory/disease.tsv") if x["projects"] == "0"}
avail = {"GPL570", "GPL13158"} | {
    r["platform"]
    for r in read(pf / "bulk/mapping_provenance.tsv")
    if int(r["n_mapped"] or "0") > 6000
}
import ctypes

ctypes.CDLL(None).prctl(41, 1, 0, 0, 0)
legacy_samples = set(
    r["sample_id"]
    for p in (
        p2 / "design/samples.tsv",
        p3 / "bulk/membership.tsv",
        p3b / "bulk/membership.tsv",
        pf / "bulk/membership.tsv",
    )
    for r in read(p)
)
