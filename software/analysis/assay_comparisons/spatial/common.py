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

work = Path(os.environ["W34"])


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
old = root.parent.parent / "study_harmonization/multi"
prev = root.parent.parent / "shared_controls/multi"
prior = root.parent.parent / "study_atlas/multi"
registry = [z for z in read(old / "inventory.tsv") if z["modality"].startswith(("空间", "病理"))]
projects = {z["project"] for z in registry}
files = collections.defaultdict(list)
for v in rows(
    "select distinct project,name,file_id,expected_bytes,disposition,original_path from v_project_files where modality like '%空间%' or modality like '%病理%' order by 1,2"
):
    files[v[0]].append(dict(v))
assert set(files) == projects


def toid(v):
    return work / v["file_id"]


def bygsm(p):
    return list(geo(p.split("/")[-1]))


bio = "BioImage Archive/S-BIAD3788"


def content(v):
    if v["name"].endswith(".gz"):
        return gzip.open(toid(v), "rb")
    return toid(v).open("rb")


def sourceids(p, key):
    return [r for r in files[p] if key in r["name"]]


import numpy as np


def hashunit(tag, pid):
    return hashlib.sha256((tag + "|" + str(pid)).encode()).hexdigest()[:16]


def profiles(tag, genes, md, yy):
    assert len(set(genes)) == len(genes) and len(md) == len(yy) > 0
    ids = [x[0] for x in md]
    assert len(set(ids)) == len(ids)
    y = np.asarray(yy)
    assert y.shape == (len(ids), len(genes)) and np.isfinite(y).all() and y.min() >= 0
    write(
        "counts_" + tag + ".tsv.gz",
        "feature " + " ".join(ids),
        ([g, *a] for g, a in zip(genes, y.T)),
    )
    write("profiles_" + tag + ".tsv", "id project file_id unit group region n library batch", md)


def blocks(tag, genes, meta, mats):
    grouped = collections.defaultdict(list)
    for r, m in zip(meta, mats):
        p, f, u, g, zone, n, b = r
        grouped[p, u, g, zone].append((f, n, b, m))
    md = []
    sums = []
    for (p, u, g, zone), a in sorted(grouped.items()):
        yy = np.stack([t[-1] for t in a]).sum(0)
        md.append(
            [
                tag + "_" + str(len(md) + 1),
                p,
                a[0][0],
                hashunit(p, u),
                g,
                zone,
                sum(z[1] for z in a),
                yy.sum(),
                "|".join(sorted(set(str(z[2]) for z in a))),
            ]
        )
        sums.append(yy)
    if md:
        profiles(tag, genes, md, sums)


def dcc(p):
    return [z for z in files[p] if ".dcc" in z["name"]]
