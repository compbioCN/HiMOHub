"""One biological name per analysis group within a study and annotation level."""

from pathlib import Path
from collections import defaultdict
import functools, json, numpy as np, csv
import groups67 as g

D = g.BASE
INDEX = D / "gene_index"


def read(p):
    with p.open() as f:
        return list(csv.DictReader(f, delimiter="\t"))


def save(p, rows, fields=None):
    with p.open("w") as f:
        w = csv.DictWriter(
            f, fields or list(rows[0]), extrasaction="ignore", delimiter="\t", lineterminator="\n"
        )
        w.writeheader()
        w.writerows(rows)


def prepare():
    cov = read(D / "markers/coverage.tsv")
    projects = read(D.parent / "HiMOHub_step46/release/HiMOHub30_projects.tsv")
    for i, (row, stat) in enumerate(zip(projects, cov, strict=True)):
        assert row["project"] == stat["project"] and i == int(row["id"])
        row["marker_tests"] = sum(int(stat[k + "_tests"]) for k in ("lineage", "subtype", "local"))
        for k in ("lineage", "subtype", "local"):
            row[k + "_groups"] = stat[k + "_groups"]
    save(INDEX / "HiMOHub30_projects.tsv", projects)
    save(
        INDEX / "input_coverage.tsv",
        cov,
        list(read(D.parent / "HiMOHub_step30/sc30/input_coverage.tsv")[0]),
    )


def install(b, public, service, annotation, nav):
    stats = read(D / "markers/coverage.tsv")
    meta = json.loads((INDEX / "labels.json").read_bytes())
    groups = defaultdict(list)
    for j, (i, level, t, n) in enumerate(meta):
        groups[i, level].append(j)
    assert len(groups) == 780 and len(meta) == 21492
    for i in range(260):
        info = b.sc.info(i)
        for level in ("local", "lineage", "subtype"):
            fields = info["fields"][level]
            assert [(r["label"], r["n"]) for r in fields] == [
                tuple(meta[j][2:]) for j in groups[i, level]
            ]
            assert (
                len({r["label"] for r in fields}) == len(fields)
                and sum(r["n"] for r in fields) == info["n"]
            )
        for j, r in enumerate(info["fields"]["local"]):
            r["code"] = f"P{j + 1}"
        b.S[i]["clusters"] = len(info["fields"]["local"])
    b.labels = meta
    b.ixs = groups
    b.data = np.load(INDEX / "data.npy", mmap_mode="r")
    ranks = np.load(INDEX / "rankings.npy", mmap_mode="r")
    many = np.load(b.W / "sc30/max_features.npy", mmap_mode="r")
    assert ranks.shape == (len(b.sym), len(meta), 4) and b.data.shape == (len(b.sym), len(meta), 3)
    b.marker_index = lambda: (ranks, many)
    sub = {}
    for t, l in b.C["subtypes"].items():
        assert sub.setdefault(g.name(t), l) == l
    assert len(sub) == 176
    public["subtypes"] = b.C["subtypes"] = sub
    for k in b.C["profiles"]:
        if k in stats[0]:
            b.C["profiles"][k] = sum(int(r[k]) for r in stats)
    public["profiles"] = b.C["profiles"]
    original = service.query

    @functools.wraps(original)
    def query(q):
        out = original(q)
        level = q.get("level", "lineage")
        if q.get("view", "summary") == "summary" and level in ("local", "subtype"):
            i = int(q["id"])
            m = g.mapping(i, level)
            src = np.asarray(out["counts"], dtype=np.int64).reshape(-1, len(m))
            pooled = np.zeros((len(src), len(g.rows(i, level))), dtype=np.int64)
            np.add.at(pooled.T, m, src.T)
            out = dict(out, counts=pooled.tolist())
        return out

    service.query = query
    nav.COUNTS = D / "by_study"
    annotation.HERE = annotation.QC = D
    annotation.TABLES = {
        "clusters": D / "annotations.tsv",
        "projects": D / "project_summary.tsv",
        "markers": D / "markers.tsv",
        "source": D / "source.tsv",
        "breakdown": D / "breakdown.tsv",
        "anchors": D.parent / "HiMOHub_step60/markers/anchors.tsv",
    }


if __name__ == "__main__":
    prepare()
