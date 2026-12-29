"""Fast gene-major cross-study lookup from the named reference atlas matrix, preserving feature availability."""

from pathlib import Path
import sys, json, csv, sqlite3, collections, re
import numpy as np

W = Path(__file__).resolve().parents[1]
B = W.parent
D = B / "cellular_landscape"
sys.path.insert(0, str(D))
from perstudy import service as s
from omics import service as o

out = W / "index"
out.mkdir(exist_ok=True)
reg = json.loads((D / "portal/explorer/registry.json").read_text())
projects = json.loads((D / "portal/explorer/studies.json").read_text())
assert len(projects) == 260 and sum(v["n"] for v in projects) == 23031807
records = {v["project"]: v for v in reg["rows"] if v["status"] == "Named atlas"}
stats = {}
subs = {}
features = []
for i, study in enumerate(projects):
    a = s.info(i)
    assert study["project"] == a["project"] and a["n"] == study["n"]
    f = a["fields"]
    k = records[a["project"]]["idx"]
    parents = json.loads((D / "study/index" / str(i) / "info.json").read_text())["parents"]
    for level in ["lineage", "subtype", "local"]:
        assert sum(t["n"] for t in f[level]) == study["n"]
        for ix, t in enumerate(f[level]):
            if level == "subtype":
                lineage = study["lineage"]
                name = t["key"].split(".")[0]
                assert name in lineage
                par = parents[ix]
                subs[t["label"]] = f["lineage"][par]["label"]
            features.append([i, level, t["label"], t["n"]])
    stats[i] = dict(
        idx=k,
        id=i,
        n=a["n"],
        donors=a["donors"],
        linked=a["linked"],
        measured=a["measured"],
        training=a["landmarks"],
        clusters=a["clusters"],
        **{
            name: [r["label"] for r in f[name]]
            for name in ["lineage", "tissue", "modality", "treatment", "arm", "inflammation"]
        },
    )
    assert stats[i]["linked"] <= a["n"]
assert len(subs) == 258, len(subs)


def index():
    n = len(s._GENES)
    path = out / "data.tmp.npy"
    A = np.lib.format.open_memmap(path, "w+", "f4", (n, len(features), 3))
    by = collections.defaultdict(list)
    for ix, (i, g, *_) in enumerate(features):
        by[i, g].append(ix)
    for i in stats:
        for level in ["lineage", "subtype", "local"]:
            ii = by[i, level]
            sl = slice(ii[0], ii[-1] + 1)
            with np.load(s.path(i) / (level + "_agg.npz")) as z:
                N = z["n"]
                P = z["p"]
                S = z["s"]
                assert (
                    np.all(P <= N)
                    and (P >= 0).all()
                    and np.isfinite(S).all()
                    and N.max() <= stats[i]["n"]
                )
                A[:, sl, 0] = S
                A[:, sl, 1] = N
                A[:, sl, 2] = P
        if i % 25 == 0:
            print("indexed", i, flush=True)
    A.flush()
    del A
    path.replace(out / "data.npy")
    (out / "labels.json").write_text(json.dumps(features))


def metadata():
    c = sqlite3.connect(
        "file:" + str(B / "source_registry/source_registry.sqlite") + "?mode=ro", uri=True
    )
    c.row_factory = sqlite3.Row
    pub = {
        t["project"]: dict(t)
        for t in c.execute("select project,pmid,doi,species,treatment_hint from studies")
    }
    platform = collections.defaultdict(set)
    for t in c.execute("select distinct project,platform from geo_samples"):
        if t["platform"]:
            platform[t["project"]].add(t["platform"])
    pmid = collections.defaultdict(set)
    for t in c.execute("select distinct project,pmids from geo_files"):
        pmid[t["project"]].update(re.findall(r"\b\d{6,9}\b", t["pmids"] or ""))
    gsm = {
        t["project"]: int(t["n_gsm"]) for t in c.execute("select project,n_gsm from geo_projects")
    }
    links = {str(t["idx"]): t["id"] for t in stats.values()}
    r = []
    for t in reg["rows"]:
        p = t["project"]
        m = pub.get(p, {})
        pp = pmid[p].union(re.findall(r"\b\d{6,9}\b", m.get("pmid") or ""))
        k = str(t["idx"])
        x = {u: t[u] for u in ["idx", "project", "assay", "title", "codes", "url"]}
        x.update(
            sc=links.get(k),
            tables=o.index["links"].get(k, []),
            gsm=gsm.get(p),
            pmid=sorted(pp),
            platform=sorted(platform[p]),
            doi=m.get("doi") or "",
            species=m.get("species") or "",
        )
        r.append(x)
    print(
        "rows/tables",
        len(r),
        sum(len(x["tables"]) for x in r),
        "PMIDs",
        sum(bool(x["pmid"]) for x in r),
        "GSMs",
        sum(bool(x["gsm"]) for x in r),
    )
    catalog = dict(
        systems=reg["systems"],
        assays=reg["assays"],
        diseases=reg["codes"],
        rows=r,
        studies=list(stats.values()),
        lineages=s._DISPLAY["classes"],
        subtypes=subs,
    )
    (out / "catalog.json").write_text(
        json.dumps(catalog, separators=(",", ":"), ensure_ascii=False)
    )
    print("tech", collections.Counter(tuple(r["modality"]) for r in stats.values()))


if __name__ == "__main__":
    metadata()
    if "--metadata" not in sys.argv:
        index()
