"""Offline validation of the distributed CLI and frozen data. Run with assertions enabled."""
from pathlib import Path
from tempfile import TemporaryDirectory
import csv
import hashlib
import json
import os
import sys

if not __debug__:
    raise RuntimeError("Run replay.py without -O or -OO to enable all checks.")
for key in ("OPENBLAS_NUM_THREADS","OMP_NUM_THREADS","MKL_NUM_THREADS"):
    os.environ[key]="1"

import numpy as np
import scipy.sparse as sp
from scipy.spatial.distance import cdist
from scipy.special import softmax

from map_cells import main
from engine51 import analyze
from formats51 import read_query

HERE = Path(__file__).resolve().parent
REF = HERE/"ref51"
EX = HERE/"examples"
QA = HERE/"validation"


def read(path):
    return json.loads(path.read_text(encoding="utf-8"))


def records(path):
    with path.open(encoding="utf-8",newline="") as f:
        return list(csv.DictReader(f,delimiter="\t"))


def integrity():
    for row in (HERE/"SHA256SUMS").read_text(encoding="utf-8").splitlines():
        digest,name = row.split("  ",1)
        assert (HERE/name).is_file() and hashlib.sha256((HERE/name).read_bytes()).hexdigest()==digest, name
    studies = records(REF/"studies.tsv")
    assert len(studies)==260 and len({s["source_group"] for s in studies})==240
    assert sum(int(s["named_profiles"]) for s in studies)==23031807
    assert sum(int(s["used_for_case_reference"]) for s in studies)==44
    assert len(records(REF/"program_genes.tsv"))==1370
    assert len(read(REF/"background51.json")["points"])==30862
    print("Reference checksums and study counts verified.")


def source_counts():
    rows = records(QA/"source_removal.tsv")
    expected = read(QA/"source_removal.json")
    def tally(sub):
        def count(key):
            return sum(int(r["profiles"])*int(r[key]) for r in sub)
        return {"n":sum(int(r["profiles"]) for r in sub),
                "sameType":count("same_class"),"sameName":count("same_name"),
                "sameCluster":count("same_cluster")}
    def verify(obs,test):
        assert obs=={k:test[k] for k in obs}
    verify(tally(rows),expected["overall"])
    for key in ("modality","status"):
        for group,test in expected[key].items():
            verify(tally([r for r in rows if r[key]==group]),test)
    verify(tally([r for r in rows if r["cluster_in_reference"]=="0"]),expected["absent"])
    verify(tally([r for r in rows if r["status"] in ("Matched","Ambiguous subtype")]),
           expected["classResolved"])
    print("Source-removal aggregates verified for 33,088 profiles.")


def demo():
    reports = []
    with TemporaryDirectory(prefix="himohub-check-") as tmp:
        for ext in ("h5ad","zip"):
            out = Path(tmp)/ext
            main([str(EX/("demo."+ext)),"--out",str(out),"--json"])
            r = read(out/"report.json")
            assert read(out/"summary.json")==r["meta"]
            for name in ("cells","types","programs","diseases"):
                assert len(records(out/(name+".tsv")))==len(r[name])
            exported = records(out/"scores.tsv")
            assert [a["id"] for a in exported]==[b["id"] for b in r["cells"]]
            assert [[float(a[p["name"]]) for p in r["programs"]] for a in exported]==r["scores"]
            reports.append(r)
        for key in ("scores","cells","programs","types","diseases"):
            assert reports[0][key]==reports[1][key]
        print("H5AD and 10x ZIP annotations, projections and scores agree.")
    return reports[0]


def check_numbers(report):
    ref = read(REF/"reference51.json")
    labels = {a["cluster"]:a for a in ref["atlas"]}
    assert len(labels)==258 and len({a["type"] for a in labels.values()})==33
    truth = records(EX/"labels.tsv")
    obs = report["cells"]
    assert [r["id"] for r in obs]==[r["id"] for r in truth]
    n = lambda key: sum(a[key]==labels[t["cluster"]][key] for a,t in zip(obs,truth))
    assert (len(obs),n("type"),n("subtype"),n("cluster"))==(120,118,96,94)
    assert report["meta"]["status"]=={"Matched":91,"Ambiguous class":10,"Ambiguous subtype":19}
    q = read_query(EX/"demo.h5ad")
    # A dense calculation on the small demonstration only.
    a = q.X.toarray().astype(float)
    a = np.log1p(10000.*a/a.sum(axis=1,keepdims=True))
    g = {s.upper():i for i,s in enumerate(q.genes)}
    scores = np.stack([a[:,[g[s.upper()] for s in p["genes"] if s.upper() in g]].mean(axis=1)
                       for p in ref["programs"]],axis=1)
    assert scores.shape==(120,85)
    np.testing.assert_allclose(scores,report["scores"],rtol=0,atol=5.1e-8)
    with np.load(REF/"centers51.npz",allow_pickle=False) as f:
        means,local,cluster,xy=(f[k]for k in ("means","local","cluster","xy"))
    own = analyze(sp.csr_matrix(means),ref["genes"],list(labels),"lognorm")
    assert all(r["id"]==r["cluster"] for r in own["cells"])
    w = (means.astype(float).mean(axis=0)+.03)**(-.25)
    def centered(v):
        return (v-v.mean(axis=1,keepdims=True))*w
    query = centered(a[:,[g[s.upper()] for s in ref["genes"]]])
    distance = cdist(query,centered(means.astype(float)),"cosine")
    for j,k in enumerate(distance.argmin(axis=1)):
        assert obs[j]["cluster"]==ref["atlas"][k]["cluster"]
        assert abs(obs[j]["similarity"]-(1-distance[j,k]))<=5.1e-7
        loc = np.flatnonzero(cluster==k)
        d = cdist(query[j:j+1],centered(local[loc]),"cosine")[0]
        nearest = np.argsort(d,kind="stable")[:5]
        pos = softmax(-d[nearest]/.03)@xy[loc[nearest]]
        np.testing.assert_allclose(pos,[obs[j]["x"],obs[j]["y"]],rtol=0,atol=5.1e-6)
    print("Verified 258 self-matches, 120 positions and 10,200 cell-program values.")
    checked = 0
    for cls in report["types"]:
        t = cls["type"]
        ix = [i for i,c in enumerate(obs) if c["type"]==t and c["status"]!="Ambiguous class"]
        if not ix:
            continue
        candidates = [r for r in ref["diseases"] if r["type"]==t]
        values = np.array([r["values"] for r in candidates],float)
        use = np.isfinite(values).all(axis=0)
        q = scores[ix][:,use]
        sim = 1-cdist(np.sqrt(np.vstack([q,q.mean(axis=0)])),np.sqrt(values[:,use]),"cosine")
        for i,row in zip(ix,sim[:-1],strict=True):
            assert obs[i]["disease"]==candidates[row.argmax()]["disease"]
            assert abs(obs[i]["diseaseScore"]-row.max())<5.1e-7
            checked+=1
        totals = [r for r in report["diseases"] if r["type"]==t]
        for record,j in zip(totals,np.argsort(-sim[-1]),strict=True):
            assert record["code"]==candidates[j]["code"]
            assert abs(record["similarity"]-sim[-1,j])<5.1e-7
    assert checked==110 and len(report["diseases"])==166
    print("Verified 110 cell-level and 166 class-level case-reference similarities.")


if __name__=="__main__":
    integrity()
    source_counts()
    check_numbers(demo())
    print("All offline checks passed.")
