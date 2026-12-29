from base import *
from collections import Counter
from scipy.stats import false_discovery_control
import numpy as np

root = Path("fine/analysis")
coh = []
ts = []
cs = []
mapped = []
by = {}
allgenes = []
for p in sorted(root.iterdir()):
    if not p.is_dir():
        continue
    old = next(z / p.name for z in [A / "analysis", B / "analysis"] if (z / p.name).exists())
    r = next(rows(p / "summary.tsv"))
    j = r["job"]
    b = next(rows(old / "summary.tsv"))
    assert b["sha256"] == r["sha256"] and r["total_umi"] == b["total_umi"]
    before = {
        (x["donor"], x["cell_type"]): (x["arm"], x["kept"], x["lineage"])
        for x in rows(old / "cell_types.tsv")
    }
    qc = {x["donor"] for x in rows(p / "qc.tsv") if int(x["kept"]) >= 100}
    assert len(before) == sum(1 for _ in rows(p / "cell_types.tsv"))
    m = Counter()
    for t in rows(p / "cell_types.tsv"):
        a, n, l = before[t["donor"], t["cell_type"]]
        assert a == t["arm"] and n == t["kept"]
        if t["lineage"] == "Other":
            continue
        assert l + "|" + t["cell_type"] == t["lineage"]
        if t["donor"] in qc:
            m[l, t["cell_type"]] += int(n)
    for (l, c), v in m.items():
        mapped.append(dict(contrast=j, lineage=l, subtype=c, n_cells=v))
    for t in rows(p / "main_tests.tsv"):
        if t["lineage"] == "Other":
            continue
        ts.append(t)
    for t in rows(p / "main_composition.tsv"):
        if t["lineage"] == "Other":
            continue
        cs.append(t)
    coh.append(r)
    if (p / "main_evidence.tsv.gz").exists():
        k = Counter()
        for g in rows(p / "main_evidence.tsv.gz"):
            k[g["lineage"]] += 1
        assert sum(k.values()) == sum(int(t["n_test"]) for t in ts if t["job"] == j)
assert len(coh) == 27
good = [x for x in cs if x["status"] == "ok"]
for r, q in zip(good, false_discovery_control([float(x["p"]) for x in good])):
    r["global_bh"] = q
for r in cs:
    r.setdefault("global_bh", "")
for fn, t in [("subtypes", mapped), ("design", coh), ("tests", ts), ("composition", cs)]:
    write("fine/" + fn + ".tsv", t)
print(
    len(coh),
    len(ts),
    sum(r["status"] == "ok" for r in ts),
    sum(int(t["n_test"]) for t in ts),
    len(good),
    sum(x["global_bh"] < 0.05 for x in good),
)
