from base import *
from collections import defaultdict, Counter
from scipy.stats import false_discovery_control
import numpy as np

P = Path("integration")
q = db(F / "HiMOHub_atlas.sqlite")
a = list(rows(P / "shared.tsv.gz"))
u = defaultdict(dict)


def bh(x, k):
    for r, t in zip(x, false_discovery_control([float(r[k]) for r in x])):
        r["q_" + k] = t


for r in rows(P / "bulk.tsv.gz"):
    u[r["gene"]][r["dx"]] = r
for r in a:
    i = r["gene"]
    s = int(r["direction"])

    # Collapse both IBD phenotypes before the partial conjunction. Correct for two opportunities within colon.
    def p(k):
        b = u[i].get(k)
        return float(b["p"]) if b and int(b["direction"]) == s and s else 1.0

    colon = min(1, 2 * min(p("CD"), p("UC")))
    r["organs"] = min(1, 6 * sorted([p("RA"), p("PsO"), p("PD"), colon])[1])
    r["outside_gut"] = min(1, 4 * sorted([p("RA"), p("PsO"), p("PD")])[1])
for k in ["organs", "outside_gut"]:
    bh(a, k)
sel = [r for r in a if int(r["robust"]) == 1]
for r in sel:
    r["organ_support"] = int(r["q_organs"] < 0.05)
test = []
for idx in [10, 11, 33, 34, 1073]:
    z = list(q.execute("select * from measurement where id=? and gene<>''", (idx,)))
    n = Counter(r["gene"] for r in z)
    m = {t["gene"]: t for t in z if n[t["gene"]] == 1}
    k = next(q.execute("select * from comparison where id=?", (idx,)))
    for r in sel:
        v = m.get(r["gene"])
        if v:
            oriented = v["effect"] * int(r["direction"]) * (-1 if idx in (10, 11, 1073) else 1)
            test.append(
                dict(
                    id=idx,
                    project=k["project"],
                    contrast=k["contrast"],
                    gene=r["gene"],
                    n=k["n1"],
                    effect=v["effect"],
                    p=v["p"],
                    source_q=v["fdr"],
                    direction_match=int(oriented > 0),
                    independence="overlaps discovery"
                    if idx == 1073
                    else "alternate subset"
                    if idx in (11, 34)
                    else "separate accession",
                )
            )
            r["match_" + str(idx)] = int(oriented > 0 and v["fdr"] < 0.05)
        else:
            r["match_" + str(idx)] = ""
write(P / "organ_sensitivity.tsv.gz", a)
write(P / "candidates.tsv", sel)
write(P / "heldout.tsv", test)
print(
    "104",
    sum(x["organ_support"] for x in sel),
    "non_gut",
    sum(x["q_outside_gut"] < 0.05 for x in sel),
)
print(
    "support",
    Counter(x["id"] for x in test),
    Counter(x["id"] for x in test if x["direction_match"] and x["source_q"] < 0.05),
)
print(
    "both",
    [
        (x["gene"], x["rep_up"], x["rep_down"])
        for x in sel
        if x["organ_support"] and x["match_10"] and x["match_33"]
    ][:8],
)
print(
    "kidney",
    [(x["gene"], x["strict_agreement"]) for x in rows(P / "kidney.tsv") if float(x["q"]) < 0.05],
)
