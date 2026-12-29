"""Independent-accession check of signed frozen signals in new bulk projects."""

from base import *
from scipy.stats import false_discovery_control
import numpy as np
from collections import Counter, defaultdict

old = db()
meta = {r["project"]: r for r in rows(T / "project_qc.tsv")}
prior = {r[0] for r in old.execute("select distinct project from comparison")}
before = {meta[r]["block_id"] for r in prior if r in meta and meta[r]["block_id"]}
reuse = {r["project"]: r["block_id"] for r in rows("bulk/reuse_blocks.tsv")}
before.update(reuse[p] for p in prior if p in reuse)
allow = {
    "normal",
    "control",
    "healthy",
    "healthy individual",
    "adult control",
    "non-asthma",
    "non-IBD",
    "healthy nonsmoker",
}
pool = []
byid = {}
for r in rows("bulk/contrasts.tsv"):
    assert r["contrast"] not in byid
    byid[r["contrast"]] = r
    if (
        r["transform"] == "source_units"
        or r["role"] != "tissue_check"
        or r["group0"] not in allow
        or min(int(r["n1"]), int(r["n0"])) < 5
    ):
        continue
    key = r["block_id"] = reuse[r["project"]]
    if not key or key in before or r["project"] in prior:
        continue
    if int(meta[r["project"]]["shared_gsm"] or "0") > 0:
        continue
    pool.append(r)
chosen = {}
blocks = set()
for r in sorted(
    pool,
    key=lambda a: (-min(int(a["n1"]), int(a["n0"])), -int(a["n1"]) - int(a["n0"]), a["contrast"]),
):
    if r["block_id"] in blocks or r["disease_id"] in chosen:
        continue
    blocks.add(r["block_id"])
    chosen[r["disease_id"]] = r
take = {v["contrast"]: v for v in chosen.values()}
dirs = {r["symbol"]: int(r["direction"]) for r in rows("scripts/frozen_panel.tsv")}
raw = defaultdict(list)
for t in rows("bulk/markers.tsv"):
    if t["contrast"] in take and t["symbol"] in dirs:
        raw[t["contrast"], t["symbol"]].append(t)


def late():
    for k, r in sorted(take.items()):
        for g, d in dirs.items():
            ts = raw[k, g]
            if len(ts) != 1:
                continue
            t = ts[0]
            b = float(t["effect"])
            p = float(t["p"])
            z = p / 2 if d * b > 0 else 1 - p / 2
            yield dict(
                gene=g,
                direction=d,
                contrast=k,
                project=r["project"],
                disease_id=r["disease_id"],
                tissue=r["tissue"],
                unit=r["unit"],
                n1=r["n1"],
                n0=r["n0"],
                ref=r["group0"],
                effect=b,
                se=t["se"],
                lo=t["lo"],
                hi=t["hi"],
                p=p,
                fdr=t["fdr"],
                oriented_p=z,
            )


d = list(late())
write("analysis/transfer_detail.tsv", d)
write("analysis/transfer_studies.tsv", take.values())
# For recurrence, freeze a single representative per organ system before looking at effects.
syschoice = {}
for t in take.values():
    syschoice.setdefault(t["disease_id"][:2], t["contrast"])
ans = []
for g, a in dirs.items():
    v = [x for x in d if x["gene"] == g]
    t = sorted([x for x in v if x["contrast"] in syschoice.values()], key=lambda x: x["oriented_p"])
    if len(t) < 2:
        continue
    p = min(1, (len(t) - 1) * t[1]["oriented_p"])
    ans.append(
        dict(
            gene=g,
            direction=a,
            diseases=len(v),
            aligned=sum(x["effect"] * a > 0 for x in v),
            positive=sum(x["effect"] * a > 0 and float(x["fdr"]) < 0.05 for x in v),
            opposite=sum(x["effect"] * a < 0 and float(x["fdr"]) < 0.05 for x in v),
            systems=len(t),
            p=p,
            first=t[0]["contrast"],
            second=t[1]["contrast"],
        )
    )
for x, q in zip(ans, false_discovery_control([x["p"] for x in ans])):
    x["bh"] = q
write("analysis/transfer.tsv", sorted(ans, key=lambda x: x["p"]))
Path("analysis/transfer_design.json").write_text(
    json.dumps(
        dict(
            eligible=len(pool),
            disease_choices=len(take),
            system_choices=syschoice,
            ambiguous=sum(len(v) > 1 for v in raw.values()),
        ),
        indent=2,
    )
)
print(len(take), len(d), len(ans), sum(x["bh"] < 0.05 for x in ans))
