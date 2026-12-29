"""Partial conjunction across systems, retaining a single source per system and cell class."""

from atlasio import *
from collections import defaultdict
from scipy.stats import false_discovery_control
import numpy as np

directions = {r["symbol"]: int(r["direction"]) for r in rows("scripts/frozen_panel.tsv")}
directions.update(PRKAA2=-1, FGF13=-1)
assert len(directions) == 103
jobs = "PD_gum SS_gland CD_child CD_ileum RA_blood COPD_lung COPD_bronchi PSO_skin AD_skin CF_lavage JDM_blood SLE_blood CD_sigmoid UC_sigmoid ERA_blood CD_ibdverse COPD_lung_geo IPF_lung_geo".split()
out = Path("analysis")
seen = {}
allT = []
samples = {}
M = {}
scores = {}
for root in [P3 / "analysis", out]:
    for m in rows(root / "summary.tsv"):
        if m["job"] in jobs:
            assert m["job"] not in samples
            samples[m["job"]] = m
    for t in rows(root / "tests.tsv"):
        if (
            t["job"] in jobs
            and t["status"] == "ok"
            and min(int(t["n1"]), int(t["n0"])) >= 5
            and t["lineage"] != "Other"
        ):
            allT.append(t)
    for a in rows(root / "markers.tsv"):
        if a["job"] in jobs and a["symbol"] in directions:
            k = (a["job"], a["lineage"], a["symbol"])
            assert k not in M, k
            M[k] = a
    for a in rows(root / "state.tsv"):
        if a["job"] in jobs and a["status"] == "ok":
            scores[a["job"], a["lineage"]] = a
assert set(samples) == set(jobs)
seenproj = set()
for t in sorted(
    allT, key=lambda x: (-min(int(x["n1"]), int(x["n0"])), -int(x["n1"]) - int(x["n0"]), x["job"])
):
    l = t["lineage"]
    s = samples[t["job"]]
    sysid = s["disease_id"][:2]
    if (l, sysid) in seen or (l, s["source"]) in seenproj:
        continue
    seen[l, sysid] = dict(
        lineage=l,
        system=sysid,
        disease_id=s["disease_id"],
        contrast=t["job"],
        project=s["source"],
        tissue=s["tissue"],
        n1=t["n1"],
        n0=t["n0"],
    )
    seenproj.add((l, s["source"]))
save(out / "representatives.tsv", seen.values())
allrows = []
final = []


def calc(dirs, kind):
    groups = defaultdict(list)
    for (l, sysid), r in sorted(seen.items()):
        j = r["contrast"]
        for g, d in dirs.items():
            v = M.get((j, l, g)) if kind == "gene" else scores.get((j, l))
            if v is None:
                continue
            b, p = float(v["effect"]), float(v["p"])
            pd = p / 2 if b * d > 0 else 1 - p / 2
            item = dict(
                kind=kind,
                gene=g,
                direction=d,
                **r,
                effect=b,
                se=v["se"],
                lo=v["lo"],
                hi=v["hi"],
                p=p,
                fdr=v["fdr"],
                one_sided=pd,
            )
            allrows.append(item)
            groups[l, g].append(item)
    tests = []
    for (l, g), e in sorted(groups.items()):
        if len(e) < 2:
            continue
        a = sorted(e, key=lambda q: q["one_sided"])
        m = len(a)
        tests.append(
            dict(
                kind=kind,
                gene=g,
                lineage=l,
                direction=dirs[g],
                n_systems=m,
                aligned=sum(x["effect"] * dirs[g] > 0 for x in a),
                first=a[0]["contrast"],
                second=a[1]["contrast"],
                p=min(1.0, (m - 1) * a[1]["one_sided"]),
                all_contrasts="|".join(x["contrast"] for x in a),
            )
        )
    p = np.array([v["p"] for v in tests])
    holm = np.empty_like(p)
    idx = np.argsort(p)
    holm[idx] = np.minimum(1.0, np.maximum.accumulate(p[idx] * np.arange(len(p), 0, -1)))
    for r, q, y, h in zip(
        tests, false_discovery_control(p), false_discovery_control(p, method="by"), holm
    ):
        r.update(bh=float(q), by_fdr=float(y), holm=float(h))
    final.extend(sorted(tests, key=lambda q: q["p"]))
    print(
        kind,
        len(p),
        sum(r["bh"] < 0.05 for r in tests),
        sum(r["by_fdr"] < 0.05 for r in tests),
        sum(r["holm"] < 0.05 for r in tests),
    )


calc(directions, "gene")
calc({"panel101": 1}, "state")
save(out / "shared.tsv", final)
save(out / "shared_detail.tsv", allrows)
