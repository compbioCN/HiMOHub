"""Freeze internal integration tests directly from TSV files; no calls to the hub or its SQLite tables."""

import pandas as pd, numpy as np, json, os, hashlib
from pathlib import Path
from scipy.stats import t

P = Path(__file__).resolve().parent
os.chdir(P)
target = P / "benchmark"
target.mkdir(exist_ok=True)


def read(p):
    return pd.read_csv(p + ".tsv", sep="\t", dtype={"disease_id": str})


def draw(df, n):
    return df.sample(n, random_state=71121)


examples = {"01.02", "07.02", "08.04", "06.01"}
e = read("bulk/effects")
e = e[~e.disease_id.isin(examples)]
v = read("bulk/coverage")
v = v[~v.disease_id.isin(examples)]
a = read("bulk/replication")
pa = read("../../cohort_inventory/therapy/models")
pa = pa[pa.modality.isin(["bulk_RNA", "array"]) & pa.role.isin(["active", "placebo"])]
jobs = []


def task(kind, q, status, val, sources):
    jobs.append(
        dict(
            task_id=len(jobs) + 1,
            kind=kind,
            question=q,
            status=status,
            value=val,
            sources=sorted(sources),
        )
    )


for i, r in enumerate(draw(e[e["split"] == "discovery"], 20).itertuples()):
    q = [
        "Source for {}",
        "Find the training study for {}",
        "Which project trained {}?",
        "Where was {} derived?",
        "Give the discovery accession of {}",
    ][i % 5].format(r.module)
    task("source", q, "ok", r.project, [r.project])
for i, r in enumerate(draw(e[e["split"] != "discovery"], 20).itertuples()):
    q = [
        "Effect of {} in {}",
        "Estimate {} in {}",
        "Report the effect and interval for {} from {}",
        "What is the case difference for {} in {}?",
        "Give the 95% CI for {} at {}",
    ][i % 5].format(r.module, r.project.split("/")[1])
    z = a[(a.module == r.module) & (a.project == r.project)].iloc[0]
    task("effect", q, "ok", [z.effect, z.lo, z.hi], [r.project])
for i, r in enumerate(draw(pa, 20).itertuples()):
    assert r.unit == "patient_pair" and r.n == r.n0
    q = [
        "Pairs in {}",
        "How many matched pairs in {}?",
        "Give the paired sample count for {}",
        "How many patients were paired in {}?",
        "Number of paired patients for {}",
    ][i % 5].format(r.model)
    task("pairs", q, "ok", [r.n, r.visit, r.drug], [r.project])
mods = e[e["split"] != "discovery"].groupby("module").size().rename("k").reset_index()
regs = {}
for mid in mods.module:
    rows = e[e.module == mid]
    d = rows.iloc[0]
    h = rows.iloc[1:]
    assert d["split"] == "discovery"
    regs[mid] = (sorted(h.project[(h.effect * d.effect) < 0]), rows)
order = mods.assign(any=mods.module.map(lambda k: len(regs[k][0]) > 0))
for i, m in enumerate(pd.concat([draw(sub, 10) for x, sub in order.groupby("any")]).module):
    q = [
        "Opposite effects for {}",
        "Which studies disagree with {}?",
        "Find direction reversals in {}",
        "List projects with the opposite sign for {}",
        "Counterexamples to {}",
    ][i % 5].format(m)
    val, z = regs[m]
    task("opposite", q, "ok", val, z.project)
for i, m in enumerate(draw(mods[mods.k >= 4], 20).module):
    z = regs[m][1].iloc[1:]
    omitted = z.project.iloc[i % len(z)]
    h = z[z.project != omitted]
    estimates = a[(a.module == m) & a.project.isin(h.project)].effect
    avg = estimates.mean()
    lo, hi = t.interval(0.95, len(h) - 1, loc=avg, scale=estimates.sem())
    q = [
        "Recompute {} without {}",
        "Drop {} from {} and average the rest",
        "Omit {} for {} and recalculate",
        "What is the mean for {} excluding {}?",
        "Leave out {} and summarize {}",
    ][i % 5]
    src = omitted.split("/")[1]
    task(
        "omit",
        q.format(*((m, src) if i % 5 in [0, 3] else (src, m))),
        "ok",
        [len(h), avg, lo, hi],
        h.project,
    )
for i, r in enumerate(draw(v[v.coverage < 0.8], 10).itertuples()):
    q = ["Effect of {} in {}", "Give the 95% CI for {} at {}"][i % 2].format(
        r.module, r.project.split("/")[1]
    )
    task("missing", q, "undercovered", None, [r.project])
for i, r in enumerate(draw(e, 5).itertuples()):
    q = "Effect of {} in GSE{}".format(r.module, 999990000 + i)
    task("missing", q, "absent", None, [])
for i in range(5):
    task("missing", "Pairs in A" + str(999900 + i), "absent", None, [])
assert len(jobs) == 120
dest = target / "gold.jsonl"
dest.write_text("".join(json.dumps(r, sort_keys=True, allow_nan=False) + "\n" for r in jobs))
(target / "gold.sha256").write_text(hashlib.sha256(dest.read_bytes()).hexdigest() + "\n")
print("Frozen", len(jobs))
