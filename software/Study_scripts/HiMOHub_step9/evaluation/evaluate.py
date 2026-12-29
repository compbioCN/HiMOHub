"""Run the frozen internal tests, retain evidence, hashes, latencies and examples."""

from pathlib import Path
import json, hashlib, time, os, random, platform
import pandas as pd, numpy as np
import sqlite3, sys
from hub import Hub

P = Path(__file__).resolve().parent
os.chdir(P)
out = P / "benchmark"
raw = (out / "gold.jsonl").read_bytes()
assert hashlib.sha256(raw).hexdigest() == (out / "gold.sha256").read_text().strip()
cases = [json.loads(x) for x in raw.splitlines()]


def match(g, x):
    if isinstance(g, list):
        return isinstance(x, list) and len(g) == len(x) and all(match(a, b) for a, b in zip(g, x))
    if isinstance(g, float):
        return x is not None and abs(g - x) < 1e-9
    return x == g


hub = Hub()
assert hub.c.execute("pragma query_only").fetchone()[0]
hub.ask("source for 0102_Blood_12")
rng = random.Random(42)
tests = []
responses = []
for rep in range(5):
    runs = [
        (profile, case) for profile in ["literal", "lookup", "search", "full"] for case in cases
    ]
    rng.shuffle(runs)
    for profile, case in runs:
        t0 = time.perf_counter_ns()
        a = hub.ask(case["question"], profile)
        dt = (time.perf_counter_ns() - t0) / 1000
        same = case["status"] == a["status"]
        value = same and match(case["value"], a["value"])
        src = same and (a["sources"] == case["sources"])
        binary = json.dumps(a, sort_keys=True, allow_nan=False)
        digest = hashlib.sha256(binary.encode()).hexdigest()
        tests.append(
            dict(
                rep=rep,
                profile=profile,
                kind=case["kind"],
                task=case["task_id"],
                route=a["route"],
                expected=case["status"],
                status=a["status"],
                value=int(value),
                source=int(src),
                correct=int(src and value),
                latency_us=dt,
                sha256=digest,
            )
        )
        if rep == 0:
            responses.append(dict(task=case["task_id"], profile=profile, answer=a))
res = pd.DataFrame(tests)
res.to_csv(out / "observations.tsv", sep="\t", index=False)
print(res.groupby(["profile", "kind"]).correct.mean().unstack())
print(res[(res.profile == "full") & (res.rep == 0)].groupby(["kind", "status"]).size())
print("unstable", sum(res.groupby(["task", "profile"]).sha256.nunique() > 1))
(out / "answers.jsonl").write_text("".join(json.dumps(x) + "\n" for x in responses))
(out / "environment.json").write_text(
    json.dumps(
        dict(
            machine=platform.machine(),
            python=platform.python_version(),
            db=sqlite3.sqlite_version,
            version=hub.ver,
            parser=hashlib.sha256((P / "hub.py").read_bytes()).hexdigest(),
            plan=hashlib.sha256(raw).hexdigest(),
        ),
        indent=2,
    )
)
demo = [
    "catalog",
    "disease 01.02",
    "lineage MonoMac",
    "marker C1QC",
    "marker C1QB",
    "spatial C1QC",
    "spatial C1QB",
    "transfer 0102_Blood_12",
    "mean 0102_Blood_12",
    "protein CXCL9",
    "qpcr IFIT1",
]
demo.extend(
    [
        "recompute 0102_Blood_12 without " + d["project"].split("/")[1]
        for d in hub.ask("mean 0102_Blood_12")["evidence"]
    ]
)
data = {q: hub.ask(q) for q in demo}
assert all(r["status"] == "ok" for r in data.values())
(out / "demo.json").write_text(json.dumps(data, indent=1, ensure_ascii=False))
hub.close()
