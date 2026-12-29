from pathlib import Path
import pandas as pd, numpy as np, json
from scipy.stats import binomtest, false_discovery_control

W = Path(__file__).resolve().parents[1]
out = W / "review/public"
out.mkdir(exist_ok=True)
modes = ["rules", "team", "single"]


def read(path):
    return {r["id"]: r for r in map(json.loads, path.read_text().splitlines())}


key = read(W / "benchmark29/key.jsonl")


def dump(name, data):
    f = pd.DataFrame(data)
    f.to_csv(out / ("Agent29_" + name + ".tsv"), index=False, float_format="%.10g", sep="\t")
    return f


scores = []
raw = []
for m in modes:
    f = W / "review/eval" / m
    a = pd.read_csv(f.with_suffix(".tsv"), sep="\t", index_col=0).sort_index()
    j = read(f.with_suffix(".jsonl"))
    assert len(a) == len(j) == 120 and set(j) == set(a.index)
    for i, r in a.iterrows():
        x = j[i]
        z = x["trace"]
        raw.append(
            dict(
                id=i,
                mode=m,
                group=r.group,
                language=r.lang,
                reference_steps=len(key[i]["plan"]),
                correct=int(r.correct),
                error=x["error"],
                valid=int(bool(x["plan"])),
                returned=len(x["plan"]),
                seconds=x["elapsed"],
                calls=len(z),
                input=sum(t["input"] for t in z),
                output=sum(t["output"] for t in z),
                limited=any(t["finish"] == "length" for t in z),
            )
        )
raw = dump("tasks", raw)
for m in modes:
    g = raw[raw["mode"] == m]
    for k, d in [
        ("Overall", g),
        *g.groupby("group"),
        *g.groupby("language"),
        ("One step", g[g.reference_steps == 1]),
        ("Multiple steps", g[g.reference_steps > 1]),
    ]:
        n = len(d)
        c = int(d.correct.sum())
        lo, hi = binomtest(c, n).proportion_ci(method="wilson")
        scores.append(
            dict(
                mode=m,
                scope=k,
                n=n,
                correct=c,
                accuracy=c / n,
                lo=lo,
                hi=hi,
                invalid=n - int(d.valid.sum()),
                mismatch=d.valid.sum() - c,
                median_s=d.seconds.median(),
                p90_s=d.seconds.quantile(0.9),
                mean_input=d.input.mean(),
                mean_output=d.output.mean(),
                calls=d.calls.sum(),
                limited=int(d.limited.sum()),
            )
        )
res = dump("scores", scores)
print(res[res.scope == "Overall"].to_string(index=False))
p = raw.pivot(index="id", columns="mode", values="correct")
pairs = []
for first, second in [("single", "team"), ("single", "rules"), ("team", "rules")]:
    diff = (p[first] - p[second]).to_numpy()
    w = int((diff > 0).sum())
    l = int((diff < 0).sum())
    lo, hi = np.percentile(
        np.random.default_rng(2901).choice(diff, (20000, len(diff))).mean(axis=1), [2.5, 97.5]
    )
    pairs.append(
        dict(
            first=first,
            second=second,
            wins=w,
            losses=l,
            both=int((p[first] * p[second]).sum()),
            neither=int(((p[first] + p[second]) == 0).sum()),
            difference=diff.mean(),
            lo=lo,
            hi=hi,
            p=binomtest(w, w + l).pvalue,
        )
    )
for r, q in zip(pairs, false_discovery_control([r["p"] for r in pairs])):
    r["q"] = q
print(dump("pairs", pairs).to_string(index=False))
