"""Post hoc checks on group balance, published normalization and matched gene universe."""

from pathlib import Path
import csv, math, collections, itertools
import numpy as np
from scipy import stats

P = Path(__file__).resolve().parents[1] / "results"


def read(n):
    with (P / (n + ".tsv")).open(newline="") as f:
        return list(csv.DictReader(f, delimiter="\t"))


def write(n, rows):
    with (P / (n + ".tsv")).open("w") as f:
        w = csv.DictWriter(f, list(rows[0]), delimiter="\t", lineterminator="\n")
        w.writeheader()
        w.writerows(rows)


rows = read("individual_scores")
qrows = read("all_sample_qc")
assert len(qrows) == len(rows)
qc = {(r["job"], r["sample_id"]): r for r in qrows}


def outlier(v):
    med = np.median(v)
    mad = np.median(abs(v - med)) * 1.4826
    return np.zeros(len(v)) if mad < 1e-9 else (v - med) / mad


checks = []
extra = []
flags = set()
for j, g in itertools.groupby(rows, key=lambda x: x["job"]):
    groups = collections.defaultdict(list)
    for x in g:
        groups[x["arm"], x["time"]].append(qc[j, x["sample_id"]])
    for (arm, t), ls in sorted(groups.items()):
        arr = lambda col: np.array([float(x[col]) for x in ls])
        med = arr("median_r")
        lib = np.log2(arr("library_total")) if ls[0]["library_total"] else np.full(len(ls), 0.0)
        pcs = np.array([outlier(arr(k)) for k in ("PC1", "PC2", "PC3")])
        z = outlier(med)
        depth = outlier(lib)
        red = (z < -4) | (np.max(abs(pcs), axis=0) > 5) | (depth < -4)
        if len(ls) < 5:
            red[:] = False
        for r, u in zip(ls, red):
            if u:
                flags.add((j, r["subject"]))
        checks.append(
            dict(
                job=j,
                arm=arm,
                visit=t,
                n_samples=len(ls),
                n_codes=len(set(x["subject"] for x in ls)),
                global_flags=sum(int(x["review"]) for x in ls),
                within_flags=int(red.sum()),
                median_correlation=np.median(med),
                min_correlation=min(med),
            )
        )
write("qc_by_group", checks)
pub = {(r["job"], r["sample_id"]): float(r["source_score"]) for r in read("normalized_scores")}
for x in rows:
    if x["job"].startswith("PSO_tx_"):
        x["author_score"] = pub[x["job"], x["sample_id"]]


def diff(j, arm, time, field, screen=False):
    ls = [
        r
        for r in rows
        if r["job"] == j and r["arm"] == arm and (not screen or (j, r["subject"]) not in flags)
    ]
    vals = {(r["subject"], r["time"]): float(r[field]) for r in ls}
    return {s: vals[s, time] - v for (s, k), v in vals.items() if k == "0"}


def summarize(key, kind, arm, time, d):
    v = np.array(list(d.values()))
    n = len(v)
    mu = v.mean()
    s = stats.sem(v)
    half = s * stats.t.ppf(0.975, n - 1)
    extra.append(
        dict(
            job=key,
            check=kind,
            arm=arm,
            week=time,
            n=n,
            mean=mu,
            lo=mu - half,
            hi=mu + half,
            median=np.median(v),
            n_decreased=int((v < 0).sum()),
            n_increased=int((v > 0).sum()),
        )
    )


for arm in ["adalimumab", "ustekinumab"]:
    for t in ["1", "12"]:
        for j in ["PSO_tx_skin", "PSO_tx_repeat", "PSO_tx_blood"]:
            for field in ["score", "common_score", "author_score"]:
                summarize(j, field, arm, t, diff(j, arm, t, field))
            summarize(j, "within_group_filter", arm, t, diff(j, arm, t, "score", True))
        a = diff("PSO_tx_skin", arm, t, "common_score")
        b = diff("PSO_tx_blood", arm, t, "common_score")
        assert set(a) == set(b)
        summarize("skin_minus_blood", "common_score", arm, t, {k: a[k] - b[k] for k in a})
write("paired_sensitivity", extra)
for r in extra:
    if r["week"] == "12" and r["job"] != "PSO_tx_blood":
        print(
            r["job"],
            r["arm"],
            r["check"],
            r["n"],
            round(r["mean"], 3),
            round(r["lo"], 3),
            round(r["hi"], 3),
            r["n_decreased"],
        )
print("within-arm flags", sum(x["within_flags"] for x in checks))
