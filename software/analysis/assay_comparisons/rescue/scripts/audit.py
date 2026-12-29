from design import *
import gzip, math, numpy as np, json
from scipy.stats import false_discovery_control

report = {}
for prefix in ["", "sensitivity_", "proxy_"]:
    ss = read(prefix + "summary.tsv")
    with gzip.open(prefix + "evidence.tsv.gz", "rt") as f:
        de = list(csv.DictReader(f, delimiter="\t"))
    assert set(v["contrast"] for v in ss) == set(v["contrast"] for v in de)
    assert len(de) == sum(int(v["n_test"]) for v in ss)
    for s in ss:
        k = s["contrast"]
        rr = [z for z in de if z["contrast"] == k]
        assert len(rr) == int(s["n_test"])
        assert len(set(r["feature"] for r in rr)) == len(rr)
        assert all(
            math.isfinite(float(r["effect"]))
            and float(r["lo"]) <= float(r["effect"]) <= float(r["hi"])
            and float(r["se"]) >= 0
            for r in rr
        )
        assert sum(bool(r["symbol"]) for r in rr) == int(s["n_mapped"])
        q = np.array([float(r["fdr"]) for r in rr])
        assert np.allclose(
            q, false_discovery_control([float(r["p"]) for r in rr]), atol=1e-14, rtol=1e-10
        )
        assert int((q < 0.05).sum()) == int(s["n_up"]) + int(s["n_down"])
        report[k] = dict(tests=len(rr), bh_recomputed=True, unique_features=True)
assert sum(int(r["n_test"]) for r in read("summary.tsv")) == 24928
assert len(read("ko_samples.tsv")) == 24 and len(read("secondary_samples.tsv")) == 23
assert len(set(r["subject"] for r in read("proxy_samples.tsv"))) == 45
assert len(read("secondary_diversity.tsv")) == 2
Path("logs/audit.json").write_text(json.dumps(report, indent=2) + "\n")
print("PASS", len(report), "models plus two diversity measures")
# Recompute all KO effect estimates and all four gene-panel coefficients in Python.
sm = read("ko_samples.tsv")
a = read("work/ko_matrix.tsv")
ids = [r["sample_id"] for r in sm]
X = np.column_stack(
    [np.ones(len(ids)), [r["arm"] == "case" for r in sm], [float(r["age"]) for r in sm]]
)
x = np.asarray([[r[k] for k in ids] for r in a], float)
keep = np.count_nonzero(x, axis=1) >= 6
x = x[keep]
mn = np.where(x > 0, x, np.inf).min(1, keepdims=True)
checks = {}
for prefix in ["", "sensitivity_"]:
    for row in read(prefix + "summary.tsv"):
        k = row["contrast"]
        if k.startswith("PMC8418087"):
            y = np.log2(np.where(x > 0, x, mn * (0.1 if prefix else 0.5)))
            beta = np.linalg.lstsq(X, (y - y.mean(0)).T, rcond=None)[0][1]
            with gzip.open("work/" + k + ".de.tsv.gz", "rt") as f:
                rr = list(csv.DictReader(f, delimiter="\t"))
            assert [v["feature"] for v in rr] == [r["feature"] for r, q in zip(a, keep) if q]
            err = float(np.max(abs(beta - np.asarray([r["effect"] for r in rr], float))))
        else:
            scores = {r["id"]: float(r["score"]) for r in read("work/" + k + ".score.tsv")}
            sel = [v for v in read("nmo_model_samples.tsv") if v["contrast"] == k]
            arms = [
                np.array([scores[v["sample_id"]] for v in sel if v["arm"] == g])
                for g in ["case", "control"]
            ]
            coef = arms[0].mean() - arms[1].mean()
            se = np.sqrt(sum(t.var(ddof=1) / (len(t) - 1) for t in arms))
            err = float(max(abs(coef - float(row["score"])), abs(se - float(row["se"]))))
        checks[k] = err
        assert err < 1e-8
Path("logs/independent_errors.json").write_text(json.dumps(checks, indent=2) + "\n")
