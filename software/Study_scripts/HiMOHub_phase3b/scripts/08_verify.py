"""Independent OLS on donor proportions. Recompute within-family BH and validate paired designs and shared controls."""

from atlasio import *
import numpy as np
from collections import defaultdict, Counter
from scipy.stats import false_discovery_control
import math


def compare(a, b, name):
    v = np.abs(np.asarray(a, dtype=float) - np.asarray(b, dtype=float))
    err[name] = max(err[name], float(np.max(v)))
    assert err[name] < 1e-7, (err, name)


err = Counter()
res = Counter()
qcd = {}
profiles = {}
maps = {}
for j in studies():
    p = Path("analysis", j)
    m = list(rows(p / "qc.tsv"))
    s = list(rows(p / "pseudobulk.tsv"))
    (info,) = rows(p / "summary.tsv")
    a = info["adjust"]
    good = {u["donor"]: u for u in m if int(u["kept"]) >= 100}
    if a == "paired":
        c = Counter(u["pair"] for u in good.values())
        good = {d: u for d, u in good.items() if c[u["pair"]] == 2}
    qcd[j] = good
    P = profiles[j] = {(x["donor"], x["lineage"]): int(x["cells"]) for x in s}
    for d, x in good.items():
        assert sum(int(z["cells"]) for z in s if z["donor"] == d) == int(x["kept"])
    X = [np.ones(len(good)), np.array([u["arm"] == "case" for u in good.values()], dtype=float)]
    if a != "none":
        for z in ["pair"] if a == "paired" else a.split("+"):
            vals = [u[z] for u in good.values()]
            if z == "age":
                X.append(np.array(vals, dtype=float))
            else:
                for code in sorted(set(vals))[1:]:
                    X.append(np.array(vals) == code)
    X = np.array(X).T
    byL = defaultdict(list)
    for t in rows(p / "main_composition.tsv"):
        if t["scope"] != "broad":
            continue
        li = t["lineage"]
        ratios = 100 * np.array([P.get((d, li), 0) / int(x["kept"]) for d, x in good.items()])
        assert [int(t["n1"]), int(t["n0"])] == [int(X[:, 1].sum()), int(len(good) - X[:, 1].sum())]
        if t["status"] != "ok":
            continue
        b = np.linalg.lstsq(X, ratios, rcond=None)[0]
        compare(b[1], t["effect"], "comp_effect")
        if a == "paired":
            pairs = defaultdict(float)
            for u, v in zip(good.values(), ratios):
                pairs[u["pair"]] += v * (1 if u["arm"] == "case" else -1)
            se = np.std(list(pairs.values()), ddof=1) / np.sqrt(len(pairs))
        else:
            pinv = np.linalg.pinv(X)
            h = np.sum(pinv.T * X, axis=1)
            se = np.linalg.norm(pinv[1] * (ratios - X @ b) / (1 - h))
        compare(se, t["se"], "comp_se")
        res["proportion_effects"] += 1
    for x in rows(p / "main_tests.tsv"):
        if x["status"] != "ok":
            continue
        li = x["lineage"]
        assert li != "Other"
        sub = [
            u
            for u in s
            if u["donor"] in good
            and u["lineage"] == li
            and int(u["cells"]) >= 20
            and int(u["umi"]) >= 10000
        ]
        if a == "paired":
            q = Counter(u["pair"] for u in sub)
            sub = [u for u in sub if q[u["pair"]] == 2]
            res["paired_tests"] += 1
        assert int(x["n1"]) == sum(u["arm"] == "case" for u in sub) and int(x["n0"]) == sum(
            u["arm"] == "control" for u in sub
        )
        maps[j, li] = int(x["n_test"])
        res["models"] += 1
    if (p / "main_evidence.tsv.gz").exists():
        for x in rows(p / "main_evidence.tsv.gz"):
            h = float(x["effect"])
            assert float(x["lo"]) <= h <= float(x["hi"])
            byL[x["lineage"]].append((float(x["p"]), float(x["fdr"])))
    for l, v in byL.items():
        assert len(v) == maps[j, l]
        arr = np.array(v)
        compare(false_discovery_control(arr[:, 0]), arr[:, 1], "de_BH")
        res["feature_rows"] += len(v)
for j, k in [
    ("CD_ibdverse", "CD_activity"),
    ("ADem_cortex", "Park_cortex"),
    ("COPD_lung_geo", "IPF_lung_geo"),
    ("CD_monocytes", "UC_monocytes"),
]:
    common = set(qcd[j]) & set(qcd[k])
    assert common
    res[j + "__" + k + "_shared_qc"] = len(common)
    for d in common:
        assert qcd[j][d]["kept"] == qcd[k][d]["kept"]
        assert {l: v for (u, l), v in profiles[j].items() if u == d} == {
            l: v for (u, l), v in profiles[k].items() if u == d
        }
for kind in ["state", "gene"]:
    g = [v for v in rows("analysis/shared.tsv") if v["kind"] == kind]
    raw = defaultdict(list)
    for row in rows("analysis/shared_detail.tsv"):
        if row["kind"] == kind:
            p = float(row["p"])
            raw[row["gene"], row["lineage"]].append(
                (
                    p / 2 if int(row["direction"]) * float(row["effect"]) > 0 else 1 - p / 2,
                    row["system"],
                )
            )
    for x in g:
        c = sorted(raw[x["gene"], x["lineage"]])
        assert len(c) == len(set(k for p, k in c))
        compare(min(1.0, c[1][0] * (len(c) - 1)), x["p"], "shared_p")
    p = np.array([float(x["p"]) for x in g])
    compare(false_discovery_control(p), [x["bh"] for x in g], "shared_BH")
    compare(
        np.minimum(1, np.maximum.accumulate(p * np.arange(len(p), 0, -1))),
        [x["holm"] for x in g],
        "shared_Holm",
    )
    res[kind + "_holm"] = sum(float(x["holm"]) < 0.05 for x in g)
js("logs/analysis_audit.json", dict(status="PASS", checks=res, max_abs_error=err))
