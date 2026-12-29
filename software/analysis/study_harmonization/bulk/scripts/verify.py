"""Independent numerical and metadata checks using public inputs."""

from common import *
from scipy.stats import rankdata, false_discovery_control, ttest_ind
from itertools import combinations

jobs = read("contrasts.tsv")
qc = read("sample_qc.tsv")
members = read("membership.tsv")
available = [x for x in jobs if x["score"]]
assert all(
    list(read(name)[0]) == list(read(p3b / "bulk" / name)[0])
    for name in ("contrasts.tsv", "membership.tsv", "registry.tsv", "markers.tsv")
)
with gzip.open("evidence.tsv.gz") as f, gzip.open(p3b / "bulk/evidence.tsv.gz") as g:
    assert next(f) == next(g)
assert len(qc) == len(members) == sum(int(x["n1"]) + int(x["n0"]) for x in jobs)
assert all(
    x["contrast"] == y["contrast"] and x["sample_id"] == y["sample_id"] and x["arm"] == y["arm"]
    for x, y in zip(qc, members)
)
assert len(jobs) == len(set(x["contrast"] for x in jobs))
assert (
    max(
        abs(
            false_discovery_control(np.array([x["p"] for x in available], float))
            - np.array([x["q"] for x in available], float)
        )
    )
    < 1e-10
)
by = defaultdict(list)
for m in qc:
    by[m["contrast"]].append(m)
meta = {}
for g in sorted(set(gn(x["project"]) for x in jobs)):
    meta[g] = {x["sample_id"]: x for x in samples(g)}


def estimate(m, j, y):
    arm = np.array([float(x["arm"] == "case") for x in m])
    X = [np.ones(len(m)), arm]
    data = meta[gn(j["project"])]
    if j["role"] == "paired":
        assert all(
            set(x["arm"] for x in m if x["pair"] == pid) == {"case", "control"}
            for pid in set(x["pair"] for x in m)
        )
        return y[arm == 1].mean() - y[arm == 0].mean()
    if "age" in j["covariates"]:
        X.append([float(data[x["sample_id"]]["age_raw"]) for x in m])
    if "sex" in j["covariates"]:
        X.append([int(data[x["sample_id"]]["sex"] == "M") for x in m])
    if "batch" in j["covariates"]:
        X.extend(
            [[int(x["batch"] == k) for x in m] for k in sorted(set(x["batch"] for x in m))[1:]]
        )
    return np.linalg.lstsq(np.array(X).T, y, rcond=None)[0][1]


maxdiff = 0
for j in available:
    m = by[j["contrast"]]
    z = np.array([x["score"] for x in m], float)
    err = abs(estimate(m, j, z) - float(j["score"]))
    assert err < 1e-8, (j["contrast"], err)
    maxdiff = max(maxdiff, float(err))
# Re-map original matrix columns and recompute scored ranks for five arrays.
pan = {r["symbol"]: int(r["direction"]) for r in read(p2 / "design/frozen_panel.tsv")}
example = [77459, 178351, 156993, 48780, 24742, 201827]
smap = {x["platform"]: {} for x in jobs if gn(x["project"]) in example}
with gzip.open("array_map.tsv.gz", "rt") as f:
    next(f)
    for row in f:
        a, b, c = row.rstrip().split("\t")
        if a in smap:
            smap[a][b] = c
audit = []
for g in example:
    z = [x for x in jobs if gn(x["project"]) == g and x["score"]]
    sy = smap[z[0]["platform"]]
    with gzip.open(work / f"{g}.gz", "rt") as f:
        for l in f:
            if l.startswith("!series_matrix_table_begin"):
                break
        h = [v.strip('"') for v in next(f).rstrip().split("\t")[1:]]
        groups = defaultdict(list)
        matrix = []
        for l in f:
            if l.startswith("!"):
                break
            v = l.rstrip("\r\n").split("\t")
            p = v[0].strip('"')
            if p not in sy:
                continue
            groups[sy[p]].append(len(matrix))
            matrix.append(
                [float(t) if t not in ("", "null", "NA", "NaN") else np.nan for t in v[1:]]
            )
    vals = np.array(matrix)
    if z[0]["transform"] == "log2(x+1)":
        vals = np.log2(vals + 1)
    Z = np.stack(
        [np.median(vals[ix, :], axis=0) if len(ix) > 1 else vals[ix[0]] for ix in groups.values()]
    )
    del vals, matrix
    for j in z:
        m = by[j["contrast"]]
        indices = [h.index(r["sample_id"]) for r in m]
        selected = Z[:, indices]
        ok = np.isfinite(selected).all(axis=1) & (np.var(selected, axis=1, ddof=1) > 1.0e-12)
        vals = selected[ok]
        keys = list(np.array(list(groups))[ok])
        ranks = rankdata(vals, axis=0)
        score = (
            np.mean(
                [
                    ((ranks[keys.index(s)] - 0.5) / len(keys) - 0.5) * d
                    for s, d in pan.items()
                    if s in keys
                ],
                axis=0,
            )
            * 100
        )
        deviations = abs(score - np.array([r["score"] for r in m], float))
        assert np.max(deviations) < 1e-7, (g, np.max(deviations))
        audit.append(
            dict(
                contrast=j["contrast"],
                n=len(m),
                score=estimate(m, j, score),
                max_abs_error=np.max(deviations),
            )
        )
write("array_score_checks.tsv", audit)
# Controlled analyses require distinct donors by treatment, correct treatment and time.
effects = read("controlled_changes.tsv")
tests = []
for e in effects:
    g = gn(e["project"])
    id_attr = {201827: "subject", 231692: "subject id", 80060: "subject id", 69967: "patient"}[g]
    current = [
        j
        for j in jobs
        if j["project"] == e["project"] and j["role"] == "paired" and j["group0"] == "baseline"
    ]
    assert len(current) == 2
    armcodes = {}
    up = {}
    for j in current:
        pts = defaultdict(list)
        for x in by[j["contrast"]]:
            d = meta[g][x["sample_id"]]
            a = dict(k.split(": ", 1) for k in json.loads(d["characteristics_json"]) if ": " in k)
            assert a["treatment"].lower() == j["contrast"].split("__")[1].lower()
            pts[a[id_attr]].append(x)
        assert len(pts) == int(j["n1"]) and all(
            len(v) == 2 and v[0]["pair"] == v[1]["pair"] for v in pts.values()
        )
        arm = "control" if "placebo" in j["group1"].lower() else "active"
        armcodes[arm] = set(pts)
        up[arm] = np.array(
            [
                sum((1 if x["arm"] == "case" else -1) * float(x["score"]) for x in v)
                for v in pts.values()
            ]
        )
    assert not armcodes["active"] & armcodes["control"]
    diff = up["active"].mean() - up["control"].mean()
    tests.append(
        dict(
            project=e["project"],
            shared_patient_codes=0,
            using_separate_arm_gene_sets=diff,
            using_joint_gene_set=e["difference"],
        )
    )
    if g in (201827, 80060):
        assert abs(diff - float(e["difference"])) < 1e-10
        assert (
            abs(ttest_ind(up["active"], up["control"], equal_var=False).pvalue - float(e["p"]))
            < 1e-8
        )
write("controlled_checks.tsv", tests)
arr = defaultdict(list)
with gzip.open("controlled_genes.tsv.gz", "rt") as f:
    for r in csv.DictReader(f, delimiter="\t"):
        arr[r["project"]].append((float(r["p"]), float(r["fdr"])))
for e in effects:
    a = np.asarray(arr[e["project"]])
    assert len(a) == int(e["n_test"]) and sum(a[:, 1] < 0.05) == int(e["n_fdr"])
    assert max(abs(false_discovery_control(a[:, 0]) - a[:, 1])) < 1e-8
assert (
    max(
        abs(
            false_discovery_control(np.array([r["p"] for r in effects], float))
            - np.array([r["q"] for r in effects], float)
        )
    )
    < 1e-8
)
report = dict(
    status="PASS",
    score_effects_recomputed=len(available),
    max_abs_effect_error=maxdiff,
    raw_array_ranks_recomputed=len(audit),
    max_abs_rank_error=max(r["max_abs_error"] for r in audit),
    controlled_pairs_checked=len(tests),
    controlled_gene_rows=sum(len(v) for v in arr.values()),
)
Path("logs/verify.json").write_text(json.dumps(report, indent=2) + "\n")
print(report)
