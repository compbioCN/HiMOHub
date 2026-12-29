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
    for name in ("contrasts.tsv", "membership.tsv", "markers.tsv")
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
new = json.loads((work / "new.json").read_text())
for g in sorted(set(gn(x["project"]) for x in jobs)):
    meta[g] = {x["sample_id"]: x for x in (new[str(g)]["rows"] if str(g) in new else samples(g))}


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
example = [25724, 25401, 55200, 6012, 10325]
smap = {x["platform"]: {} for x in jobs if gn(x["project"]) in example}
with gzip.open(pf / "bulk/array_map.tsv.gz", "rt") as f:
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

reg = read("registry.tsv")
old = read(pf / "bulk/registry.tsv")
assert len(reg) == 759 and {r["project"] for r in reg} == {
    r["project"] for r in old if "modeled" not in r["status"]
}
assert set(x["project"] for x in jobs).isdisjoint(
    r["project"] for r in old if "modeled" in r["status"]
)
assert not set(x["sample_id"] for x in members) & legacy_samples
for j in jobs:
    rows = by[j["contrast"]]
    assert len(rows) == len({x["sample_id"] for x in rows})
    dat = meta[gn(j["project"])]
    assert all(
        dat[x["sample_id"]]["organism"] == "Homo sapiens"
        and dat[x["sample_id"]]["platform"] == j["platform"]
        for x in rows
    )
if True:
    a = dict(
        scores_recalculated=len(available),
        max_score_diff=maxdiff,
        arrays_from_matrix=len(audit),
        max_rankscore_diff=max(v["max_abs_error"] for v in audit),
        earlier_GSM_overlap=0,
        registry_unique=759,
        unique_gsm=len({x["sample_id"] for x in members}),
    )
    print(a)
    Path("logs/verification.json").write_text(json.dumps(a, indent=2) + "\n")
