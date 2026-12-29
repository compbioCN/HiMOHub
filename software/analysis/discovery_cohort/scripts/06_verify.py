"""Read-only discovery arithmetic audit. Python, numpy, scipy. R only decodes RDS."""

import csv, gzip, json, os, sqlite3, subprocess
from pathlib import Path
from collections import defaultdict
import numpy as np
from scipy import stats

if not __debug__:
    raise RuntimeError("Do not use python -O")
base = Path(__file__).resolve().parents[1]
os.chdir(base)
report = {}


def read(name):
    with (gzip.open if name.endswith(".gz") else open)(name, "rt") as f:
        return list(csv.DictReader(f, delimiter="\t", quoting=csv.QUOTE_NONE))


def res(name):
    return read("results/" + name + ".tsv")


def idx(rows, *keys):
    out = {tuple(r[k] for k in keys): r for r in rows}
    assert len(rows) == len(out)
    return out


def group(rows, key):
    d = defaultdict(list)
    for r in rows:
        d[r[key]].append(r)
    return d


def vec(rows, key, dtype=float):
    return np.array([r[key] for r in rows], dtype=dtype)


def check(a, b):
    np.testing.assert_allclose(a, b, rtol=1e-8, atol=1e-11, equal_nan=False)


def bh(p):
    return stats.false_discovery_control(p, method="bh")


jobs = read("design/analyses.tsv")
scores = res("individual_scores")
samples = idx(read("design/samples.tsv"), "job", "sample_id")
assert len(samples) == len(idx(scores, "job", "sample_id"))
for r in scores:
    for k, v in samples[r["job"], r["sample_id"]].items():
        assert r[k] == v, (r["job"], k, v, r[k])
byjob = group(scores, "job")
path = Path(
    os.getenv("HIMO_REGISTRY", base.parent / "source_registry/source_registry.sqlite")
).resolve()
db = sqlite3.connect(path.as_uri() + "?mode=ro&immutable=1", uri=True)
db.row_factory = sqlite3.Row
source_registry = [dict(r) for r in db.execute("SELECT * FROM paired_visits")]
db.close()
extra = read("evidence/replication_visits.tsv")
src = idx(source_registry + extra, "file_id", "sample_id")
paired = idx([r for r in scores if r["basis"] == "paired"], "file_id", "sample_id")
assert src.keys() == paired.keys()
for key, r in paired.items():
    s = src[key]
    for k in ("project", "time", "treatment", "response", "subject", "column", "col_1based"):
        val = s[
            dict(subject="subject_key", column="matrix_column", col_1based="data_col_1based").get(
                k, k
            )
        ]
        assert r[k] == str("" if val is None else val), (k, r[k], val)
    for k in ("pasi", "mayo", "das28"):
        assert (s[k] in (None, "") and r[k] == "") or float(s[k]) == float(r[k])
report.update(
    jobs=len(jobs), samples=len(scores), registry_visits=len(source_registry), extra_visits=len(extra)
)
for k in ("mayo", "pasi"):
    zero = [r for r in paired.values() if r[k] and float(r[k]) == 0]
    report[k + "_zero"] = {"rows": len(zero), "persons": len(set(r["subject"] for r in zero))}

fits = idx(res("score_effects"), "job", "term")
clinical = idx(res("pasi_models"), "job", "arm")
tested = defaultdict(dict)
maxerr = 0


def fit(y, *x, i=0):
    global maxerr
    y = np.asarray(y, float)
    X = np.column_stack([np.ones(len(y)), *x]).astype(float)
    Q, R = np.linalg.qr(X)
    assert np.linalg.matrix_rank(X) == X.shape[1]
    A = np.linalg.solve(R, Q.T)
    beta = A @ y
    se = np.linalg.norm(A[i] * (y - X @ beta) / (1 - (Q**2).sum(axis=1)))
    est = beta[i]
    df = X.shape[0] - X.shape[1]
    delta = stats.t.ppf(0.975, df) * se
    return np.array([est, se, est - delta, est + delta, 2 * stats.t.sf(abs(est / se), df)])


def verify(row, values, fam, key):
    global maxerr
    pkey = "q" if fam == "pasi" else "q_family"
    cols = ["estimate", "se", "lo", "hi", "p"]
    if fam == "discovery":
        assert row["p"] == row[pkey] == ""
        cols.pop()
    else:
        tested[fam][key] = (values[-1], float(row[pkey]))
    actual = np.array([float(row[k]) for k in cols])
    check(actual, values[: len(cols)])
    maxerr = max(maxerr, float(np.max(abs(values[: len(cols)] - actual))))


def score(term, y, *x, n1=None, n0=0, i=0, fam=None):
    key = (j, term)
    row = fits.pop(key)
    assert row["family"] == (fam or job["role"])
    assert [int(row[k]) for k in ("n1", "n0", "n_fit")] == [
        len(y) if n1 is None else n1,
        n0,
        len(y),
    ]
    verify(row, fit(y, *x, i=i), row["family"], key)


ps = {}
stems = {
    r["sample_id"]: r["cel_stem"]
    for r in read("evidence/uc_cel_stems.tsv")
    if r["in_paired"] == "1"
}
for job in jobs:
    j, m = job["job"], job["model"]
    d = byjob[j]
    people = group(d, "subject")
    assert (len(d), len(people)) == (int(job["n_input"]), int(job["n_units"]))
    if m in ("cross", "oral", "airway", "skin"):
        arm = vec(d, "arm", str)
        x = [arm == "case"]
        if m != "cross":
            x.append(vec(d, "sex", str) == "M")
        if m in ("airway", "oral"):
            x.append(vec(d, "age"))
        if m == "oral":
            x.extend([arm == "gingivitis", vec(d, "batch", str) == "B"])
        for a, i in [("case", 1)] + ([("gingivitis", 4)] if m == "oral" else []):
            score(
                a + "_control", vec(d, "score"), *x, n1=sum(arm == a), n0=sum(arm == "control"), i=i
            )
        continue
    if m == "site":
        delta = []
        for rows in people.values():
            g = group(rows, "arm")
            assert set(g) == {"case", "control"}
            delta.append(vec(g["case"], "score").mean() - vec(g["control"], "score").mean())
        score("affected_reference", delta)
        continue
    times = {"ps": ["0", "1", "12"], "ra": ["pre", "post"], "uc": ["0", "6"]}[m]
    ids = sorted(people)
    lookup = idx(d, "subject", "time")
    visits = [[lookup[u, w] for u in ids] for w in times]
    assert len(lookup) == len(ids) * len(times)
    arm = vec(visits[0], "arm", str)
    assert all(np.array_equal(arm, vec(v, k, str)) for v in visits for k in ("arm", "treatment"))
    pre, post = visits[:2]
    y = vec(post, "score") - vec(pre, "score")
    if m == "ps":
        for a in sorted(set(arm)):
            g = arm == a
            for w, v in zip(times[1:], visits[1:]):
                score(
                    a + "_week" + w,
                    (vec(v, "score") - vec(pre, "score"))[g],
                    fam="skin_repeat" if job["role"] == "replication" else "skin_blood",
                )
            pasi = vec(pre, "pasi")
            improve = pasi - vec(visits[2], "pasi")
            result = fit(improve[g], y[g], vec(pre, "score")[g], pasi[g], i=1)
            row = clinical.pop((j, a))
            assert int(row["n"]) == sum(g)
            verify(row, result, "pasi", (j, a))
        ps[j] = (ids, arm, pasi, improve, y, vec(post, "common_score") - vec(pre, "common_score"))
    else:
        for a in set(arm):
            score(a, y[arm == a], fam="tx_arms")
        if m == "ra":
            score("post_pre", y, fam="treatment")
            check(vec(pre, "same_joint"), vec(post, "same_joint"))
            score("same_joint", y[vec(pre, "same_joint") == 1], fam="sensitivity")
        else:
            drug = arm == "golimumab"

            def dummy(v, t):
                return np.array([int(stems[r["sample_id"]] == t) for r in v])

            Z = [dummy(post, t) - dummy(pre, t) for t in sorted(set(stems.values()))[1:]]
            for term, f, z in [
                ("time_by_drug", "treatment", []),
                ("stem_adjusted", "sensitivity", Z),
            ]:
                score(term, y, drug, *z, n1=sum(drug), n0=sum(~drug), i=1, fam=f)
assert not fits and not clinical
for g in tested.values():
    p, q = zip(*g.values())
    check(bh(p), q)
report.update(
    score_effects=len(res("score_effects")), pasi_models=len(tested["pasi"]), hc3_max_error=maxerr
)
skin, blood = ps["PSO_tx_skin"], ps["PSO_tx_blood"]
assert skin[0] == blood[0] and not set(skin[0]).intersection(ps["PSO_tx_repeat"][0])
assert np.array_equal(skin[1], blood[1])
for k in [2, 3]:
    check(skin[k], blood[k])
changes = idx(res("skin_blood_changes"), "subject")
assert len(changes) == len(skin[0])
for i, u in enumerate(skin[0]):
    r = changes[u,]
    assert r["arm"] == skin[1][i]
    check(
        [float(r[k]) for k in ("skin", "blood", "baseline_PASI", "PASI_improvement")],
        [skin[4][i], blood[4][i], skin[2][i], skin[3][i]],
    )
rng = np.random.default_rng(20261217)
cierr = []
for panel, rows in group(res("skin_blood_correlation"), "panel").items():
    i = {"score": 4, "common_score": 5}[panel]
    pv = []
    for r in rows:
        g = skin[1] == r["arm"]
        x, y = skin[i][g], blood[i][g]
        assert len(x) == int(r["n"])
        rho, p = stats.spearmanr(x, y)
        check([rho, p], [float(r["rho"]), float(r["p"])])
        pv.append(p)
        B = rng.integers(len(x), size=(5000, len(x)))

        def ranks(z):
            a = stats.rankdata(z[B], axis=1)
            a -= a.mean(axis=1, keepdims=True)
            return a / np.linalg.norm(a, axis=1, keepdims=True)

        ci = np.quantile((ranks(x) * ranks(y)).sum(axis=1), [0.025, 0.975])
        cierr.extend(abs(ci - [float(r["lo"]), float(r["hi"])]))
    check(bh(pv), vec(rows, "q"))
assert max(cierr) < 0.06
report.update(
    skin_blood_pairs=len(changes),
    correlations=len(cierr) // 2,
    bootstrap_max_error=float(max(cierr)),
)
print(report, flush=True)
# Read RDS in a subprocess only for its data format. Recreate all ranks as
# empirical CDF midpoints, splitting tied observations equally at each value.
decode = r"""
m=readRDS(commandArgs(TRUE)[1])
i=!is.na(m$symbol)&nzchar(m$symbol)
writeLines(c(paste(m$symbol[i],collapse="\t"),paste(m$samples$sample_id,collapse="\t")))
flush(stdout())
con=file("/dev/stdout",open="wb",raw=TRUE)
writeBin(as.numeric(m$expression[i,,drop=FALSE]),con,size=8L,endian="little")
close(con)
"""
panel = {r["symbol"]: int(r["direction"]) for r in read("design/frozen_panel.tsv")}
coverage = idx(res("coverage"), "job")
matrices = {}
rankerr = []


def rank_check(job, syms, matrix, common=False):
    selected = [k for k, g in enumerate(syms) if g in panel]
    weights = np.array([panel[syms[k]] for k in selected])
    assert len(selected) >= max(5, 0.7 * len(panel))
    assert int(coverage[job,]["common_n" if common else "n_found"]) == len(selected)

    def value(row):
        z = np.sort(row)
        p = (z.searchsorted(row[selected], "left") + z.searchsorted(row[selected], "right")) / (
            2 * len(row)
        )
        return np.mean((p - 0.5) * weights) * 100

    computed = np.array([value(row) for row in matrix])
    observed = vec(byjob[job], "common_score" if common else "score")
    check(computed, observed)
    rankerr.extend(abs(computed - observed))


for j in byjob:
    head, ids, raw = subprocess.check_output(
        ["Rscript", "--vanilla", "-e", decode, f"results/{j}/normalized.rds"]
    ).split(b"\n", 2)
    symbols = head.decode().split("\t")
    assert len(set(symbols)) == len(symbols)
    assert ids.decode().split("\t") == [r["sample_id"] for r in byjob[j]]
    matrix = np.frombuffer(raw, dtype="<f8").reshape(len(byjob[j]), len(symbols))
    assert np.isfinite(matrix).all()
    rank_check(j, symbols, matrix)
    if j in ps:
        matrices[j] = (symbols, matrix)
common = set.intersection(*(set(s) for s, _ in matrices.values()))
for j, (s, x) in matrices.items():
    rank_check(j, [g for g in s if g in common], x[:, [g in common for g in s]], True)
report.update(sample_scores=len(rankerr), rank_max_error=float(max(rankerr)))
print(report, flush=True)
# Recompute t tail probabilities, BH, confidence intervals and thresholds.
contrasts = res("contrasts")
assert idx(contrasts, "contrast").keys() == idx(res("score_effects"), "contrast").keys()
discovery = {}
evidence = idx(res("marker_evidence"), "contrast", "symbol")
total = 0
for c in contrasts:
    j = c["job"]
    d = read("results/" + j + "/" + c["term"] + ".tsv.gz")
    total += len(d)
    e, se, t, df, p, q = [vec(d, k) for k in ["effect", "se", "t", "df", "p", "fdr"]]
    check(e / se, t)
    check(2 * stats.t.sf(abs(t), df), p)
    check(bh(p), q)
    delta = se * stats.t.ppf(0.975, df)
    check(e - delta, vec(d, "lo"))
    check(e + delta, vec(d, "hi"))
    sig = q < 0.05
    mapped = {r["symbol"]: r for r in d if r["symbol"]}
    assert [int(c[k]) for k in ("n_test", "mapped", "n_up", "n_down", "n_effect")] == [
        len(d),
        len(mapped),
        sum(sig & (e > 0)),
        sum(sig & (e < 0)),
        sum(sig & (abs(e) >= 0.5)),
    ]
    if j in ("UC_colon", "RA_synovium", "PSO_lesion"):
        discovery[j] = mapped
    for sym, direction in panel.items():
        item = evidence.pop((c["contrast"], sym))
        assert int(item["direction"]) == direction
        for k in ("effect", "se", "lo", "hi", "p", "fdr"):
            assert (
                item[k] == mapped.get(sym, {}).get(k, "")
                or abs(float(item[k]) - float(mapped[sym][k])) < 1e-10
            )
assert not evidence
u = read("results/discovery_universe.tsv.gz")
symbols = [r["symbol"] for r in u]
assert len(set(symbols)) == len(u)
assert set(symbols) == set.intersection(*(set(a) for a in discovery.values()))


def stack(k):
    return np.array([[float(a[g][k]) for g in symbols] for a in discovery.values()])


eff = stack("effect")
direc = np.where((eff > 0).all(axis=0), 1, np.where((eff < 0).all(axis=0), -1, 0))
iut = np.where(direc != 0, stack("p").max(axis=0), 1)
q = bh(iut)
chosen = (direc != 0) & (abs(eff).min(axis=0) >= 0.5) & (stack("fdr").max(axis=0) < 0.05)
for k, v in [("direction", direc), ("iut_p", iut), ("iut_bh", q), ("candidate", chosen)]:
    check(vec(u, k), v)
assert panel == {s: int(di) for s, di, ok in zip(symbols, direc, chosen) if ok}
report.update(
    contrasts=len(contrasts),
    gene_statistics=total,
    marker_evidence=len(contrasts) * len(panel),
    shared_genes=len(u),
    panel=len(panel),
    panel_up=sum(v > 0 for v in panel.values()),
    iut_bh_005=int(sum(q < 0.05)),
    panel_iut_bh_005=int(sum((q < 0.05) & chosen)),
    scope="Arithmetic verification from normalized matrices, feature tests and visit metadata. No raw expression reprocessing or independent limma model fitting.",
    bootstrap="5000 resamples per group with an independent RNG. Maximum absolute endpoint discrepancy threshold 0.06.",
    status="PASS",
)
Path("logs/independent_checks.json").write_text(json.dumps(report, indent=2) + "\n")
print(report)
