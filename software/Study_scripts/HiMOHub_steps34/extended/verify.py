from submit import *
from scipy.stats import false_discovery_control
from scipy.stats import rankdata, ttest_ind
from collections import Counter, defaultdict

sm = read("summary.tsv")
assert len(set(x["job"] for x in sm)) == len(sm) == 36
q = defaultdict(list)
pall = []
gall = []
with gzip.open("evidence.tsv.gz", "rt") as f:
    for z in csv.DictReader(f, delimiter="\t"):
        q[z["job"]].append(z)
        pall.append(float(z["p"]))
        gall.append(float(z["q_global"]))
assert np.allclose(false_discovery_control(pall), gall, rtol=1e-5, atol=1e-13)
mods = Counter()
stats = defaultdict(Counter)
samples = []
features = []
for r in sm:
    k = r["job"]
    z = q[k]
    d = H / "input" / k
    md = read(d / "design.tsv")
    fe = read(d / "features.tsv")
    terms = {v["feature"] for v in z}
    assert re.fullmatch("[0-9]{2}\\.[0-9]{2}", r["disease_id"]) and len(z) == len(terms) == int(
        r["n_features"]
    )
    assert len(md) == int(r["n_case"]) + int(r["n_control"])
    m = np.loadtxt(d / "matrix.tsv.gz", delimiter="\t", ndmin=2)
    assert m.shape == (len(fe), len(md)) and np.isfinite(m).all()
    assert terms.issubset({b["feature"] for b in fe}) and all(
        x["n_case"] == r["n_case"]
        and x["n_control"] == r["n_control"]
        and float(x["lo"]) <= float(x["effect"]) <= float(x["hi"])
        and float(x["se"]) > 0
        for x in z
    )
    pv = [float(x["p"]) for x in z]
    fdr = [float(x["fdr"]) for x in z]
    assert np.allclose(false_discovery_control(pv), fdr) and sum(v < 0.05 for v in fdr) == int(
        r["n_fdr05"]
    )
    assert sum(float(x["q_global"]) < 0.05 for x in z) == int(r["n_global05"])
    mod = r["modality"]
    stats[mod].update(
        dict(jobs=1, tested=len(z), fdr05=int(r["n_fdr05"]), global05=int(r["n_global05"]))
    )
    for j, x in enumerate(md):
        samples.append(dict(job=k, column=j + 1, project=r["project"], **x))
    for j, x in enumerate(fe):
        unit = r["unit"]
        if mod in ("TCR", "BCR"):
            v = x["feature"]
            unit = (
                "junction length in amino acids"
                if v == "cdr3_len"
                else "expected clonotypes per " + v[4:] + " units"
                if v.startswith("rich")
                else "percentage points"
            )
        features.append(dict(job=k, row=j + 1, **x, tested=int(x["feature"] in terms), unit=unit))
    if k == "PD_HOMIM_plaque":
        group = np.array([x["arm"] == "case" for x in md])
        Y = 100 * rankdata(m, axis=0) / len(m)
        diff = Y[:, group].mean(1) - Y[:, ~group].mean(1)
        p = ttest_ind(Y[:, group], Y[:, ~group], equal_var=False, axis=1).pvalue
        zz = {x["feature"]: float(x["effect"]) for x in z}
        save(
            "tables/HOMIM_rank_check.tsv",
            [
                dict(
                    probe=x["feature"],
                    universal_log2=zz[x["feature"]],
                    rank_difference=b,
                    p=pv,
                    fdr=t,
                )
                for x, b, pv, t in zip(fe, diff, p, false_discovery_control(p))
            ],
        )
save("samples.tsv", samples)
save("features.tsv.gz", features)
rg = read("registry.tsv")
assert sum(int(r["n_models"]) for r in rg) == len(sm)
assert (
    len(read("tables/repertoire_libraries.tsv")) == 229
    and len(read("tables/atac_track_qc.tsv")) == 116
)
check = read("tables/HOMIM_rank_check.tsv")
ans = dict(
    qc="PASS",
    screened_projects=len(P),
    screened_manifest_files=len(M),
    focused_projects=len(rg),
    registry=Counter(z["status"] for z in rg),
    analysis_jobs=len(sm),
    project_count=len(set(r["project"] for r in sm)),
    design_rows_with_reuse=len(samples),
    evidence_rows=len(pall),
    by_modality=stats,
    oral_rank_robust_significant=sum(
        float(z["fdr"]) < 0.05 and float(z["universal_log2"]) * float(z["rank_difference"]) > 0
        for z in check
    ),
)
(H / "verification.json").write_text(json.dumps(ans, indent=2) + "\n")
print(ans)
