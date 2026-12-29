from common import *

meta = {z["model"]: z for z in read("models")}
audit = []
fx = []
donors = []


def score(model, mat, keys, people, arm, pair=0, norm=False, cov=None):
    names, gs, Y = mat
    x = Y[[names.index(k) for k in keys]]
    idx = {g: i for i, g in enumerate(gs)}
    case = np.array(arm, bool)
    d = meta[model]
    assert sum(case) == int(d["n1"]) and (pair or sum(~case) == int(d["n0"])), (
        model,
        sum(case),
        d["n1"],
    )
    assert len(keys) == len(set(keys)) == len(x)
    R = (rankdata(x, axis=1) - 0.5) * 100 / len(gs)
    panel = []
    scores = []
    detect = (np.ptp(x, axis=0) > 1.0e-9) if norm else (x > 0).mean(0) >= 0.2
    for k, genes in programs.items():
        j = [idx[z] for z in genes if z in idx]
        m = len(j)
        n = sum(detect[j])
        passed = m >= math.ceil(0.8 * len(genes)) and n >= math.ceil(0.5 * len(genes))
        audit.append(
            dict(
                model=model,
                program=k,
                background=len(gs),
                mapped=m,
                detected=n,
                retained=int(passed),
                paired=pair,
                normalized=int(norm),
            )
        )
        if not passed:
            continue
        panel.append(k)
        scores.append(R[:, j].mean(1))
    if not scores:
        return
    Y = np.stack(scores).T
    if pair:
        lev = sorted(set(people))
        assert len(lev) * 2 == len(people)
        ind = {(s, g): i for i, (s, g) in enumerate(zip(people, case))}
        val = Y[[ind[v, True] for v in lev]] - Y[[ind[v, False] for v in lev]]
        D = np.ones((len(val), 1))
    else:
        assert len(set(people)) == len(people)
        D = np.c_[np.ones(len(x)), case]
        if cov is not None:
            D = np.c_[D, cov]
        val = Y
    tests = test(val, D, pair)
    for j, k in enumerate(panel):
        exact = ""
        npos = ""
        shift = ""
        if pair:
            diff = val[:, j]
            npos = sum(diff > 0)
            shift = np.median(diff)
            if len(diff) <= 12:
                exact = sum(
                    abs(np.dot(sign, diff)) >= abs(sum(diff)) - 1.0e-9
                    for sign in itertools.product((-1, 1), repeat=len(diff))
                ) / 2 ** len(diff)
        fx.append(
            dict(
                model=model,
                program=k,
                contrast=d["contrast"],
                project=d["project"],
                disease_id=d["disease_id"],
                unit=d["unit"],
                n1=d["n1"],
                n0=d["n0"],
                method="paired_t" if pair else "OLS_HC3",
                adjusted=int(cov is not None),
                mean1=Y[case, j].mean(),
                mean0=Y[~case, j].mean(),
                **tests[j],
                positive_pairs=npos,
                paired_median=shift,
                p_exact=exact,
            )
        )
        donors.extend(
            dict(model=model, program=k, source_unit=v, arm=int(case[i]), score=Y[i, j])
            for i, v in enumerate(people)
        )


a = list(rows(A / "spatial_profiles.tsv"))
mat = loadmat(A / "spatial_sums.tsv.gz")
for mod in ["P237", "P238"]:
    b = [z for z in a if z["disease_id"] == meta[mod]["disease_id"]]
    score(
        mod,
        mat,
        [z["profile"] for z in b],
        [z["subject"] for z in b],
        [z["tissue_status"] == "lesion" for z in b],
        pair=1,
    )
mat = loadmat(B / "skin_counts.tsv.gz", 1)
for mod, groupname in [("P426", "PsO"), ("P427", "PsA")]:
    b = [z for z in rows(B / "skin_pairs.tsv") if z["disease_group"] == groupname]
    score(
        mod,
        mat,
        [z["gsm"] for z in b],
        [z["pair_id"] for z in b],
        [z["arm"] == "Lesional" for z in b],
        pair=1,
    )
f = F / "multi"
mat = loadmat(f / "gland_counts.tsv.gz", 1)
b = list(rows(f / "gland_profiles.tsv"))
score(
    "P689",
    mat,
    [z["id"] for z in b],
    [z["donor"] for z in b],
    [z["area"] == "high" for z in b],
    pair=1,
)
mat = loadmat(f / "cosmx_counts.tsv.gz")
for tag, d in phase.items():
    if d["project"] != "GEO/GSE234713":
        continue
    dis = d["contrast"].split("_")[1]
    lin = d["contrast"].split("HC_")[1]
    b = [
        z
        for z in rows(f / "cosmx_profiles.tsv")
        if z["lineage"] == lin and z["diagnosis"] in (dis, "HC")
    ]
    score(
        "P" + str(tag),
        mat,
        [z["gsm"] + "_" + lin for z in b],
        [z["gsm"] for z in b],
        [z["diagnosis"] == dis for z in b],
    )
s = D / "spatial"
us = group(rows(s / "units.tsv"), "contrast")
for key, a in group(rows(s / "contrasts.tsv"), "source_key").items():
    mat = loadmat(s / ("counts_" + key + ".tsv.gz"))
    for x in a:
        b = us[x["contrast"]]
        mod = "S" + d34[x["contrast"]]["id"]
        cov = None
        if int(x["n_coef"]) > 2:
            levels = sorted({z["batch"] for z in b})
            assert len(levels) + 1 == int(x["n_coef"])
            cov = np.array([[z["batch"] == k for k in levels[1:]] for z in b])
        score(
            mod,
            mat,
            [z["id"] for z in b],
            [z["unit"] for z in b],
            [int(z["case_indicator"]) for z in b],
            norm=" norm " in x["description"],
            cov=cov,
        )
# GEO Log2_Q3 table. Match title order to previously frozen ROI keys and confirm matrix filter.
fpath = {
    v["name"]: v["path"]
    for v in rows(root / "source_registry/tables/manifest.tsv")
    if v["name"].startswith("GSE237120")
}
path = fpath["GSE237120_matrix_Log2_Q3_normalized.txt.gz"]
sha = next(z["sha256"] for z in rows(B / "sources.tsv") if z["filename"] == Path(path).name)
assert digest(path) == sha
with gzip.open(path, "rt") as f:
    for line in f:
        if line.startswith("ID_REF"):
            break
    header = next(f).rstrip().split("\t")[1:]
    m = list(csv.reader(f, delimiter="\t"))
roi = list(rows(B / "lung_roi_keys.tsv"))
b = list(rows(B / "lung_subjects.tsv"))
assert len(roi) == len(header) == 115
titles = {}
for name, path in fpath.items():
    if not name.endswith("series_matrix.txt.gz"):
        continue
    with gzip.open(path, "rt") as f:
        for v in csv.reader(f, delimiter="\t"):
            if not v:
                continue
            if v[0] == "!Sample_title":
                title = v[1:]
            if v[0] == "!Sample_geo_accession":
                titles.update(zip(v[1:], title))
                break
assert [titles[z["gsm"]] + ".dcc" for z in roi] == header
d = list(rows(B / "lung_filter.tsv.gz"))
assert [z[0] for z in m] == [z["feature"] for z in d]
names = [z["subject"] for z in b]
full = np.array([r[1:] for r in m], float)
Y = np.array([full[:, [i for i, z in enumerate(roi) if z["subject"] == k]].mean(1) for k in names])
mask = (Y > Y[:, [next(i for i, r in enumerate(d) if r["feature"] == "NegProbe-WTX")]]).mean(
    0
) >= 0.5
assert list(mask & (Y.std(0) > 0)) == [z["included"] == "1" for z in d]
idx = [i for i, z in enumerate(d) if z["included"] == "1" and z["feature"] in ss]
mat = names, [d[i]["feature"] for i in idx], Y[:, idx]
score(
    "P428",
    mat,
    names,
    names,
    [z["arm"] == "copd" for z in b],
    norm=True,
    cov=np.array([[float(z["fraction_oct"]), float(z["fraction_aug"])] for z in b]),
)
assert len(audit) == 139 * len(programs), len(audit)
adjust(fx)
write("spatial_coverage", audit)
save(dest / "spatial_scores.tsv.gz", donors)
write("spatial_effects", fx)
print(
    "Spatial",
    len(audit),
    len(fx),
    len(donors),
    sum(z["q"] < 0.05 for z in fx),
    len(group(fx, "project")),
)
