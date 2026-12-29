from hlib import *
import numpy as np
from scipy.stats import false_discovery_control
from collections import defaultdict, Counter
import platform

ev = read("evidence.tsv.gz")
fam = defaultdict(list)
src = {d["file_id"] for d in source.values()}
for d in ev:
    assert (
        d["file_id"] in src
        and d["feature"]
        and (
            d["gene"] == ""
            if d["modality"] in ("flow", "CyTOF", "metabolomics", "lipidomics")
            else True
        )
    )
    fam[d["contrast"]].append(d)
units = defaultdict(list)
for z in read("model_units.tsv.gz"):
    units[z["contrast"]].append(z)


def load(tag, t):
    return np.loadtxt(local(tag + "_" + t + ".tsv"), delimiter="\t", skiprows=1)


def vec(a, k):
    return np.array([float(x[k]) for x in a])


def err(a, b):
    return float(np.max(abs(a - b)))


be = se = qe = 0
for d in read("contrasts.tsv"):
    tag = d["contrast"]
    a = fam[tag]
    p = vec(a, "p")
    q = vec(a, "fdr")
    s = vec(a, "se")
    b = vec(a, "effect")
    assert (
        np.all(s > 0)
        and np.all((p >= 0) & (p <= q + 1e-10) & (q <= 1))
        and np.allclose(vec(a, "hi") + vec(a, "lo"), 2 * b)
    )
    qe = max(qe, err(q, false_discovery_control(p)))
    n1, n0 = int(d["n1"]), int(d["n0"])
    if a[0]["modality"] == "spatial_RNA":
        X, Y, W = [load(tag, l) for l in "XYW"]
        assert np.all(W > 0) and sum(X[:, 1]) == n1 and len(X) == n1 + (n0 or n1)
        ww = X[None, :, :] * W[:, :, None]
        normal = X.T @ ww
        fit = np.linalg.solve(normal, ww.transpose(0, 2, 1) @ Y[:, :, None])
        coef = fit[:, 1, 0]
    else:
        z = np.load(local(tag + ".npz"))
        X, Y = z["X"], z["Y"]
        u = units[tag]
        assert len(X) == len(u) == len(set(x["unit_id"] for x in u)) == n1 + n0 and np.all(
            X[:, 1] == vec(u, "is_case")
        )
        theta = np.linalg.lstsq(X, Y.T, rcond=None)[0]
        coef = theta[1]
        A = np.linalg.inv(X.T @ X)
        e = (Y.T - X @ theta) / (1 - np.diag(X @ A @ X.T))[:, None]
        meat = np.einsum("ij,il,ik->ljk", X, e * e, X)
        se = max(se, err(s, np.sqrt((A @ meat @ A)[:, 1, 1])))
    be = max(be, err(b, coef))
    assert len(X) - np.linalg.matrix_rank(X) == int(d["residual_df"])
assert max(be, se, qe) < 1e-7
qa = read("cosmx_qc.tsv")
g = read("gland_donors.tsv")
assert (
    len(qa) == 9
    and len(g) == 21
    and len(set(z["donor"] for z in g)) == 21
    and sum(x["status"] == "case" for x in g) == 18
)
c = read("cite_qc.tsv")
assert len(c) == 16 and len({z["batch"] for z in c}) == 3
assert all(
    len({(z["diagnosis"] == "healthy control") for z in c if z["batch"] == b}) == 1
    for b in set(z["batch"] for z in c)
)
pr = read("protein_flow.tsv.gz")
assert len(pr) == 1130 and set(vec(pr, "n")) == {114}
assert np.allclose(false_discovery_control(vec(pr, "p")), vec(pr, "fdr"))
fo = defaultdict(list)
for d in read("cosmx_fov.tsv.gz"):
    fo[d["gsm"], d["k"], d["target"]].append(d)
deltas = defaultdict(list)
loc = read("location.tsv.gz")
for d in loc:
    l = fo[d["gsm"], d["k"], d["target"]]
    assert np.isclose(np.average(vec(l, "delta"), weights=vec(l, "weight")), float(d["delta"]))
    deltas[d["target"], int(d["k"])].append(float(d["delta"]))
assert len(deltas) == 21 and all(len(x) == 9 for x in deltas.values())
write(
    "neighborhood_summary.tsv",
    "target k specimens positive median_delta min_delta max_delta",
    (
        [*k, len(a), sum(v > 0 for v in a), np.median(a), min(a), max(a)]
        for k, a in sorted(deltas.items())
    ),
)
uc = read("uc_pathology.tsv")
assert sum(vec(uc, "events")) == sum(int(row["events"]) for row in read("uc_grid.tsv.gz"))
inv = read("inventory.tsv")
report = dict(
    rows=len(ev),
    contrasts=len(fam),
    n_BH05=int(sum(vec(ev, "fdr") < 0.05)),
    modality=Counter(z["modality"] for z in ev),
    project_identifiers=len(set(z["project"] for z in ev)),
    diseases=len(set(z["disease_id"] for z in ev)),
    links=len(inv),
    distinct_projects=len(set(z["project"] for z in inv)),
    status=Counter(z["status"] for z in inv),
    sources=len(src),
    spatial_specimens=len(qa),
    cosmx={
        k: int(sum(vec(qa, k))) for k in ("n_fov", "source_cells", "linked_annotations", "retained")
    },
    gland=Counter(d["status"] for d in g),
    cite_cells=int(sum(vec(c, "retained"))),
    uc_events=int(sum(vec(uc, "events"))),
    protein_flow_tests=len(pr),
    max_abs_effect_error=be,
    max_abs_se_error_nonspatial=se,
    max_abs_bh_error=qe,
    python=platform.python_version(),
)
print(json.dumps(report, indent=2))
Path("audit.json").write_text(json.dumps(report, indent=2) + "\n")
