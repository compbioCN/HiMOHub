from fit import *
import openpyxl, zipfile

flow = "Supplementary Spreadsheet 3.xlsx"
ms = "Supplementary Spreadsheet 4.xlsx"


def load(p):
    h = openpyxl.load_workbook(local(p), read_only=True, data_only=True)
    return list(h.worksheets[0].values)


u = load(flow)
v = load(ms)
c = {row[0]: row for row in u[1:]}
cols = {k: j for j, k in enumerate(v[0]) if j >= 3}
assert (
    len(cols) == 185
    and len(c) == 186
    and set(c) - set(cols) == {"HEA19"}
    and not set(cols) - set(c)
)
pool = sorted(k for k in cols if c[k][1] in ("Healthy", "Still's disease", "Behcet"))
symbols = {z["Symbol"] for z in read(p2 / "design/gene_reference.tsv")}
genes = [z[2] if z[2] in symbols else "" for z in v[1:]]
ids = [r[0] for r in v[1:]]
assert len(ids) == len(set(ids)) and len({r[0] for r in u[1:]}) == len(c)
write(
    "immunaid_proteins.tsv",
    "feature gene source_gene protein_names",
    ([r[0], g, r[2], r[1]] for r, g in zip(v[1:], genes)),
)
means = []
for case, dc, tt in [("Behcet", "01.08", "BD"), ("Still's disease", "01.11", "Still")]:
    keys = [k for k in pool if c[k][1] in ("Healthy", case)]
    age = np.array([float(c[k][2]) for k in keys])
    sex = np.array([c[k][3] == "Female" for k in keys], float)
    a = np.array([c[k][1] == case for k in keys], int)
    assert all(c[k][3] in ("Female", "Male") for k in keys)
    for layer in ["S3", "S4"]:
        desc = (
            case
            + " vs healthy. Same subjects in S3 and S4, age and sex adjusted. Treatment may confound."
        )
        if layer == "S3":
            Y = np.array([[num(c[k][j]) for k in keys] for j in range(5, len(u[0]))])
            fit(
                "ImmunAID_" + tt + "_flow",
                flow,
                dc,
                "flow",
                "blood",
                "matched_participants",
                "pct_points",
                u[0][5:],
                Y,
                a,
                desc,
                keys,
                "subject",
                [age, sex],
            )
        else:
            M = np.array([[num(r[cols[k]]) for k in keys] for r in v[1:]])
            fit(
                "ImmunAID_" + tt + "_MS",
                ms,
                dc,
                "MS_proteome",
                "blood",
                "matched_participants",
                "source_abundance",
                ids,
                M,
                a,
                desc,
                keys,
                "subject",
                [age, sex],
                genes,
            )
    print("ImmunAID treatment", tt, sum(c[k][4] == 1 for k in keys), sum(a))
# Correlate measured protein and cell proportions within aligned participants after regression.
ff = [
    i for i, k in enumerate(u[0]) if k.endswith(" in Live Cells") or k == "Plasmablasts in B Cells"
]
C = np.array([[num(c[k][j]) for k in pool] for j in ff])
P = np.array([[num(r[cols[k]]) for k in pool] for r in v[1:]])
X = np.array(
    [
        [
            1,
            c[k][1] == "Behcet",
            c[k][1] == "Still's disease",
            float(c[k][2]),
            c[k][3] == "Female",
            c[k][4] == 1,
        ]
        for k in pool
    ],
    float,
)


def residual(Q):
    z = np.flatnonzero(np.isfinite(Q).all(1))
    b = Q[z].T - X @ np.linalg.lstsq(X, Q[z].T, rcond=None)[0]
    s = np.linalg.norm(b, axis=0)
    return z[s > 1e-9], b[:, s > 1e-9] / s[s > 1e-9]


pi, m = residual(P)
ci, f = residual(C)
R = m.T @ f
df = len(pool) - np.linalg.matrix_rank(X) - 1
pv = 2 * t.sf(np.abs(R) * np.sqrt(df / (1 - R * R)), df)
qs = false_discovery_control(pv.ravel()).reshape(pv.shape)
assert np.isfinite(qs).all() and np.linalg.matrix_rank(X) == 6
write(
    "protein_flow.tsv.gz",
    "protein_id gene cell_measure n partial_r df p fdr",
    (
        [ids[j], genes[j], u[0][ff[l]], len(pool), R[i, k], df, pv[i, k], qs[i, k]]
        for i, j in enumerate(pi)
        for k, l in enumerate(ci)
    ),
)
print("protein-flow", R.shape, len(pool), sum(qs.ravel() < 0.05))
with zipfile.ZipFile(local("1")) as z:
    (n,) = [v for v in z.namelist() if "F_Population" in v]
    r = csv.DictReader(z.read(n).decode().splitlines())
    a = [
        x
        for x in r
        if x["Time Point"] == "A"
        and x["Condition"] == "T0"
        and x["percentOfUniqueName"] == "Lymphocytes"
    ]
labels = sorted(
    q
    for q, k in Counter(x["uniquePopulationName"] for x in a).items()
    if k == 45 and q not in ("granulocytes", "Lymphocytes")
)
cases = sorted(set(x["Individual"] for x in a))
s = {(x["Individual"], x["uniquePopulationName"]): num(x["percent"]) for x in a}
group = {x["Individual"]: (x["Disease State"], x["Nephritis"]) for x in a}
assert len(cases) == 45 and len(set(x["filename"] for x in a)) == 45 and len(group) == 45
for tag, d, left, right in [
    ("SLE_vs_control", "01.02", ("SLE",), ("HC_SLE",)),
    ("nephritis_vs_SLE_no_nephritis", "07.02", ("SLE", "Yes"), ("SLE", "no")),
]:
    keys = [k for k in cases if group[k][: len(left)] in (left, right)]
    Y = np.array([[s[k, q] for k in keys] for q in labels])
    arm = np.array([group[k][: len(left)] == left for k in keys])
    fit(
        "CyTOF_" + tag,
        "1",
        d,
        "CyTOF",
        "blood",
        "visit_A_condition_T0",
        "pct_of_lymphocytes",
        labels,
        Y,
        arm,
        "Source visit A, condition T0. Only unique populations reported as percent of lymphocytes, unadjusted.",
        keys,
        "subject",
    )
save("prot")
# Leave-one-participant-out and rank sensitivity for the selected correlations.
from scipy.stats import rankdata

sensitivity = []


def partial(y, x):
    resid = y - x @ np.linalg.lstsq(x, y, rcond=None)[0]
    return np.corrcoef(resid.T)[0, 1]


for i, k in zip(*np.nonzero(qs < 0.05)):
    j = pi[i]
    l = ci[k]
    mat = np.column_stack([P[j], C[l]])
    assert np.isclose(partial(mat, X), R[i, k])
    corrs = []
    for sub in ("Healthy", "Behcet", "Still's disease"):
        ix = np.array([c[z][1] == sub for z in pool])
        corrs.append(partial(mat[ix], X[ix]))
    loo = np.array([partial(np.delete(mat, h, 0), np.delete(X, h, 0)) for h in range(len(pool))])
    sensitivity.append(
        [
            ids[j],
            genes[j],
            u[0][ff[l]],
            R[i, k],
            partial(rankdata(mat, axis=0), X),
            loo.min(),
            loo.max(),
            *corrs,
        ]
    )
write(
    "protein_flow_sensitivity.tsv",
    "protein_id gene cell_measure partial_r rank_partial_r min_LOO max_LOO healthy_r behcet_r still_r",
    sensitivity,
)
