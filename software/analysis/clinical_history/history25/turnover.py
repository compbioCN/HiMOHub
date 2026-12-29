"""Direct tests of differential change between coordinated response programs."""

from analysis import *

m, f, w, a = pd.read_pickle(Q / "matched.pkl")
# Compare epithelial states to non-overlapping injury and immune benchmarks.
states = [
    "Gland repair",
    "Regenerative keratins",
    "Mucus",
    "Transport",
    "Brush border",
    "Junctions",
    "Crypt cycling",
]
bench = ["Epithelial injury", "IFN response", "S100 response", "Effector", "Neutrophils"]
sets = pd.read_table(O / "History25_membership.tsv").set_index("program").genes.str.split("|")
assert not (set(sets[states].sum()) & set(sets[bench].sum()))
labels = [x + " vs " + y for x in states for y in bench]
d = m[["site", "study", "pid", "prior", "ind", "dx"]].copy()
for label in labels:
    x, y = label.split(" vs ")
    d[label] = (m[x] - a[x]) - (m[y] - a[y])
p = []
for name, t, mode in [
    ("All", d, "main"),
    ("Bulk", d[d.study != "GSE282122"], "main"),
    ("GSE100833", d[d.study == "GSE100833"], "main"),
    ("GSE112366", d[d.study == "GSE112366"], "main"),
    ("GSE282122", d[d.study == "GSE282122"], "main"),
    ("Other studies", d[d.study != "GSE100833"], "main"),
    ("Paired", d[d.groupby("pid").prior.transform("nunique") == 2], "paired"),
]:
    z = model(t, labels, mode)
    z["contrast"] = name
    z["q"] = multipletests(z.p, method="fdr_bh")[1]
    p.append(z)
p = pd.concat(p)
save(p, "differences")
print(p[(p.contrast == "All") & (p.q < 0.06)].round(4).to_string(index=False))
print(
    p[p.feature.isin(["Gland repair vs Epithelial injury", "Gland repair vs IFN response"])]
    .round(4)
    .to_string(index=False)
)
# Tissue expression context at the same quiet sites.
q = []
for k in [
    "Gland repair",
    "Epithelial injury",
    "Regenerative keratins",
    "Mucus",
    "Immunoglobulin",
    "IFN response",
    "S100P",
    "CLDN8",
    "TFF1",
    "TFF2",
    "SPINK4",
]:
    for scope, v in [
        ("Epithelial", ["Epithelial"]),
        ("Injury", ["Epithelial injury", "IFN response", "S100 response"]),
        ("Both", ["Epithelial", "Epithelial injury", "IFN response", "S100 response"]),
    ]:
        if k in v:
            continue
        X = np.column_stack([m.prior, design(m), m[v]])
        w = 1 / m.groupby("pid").pid.transform("size")
        r = sm.WLS(m[k], X, weights=w).fit(
            cov_type="cluster", cov_kwds={"groups": m.pid}, use_t=True
        )
        q.append(
            dict(
                adjustment=scope,
                feature=k,
                beta=r.params.iloc[0],
                lo=r.conf_int().iloc[0, 0],
                hi=r.conf_int().iloc[0, 1],
                p=r.pvalues.iloc[0],
            )
        )
z = pd.DataFrame(q)
z["q"] = multipletests(z.p, method="fdr_bh")[1]
print(z[(z.adjustment == "Both")].round(4).to_string(index=False))
save(z, "conditional")
