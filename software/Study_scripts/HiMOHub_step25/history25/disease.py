"""Diagnosis-specific estimates, for interpretation of exploratory pooled results."""

from analysis import *

m, f, w, a = pd.read_pickle(Q / "matched.pkl")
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
labels = [x + " vs " + y for x in states for y in bench]
d = m[["site", "study", "pid", "prior", "ind", "dx"]].copy()
for label in labels:
    x, y = label.split(" vs ")
    d[label] = (m[x] - a[x]) - (m[y] - a[y])
s = pd.read_table(O / "History25_membership.tsv")
terms = s[(s.family == "Tissue") & s.tested].program.to_list()
r = []
for diagnosis in ["CD", "UC"]:
    for t, targets in [(d, labels), (m, terms)]:
        v = t[t.dx.eq(diagnosis)]
        z = model(v, targets, "main")
        z["q"] = multipletests(z.p, method="fdr_bh")[1]
        z["diagnosis"] = diagnosis
        z["sites"] = len(v)
        z["people"] = v.pid.nunique()
        r.append(z)
z = pd.concat(r)
z.to_csv(Q / "diagnosis.tsv", sep="\t", index=False, float_format="%.10g")
print(
    z[z.feature.isin(["Gland repair", "Gland repair vs Epithelial injury"])]
    .round(5)
    .to_string(index=False)
)
