"""Rebuild S79 key estimates without importing the modelling routines."""

from pathlib import Path
import pandas as pd
import numpy as np
from scipy import stats
import qa_pdf

D = Path(__file__).resolve().parent
W = D.parent
P = D / "private"
O = D / "public"
mats = pd.read_pickle(P / "clean.pkl")


def near(a, b):
    np.testing.assert_allclose(a, b, atol=2e-8, rtol=1e-7)


for name in ["effects", "adjusted"]:
    r = pd.read_table(O / f"Return27_{name}.tsv")
    assert not r.duplicated(["study", "contrast", "feature"]).any()
    for _, d in r.groupby(["study", "contrast"]):
        near(stats.false_discovery_control(d.p), d.q)
    assert (r.lo <= r.beta).all() and (r.beta <= r.hi).all()


def z(a):
    return (a - a.mean()) / a.std(ddof=0)


q = pd.read_table(O / "Return27_effects.tsv").set_index(["contrast", "feature"])
feat = pd.read_table(O / "Return27_membership.tsv").set_index(["study", "feature"])
x, y = mats["119136"]
x = x[x.disease == "GPA"]
scores = []
for t in ["Skin Higher", "Skin Lower"]:
    g = feat.loc[("GSE119136", t), "genes"].split("|")
    scores.append(z(y.loc[x.index, g]).mean(axis=1))
s = z(scores[0] - scores[1])
near(
    s[x.iloc[:, 2] == "Inactive"].mean() - s[x.iloc[:, 2] == "Never"].mean(),
    q.loc[("Nasal Inactive vs never", "Skin transfer"), "beta"],
)
a = mats["192861"][0]
b, y = mats["292059"]
r = a[(a.visit == "Randomization") & (a.treatment != "NA")]
assert (len(r), r["exacerbation number"].astype(int).sum()) == (279, 334)
h = a[a.visit == "Visit 3"].index.intersection(b[b.illness == "NA"].index)
ix = b.index[b.illness.isin(["Cold", "Exacerbation"])]
assert len(h) == 197 and len(ix) == 176 and b.loc[ix].donorid.nunique() == 108
ref = y.loc[h, ["FAP", "POSTN", "CTHRC1", "TNC"]]
f = ((y.loc[ix, ref.columns] - ref.mean()) / ref.std(ddof=0)).mean(1)
x = b.loc[ix]
X = np.column_stack([np.ones(len(x)), x.illness == "Exacerbation", x.treatment == "Mepolizumab"])
effect = np.linalg.lstsq(X, f.values, rcond=None)[0][1] / z(ref).mean(axis=1).std(ddof=0)
near(effect, q.loc[("During illness", "Fibroblast activation"), "beta"])
u, x = pd.read_pickle(P / "snap.pkl")["Change to later illness"]
assert len(u) == 38 and x.Event.sum() == 11
near(
    np.linalg.lstsq(x.values, u["Matrix shift"], rcond=None)[0][1],
    q.loc[("Change to later illness", "Matrix shift"), "beta"],
)
assert not qa_pdf.audit("S79", W / "output")[0]
print("Verified S79 design counts, corrections, skin transfer, ECM, paired changes and all PDFs")
