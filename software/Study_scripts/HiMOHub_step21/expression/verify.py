"""Validate aligned rows and independent reconstruction of the previous within-case estimates."""

from matrix import *

scores = pd.read_pickle(Q / "scores.pkl")
clinical = pd.read_pickle(Q / "clinical.pkl")
genes = pd.read_pickle(Q / "genes.pkl")
design = pd.read_pickle(Q / "design.pkl")
assert len(scores) == 2545 and scores.arm.eq("case").sum() == 1922
assert scores.index.equals(genes.index) and scores.index.equals(clinical.index)
assert scores.subject.equals(clinical.subject)
assert len(catalog) == 85 and scores.source.nunique() == 35
r = (
    pd.read_table(W / "programs/public/Tissue_studies.tsv")
    .query("model=='Base'")
    .set_index(["source", "program"])
)
c = 0
err = []
for j, s in scores.groupby("source"):
    case = s[s.arm == "case"]
    mask = design[j][:, 1] == 1
    assert np.array_equal(mask, s.arm.eq("case").values)
    X = np.column_stack([case.Intensity, case.Balance, np.delete(design[j][mask], 1, axis=1)])
    v = case[catalog.short].dropna(axis=1)
    b = np.linalg.lstsq(X, v.values, rcond=None)[0][:2].T
    ref = r.loc[j].loc[v.columns, ["Intensity", "Balance"]].values
    err.append(abs(b - ref).max())
    c += len(b)
assert c == len(r) and max(err) < 1.0e-7, (c, len(r), max(err))
print(c, "programs across sources reconstructed, maximum coefficient discrepancy", max(err))
