"""Protein-only IgAN extension. Grade comparison with donor-wise permutation."""

from analyze import *

urine, blood, grade, m = pd.read_pickle(C / "igan.pkl")
rng = np.random.default_rng(519)
par = (rng.random((99999, len(grade))).argsort(axis=1) < 16) * 2.0 - 1.0
out = []
for gene in urine:
    u = z(urine[gene].rank())
    b = z(blood[gene].rank())
    for tissue, y in [("Urine", u), ("Serum", b), ("Urine minus serum", u - b)]:
        coef = (grade * 2 - 1) @ y / 16
        pv = (1 + (np.abs(par @ y.values / 16) >= abs(coef) - 1e-10).sum()) / 100000
        out.append(
            dict(protein=gene, site=tissue, lower_grade=16, upper_grade=16, delta=coef, p=pv)
        )
r = pd.DataFrame(out)
r["q"] = adj(r)
write(r, "igan_grade")
print(r.sort_values("q").head(9).round(4).to_string(index=False))
