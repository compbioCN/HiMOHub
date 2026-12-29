from base import *
from scipy.stats import false_discovery_control

sys.path.insert(0, str(D))
from common import linear

ab = read(R / "selected_donor.tsv")
out = []
for p in ["0e5c75_ileum", "5e9d99_ileum"]:
    x = ab[ab.p == p].reset_index(drop=True)
    m = read(D / "models" / (p + "__02.01__Total.design"))
    assert np.array_equal(m.case, x.case)
    for col in ["cpm", "total", "other"]:
        v = (x.total - x.cpm).clip(lower=0) if col == "other" else x[col]
        for name, hi, lo in [
            ("I-R", "inflamed", "Ref"),
            ("U-R", "uninflamed", "Ref"),
            ("I-U", "inflamed", "uninflamed"),
        ]:
            idx = x.group.isin([hi, lo])
            X = m.loc[idx].copy()
            X["case"] = (x.loc[idx, "group"] == hi).astype(int)
            for lev, r in [("CPM", v), ("log2", np.log2(v + 1))]:
                t = linear(X, r[idx].to_numpy())
                out.append([p, col, name, hi, lo, lev, X.case.sum(), len(X) - X.case.sum(), *t])
out = pd.DataFrame(
    out, columns="p signal contrast comparison reference scale n1 n0 effect lo hi pval".split()
)
out["q"] = false_discovery_control(out.pval)
write(out, "severity.tsv")
print(out[out.signal == "cpm"].round(3).to_string(index=False))
