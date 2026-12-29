"""Direct tissue history contrast and within-biopsy, cross-lineage associations."""

from within import *

t0 = pd.read_pickle(Q / "paired_t.pkl")
g = pd.read_pickle(Q / "paired.pkl")["282122"]
base, b, post, ch = g["Expression"]


def regression(v, y, k, cov):
    x = pd.get_dummies(v[["diagnosis", "site"]], drop_first=True, dtype=float)
    x = pd.concat([v[[k] + cov], x], axis=1)
    x = sm.add_constant(x, has_constant="add")
    assert np.linalg.matrix_rank(x) == x.shape[1]
    w = 1 / v.groupby("donor").arm.transform("size")
    fit = sm.WLS(v[y], x, weights=w).fit(
        cov_type="cluster", cov_kwds={"groups": v.donor}, use_t=True
    )
    return [len(v), v.donor.nunique(), fit.params[k], *fit.conf_int().loc[k], fit.pvalues[k]]


result = []
rel = []
for kind in ["Observed", "Subtype matched"]:
    delta = t0["282122", kind]
    for k1, k2 in combinations(["Residency", "T17", "Effector", "IFN"], 2):
        g1 = "T " + k1
        g2 = "T " + k2
        for ref in ["II", "NN"]:
            z = base.join(
                pd.DataFrame({"start": b[g1] - b[g2], "change": delta[k1] - delta[k2]})
            ).dropna()
            z = z[z.arm.isin(["IN", ref])].copy()
            z["clear"] = z.arm.eq("IN").astype(float)
            for cov in [[], ["start"]]:
                result.append(
                    [
                        kind,
                        "IN vs " + ref,
                        k1 + " vs " + k2,
                        bool(cov),
                        *regression(z, "change", "clear", cov),
                    ]
                )
    z = base.copy()
    z["T shift"] = delta.Residency - delta.T17
    z["T base"] = b["T Residency"] - b["T T17"]
    z["involved"] = z.arm.str[0].eq("I").astype(float)
    for k in [
        "MonoMac Chemokine",
        "MonoMac Infiltrate",
        "Epithelial Barrier",
        "Epithelial IFN",
        "Fibroblast Inflammatory",
        "Fibroblast IFN",
        "Plasma IgG",
        "Plasma IgA",
    ]:
        h = z.join(pd.DataFrame({"change": ch[k], "start": b[k]})).dropna()
        rel.append([kind, k, *regression(h, "change", "T shift", ["T base", "start", "involved"])])
f = "segments people beta lo hi p"
c = export(
    adjust(
        pd.DataFrame(
            result, columns=("weighting contrast comparison baseline_adjusted " + f).split()
        ),
        ["weighting", "baseline_adjusted"],
    ),
    "Tresponse",
)
r = export(
    adjust(pd.DataFrame(rel, columns=("weighting response " + f).split()), ["weighting"]), "link"
)
print(c[c.comparison.eq("Residency vs T17")].round(5).to_string(index=False))
print(r.round(4).to_string(index=False))
