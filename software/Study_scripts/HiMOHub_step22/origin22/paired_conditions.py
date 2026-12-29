"""Matched T-cell response across diagnoses, history comparisons and contemporaneous tissue slopes."""

from measure import *

m, b, p, d = pd.read_pickle(Q / "paired.pkl")["282122"]["Expression"]
v = pd.read_pickle(Q / "equalized.pkl")
v = v[(v.study == "282122") & (v.matching == "Subtypes")].rename(columns={"history": "arm"})
z = (
    m.reset_index(names="order")
    .merge(v, on=["donor", "site", "arm"], how="inner", validate="1:1")
    .set_index("order")
)
assert len(z) == len(m) and z[m.columns].equals(m)
z["start"] = b["T Residency"] - b["T T17"]
z["initial"] = z.arm.str[0].eq("I").astype(float)


def fit(t, measure, y, key, cov):
    t = t.dropna(subset=[measure, *cov, key])
    x = pd.get_dummies(t[["site", "diagnosis"]], drop_first=True, dtype=float)
    x = sm.add_constant(x.join(t[[key, *cov]]))
    assert np.linalg.matrix_rank(x) == x.shape[1]
    r = sm.WLS(t[measure], x, weights=1 / t.groupby("donor").site.transform("size")).fit(
        cov_type="cluster", cov_kwds={"groups": t.donor}, use_t=True
    )
    return [y, len(t), t.donor.nunique(), r.params[key], *r.conf_int().loc[key], r.pvalues[key]]


rows = []
for ref in ["II", "NN"]:
    h = z[z.arm.isin(["IN", ref])].copy()
    h["resolved"] = (h.arm == "IN").astype(float)
    for term in ["Gap", "Residency", "T17"]:
        h["base"] = z.start if term == "Gap" else b["T " + term]
        for cov in [[], ["base"]]:
            rows.append(
                [
                    "IN vs " + ref,
                    "Adjusted" if cov else "Unadjusted baseline",
                    *fit(h, term, term, "resolved", cov),
                ]
            )
for term in [
    "MonoMac Chemokine",
    "MonoMac Infiltrate",
    "Epithelial Barrier",
    "Epithelial IFN",
    "Fibroblast Inflammatory",
    "Fibroblast IFN",
    "Plasma IgG",
    "Plasma IgA",
]:
    h = z.assign(change=d[term], base=b[term])
    rows.append(
        ["T cell shift", "Adjusted", *fit(h, "change", term, "Gap", ["initial", "base", "start"])]
    )
for dx in ["UC", "CD"]:
    for arm in ["II", "IN", "NN"]:
        h = z[(z.diagnosis == dx) & (z.arm == arm)]
        u = h.groupby("donor").Gap.mean()
        rows.append(["By diagnosis", dx, arm, len(h), len(u), *test(u)])
t = pd.DataFrame(rows, columns="analysis baseline_model outcome pairs people beta lo hi p".split())
t["q"] = t.groupby(t.analysis.map(lambda a: "History" if a.startswith("IN") else a)).p.transform(
    st.false_discovery_control
)
export(t, "resolution")
print(t.round(4).to_string(index=False))
