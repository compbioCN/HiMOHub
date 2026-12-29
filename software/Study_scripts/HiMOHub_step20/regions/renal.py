from base import *
from scipy import stats as st
import statsmodels.api as sm

m, x = pd.read_pickle(C / "kidney.pkl")
assert (m.groupby("who").response.nunique() == 1).all()
m = m[m.groupby("who").m_Sex.transform("nunique") == 1].copy()
sigs = {
    "Three": ["CXCL8", "CXCL9", "CXCL10"],
    "S100": ["CD14", "S100A9"],
    "Cytotoxic": ["GZMA", "GZMB", "PRF1", "GNLY", "CCL5"],
    "Early": ["CCL2", "CCL20", "CCL3", "CCL4", "CXCL1", "CXCL2", "IL1B", "PTGS2"],
}


def z(x, r):
    return (x - r.mean()) / r.std(ddof=0)


L = {}
for loc in ["Glom", "TI"]:
    a = m.loc[m.site.eq(loc)]
    u = x.loc[a.index]
    b = a[a.time == "A"].index
    y = z(u, u.loc[b])
    s = pd.DataFrame({k: y[v].mean(1) for k, v in sigs.items()})
    s = z(s, s.loc[b])
    s["Other"] = s[["S100", "Cytotoxic", "Early"]].mean(1)
    s.Other = z(s.Other, s.Other.loc[b])
    for t in ["A", "B"]:
        h = a[a.time == t]
        L[loc, t] = s.loc[h.index].set_axis(h.who)
base = pd.concat(
    [L["TI", "A"].add_prefix("T"), L["Glom", "A"].add_prefix("G")], axis=1, join="inner"
)
second = pd.concat(
    [L["TI", "B"].add_prefix("T"), L["Glom", "B"].add_prefix("G")], axis=1, join="inner"
)
r = (
    m.groupby("who")
    .response.first()
    .map({"No Response": 2, "Partial Response": 1, "complete response": 0})
)
rows = []
for model in ["Three", "Other", "S100", "Cytotoxic", "Early"]:
    q = base.copy()
    q["mean"] = (q["T" + model] + q["G" + model]) / 2
    q["gap"] = q["T" + model] - q["G" + model]
    q["abs"] = q.gap.abs()
    q["severity"] = r
    q["incomplete"] = q.severity.ne(0).astype(float)
    q["none"] = q.severity.eq(2).astype(float)
    q["revisit"] = (second.TOther + second.GOther) / 2
    q["start"] = (q.TOther + q.GOther) / 2
    q["laterTI"] = second.TOther
    q["laterGlom"] = second.GOther
    for pred in ["gap", "abs"]:
        for y in ["incomplete", "severity", "none", "revisit", "laterTI", "laterGlom"]:
            cov = ["mean"] + (
                ["start"] if y in ["revisit", "laterTI", "laterGlom"] and model != "Other" else []
            )
            t = q[[pred, y] + cov].dropna()
            t[pred] = z(t[pred], t[pred])
            fit = sm.OLS(t[y], sm.add_constant(t[[pred] + cov])).fit(cov_type="HC3", use_t=True)
            l, h = fit.conf_int().loc[pred]
            rows.append(
                dict(
                    program=model,
                    contrast=pred,
                    outcome=y,
                    n=len(t),
                    beta=fit.params[pred],
                    lo=l,
                    hi=h,
                    p=fit.pvalues[pred],
                )
            )
d = pd.DataFrame(rows)
d["q"] = st.false_discovery_control(d.p)
d.to_csv(O / "Renal_followup.tsv", index=False, sep="\t")
print(d.sort_values("p").head(7).round(3))
print(d.iloc[:4].round(3))
print(r.loc[base.index].value_counts(), q.revisit.notna().sum())
