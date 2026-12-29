"""Cross-check the contemporaneous IGHG1 and IGHA1 biopsy signals in external tissue arrays."""

from stats23 import *

m, g = pd.read_pickle(D.parent / "follow23/private/sources.pkl")
rows = []
for code, times in [("100833", [6, 22]), ("112366", [8, 44])]:
    t = m[code].copy()
    v = g[code].copy()
    assert t.index.equals(v.index)
    r = v[["IGHG1", "IGHA1"]].copy()
    r["Ig contrast"] = r.IGHG1 - r.IGHA1
    t = t.join(r).dropna(subset=["score"])
    for w in times:
        dd = t[t.week == w].merge(
            t[t.week == 0], on=["who", "site"], suffixes=("", "_pre"), validate="1:1"
        )
        dd["history"] = np.where(dd.score_pre > 0, "I", "N")
        dd = dd[dd.score == 0].copy()
        dd["prior"] = (dd.history == "I").astype(float)
        cov = ["prior", "ind"] + (["maint"] if w in [22, 44] else [])
        x = pd.get_dummies(dd[cov + ["site"]], drop_first=True, dtype=float)
        x = sm.add_constant(x, has_constant="add")
        assert np.linalg.matrix_rank(x) == x.shape[1]
        for k in r.columns:
            y = dd[k]
            groups = dd.groupby("history").who.nunique()
            if groups.min() < 5:
                continue
            if code == "100833":
                f = sm.WLS(y, x, weights=1 / dd.groupby("who").site.transform("size")).fit(
                    cov_type="cluster", cov_kwds={"groups": dd.who}, use_t=True
                )
            else:
                assert dd.who.is_unique
                f = sm.OLS(y, x).fit(cov_type="HC3", use_t=True)
            rows.append(
                [
                    "GSE" + code,
                    "M44" if w == 44 else "W" + str(w),
                    k,
                    len(dd),
                    dd.who.nunique(),
                    groups.I,
                    groups.N,
                    f.params.prior,
                    *f.conf_int().loc["prior"],
                    f.pvalues.prior,
                ]
            )
u = frame(
    rows,
    "study window signal pairs people ever_involved never_involved beta lo hi p",
    lambda i: "group",
    "bulk",
)
print(u.round(4).to_string(index=False))
