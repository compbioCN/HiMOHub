"""Exploratory anatomical matching and baseline-mean adjustment in GSE100833."""

from analyze import *

l, b, a, m = pd.read_pickle(C / "cd.pkl")
d = pd.read_pickle(C / "score.pkl")["CD"]
h = pd.read_pickle(C / "followup.pkl")
x = l.reset_index()
x = x[x.who.isin(d.index) & x.week.eq(0)]
t = x[x.who.isin(pd.read_pickle(C / "gaps.pkl").index)]
X = pd.get_dummies(t.site, dtype=float, drop_first=True)
V = pd.concat([t[["active"]], X], axis=1)
D = V - V.groupby(t.who).transform("mean")
res = []
for gene in ["Local", "S100", "Tcell", "Early"]:
    est = sm.OLS(t[gene] - t[gene].groupby(t.who).transform("mean"), D).fit()
    adjusted = t[gene] - X @ est.params[X.columns]
    u = adjusted.groupby([t.who, t.active]).mean().unstack()
    gapadj = u[1] - u[0]
    for w in (6, 22):
        v = h[w].dropna(subset=["gap_Local"]).copy()
        raw = pd.read_pickle(C / f"segments{w}.pkl")
        keep = raw.groupby(["who", "active_base"])[gene + "_base"].mean().unstack()
        v["retained"] = keep[1] - keep[0]
        v["adjusted"] = gapadj
        v["mean"] = d[gene]
        v["raw"] = v["gap_" + gene]
        for spec, predictor, add in [
            ("With mean", "raw", ["mean"]),
            ("Same segments", "retained", ["mean"]),
            ("Segment-adjusted", "adjusted", ["mean"]),
            ("Low blood", "raw", []),
        ]:
            s = v.dropna(subset=[predictor]).copy()
            if spec == "Low blood":
                s = s[s.blood_low]
            cov = [predictor, "active_base", "b_Local", "induction"] + add
            if s.induction.nunique() < 2:
                cov.remove("induction")
            m0 = sm.OLS(s.change, sm.add_constant(s[cov])).fit(cov_type="HC3", use_t=True)
            res.append(dict(week=w, model=spec, marker=gene, n=len(s), **coef(m0, predictor)))
r = pd.DataFrame(res)
r["q"] = adj(r, "model")
write(r, "gap_checks")
print(r[(r.marker == "Local") | (r.marker == "S100")].round(5).to_string(index=False))
