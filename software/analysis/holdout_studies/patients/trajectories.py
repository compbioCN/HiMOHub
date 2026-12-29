import pandas as pd, numpy as np, statsmodels.api as sm
from pathlib import Path
from scipy import stats as st

D = Path(__file__).resolve().parent
C = D.parent / "holdout/data"
L, B, a, m = pd.read_pickle(C / "cd.pkl")
f = pd.read_pickle(C / "followup.pkl")
out = []
records = {}
for week, cohort in f.items():
    t = pd.read_pickle(C / f"segments{week}.pkl")
    c = cohort.dropna(subset=["gap_Local"]).copy()
    if week == 22:
        mm = m.query("week==22").copy()
        arms = mm.m_treatment_group.str.split("_").str[-1].replace({"Placebo": "PBO"})
        assert arms.groupby(mm.who).nunique().max() == 1
        c["maintenance"] = arms.groupby(mm.who).first().reindex(c.index).eq("Ust").astype(float)
    for prior, label in [(1, "Persistent"), (0, "New"), (None, "Any")]:
        s = t if prior == None else t[t.active_base == prior]
        counts = s.groupby("who").active_after.agg(["mean", "size", "sum"])
        w = c.join(counts, how="inner")
        adj = ["active_base", "induction", "b_Local"] + (["maintenance"] if week == 22 else [])
        for x in ["Local", "S100", "Early", "Tcell"]:
            term = "gap_" + x
            v = sm.add_constant(w[[term] + adj])
            assert np.linalg.matrix_rank(v) == v.shape[1]
            fit = sm.OLS(w["mean"], v).fit(cov_type="HC3", use_t=True)
            l, h = fit.conf_int().loc[term]
            out.append(
                dict(
                    week=week,
                    endpoint=label,
                    marker=x,
                    n=len(v),
                    sites=w["size"].sum(),
                    involved=w["sum"].sum(),
                    beta=fit.params[term],
                    lo=l,
                    hi=h,
                    p=fit.pvalues[term],
                )
            )
        w["resX"] = sm.OLS(w.gap_Local, sm.add_constant(w[adj])).fit().resid
        w["resY"] = sm.OLS(w["mean"], sm.add_constant(w[adj])).fit().resid
        records[week, label] = w
d = pd.DataFrame(out)
d["q"] = st.false_discovery_control(d.p)
d.to_csv(D / "public/Segment_fate.tsv", sep="\t", index=False)
print(d.query("marker=='Local' or q<.05").round(4).to_string(index=False))
pd.to_pickle(records, D / "segment.pkl")
checks = []
for week in (6, 22):
    p = records[week, "Persistent"]
    n = records[week, "New"]
    both = p.join(n[["mean"]].rename(columns={"mean": "new"}), how="inner")
    adj = ["active_base", "induction", "b_Local"] + (["maintenance"] if week == 22 else [])
    for name, t, g, y in [
        ("Persistence minus new", both, adj, both["mean"] - both.new),
        ("Persistence with mean", p, adj + ["Local"], p["mean"]),
        ("Persistence low blood", p[p.blood_low], adj, p[p.blood_low]["mean"]),
    ]:
        m = sm.OLS(y, sm.add_constant(t[["gap_Local"] + g])).fit(cov_type="HC3", use_t=True)
        l, h = m.conf_int().loc["gap_Local"]
        checks.append(
            dict(
                week=week,
                analysis=name,
                n=len(y),
                beta=m.params.gap_Local,
                lo=l,
                hi=h,
                p=m.pvalues.gap_Local,
            )
        )
c = pd.DataFrame(checks)
c["q"] = st.false_discovery_control(c.p)
c.to_csv(D / "public/Progression.tsv", sep="\t", index=False)
print(c.round(4))
