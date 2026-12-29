from base import *
from scipy import stats as st

obs = rd(O / "Regional_coupling.tsv")
parts = pd.read_pickle(C / "parts.pkl")
all = pd.read_pickle(C / "all.pkl")
rows = []
for a, (k, (g, h)) in enumerate(parts.items()):
    if k in ["Lung", "Renal", "Kidney"]:
        continue
    lab = obs.iloc[a * 14].cohort
    for m in ["Local", "IFNpair", "NeutrophilPair", "S100", "Early", "Tcell", "Effector"]:
        # Lesion minus reference, peripheral minus central, TI minus Glom, large minus small
        y = g[m] * (-1 if k in ["Renal", "Kidney", "Airway"] else 1)
        t = st.ttest_1samp(y, 0)
        lo, hi = t.confidence_interval()
        rows.append(
            dict(
                cohort=lab,
                study=obs.iloc[a * 14].study,
                program=m,
                n=len(y),
                delta=y.mean(),
                lo=lo,
                hi=hi,
                p=t.pvalue,
            )
        )
out = pd.DataFrame(rows)
out["q"] = st.false_discovery_control(out.p)
out.to_csv(O / "Mean_shift.tsv", sep="\t", index=False)
print(out.pivot(index="cohort", columns="program", values="delta").round(2))
print(out.pivot(index="cohort", columns="program", values="q").round(3))
print(obs[obs.program == "Effector"][["cohort", "level", "r", "q"]].round(4))
