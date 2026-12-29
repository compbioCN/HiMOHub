from core import *

each = pd.read_pickle(Q / "skin_scored.pkl")
groups = []
between = []
pooled = []
out = []
grad = []
trial = []
for key, d in each.items():
    d = d.dropna(subset=["NLocal"]).copy()
    if not len(d):
        continue
    d["therapy"] = d.treatment_raw.ne("Placebo").astype(int)
    for j in ["Local", "S100", "Early", "Tcell", "Keratin", "Joint"]:
        d[j] = d["F" + j] - d["N" + j]
        d[j + "0"] = d["L" + j] - d["R" + j]
        for arm, t in d.groupby("treatment_raw"):
            test = st.ttest_1samp(t[j], 0)
            l, h = test.confidence_interval()
            groups.append(
                dict(
                    study="GSE" + key,
                    arm=arm,
                    program=j,
                    n=len(t),
                    base=t[j + "0"].mean(),
                    beta=t[j].mean(),
                    se=st.sem(t[j]),
                    lo=l,
                    hi=h,
                    p=test.pvalue,
                )
            )
        between.append(dict(study="GSE" + key, program=j, **reg(d, "therapy", j, [j + "0"])))
    for j in ["Local", "S100", "Early", "Tcell", "Joint"]:
        for arm, t in d.groupby("therapy"):
            delta = t[j] - t.Keratin
            test = st.ttest_1samp(delta, 0)
            l, h = test.confidence_interval()
            out.append(
                dict(
                    study="GSE" + key,
                    treatment="Active" if arm else "Placebo",
                    program=j,
                    n=len(t),
                    beta=delta.mean(),
                    se=st.sem(delta),
                    lo=l,
                    hi=h,
                    p=test.pvalue,
                )
            )
groups = save(groups, "arm_gaps")
print(groups[groups.arm != "Placebo"].round(4).to_string(index=False))
print(save(between, "arm_contrasts").round(3).to_string(index=False))
r = save(out, "immune_keratin")
for name, h in [
    ("Regional", groups[groups.arm != "Placebo"]),
    ("Above keratin", r[r.treatment == "Active"]),
]:
    for j, t in h.groupby("program"):
        w = 1 / t.se**2
        mu = t.beta @ w / w.sum()
        se = 1 / np.sqrt(w.sum())
        pooled.append(
            dict(
                model=name,
                program=j,
                n=t.n.sum(),
                studies=len(t),
                beta=mu,
                lo=mu - 1.96 * se,
                hi=mu + 1.96 * se,
                se=se,
                p=st.norm.sf(abs(mu / se)) * 2,
            )
        )
print(save(pooled, "active_gaps").round(4).to_string(index=False))
