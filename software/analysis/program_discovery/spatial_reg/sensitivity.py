"""Robustness checks for displayed renal and oral observations."""

from support import *
import statsmodels.api as sm

r = load("kidney_units").query("cells>=50 and umi>=1000")
keys = read(Pr / "renal_key_qc.tsv")
exclude = set(keys[keys.participant_labels > 1].unit)
rows = []
for tests in ["drop_keys", "drop_keys_batch0", "leave_one_out"]:
    for dropped in r.unit.unique() if tests == "leave_one_out" else [""]:
        ss = r[r.unit != dropped] if dropped else r[~r.unit.isin(exclude)]
        if tests.endswith("batch0"):
            ss = ss.query("batch==0")
        ss = ss[ss.region == "Glom"]
        for target in ["C1QB", "C1QC", "FCER1G", "TYROBP", "LAPTM5"]:
            design = pd.DataFrame(
                {"intercept": 1, "case": (ss.group == "SLE").astype(int), "MNP": ss.myeloid}
            )
            if ss.batch.nunique() > 1:
                design["batch"] = ss.batch
            fit = sm.OLS(ss[target], design).fit(cov_type="HC3", use_t=True)
            rows.append(
                [
                    tests,
                    dropped,
                    target,
                    design["case"].sum(),
                    (1 - design["case"]).sum(),
                    fit.params["case"],
                    *fit.conf_int().loc["case"],
                    fit.pvalues["case"],
                ]
            )
z = pd.DataFrame(rows, columns="analysis omitted gene n1 n0 effect lo hi p".split())
print(
    z[z.gene.isin(["C1QB", "C1QC"])]
    .groupby(["analysis", "gene"])
    .agg(n1=("n1", "min"), n0=("n0", "min"), minimum=("effect", "min"), maximum=("effect", "max"))
)
save(z, "renal_sensitivity")
a = load("gingiva_plasma")
r = load("gingiva_celltypes")
w = []
for key, sub in [
    ("fraction", a),
    ("cpm", a[a.sufficient == True]),
    ("CLU_log", r.query('lineage=="Endothelial" and sufficient==True')),
]:
    x = sub[sub.arm == "case"][key]
    y = sub[sub.arm == "control"][key]
    test = st.ttest_ind(x, y, equal_var=False)
    effect = x.mean() - y.mean()
    loocv = [x.drop(d).mean() - y.mean() for d in x.index] + [
        x.mean() - y.drop(d).mean() for d in y.index
    ]
    rank = st.mannwhitneyu(x, y, alternative="two-sided")
    w.append(
        [
            key,
            len(x),
            len(y),
            effect,
            *test.confidence_interval(),
            test.pvalue,
            min(loocv),
            max(loocv),
            rank.pvalue,
        ]
    )
z = pd.DataFrame(w, columns="measure n1 n0 effect lo hi p loo_min loo_max rank_p".split())
z["q_selected"] = st.false_discovery_control(z.p)
print(z.round(4).to_string(index=False))
save(z, "oral_sensitivity")
