from design import *

t = pd.read_table("projection_source.tsv", dtype={"dx": str})
g = t.groupby(["dx", "arm", "test"]).delta.mean().unstack("arm").dropna().reset_index()
g["local_minus_blood"] = g.Local - g.Blood
write(g, D / "paired_diagnosis.tsv")
res = []
for k, m in g.groupby("test"):
    for var in ("Blood", "Local", "local_minus_blood"):
        a = m[var]
        conf = stats.ttest_1samp(a, 0).confidence_interval()
        res.append(
            dict(
                test=k,
                where=var,
                n_dx=len(a),
                positive=a.gt(0).sum(),
                avg=a.mean(),
                lo=conf.low,
                hi=conf.high,
                p=stats.ttest_1samp(a, 0).pvalue,
                sign=stats.binomtest(a.gt(0).sum(), len(a)).pvalue,
            )
        )
r = pd.DataFrame(res)
r["q"] = stats.false_discovery_control(r.p.to_numpy())
r["q_sign"] = stats.false_discovery_control(r.sign.to_numpy())
print(r.round(5).to_string(index=False))
write(r, D / "paired_tests.tsv")
print(g[g.test == "Difference"].round(2))
