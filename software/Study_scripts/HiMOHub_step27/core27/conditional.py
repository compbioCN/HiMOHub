from atlas import *


def summarize():
    rows = []
    patients = []

    def one(c, cls, x):
        if len(x) < 4:
            return
        for metric, z in x.items():
            r = stats.ttest_1samp(z, 0)
            lo, hi = r.confidence_interval()
            rows.append([c, cls, metric, len(x), z.mean(), lo, hi, r.pvalue])

    for code in ["278330", "228421", "282122", "302339"]:
        y = pd.read_pickle(P / ("joint" + code + ".pkl"))
        a = (
            y.set_index(["donor", "lineage", "unit", "cluster", "bin", "pos"])
            .unstack("pos")
            .dropna()
        )
        w = 1 / (1 / a["n"][1] + 1 / a["n"][0])
        v = pd.DataFrame({k: a[k][1] - a[k][0] for k in ["Epi", "Myeloid"]})
        v["Difference"] = v.Epi - v.Myeloid
        v["weight"] = w
        per = v.groupby(level=["donor", "lineage"])
        raw = (
            v.iloc[:, :3]
            .mul(w, axis=0)
            .groupby(level=["donor", "lineage"])
            .sum()
            .div(per.weight.sum(), axis=0)
        )
        res = raw[per.weight.sum() >= 10]
        patients.append(res.assign(study=code))
        for cls, x in res.groupby(level="lineage"):
            one(code, cls, x)
        u = res.unstack("lineage").dropna()
        if len(u) >= 4:
            one(
                code,
                "Interaction",
                u.xs("Epithelial", level=1, axis=1) - u.xs("MonoMac", level=1, axis=1),
            )
    d = pd.DataFrame(rows, columns="study lineage metric people beta lo hi p".split())
    d["q"] = stats.false_discovery_control(d.p)
    d.study = "GSE" + d.study
    save(d, "within")
    pd.concat(patients).to_pickle(P / "coexpression.pkl")
    print(d[d.metric.eq("Difference")].round(5).to_string(index=False))


if __name__ == "__main__":
    summarize()
