from anchors import *

if __name__ == "__main__":
    a, b = [data("PSO_tx_" + site, "pasi") for site in ["skin", "blood"]]
    w = read(P / "weights.tsv").set_index("feature").loc[features, ["rna_T", "rna_M"]].values
    common = a.columns.intersection(b.columns)
    cols = set(common) & set(genes)
    frames = [
        project_scores(f[common], w).pivot(
            index="subject", columns="visit", values=["Axis", "Ratio", "IFN"]
        )
        for f in [a, b]
    ]
    assert frames[0].index.equals(frames[1].index)
    rows = []
    for name in ["Axis", "Ratio", "IFN"]:
        x, y = [z[name][12] - z[name][0] for z in frames]
        t = st.ttest_rel(x, y)
        lo, hi = t.confidence_interval()
        rows.append(
            dict(
                feature=name,
                features=len(cols),
                n=len(x),
                skin=x.mean(),
                blood=y.mean(),
                gap=x.mean() - y.mean(),
                lo=lo,
                hi=hi,
                p=t.pvalue,
            )
        )
    print(save(rows, "shared", True).round(4).to_string(index=False))
