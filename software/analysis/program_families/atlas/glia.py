from project import *


def main():
    x = eligible(selected())
    x = x[x.p == "37a17b_cortex"]
    X, G = mat("37a17b_cortex")
    out = []
    raw = []
    for k in ["Microglia", "Astrocyte", "Oligodendrocyte", "Endothelial", "OPC", "Mural"]:
        b = x[
            x.cluster.eq(k)
            & x.sex.isin(["female", "male"])
            & x.age_num.notna()
            & x.dx.isin(["04.03", "04.04", "Ref"])
        ].copy()
        if min((b.dx == l).sum() for l in ["Ref", "04.03", "04.04"]) < 5:
            continue
        g = manual["Glial_lipid"].split()
        lists = {
            "All": g,
            **{a: [a] for a in g},
            **{"omit_" + a: [h for h in g if h != a] for a in g},
        }
        u = calc(X, G, b, lists)
        ok = u.std(0) > 1e-5
        u = u.loc[:, ok]
        w = (b.age_num - b.age_num.mean()) / 10
        for age in [0, 80]:
            f = b.age_num >= age
            v = b[f]
            D = np.column_stack(
                [
                    np.ones(len(b)),
                    b.dx.eq("04.03"),
                    b.dx.eq("04.04"),
                    b.sex.eq("male"),
                    w,
                    w * w,
                    np.log(b.depth),
                    np.log(b.dn),
                ]
            )[f]
            z = u.loc[f]
            valid = z.std() > 1e-5
            val = z.loc[:, valid].values
            for l, e, lo, hi, pv in zip(
                z.columns[valid], *linear(D, (val - val.mean(0)) / val.std(0))
            ):
                out.append([k, l, age, len(v), e, lo, hi, pv])
        raw.append(b[["sid", "cluster", "age_num", "sex", "depth", "dx"]].join(u))
    t = pd.DataFrame(out, columns="lineage gene age n beta lo hi pval".split())
    t["class"] = np.where(t.gene.str.startswith("omit"), "deletion", "gene")
    t["q"] = t.groupby(["age", "class"]).pval.transform(lambda s: fdr(s.values))
    write(t, "lipid.tsv")
    write(pd.concat(raw), "lipid_scores.tsv.gz")
    t = t[(t.lineage == "Microglia") & (t.age == 0)]
    print(t[t["class"] == "deletion"].beta.describe())
    print(t[t["class"] == "gene"].sort_values("beta").to_string(index=False))


if __name__ == "__main__":
    main()
