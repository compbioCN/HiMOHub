from analyses import *


def shared():
    v = read(data / "verse_folds.tsv")
    u = read(data / "ibdome_scores.tsv").query("index_visit")
    w = read(data / "ibdome_shared.tsv").set_index("feature")
    z = read(data / "verse_sets.tsv").set_index("program")
    normal = read(data / "ibdome_mapping.tsv").set_index("program")
    prog = sorted(set(w.index) & set(z.index))

    def mk(covars):
        return sm.add_constant(
            pd.concat([covars, pd.get_dummies(v.accession, dtype="float", drop_first=True)], axis=1)
        )

    rows = []
    for k in prog + ["IFN"]:
        for t in ["MonoMac_blood", "T_blood", "MonoMac_ileum", "T_ileum", "Epithelial_ileum"]:
            X = pd.DataFrame({"cells": np.log2(v["n_" + t]), "depth": np.log2(v["mapped_" + t])})
            for adj in [False, True] if t.endswith("ileum") else [False]:
                if adj:
                    X["bloodM"] = v[k + "_MonoMac_blood"]
                    X["bloodT"] = v[k + "_T_blood"]
                X["inflamed"] = v.status.eq("inflamed").astype(int)
                C = mk(X)
                m = sm.OLS(ss.zscore(v[k + "_" + t]), C).fit(cov_type="HC3", use_t=True)
                rows.append(
                    [
                        k,
                        names.get(k, "IFN"),
                        t,
                        adj,
                        m.params.inflamed,
                        *m.conf_int().loc["inflamed"],
                        m.pvalues.inflamed,
                    ]
                )
    R = pd.DataFrame(rows, columns="program lead site adjusted beta lo hi p".split())
    R["q"] = fdr(R.p)
    save(R, "verse_differences")
    print(R.query("q<.05").sort_values("q").head(20).to_string())
    J = R.query('adjusted and program!="IFN"').merge(
        w.reset_index().drop(columns="lead"), left_on="program", right_on="feature"
    )
    J["p_conj"] = joint(J.p, J.p_adj, J.beta, J.beta_CD)
    J["q_conj"] = fdr(J.p_conj)

    def overlap(k):
        a, b = [set(c.at[k, "genes"].split("|")) for c in [normal, z]]
        return len(a & b) / len(a | b)

    J["jaccard"] = J.program.map(overlap)
    save(J, "disease_triads")
    print(
        J.sort_values("q_conj")
        .head(10)[
            ["program", "lead", "site", "beta", "beta_CD", "beta_UC", "p_conj", "q_conj", "jaccard"]
        ]
        .round(3)
        .to_string()
    )


if __name__ == "__main__":
    shared()
