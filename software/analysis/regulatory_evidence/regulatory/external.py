from interaction import *
from match import matched


def external():
    out = []
    data = []
    for g, p, l, m in [
        ("NCF4", "a37f85_ileum_lamina_propria", "MonoMac", "T"),
        ("RNASET2", "8e47ed_ileal_mucosa", "Epithelial", "T"),
    ]:
        for k in [*pkeys[:2], p] + (["fe4b89"] if g == "RNASET2" else []):
            if k == "fe4b89":
                s, v = matched()
            else:
                s = estimates(k, l, [g])
                v = estimates(k, m, [g])
            common = s.index.intersection(v.index)
            s = s.loc[common]
            v = v.loc[common]
            assert (s.dx == v.dx).all()
            X = pd.DataFrame(
                dict(
                    intercept=1,
                    case=s.dx.ne("Ref").astype(float),
                    age=pd.to_numeric(s.age_num),
                    sex=s.sex.eq("male").astype(int),
                )
            )
            X = X.loc[:, (X.std() > 0) | (X.columns == "intercept")]
            assert (
                np.linalg.matrix_rank(X) == X.shape[1]
                and np.diag(X.values @ np.linalg.pinv(X.values)).max() < 0.99999
            )
            y = s[g] - v[g]
            for tag, yi in [(l, s[g]), (m, v[g]), ("Difference", y)]:
                fit = sm.OLS(yi, X).fit(cov_type="HC3", use_t=True)
                out.append(
                    dict(
                        gene=g,
                        panel=k[:6],
                        lineage_A=l,
                        lineage_B=m,
                        n_case=int(X.case.sum()),
                        n_ref=int((1 - X.case).sum()),
                        response=tag,
                        beta=fit.params["case"],
                        lo=fit.conf_int().loc["case", 0],
                        hi=fit.conf_int().loc["case", 1],
                        p=fit.pvalues["case"],
                    )
                )
            data.extend(
                [dict(gene=g, panel=k[:6], A=x, B=y, case=z) for x, y, z in zip(s[g], v[g], X.case)]
            )
    df = save(out, "paired_lineages")
    v = save(
        adj(df.loc[~df.panel.isin(["0e5c75", "5e9d99"]) & df.response.eq("Difference")]), "external"
    )
    print(v.round(4).to_string(index=False))
    return pd.DataFrame(data)


if __name__ == "__main__":
    external()
