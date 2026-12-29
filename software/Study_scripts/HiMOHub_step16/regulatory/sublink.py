from interaction import *


def linked():
    result = []
    for p in pkeys[:2]:
        sel = ["CA2", "RFLNB", "NUPR1", "CCL20", "GSDMB"]
        m = estimates(p, "Epithelial.10", sel)
        f = estimates(p, "Epithelial.11", sel)
        ix = m.index.intersection(f.index)
        m = m.loc[ix]
        f = f.loc[ix]
        assert (m.dx == f.dx).all()
        X = pd.DataFrame(
            dict(
                intercept=1,
                case=m.dx.ne("Ref").astype(float),
                age=pd.to_numeric(m.age_num),
                sex=m.sex.eq("male").astype(int),
            )
        )
        for g in sel:
            y = m[g] - f[g]
            fit = sm.OLS(y, X).fit(cov_type="HC3", use_t=True)
            result.append(
                dict(
                    gene=g,
                    panel=p[:6],
                    n_case=int(X.case.sum()),
                    n_ref=int((1 - X.case).sum()),
                    beta=fit.params["case"],
                    lo=fit.conf_int().loc["case", 0],
                    hi=fit.conf_int().loc["case", 1],
                    p=fit.pvalues["case"],
                )
            )
    print(save(adj(result), "paired_subtypes").round(5).to_string(index=False))


if __name__ == "__main__":
    linked()
