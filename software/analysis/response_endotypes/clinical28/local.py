"""Local variation, conditional associations among scores. Exploratory after the main test."""

from validate import *
import statsmodels.api as sm


def run():
    rows = []
    fitted = pd.read_pickle(P / "models.pkl")
    for version, (u, _, b) in fitted.items():
        v = u[u.nancy.notna()].copy().join(b)
        # Require different anatomical labels, retaining all scored biopsies per person.
        v = v[v.groupby("pid").site.transform("nunique").gt(1)]
        for scope, r in [
            ("All", v),
            ("Remission", v[v.endoremiss.eq(1)]),
            ("UC", v[v.dx == "UC"]),
            ("CD", v[v.dx == "CD"]),
        ]:
            for m in ["Anatomy", "Lineages", "Histology"]:
                a = ["S100 response", "Epithelial stress"]
                other = ["Phagocytes", "Lymphocytes", "Epithelium", "Stroma"]
                if m != "Anatomy":
                    a += other
                if m == "Histology":
                    a += ["nancy"]
                z = r[a + ["S100"]].join(pd.get_dummies(r.site, drop_first=True, dtype=float))
                z -= z.groupby(r.pid).transform("mean")
                w = 1 / r.groupby("pid").pid.transform("size")
                y = z.pop("S100")
                assert np.linalg.matrix_rank(z) == z.shape[1]
                fit = sm.WLS(y, z, weights=w).fit(
                    cov_type="cluster", cov_kwds={"groups": r.pid}, use_t=True
                )
                for k in a + ["S100 response minus epithelial stress"]:
                    cc = np.zeros(z.shape[1])
                    cc[:2] = [1, -1] if k not in a else [0, 0]
                    if k in a:
                        cc[a.index(k)] = 1
                    c = fit.t_test(cc)
                    rows.append(
                        [
                            version,
                            scope,
                            m,
                            r.pid.nunique(),
                            len(r),
                            k,
                            c.effect.item(),
                            *c.conf_int()[0],
                            c.pvalue.item(),
                        ]
                    )
    d = pd.DataFrame(
        rows, columns="version scope adjustment people records term beta lo hi p".split()
    )
    d["q"] = d.groupby("version").p.transform(stats.false_discovery_control)
    save(d, "regional")
    print(
        d.query('version=="Full" and term.str.contains("S100|stress")', engine="python")
        .round(5)
        .to_string(index=False)
    )


if __name__ == "__main__":
    run()
