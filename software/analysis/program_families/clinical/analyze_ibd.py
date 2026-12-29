from common import *
from sklearn.model_selection import GroupKFold
import statsmodels.api as sm

rng = np.random.default_rng(8491)


def corr(a, b):
    return np.nanmean(
        ss.zscore(ss.rankdata(a, axis=-1), axis=-1) * ss.zscore(ss.rankdata(b, axis=-1), axis=-1),
        axis=-1,
    )


def index():
    x = rd("index_site")
    u = rd("all_sites")
    both = u.dropna(subset="endoscopy").sort_values("site_idx").drop_duplicates("person").copy()
    print("endo subjects", len(both))
    checks = []
    for score in ["lower", "upper"]:
        r = (
            u.assign(endoscopy=u.endoscopy.fillna(u[score].where(u.dx == "CD")))
            .dropna(subset="endoscopy")
            .sort_values("site_idx")
            .drop_duplicates("person")
        )
        for dx, k in r.groupby("dx"):
            for f in ["IPSS", "bMIS", "tissue_score", "E_DUOX"]:
                checks.append([score, dx, f, len(k), k.endoscopy.corr(k[f], method="spearman")])
    save(pd.DataFrame(checks, columns="choice dx feature n rho".split()), "endoscopy_conflict")
    rows = []
    tests = []
    boot = []
    for scope, f in [("Index", x), ("Endoscopy", both)]:
        for dx, g in f.groupby("dx"):
            m = rng.integers(0, len(g), size=(4000, len(g)))
            for feat in [
                "bMIS",
                "IPSS",
                "IBD_IPSS",
                "CXCL9",
                "serum_score",
                "matched_RNA",
                "tissue_score",
                "E_DUOX",
                "M_IFN",
                "T_IFN",
                "M_IL6",
                "T_cycle",
                "G_CCL3",
                "A_SOCS",
            ]:
                s = g[feat].to_numpy()
                for ky in ["pathology"] if scope == "Index" else ["pathology", "endoscopy"]:
                    t = g[ky].to_numpy()
                    co, p = ss.spearmanr(s, t)
                    bs = corr(s[m], t[m])
                    rows.append(
                        [
                            scope,
                            dx,
                            ky,
                            feat,
                            len(g),
                            co,
                            *np.nanpercentile(bs, [2.5, 97.5]),
                            p,
                            ss.pearsonr(s, t).statistic,
                        ]
                    )
                    boot.append(
                        pd.DataFrame(
                            dict(
                                scope=scope,
                                dx=dx,
                                endpoint=ky,
                                feature=feat,
                                rho=bs,
                                rep=range(len(bs)),
                            )
                        )
                    )
                if scope == "Endoscopy":
                    q = g.endoscopy.values
                    y = g.pathology.values
                    d = corr(s[m], q[m]) - corr(s[m], y[m])
                    tests.append(
                        [
                            dx,
                            feat,
                            len(g),
                            corr(s, q) - corr(s, y),
                            *np.nanpercentile(d, [2.5, 97.5]),
                        ]
                    )
    tab = pd.DataFrame(rows, columns="scope dx endpoint feature n rho lo hi p pearson".split())
    tab["q"] = ss.false_discovery_control(tab.p)
    save(tab, "ipss_assoc")
    save(pd.DataFrame(tests, columns="dx feature n delta lo hi".split()), "ipss_endpoint")
    pd.concat(boot).to_csv(out / "ipss_boot.tsv.gz", sep="\t", index=False, float_format="%.8g")
    save(both, "endoscopy")
    # Residual IPSS and tissue RNA on the same scale, with pre-existing clinical adjustment.
    model = []
    prs = []
    bst = []
    for dx, g in x.groupby("dx"):
        Z = sm.add_constant(
            g[["IPSS", "age", "female", "ileal", "resected"]]
            .assign(center=g.center.eq("Berlin").astype(float))
            .values
        )
        for k in ["tissue_score", "E_DUOX", "matched_RNA"]:
            v = ss.zscore(g[k].to_numpy())
            y = ss.zscore(g.pathology.to_numpy())
            M = sm.OLS(y, np.column_stack([Z, v])).fit(cov_type="HC3", use_t=True)
            a = sm.OLS(y, Z).fit().resid
            b = sm.OLS(v, Z).fit().resid
            model.append(
                [
                    dx,
                    k,
                    len(g),
                    M.params[-1],
                    *M.conf_int()[-1],
                    M.pvalues[-1],
                    ss.pearsonr(a, b).statistic,
                ]
            )
            prs.append(pd.DataFrame(dict(dx=dx, feature=k, rpath=a, rtissue=b, row=g.row)))
    z = pd.DataFrame(model, columns="dx feature n slope lo hi p r".split())
    z["q"] = ss.false_discovery_control(z.p)
    save(z, "ipss_adjust")
    save(pd.concat(prs), "ipss_resid")
    print(z.round(3))
    print(pd.DataFrame(tests)[lambda d: d[1] == "IPSS"])


def cv():
    v = rd("index_site")
    cov = ["age", "female", "ileal", "resected"]
    all92 = get("olink").oid.to_list()
    m = {
        "bMIS": cov + ["bMIS"],
        "bMIS + Epi29": cov + ["bMIS", "tissue_score"],
        "Covariates": cov,
        "CXCL9": cov + ["CXCL9"],
        "OSM": cov + ["OID00494"],
        "Serum trio": cov + ["serum_score"],
        "Serum panel": cov + all92,
        "IPSS": cov + ["IPSS"],
        "DUOX": cov + ["E_DUOX"],
        "Epi29": cov + ["tissue_score"],
        "IPSS + DUOX": cov + ["IPSS", "E_DUOX"],
        "IPSS + Epi29": cov + ["IPSS", "tissue_score"],
        "CXCL9 + Epi29": cov + ["CXCL9", "tissue_score"],
    }
    estimates = []
    predict = []
    pairs = []
    for dx, k in v.groupby("dx"):
        for scheme in ["center", "person"]:
            pr = cross(dx, k, "pathology", scheme, m)
            t = evaluate(pr, k, dx, "pathology", scheme)
            estimates.append(t)
            predict.append(pr)
            y = pr.groupby("row").obs.first()
            Y = pr.groupby(["row", "features"]).pred.mean().unstack()
            for a, b in [
                ("IPSS", "IPSS + DUOX"),
                ("IPSS", "IPSS + Epi29"),
                ("Epi29", "IPSS + Epi29"),
                ("CXCL9", "CXCL9 + Epi29"),
                ("bMIS", "bMIS + Epi29"),
            ]:
                diff = abs(Y[a] - y) - abs(Y[b] - y)
                ix = rng.integers(0, len(diff), size=(5000, len(diff)))
                pairs.append(
                    [
                        dx,
                        scheme,
                        a,
                        b,
                        diff.mean(),
                        *np.percentile(diff.values[ix].mean(1), [2.5, 97.5]),
                    ]
                )
    save(pd.concat(estimates), "comparison")
    save(pd.DataFrame(pairs, columns="dx scheme base full delta lo hi".split()), "added")
    pd.concat(predict).to_csv(out / "cv.tsv.gz", sep="\t", index=False, float_format="%.8g")
    print(rd("added").round(3).to_string(index=False))


def multisite():
    u = rd("all_sites")
    # Keep the first same-day ileal/colonic pair per person. No selection on severity.
    paired = []
    for (per, day), g in u.groupby(["person", "day"]):
        if set(g.region) != set(["ileum", "colorectum"]):
            continue
        a = g[g.region == "ileum"].sort_values("site_idx").iloc[0]
        b = g[g.region == "colorectum"].sort_values("site_idx").iloc[0]
        assert a.IPSS == b.IPSS and a.sampling_procedure == b.sampling_procedure
        rec = dict(person=per, day=day, dx=a.dx, IPSS=a.IPSS, center=a.center)
        for k in [
            "pathology",
            "tissue_score",
            "E_DUOX",
            "M_IL6",
            "T_IFN",
            "M_IFN",
            "matched_RNA",
            "T_cycle",
            "G_CCL3",
            "A_SOCS",
        ]:
            rec[k + "_I"] = a[k]
            rec[k + "_C"] = b[k]
            rec[k] = b[k] - a[k]
        paired.append(rec)
    q = pd.DataFrame(paired).sort_values("day").drop_duplicates("person")
    save(q, "pairs")
    rows = []
    for dx, g in q.groupby("dx"):
        ix = rng.integers(0, len(g), size=(4000, len(g)))
        y = g.pathology.values
        for k in [
            "tissue_score",
            "E_DUOX",
            "M_IL6",
            "T_IFN",
            "M_IFN",
            "matched_RNA",
            "T_cycle",
            "G_CCL3",
            "A_SOCS",
        ]:
            z = g[k].values
            obs, p = ss.spearmanr(z, y)
            bs = corr(z[ix], y[ix])
            rows.append(
                [
                    dx,
                    k,
                    len(g),
                    sum(y != 0),
                    obs,
                    *np.nanpercentile(bs, [2.5, 97.5]),
                    p,
                    ((y * z) > 0).sum(),
                ]
            )
    res = pd.DataFrame(rows, columns="dx feature n unequal rho lo hi p concordant".split())
    res["q"] = ss.false_discovery_control(res.p)
    print(res.round(3).to_string(index=False))
    save(res, "pair_technical")


def compare_verse():
    a = get("verse")
    rows = []
    for b in ["T", "MonoMac"]:
        u = a["IFN_" + b + "_blood"].values
        v = a["IFN_MonoMac_ileum"].values
        y = a["IFN_Epithelial_ileum"].values
        for scope, g in [("All", a), ("Matched project", a[a.same == True])]:
            ix = g.index.values
            ids = rng.choice(ix, size=(5000, len(ix)))
            delta = corr(u[ids], v[ids]) - corr(u[ids], y[ids])
            rows.append(
                [
                    b,
                    scope,
                    len(ix),
                    corr(u[ix], v[ix]),
                    corr(u[ix], y[ix]),
                    corr(u[ix], v[ix]) - corr(u[ix], y[ix]),
                    *np.percentile(delta, [2.5, 97.5]),
                ]
            )
    out = pd.DataFrame(rows, columns="blood subset n M E diff lo hi".split())
    save(out, "verse_gap")
    print(out)


if __name__ == "__main__":
    index()
    multisite()
    compare_verse()
    cv()
