from skin import *


def rank_tests():
    t = read(data / "paired_points.tsv")
    rng = np.random.default_rng(648)
    rows = []
    for dx, g in t.groupby("dx"):
        r = g.pivot(index="row", columns="program", values="d_score")
        x = g.groupby("row").d_hist.first().to_numpy()
        y = ss.zscore(ss.rankdata(r.to_numpy(), axis=0), axis=0)
        a = ss.zscore(ss.rankdata(x))
        rho = a @ y / len(a)
        perm = rng.permuted(np.tile(a, (50000, 1)), axis=1)
        null = perm @ y / len(a)
        p = (1 + (abs(null) >= abs(rho) - 1e-10).sum(0)) / 50001
        ids = rng.integers(0, len(a), size=(5000, len(a)))
        for j, k in enumerate(r.columns):
            xx = ss.zscore(ss.rankdata(x[ids], axis=1), axis=1)
            yy = ss.zscore(ss.rankdata(r[k].values[ids], axis=1), axis=1)
            ci = np.nanpercentile(np.mean(xx * yy, axis=1), [2.5, 97.5])
            rows.append([dx, k, len(x), rho[j], *ci, p[j]])
    u = pd.DataFrame(rows, columns="dx program n rho lo hi p".split())
    u["q"] = fdr(u.p)
    save(u, "paired_permutation")
    print(u.sort_values("p").head(5))


def common():
    obs = read(data / "skin_mapping.tsv")
    fit = read(data / "reversal.tsv")
    s = ["GSE178228_Ixekizumab_28", "GSE201827_Secukinumab_84", "GSE268958_Brodalumab_84"]
    pp = read(top / "cohort_inventory/therapy/series_pairs.tsv")
    gene = {
        k: sorted(set.intersection(*[set(f.split("|")) for f in obs.query("program==@k").genes]))
        for k in fit.program
    }
    test = []
    trials = []
    indiv = []
    indiv_rank = []
    A = {}
    R = {}
    for series in s:
        k = series.split("_")[0][3:]
        x = pd.read_csv(prev / "data" / f"{k}_rank.tsv.gz", sep="\t", index_col=0).T
        g = pp[pp.series.eq(series)]
        assert g.pair.is_unique
        R[k] = x
        A[k] = x.loc[g.Lt].reset_index(drop=True) - x.loc[g.L0].reset_index(drop=True)
    for f, G in gene.items():
        out = []
        changes = []
        gene_rows = []
        for k, d in A.items():
            g = pp[pp.series.isin(s) & pp.series.str.contains(k)]
            base = R[k].loc[g.L0, G].mean(1).values
            post = R[k].loc[g.Lt, G].mean(1).values
            if k != "178228":
                ref = R[k].loc[g.N0, G].mean(1).values
                changes.append(base - ref)
            out.append(post - base)
            for name in G:
                gene_rows.append([f, k, name, *comp(d[name])])
        indiv_rank.extend(gene_rows)
        ts = [comp(d) for d in out + changes]
        signs = np.sign([u[0] for u in ts])
        signs[-2:] *= -1
        p = max(u[-1] for u in ts) if len(set(signs)) == 1 else 1.0
        test.append([f, "|".join(G), len(G), *[u[0] for u in ts], p])
    a = pd.DataFrame(test, columns="program genes k ixe sec bro sec_pre bro_pre p".split())
    a["q"] = fdr(a.p)
    save(a, "matched_genes")
    print(a.drop(columns="genes").sort_values("q").round(4))
    v = pd.DataFrame(indiv_rank, columns="program geo gene delta lo hi p".split())
    v["q"] = fdr(v.p)
    save(v, "member_delta")
    from itertools import combinations

    rows = []
    pairs = []
    for f, h in combinations(fit.program, 2):
        F, H = [list(set(gene[r]) - set(gene[t])) for r, t in [(f, h), (h, f)]]
        if min(len(F), len(H)) < 3:
            continue
        dots = []
        for k, d in A.items():
            x, y = [ss.zscore(ss.rankdata(d[g].mean(1))) for g in (F, H)]
            dots.extend([[f, h, k, j, u, v] for j, (u, v) in enumerate(zip(x, y))])
        d = pd.DataFrame(dots, columns="left right geo row x y".split())
        C = sm.add_constant(pd.get_dummies(d.geo, drop_first=True, dtype=float))
        C["x"] = d.x
        m = sm.OLS(d.y, C).fit(cov_type="HC3", use_t=True)
        rows.append(
            [
                f,
                h,
                len(F),
                len(H),
                *[ss.pearsonr(v.x, v.y).statistic for _, v in d.groupby("geo")],
                m.params.x,
                *m.conf_int().loc["x"],
                m.pvalues.x,
            ]
        )
        pairs.append(d)
    u = pd.DataFrame(rows, columns="left right kL kR ixe sec bro beta lo hi p".split())
    u["q"] = fdr(u.p)
    save(u, "disjoint")
    save(pd.concat(pairs), "disjoint_points")
    print(u.sort_values("q").head(10))


def treatment():
    x = read(data / "tissue_models.tsv")
    rows = []
    for k, g in x.groupby("program"):
        if len(g) < 5:
            continue
        pos = (g.effect > 0).sum()
        rows.append(
            [
                k,
                g["first"].iloc[0],
                len(g),
                g.disease_id.nunique(),
                g.effect.mean(),
                g.effect.median(),
                pos,
                ss.binomtest(pos, len(g)).pvalue,
            ]
        )
    z = pd.DataFrame(rows, columns="program lead n diagnoses mean median up p".split())
    z["q"] = fdr(z.p)
    save(z, "direction")
    print(z.sort_values("q").head())


if __name__ == "__main__":
    rank_tests()
    common()
    treatment()
