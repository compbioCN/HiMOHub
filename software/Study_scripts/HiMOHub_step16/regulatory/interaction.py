from cd import *


def estimates(p, cluster, genes):
    tag = p + "__02.01__" + cluster
    n = read(core / "models" / (tag + ".donors"))
    y = read(core / "models" / (tag + ".gene")).gene
    a = np.fromfile(core / "models" / (tag + ".bin"), dtype="<i4").reshape(-1, len(y))
    assert n.donor.is_unique and np.array_equal(a.sum(1), n.dm.to_numpy())
    idx = y.isin(genes)
    z = pd.DataFrame(
        np.log2(1 + 1.0e6 * a[:, idx] / n.dm.to_numpy()[:, None]), index=n.donor, columns=y[idx]
    )
    for k in ["sex", "age_num", "dx", "inflammation", "dm", "sid", "sample"]:
        z[k] = n[k].values
    return z


def test():
    z = read("strict_replication.tsv")
    gene_list = z.gene.unique()
    pairs = [
        (g, l, m)
        for g, v in z.groupby("gene")
        for l, m in combinations(sorted(v.cluster.unique()), 2)
    ]
    records = []
    contrasts = []
    for p in pkeys[:2]:
        data = {cl: estimates(p, cl, gene_list) for cl in z.cluster.unique()}
        for g, l, m in pairs:
            s = data[l]
            v = data[m]
            common = s.index.intersection(v.index)
            if g not in s or g not in v:
                continue
            s = s.loc[common]
            v = v.loc[common]
            assert (
                (s.dx == v.dx).all()
                and (s.sex == v.sex).all()
                and (s.sid == v.sid).all()
                and (s["sample"] == v["sample"]).all()
            )
            cov = pd.DataFrame(
                dict(
                    intercept=1,
                    case=s.dx.ne("Ref").astype(float),
                    age=pd.to_numeric(s.age_num, errors="coerce"),
                    sex=s.sex.eq("male").astype(int),
                )
            )
            if cov.isna().any().any():
                continue
            if cov.case.value_counts().min() < 5:
                continue
            if np.linalg.matrix_rank(cov) != 4:
                continue
            ys = [s[g], v[g], s[g] - v[g]]
            for response, y in zip([l, m, "Difference"], ys):
                fit = sm.OLS(y, cov).fit(cov_type="HC3", use_t=True)
                item = dict(
                    gene=g,
                    cohort=group(p),
                    lineage_A=l,
                    lineage_B=m,
                    n_case=int(cov.case.sum()),
                    n_ref=int((1 - cov.case).sum()),
                    response=response,
                    beta=fit.params["case"],
                    lo=fit.conf_int().loc["case", 0],
                    hi=fit.conf_int().loc["case", 1],
                    p=fit.pvalues["case"],
                )
                records.append(item)
    f = save(records, "interactions")
    for g, l, m in pairs:
        x = f[
            (f.gene == g) & (f.lineage_A == l) & (f.lineage_B == m) & (f.response == "Difference")
        ]
        p = x.p.max() if len(x) == 2 and (x.beta.prod() > 0) else 1.0
        contrasts.append(dict(gene=g, lineage_A=l, lineage_B=m, releases=len(x), p=p))
    t = save(adj(contrasts), "interaction_tests")
    y = t[t.q < 0.05]
    print("Tested", len(t), "replicated", len(y))
    print(t.sort_values("q").head(10).to_string(index=False))
    print(f.merge(y, on=["gene", "lineage_A", "lineage_B"]).round(4).to_string(index=False)[:2400])


if __name__ == "__main__":
    test()
