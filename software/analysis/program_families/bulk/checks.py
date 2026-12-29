from transfer import *


def pcr():
    z = read("bulk/duplicates")
    t = read("bulk/qpcr")
    z["Ct"] = (z.a + z.b) / 2
    v = z.pivot(index=["arm", "accession"], columns="gene", values="Ct")
    w = v[["ACTB", "GAPDH", "B2M"]]
    opts = {
        "Source": w.prod(1, skipna=False) ** (1 / 3),
        "Mean": w.mean(1, skipna=False),
        **{k: w[k] for k in w},
    }
    rows = []
    for method, ref in opts.items():
        vals = v[t.gene].rsub(ref, axis=0)
        for g in t.gene:
            a = vals.xs("SLE")[g].dropna()
            b = vals.xs("control")[g].dropna()
            test = st.ttest_ind(a, b, equal_var=False)
            rows.append(
                [
                    method,
                    g,
                    len(a),
                    len(b),
                    a.mean() - b.mean(),
                    *test.confidence_interval(),
                    test.pvalue,
                ]
            )
    d = pd.DataFrame(rows, columns="method gene n1 n0 effect lo hi p".split())
    d["q"] = d.groupby("method").p.transform(bh)
    assert np.allclose(d[d.method == "Source"].effect, t.effect)
    save(d, "references")
    print(d.assign(hit=d.q < 0.05).groupby("method").hit.sum(), d.groupby("gene").q.max())


def skin():
    sys.path.insert(0, str(O))
    import modules as m

    d = read("bulk/effects").query(
        "context in ['0601_Skin','0602_Skin'] and top_gene in ['OAS2','GJB2']"
    )
    w = read("bulk/weights")
    rows = []
    for idx, v in d.groupby("idx"):
        gs, meta, Z, X, *_ = m.load(idx)
        for r in v.itertuples():
            u = w[w.module == r.module].copy()
            alt = d[(d.context != r.context) & (d.top_gene == r.top_gene)].module.unique()
            u["shared"] = u.gene.isin(w[w.module.isin(alt)].gene)
            for a, key in [(True, "Shared"), (False, "Distinct")]:
                w0 = u[u.shared == a]
                f = w0[w0.gene.isin(gs)]
                z = Z[:, gs.get_indexer(f.gene)] @ f.weight.values
                fit = m.effect(z, X, m.C[idx].covariates == "pair")
                rows.append(
                    [
                        r.module,
                        r.context,
                        r.project,
                        r.split,
                        r.assay,
                        r.top_gene,
                        key,
                        len(w0),
                        len(f),
                        len(f) / len(w0),
                        r.effect,
                        fit["effect"],
                        fit["lo"],
                        fit["hi"],
                        fit["p"],
                    ]
                )
    x = pd.DataFrame(
        rows,
        columns="module context project split assay top_gene component k n coverage full effect lo hi p".split(),
    )
    save(x, "skin")
    v = x.query("split=='cross' and coverage>=0.8")
    print(
        v.assign(pos=v.effect > 0)
        .groupby(["module", "component"])
        .agg(n=("effect", "size"), agree=("pos", "sum"), mean=("effect", "median"))
    )


def oral():
    rows = []
    for tag, f, l, r in [("miRNA", "pairs", "5p", "3p"), ("Circular", "links", "linear", "circ")]:
        x = read("oral/" + f)
        for group in ["pooled", "positive", "negative"]:
            a = x[group + "_" + l]
            b = x[group + "_" + r]
            rows.append([tag, group, len(a), a.corr(b, method="spearman"), (a * b < 0).sum()])
    t = pd.DataFrame(rows, columns="assay stratum n rho discordant".split())
    print(t)
    save(t, "oral")


if __name__ == "__main__":
    pcr()
    oral()
    skin()

if __name__ == "__main__":
    v = pd.read_table(D / "skin.tsv").query("split=='cross' and coverage>=0.8")
    ss = v.groupby("project").context.nunique()
    rr = v[v.project.isin(ss[ss == 1].index)]
    full = []
    for k, z in [("all", v), ("unique", rr)]:
        w = (
            z.assign(pos=z.effect > 0)
            .groupby(["module", "component"])
            .agg(n=("effect", "size"), positive=("pos", "sum"), median=("effect", "median"))
            .reset_index()
        )
        w["subset"] = k
        full.append(w)
    save(pd.concat(full), "skin_subset")
