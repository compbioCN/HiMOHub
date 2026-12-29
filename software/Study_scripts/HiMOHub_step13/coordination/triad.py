"""Complete donor triplets with mutually exclusive gene scores and separate response arms."""

from compare import *

tr = ["Epithelial", "MonoMac", "T"]
splits = [(j, k) for j in range(3) for k in range(3) if j != k]
part = {k: [v[j::3] for j in range(3)] for k, v in G.items()}
ieg = "EGR1 EGR2 EGR3 NR4A3 NR4A1 FOS FOSB ATF3 FOSL1".split()
cyt = "CXCL8 CCL3 IL1B CCL4 CCL4L2 CXCL2 CXCL3 CCL20 CXCL1 IL1A CCL3L3 IL6 CCL2 CSF3".split()
stress = [g for g in G["PF021"] if g not in G["PF001"]]
arms = {"Early TF": ieg, "Cytokine": cyt, "Stress": stress, "IFN": G["PF004"]}


def triples():
    for (p, s, m), g in x.groupby(["project", "tissue", "modality"]):
        f = g[g.lineage.isin(tr)].copy()
        u = f.groupby("uid").size()
        h = f[f.uid.isin(u[u == len(tr)].index)]
        if h.uid.nunique() < 20:
            continue
        a = [h[h.lineage == l].sort_values("uid") for l in tr]
        K = model(a)
        df = len(K) - np.linalg.matrix_rank(K) - 1
        if df < 10:
            continue
        r = dict(project=p, tissue=s, modality=m, source=h.block.iloc[0], n=len(K), df=df)
        yield r, K, a


def score(A, li):
    q = A[:, [genes.index(g) for g in li]]
    if np.min(np.isfinite(q).mean(1)) < 0.8 or (q > 0).sum() / np.isfinite(q).sum() < 0.20:
        return None
    e = np.nanmean(q, axis=1)
    if np.std(e) < 1e-10:
        return None
    return e


def res(K, V):
    u = rankcov(K, V)
    return u / np.linalg.norm(u, axis=0)


def estimate():
    source = []
    arm = []
    sco = []
    levels = []
    genescores = []
    for r, K, a in triples():
        obs = [Z[b.index] for b in a]
        for key, gs in part.items():
            vals = [score(A, li) for A in obs for li in gs]
            if any(v is None for v in vals):
                continue
            W = res(K, np.column_stack(vals)).reshape(len(K), 3, 3)
            for j, k in itertools.combinations(range(3), 2):
                R = W[:, j, :].T @ W[:, k, :]
                source.append(
                    dict(
                        **r,
                        signature=key,
                        name=cats.loc[key, "name"],
                        left=tr[j],
                        right=tr[k],
                        mean_r=R[~np.eye(3, dtype=bool)].mean(),
                        min_r=R[~np.eye(3, dtype=bool)].min(),
                    )
                )
        data = {(n, l): score(A, li) for n, li in arms.items() for l, A in zip(tr, obs)}
        if any(v is None for v in data.values()):
            continue
        A = np.column_stack(list(data.values()))
        for i, l in enumerate(tr):
            for gene in G["PF001"]:
                y = obs[i][:, genes.index(gene)]
                if np.isfinite(y).all():
                    levels.append(
                        dict(**r, cell=l, gene=gene, median=np.median(y), mean=np.mean(y))
                    )
        for adj in ["Clinical and depth", "Stress and IFN"]:
            k = K if adj.startswith("Clinical") else np.c_[K, rankdata(A[:, 6:], axis=0)]
            df = len(K) - np.linalg.matrix_rank(k) - 1
            if df < 10:
                continue
            w = res(k, A[:, :6])
            for j, l in enumerate(tr):
                for h, tcell in enumerate(tr):
                    if l == tcell:
                        continue
                    arm.append(
                        dict(
                            **(r | {"df": df}),
                            covariates=adj,
                            tf_cell=l,
                            cytokine_cell=tcell,
                            r=w[:, j] @ w[:, h + 3],
                        )
                    )
            if adj.startswith("Clinical"):
                for z in w:
                    sco.append(
                        dict(
                            **r,
                            **{
                                n + " " + l: val * np.sqrt(len(k))
                                for (n, l), val in zip(list(data), z)
                            },
                        )
                    )
    for key, d in [
        ("triple_source", source),
        ("arms_source", arm),
        ("arms_scores", sco),
        ("gene_levels", levels),
    ]:
        save(pd.DataFrame(d), key)
    save(
        pd.DataFrame([(k, "|".join(v)) for k, v in arms.items()], columns=["arm", "genes"]),
        "arm_definitions",
    )


def independent(data, keys):
    x0 = read(wd / f"{data}.tsv").query('modality=="cell"')
    return x0.sort_values(
        ["n", "df", "project", "tissue"], ascending=[False, False, True, True]
    ).drop_duplicates(["source"] + keys)


def pooled():
    z = independent("triple_source", ["signature", "left", "right"])
    rows = []
    for (key, l, r), u in z.groupby(["signature", "left", "right"]):
        if len(u) < 5:
            continue
        j = meta(u.mean_r.values, u.df.values)
        rows.append(
            dict(
                signature=key,
                name=cats.loc[key, "name"],
                left=l,
                right=r,
                sources=len(u),
                n=u.n.sum(),
                r=j[0],
                lo=j[1],
                hi=j[2],
                pval=j[3],
            )
        )
    t0 = pd.DataFrame(rows)
    t0 = bh(t0)
    save(t0, "triples")
    c = (
        t0.groupby(["signature", "name"])
        .agg(
            sources=("sources", "min"),
            donors=("n", "min"),
            min_r=("r", "min"),
            max_r=("r", "max"),
            pval=("pval", "max"),
        )
        .reset_index()
    )
    c.loc[c.min_r < 0, "pval"] = 1
    save(bh(c).sort_values("q"), "triangle_test")
    print(c.sort_values("q").head(10).to_string(index=False))
    d = independent("arms_source", ["tf_cell", "cytokine_cell", "covariates"])
    rows = []
    print(d.drop_duplicates("source")[["source", "n", "tissue"]])
    for (c, l, r), u in d.groupby(["covariates", "tf_cell", "cytokine_cell"]):
        if len(u) < 3:
            continue
        j = meta(u.r.values, u.df.values)
        rows.append(
            dict(
                covariates=c,
                tf_cell=l,
                cytokine_cell=r,
                sources=len(u),
                n=u.n.sum(),
                r=j[0],
                lo=j[1],
                hi=j[2],
                pval=j[3],
            )
        )
    f = bh(pd.DataFrame(rows))
    save(f, "arms_pooled")
    print(f.to_string(index=False))


if __name__ == "__main__":
    estimate()
    pooled()
