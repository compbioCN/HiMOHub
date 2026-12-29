from project import *

pf = df("families.tsv").query("family=='PF030'").genes.iloc[0].split("|")
trim = [k for k in pf if k not in ["APOA1", "APOC3", "LINC00278"]]
adjust = dict(
    Goblet="MUC2 TFF3 FCGBP CLCA1 ZG16 SPINK4 AGR2".split(),
    Absorb="ALPI APOA4 SI FABP1 FABP2 RBP2 VIL1 SLC5A1".split(),
)
e = eligible(selected())
f = df("fold_genes.tsv")
f = f[(f.program == "PF030") & (f.split == "source")].set_index("excluded").genes
y = df("family_effects.tsv.gz")
w = y[
    (y.cluster == "Epithelial.10")
    & (y.dx == "02.01")
    & (y.program == "PF030")
    & (y.split == "source")
]
r = []
g = []
people = []
for p in w.p.unique():
    X, G = mat(p)
    vv = e[e.p == p]
    block = vv.block.iloc[0]
    gs = {**adjust, "All": pf, "Trim": trim, "Fold": f[block].split("|"), "DUOX": fixed["E_DUOX"]}
    for c in ["Epithelial", "Epithelial.10", "Epithelial.11", "Epithelial.30"]:
        a = vv[vv.cluster == c]
        for contrast in ["CD", "Local"]:
            if contrast == "Local":
                a = a[(a.dx == "02.01") & a.inflammation.isin(["inflamed", "uninflamed"])].copy()
                a.loc[a.inflammation.eq("uninflamed"), "dx"] = "Ref"
            spec = prep(a, "02.01")
            if spec is None:
                continue
            b, D, _ = spec
            u = calc(X, G, b, gs)
            if not set(gs).issubset(u.columns):
                print("unavailable", p, c, set(gs) - set(u.columns))
            T = b[["sid", "age_num", "sex", "inflammation", "dx", "depth", "dn", "n"]].join(u)
            people.append(T.assign(p=p, cluster=c, contrast=contrast))
            for adj in ["Base", "Depth", "Markers"]:
                F = D.copy()
                if adj != "Base":
                    F["log_depth"] = np.log(b.depth)
                    F["log_n"] = np.log(b.dn)
                if adj == "Markers":
                    if not set(adjust).issubset(u.columns):
                        continue
                    F[["Goblet", "Absorb"]] = u[["Goblet", "Absorb"]]
                if len(F) - len(F.columns) < 5 or np.linalg.matrix_rank(F.values) < len(F.columns):
                    continue
                for k in ["All", "Fold", "Trim", "DUOX"]:
                    if k not in u or u[k].std() < 1.0e-6:
                        continue
                    z = stats.zscore(u[k].values)
                    B, lo, hi, pv = [t[0] for t in linear(F, z[:, None])]
                    r.append(
                        [
                            p,
                            block,
                            c,
                            contrast,
                            adj,
                            k,
                            len(b),
                            int(F.case.sum()),
                            int(len(b) - F.case.sum()),
                            B,
                            lo,
                            hi,
                            pv,
                        ]
                    )
                if adj == "Depth" and c == "Epithelial.10" and contrast == "CD":
                    dd = {
                        **{k: [k] for k in pf},
                        **{"drop_" + k: [i for i in pf if i != k] for k in pf},
                    }
                    Y = calc(X, G, b, dd)
                    Y = Y.loc[:, Y.std() > 1e-5]
                    for nm, v, l, h, p0 in zip(Y.columns, *linear(F, stats.zscore(Y))):
                        g.append([p, c, nm, v, l, h, p0])
t = pd.DataFrame(r, columns="p block cluster contrast adj score n case ref beta lo hi pval".split())
t["q"] = fdr(t.pval)
write(t, "epithelial.tsv")
d = pd.DataFrame(g, columns="p cluster feature beta lo hi pval".split())
d["q"] = fdr(d.pval)
write(d, "epithelial_genes.tsv")
write(pd.concat(people), "epithelial_scores.tsv.gz")
k = t[(t.cluster == "Epithelial.10") & (t.contrast == "CD")]
assert np.allclose(k[(k.score == "Fold") & (k.adj == "Base")].beta.values, w.beta.values)
print(
    k[["p", "score", "adj", "case", "ref", "beta", "lo", "hi", "q"]].round(3).to_string(index=False)
)
print(
    t[(t.cluster == "Epithelial.10") & (t.contrast == "Local") & (t.adj == "Depth")][
        ["p", "score", "adj", "case", "ref", "beta", "lo", "hi", "q"]
    ]
    .round(3)
    .to_string(index=False)
)
