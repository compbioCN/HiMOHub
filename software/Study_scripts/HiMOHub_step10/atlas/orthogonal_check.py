from lib import *

q = P / "orthogonal"
s = df("fixed_scores.tsv.gz")
lists = {
    x.program: set(x.genes.split("|"))
    for x in df("fold_genes.tsv").query("split=='fixed'").itertuples()
}
r = []
long = []
for f in sorted(q.glob("*.markers.tsv")):
    nm = f.name.split(".")[0]
    p, c = nm.split("__")
    scored = df(q / (nm + ".tsv"))
    W = np.load(q / (nm + ".scores.npy"))
    M = df(f).values
    A = pd.DataFrame(W).groupby(scored.sid).mean()
    w = s[(s.p == p) & (s.cluster == c)].set_index("sid")
    for label, genes in lists.items():
        if label not in w or len(set(w[label])) < 2:
            continue
        n = [len(genes & set(b)) for b in M]
        j = np.argmax(n)
        y = (
            A[[j]]
            .join(w[[label]], how="inner")
            .apply(pd.to_numeric, errors="coerce")
            .dropna()
            .astype(float)
        )
        if len(y) < 6:
            continue
        rho, pv = stats.spearmanr(y[j], y[label])
        r.append(
            [
                p,
                c,
                label,
                len(scored),
                len(y),
                j,
                n[j],
                rho,
                pv,
                "|".join(sorted(genes & set(M[j]))),
            ]
        )
        if n[j] > 0:
            long.extend([[p, c, label, t, b, a] for t, a, b in y.itertuples()])
z = pd.DataFrame(r, columns="p lineage label cells donors factor overlap rho pval genes".split())
write(z, "spectra.tsv")
write(pd.DataFrame(long, columns="p lineage label sid score spectra".split()), "spectra_scores.tsv")
print(
    z[
        ((z.label == "T_IFN") & (z.lineage == "T"))
        | ((z.label == "M_IFN") & (z.lineage == "MonoMac"))
    ]
    .iloc[:, :8]
    .to_string(index=False)
)
v = []
for u in df(q / "qc_manifest.tsv").itertuples():
    fn = q / f"qc_{u.sid}.result.tsv"
    if not fn.exists():
        print("missing", fn)
        continue
    a = df(fn)
    v.append([u.p, u.sid, u.modality, len(a), a.flag.sum(), a.score.median(), a.threshold.iloc[0]])
v = pd.DataFrame(v, columns="p sid modality n flagged median threshold".split())
print(v.groupby("modality").sum(numeric_only=True))
write(v, "scrublet.tsv")
