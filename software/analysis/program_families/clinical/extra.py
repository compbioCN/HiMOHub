from common import *

z = rd("skin_screen")
ref = z.loc[(z.Nq < 0.05) & (z.N12 < 0), "gene"].tolist()
sigs = {
    k: g.gene.tolist()
    for k, g in rd("signature").groupby("program")
    if k in ["SK1", "SK2", "T_IFN", "M_IFN", "T_only", "M_only", "shared", "T_cycle"]
}
print("overlap SK1", len(set(ref) & set(sigs["SK1"])))
sigs["NL13"] = ref
sigs["SK17"] = [g for g in sigs["SK1"] if g not in ref]
p = pd.read_csv(root / "cohort_inventory/therapy/series_pairs.tsv", sep="\t")
scores = []
tests = []
for k in ["201827", "268958", "178228"]:
    x = pd.read_csv(out / f"{k}_rank.tsv.gz", sep="\t", index_col=0).T
    for h, g in p[p.series.str.startswith("GSE" + k)].groupby("series"):
        for label, genes in sigs.items():
            rs = x[x.columns.intersection(genes)].mean(1)
            if rs.isna().any():
                continue
            mat = pd.DataFrame({y: g[y].map(rs) for y in ["L0", "N0", "Lt", "Nt"]})
            mat = mat.assign(
                dL=mat.Lt - mat.L0,
                dN=mat.Nt - mat.N0,
                gap=mat.Lt - mat.Nt,
                vs_base=mat.Lt - mat.N0,
                series=h,
                score=label,
                person=g["pair"].map(lambda s: hashlib.sha256(s.encode()).hexdigest()[:12]),
                nGenes=len(x.columns.intersection(genes)),
            )
            scores.append(mat)
            for t in ["dL", "dN", "gap", "vs_base"]:
                y = mat[t].dropna()
                if len(y) < 3:
                    continue
                res = ss.ttest_1samp(y, 0)
                tests.append(
                    [h, label, t, len(y), y.mean(), *res.confidence_interval(), res.pvalue]
                )
save(pd.concat(scores), "cross_trial")
t = pd.DataFrame(tests, columns="series score contrast n mean lo hi p".split())
t["q"] = ss.false_discovery_control(t.p)
print(
    t.query('score in ["NL13","M_IFN"] and contrast in ["dL","gap"]')
    .round(3)
    .to_string(index=False)
)
save(t, "cross_test")
a = get("expansion")
e = a[a.cluster.isin(["T.05", "T.07", "T.10"])]
rows = []
for (vis, cl, score), b in e.groupby(["visit", "cluster", "panel"]):
    vals = b["diff"]
    res = ss.wilcoxon(vals, method="exact")
    rows.append([vis, cl, score, len(vals), sum(vals > 0), vals.mean(), vals.median(), res.pvalue])
s = pd.DataFrame(rows, columns="visit cluster score n positive mean median p".split())
s["q"] = ss.false_discovery_control(s.p)
print(s.round(3))
save(s, "clone_tests")
