from support import *
import subprocess
import statsmodels.api as sm

matched = load("gingiva_matched")
markers = ["JCHAIN", "CD38", "SDC1", "PRDM1", "XBP1"]
subprocess.run(
    [
        "Rscript",
        "--vanilla",
        "-e",
        """
x=readRDS("../../discovery_cohort/results/PD_RNA/normalized.rds")
g=read.delim("data/gingiva_matched.tsv")
s=intersect(unique(c(g$gene,"JCHAIN","CD38","SDC1","PRDM1","XBP1")),x$symbol)
y=x$expression[match(s,x$symbol),]
stopifnot(!anyDuplicated(s))
write.table(data.frame(gene=s,y),file="data/oral_paired_rna.tsv",sep="\\t",quote=FALSE,row.names=FALSE)
""",
    ],
    cwd=H,
    check=True,
)
y = load("oral_paired_rna").set_index("gene")
src = paths().query('name=="GSE173081_series_matrix.txt.gz"').iloc[0]
probes = set(matched.probe)
with gzip.open(src.path, "rt") as f:
    for l in f:
        if l.startswith("!series_matrix_table_begin"):
            break
    h = next(f)
    text0 = [h]
    for l in f:
        if l.split("\t", 1)[0].strip('"') in probes:
            text0.append(l)
z = read(io.StringIO("".join(text0)), index_col=0)
save(z.reset_index(), "oral_paired_cpg")
m = read(P / "source_registry/tables/oral_assay_links.tsv")
p = read(P / "discovery_cohort/design/samples.tsv").query('job=="PD_RNA"')
m = m.merge(p, left_on=["rna_gsm", "batch"], right_on=["sample_id", "batch"], validate="1:1")
assert len(m) == 36 and len(z) == len(probes)
x = sm.add_constant(
    pd.get_dummies(m[["arm", "age", "batch", "sex"]], drop_first=True).astype(float).to_numpy()
)
assert x.shape == (36, 6)
use = [v for v in markers if v in y.index]
print(use)
module = st.zscore(y.loc[use, m.rna_gsm].values, axis=1).mean(0)
rows = []
results = []
for a in matched.itertuples():
    vals = np.column_stack([z.loc[a.probe, m.methyl_gsm], y.loc[a.gene, m.rna_gsm]])
    for model, v in [("base", x), ("proxy", np.column_stack([x, module]))]:
        df = len(m) - v.shape[1] - 1
        A, B = (vals - v @ np.linalg.lstsq(v, vals, rcond=None)[0]).T
        r = np.corrcoef(A, B)[0, 1]
        if model == "base":
            assert np.isclose(r, a.partial_r), [r, a.partial_r]
        pval = 2 * st.t.sf(abs(r) * np.sqrt(df / (1 - r**2)), df)
        ci = np.tanh(np.arctanh(r) + np.array([-1, 1]) * 1.959964 / np.sqrt(df - 1))
        results.append([a.probe, a.gene, model, r, *ci, pval])
        rows.append(
            pd.DataFrame(
                dict(
                    probe=a.probe,
                    gene=a.gene,
                    model=model,
                    specimen=range(1, 37),
                    arm=m.arm,
                    cpg=A,
                    rna=B,
                    proxy=module,
                )
            )
        )
res = pd.DataFrame(results, columns="probe gene model partial_r lo hi p".split())
res["q_subset"] = res.groupby("model").p.transform(st.false_discovery_control)
print(res.query("gene=='MZB1'"))
save(pd.concat(rows), "paired_residuals")
save(res, "paired_partial")
