from source import *

B = base / "program_discovery/evaluation/bulk"
plans = read(B / "contexts.tsv", dtype=str, keep_default_na=False)
meta = read(B / "model_units.tsv", dtype=str, keep_default_na=False)
from pairgenes import signature as gene_sets

fits = []
for s in plans.itertuples():
    file = B / "expr" / s.idx
    ids = pd.Index(file.with_suffix(".samples").read_text().splitlines())
    symbols = pd.Index(file.with_suffix(".genes").read_text().splitlines())
    assert ids.is_unique and symbols.is_unique
    expr = np.memmap(
        file.with_suffix(".f32"), dtype="<f4", mode="r", shape=(len(ids), len(symbols))
    )
    candidates = sorted(set.union(*map(set, gene_sets.values())) & set(symbols))
    m = meta[meta.idx == s.idx].copy()
    key = (
        "pair"
        if s.covariates == "pair"
        else "patient"
        if s.unit.endswith("aggregated")
        else "sample"
    )
    m["subject"] = m[key]
    K = ["arm", "subject"]
    u = m.drop_duplicates(K).set_index(K)
    sampleidx = ids.get_indexer(m["sample"])
    assert min(sampleidx) >= 0
    tiny = pd.DataFrame(
        expr[np.ix_(sampleidx, symbols.get_indexer(candidates))],
        index=pd.MultiIndex.from_frame(m[K]),
        columns=candidates,
        dtype=float,
    )
    a = tiny.groupby(level=[0, 1]).mean().reindex(u.index)
    std = a.std()
    a = (a - a.mean()).divide(std)
    a = a.loc[:, std.gt(1e-6) & np.isfinite(std)]
    assert len(u) == int(s.n0) + int(s.n1)
    g = np.array(u.index.get_level_values(0) == "case", int)
    assert g.sum() == int(s.n1)
    design = pd.DataFrame({"constant": np.ones(len(g)), "case": g})
    for term in s.covariates.split("+"):
        if term in ["none", "pair"]:
            continue
        raw = u[term].reset_index(drop=True)
        if term in ["age", "packyears"]:
            design[term] = raw.astype(float)
        else:
            design = design.join(pd.get_dummies(raw, drop_first=True, prefix=term))
    X = design.to_numpy(dtype="f8")

    # Exclude the twin-pair design. Other designs retain their source units.
    if s.covariates == "pair":
        continue
    ids0 = [k for k, v in gene_sets.items() if len(set(v) & set(a.columns)) >= 0.8 * len(v)]
    if len(ids0) < 2:
        continue
    scores = np.column_stack([a[a.columns.intersection(gene_sets[k])].mean(axis=1) for k in ids0])
    result = []
    dfs = []
    for case in [0, 1]:
        ix = g == case
        x = np.delete(X[ix], 1, axis=1)
        y = scores[ix]
        df = len(y) - np.linalg.matrix_rank(x) - 2
        if df < 5:
            break
        err = y - x @ np.linalg.lstsq(x, y, rcond=None)[0]
        err[:, err.std(axis=0) < 1e-8] = np.nan
        result.append(np.corrcoef(err.T))
        dfs.append(df)
    if len(result) < 2:
        continue
    for i, u0 in enumerate(ids0):
        for j in range(i + 1, len(ids0)):
            a0, b0 = result[0][i, j], result[1][i, j]
            if not np.isfinite([a0, b0]).all() or max(abs(a0), abs(b0)) >= 1:
                continue
            fits.append(
                [
                    s.idx,
                    s.project,
                    s.block,
                    s.assay,
                    s.disease_id,
                    s.compartment,
                    s.unit,
                    len(g),
                    sum(g == 0),
                    sum(g == 1),
                    u0,
                    ids0[j],
                    a0,
                    b0,
                    np.arctanh(b0) - np.arctanh(a0),
                    *dfs,
                ]
            )
f = pd.DataFrame(
    fits,
    columns="idx project block assay dx site unit n nref ncase f1 f2 ref case delta_z dfref dfcase".split(),
)
# One source, one vote. Do not choose study by effect or significance.
k = ["f1", "f2"]
z = f.sort_values(["n", "idx"], ascending=[False, True]).drop_duplicates(k + ["block"])
f["representative"] = f.index.isin(z.index)
save(f, "bulk_edges")
rows = []
for pair, w in z.groupby(k):
    if len(w) < 8:
        continue
    for group in ["ref", "case", "delta_z"]:
        rows.append(
            [
                *pair,
                group,
                w.dx.nunique(),
                w.site.nunique(),
                w.n.sum(),
                len(w),
                w[group].mean(),
                *st.t.interval(0.95, len(w) - 1, loc=w[group].mean(), scale=st.sem(w[group])),
                st.wilcoxon(w[group], method="auto").pvalue,
            ]
        )
u = pd.DataFrame(rows, columns="f1 f2 group dx site units n estimate lo hi p".split())
u["q"] = u.groupby("group").p.transform(lambda p: st.false_discovery_control(p))
print("independent sources", z.block.nunique(), len(u), z.dx.nunique(), z.site.nunique())
print(u.query("q<0.05").groupby("group").size())
print(u.query('group=="delta_z"').nsmallest(12, "p").to_string(index=False))
save(u, "coordination")

w = load("edge_tests")
v = u.pivot(index=k, columns="group", values=["p", "estimate", "dx", "site", "units", "n"]).dropna()
v.columns = ["_".join(j) for j in v.columns]
x = (
    w.query("group in ('Gland','lesion','reference')")
    .drop(columns="q")
    .rename(columns={"p": "p_adjacency"})
    .merge(v.reset_index(), on=k, validate="many_to_one")
)
# Joint null: at least one arm has zero correlation. Require the same observed direction throughout.
sign = np.sign(x[["r", "estimate_ref", "estimate_case"]])
x["p"] = (
    x[["p_adjacency", "p_case", "p_ref"]]
    .max(axis=1)
    .where(sign.abs().sum(axis=1).eq(3) & sign.sum(axis=1).abs().eq(3), 1.0)
)
x = bh(x)
save(x, "joint_edges")
m = read(base / "program_families/portal/derived/family_scores.tsv")
m = m[m.signature.isin(gene_sets)]
save(m, "edge_profiles")
print("joint edges", len(x))
print(x.query("q<.05").sort_values("p").to_string(index=False))
print(
    m[m.signature.isin(["PF014", "PF019", "PF048", "PF007", "PF026"])]
    .sort_values("mean_score", ascending=False)
    .groupby("signature")
    .head(2)
    .to_string(index=False)
)
