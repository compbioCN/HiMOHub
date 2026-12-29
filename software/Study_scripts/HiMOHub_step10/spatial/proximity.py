from anatomy import *

z = load("renal_local")
z["t"] = z.type.eq("Myeloid")
parts = []
for _, v in z.groupby(["unit", "slide", "biopsy", "glom"]):
    v = v.copy()
    for label, idx in [("pos", v.t & v.C1Q.gt(0)), ("neg", v.t & v.C1Q.eq(0)), ("mnp", v.t)]:
        v[label] = (
            cKDTree(v.loc[idx, ["x", "y"]].values).query(v[["x", "y"]])[0] if idx.sum() else np.inf
        )
    parts.append(v)
z = pd.concat(parts)
z["dbin"] = np.digitize(z["pos"], [10, 20, 30, 50])
vals = z[(~z.t) & (z.group == "SLE")].copy()
genes = [
    "C1Q",
    "TIMP1",
    "FN1",
    "CD44",
    "C1QB",
    "C1QC",
    "TGFBI",
    "SOD2",
    "TYROBP",
    "FABP5",
    "CDKN1A",
]
save(vals.groupby(["unit", "type", "dbin"])[["umi"] + genes].sum().reset_index(), "within_glom")
vals["rad"] = np.digitize(vals.dist, [12, 18, 24, 32])
rows = []
ds = []
for target in ["Total", "Endothelial", "Mesangial", "Podocyte", "Parietal"]:
    q = vals if target == "Total" else vals[vals.type == target]
    for key in ["baseline", "matched", "density"]:
        a = q.copy()
        a["positive"] = a.neighbors_c1q.gt(0).astype(int)
        if key != "baseline":
            a = a[a.neighbors.gt(0)]
        layers = ["unit", "slide", "biopsy", "glom", "cell"]
        if key in ["matched", "density"]:
            layers += ["neighbors"]
        if key == "density":
            layers += ["rad"]
        b = a.groupby(layers + ["positive"])[["umi"] + genes].sum().unstack("positive").dropna()
        for k, v in b.groupby(level="unit"):
            if len(v) < 2:
                continue
            m = np.minimum(v["umi"][0], v["umi"][1]).to_numpy()
            if m.sum() < 200:
                continue
            pts = []
            for y in [0, 1]:
                counts = v[genes].xs(y, level=1, axis=1).values
                den = v["umi"][y].values[:, None]
                pts.append(np.sum(counts / den * m[:, None], axis=0))
            a, b0 = pts
            for ii, g in enumerate(genes):
                ds.append(
                    [
                        target,
                        key,
                        k,
                        g,
                        len(v),
                        m.sum(),
                        a[ii],
                        b0[ii],
                        1000 * (b0[ii] - a[ii]) / m.sum(),
                        np.log2((b0[ii] + 0.5) / (a[ii] + 0.5)),
                    ]
                )
D0 = pd.DataFrame(ds, columns="target model unit gene strata umi nneg npos diff logFC".split())
save(D0, "adjacent_donors")
for (target, model, g), v in D0.groupby(["target", "model", "gene"]):
    if len(v) < 6:
        continue
    a = v.logFC.to_numpy()
    delta = v["diff"].to_numpy()
    signs = 1 - 2 * ((np.arange(2 ** len(v))[:, None] >> np.arange(len(v))) & 1)
    means = (signs @ delta) / len(v)
    p = (abs(means) >= abs(delta.mean()) - 1e-8).mean()
    ci = st.ttest_1samp(delta, 0).confidence_interval()
    rows.append(
        [
            target,
            model,
            g,
            len(v),
            np.sum(delta > 0),
            delta.mean(),
            delta.std() / np.sqrt(len(v)),
            *ci,
            np.median(a),
            p,
        ]
    )
out = pd.DataFrame(rows, columns="target model gene n higher diff se lo hi log2median p".split())
out["q"] = bh(out.p)
save(out, "adjacent")
print(out[(out.gene == "C1Q") | (out.q < 0.10)].round(5).to_string(index=False))
r = []
for cutoff in [0, 10, 20, 30, 50]:
    keep = ~z.t & z.pos.ge(cutoff)
    f = z[keep].groupby(["unit", "group", "batch"])[["umi"] + genes].sum().reset_index()
    for g in genes:
        y = np.log2((f[g] + 0.5) * 1e5 / f.umi)
        X = sm.add_constant(
            pd.DataFrame({"status": f.group.eq("SLE").astype(int), "batch": f.batch})
        )
        fit = sm.OLS(y, X).fit(cov_type="HC3", use_t=True)
        r.append(
            [
                cutoff,
                g,
                len(y),
                sum(f.group == "SLE"),
                fit.params.status,
                *fit.conf_int().loc["status"],
                fit.pvalues.status,
            ]
        )
pd.DataFrame(r, columns="cutoff gene n ncase beta lo hi p".split()).to_csv(
    D / "away.tsv", sep="\t", index=False
)
print(load("away").query("gene=='C1Q'"))
