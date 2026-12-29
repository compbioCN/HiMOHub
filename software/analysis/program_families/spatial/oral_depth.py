from anatomy import *

v = load("oral_selected")
u = load("gingiva_mapped")
fits = []
brackets = []
for g, lin in [("MZB1", "Plasma"), ("CLU", "Endothelial")]:
    q = u[u.lineage == lin].copy()
    q = q[(q.n >= 20) & (q.total >= 1e4)]
    q["depth"] = q.total / q.n
    bins = [0, 1000, 2000, 4000, 8000, 16000, np.inf]
    s = v[v.lineage == lin]
    print(lin, len(s), s.label.value_counts().head())
    for lab in ["All", "Concordant"]:
        a = (
            s
            if lab == "All"
            else s[
                s.label.str.contains(
                    "plasma cell" if lin == "Plasma" else "endothelial cell",
                    case=False,
                    regex=False,
                )
            ]
        )
        for low, high in zip(bins[:-1], bins[1:]):
            w = (
                a[(a.total >= low) & (a.total < high)]
                .groupby(["donor", "arm"])[[g, "total", "n"]]
                .sum()
                .reset_index()
            )
            for i, r in w.iterrows():
                brackets.append(
                    [
                        lin,
                        g,
                        lab,
                        low,
                        high,
                        r.donor,
                        r.arm,
                        r.n,
                        r.total,
                        r[g],
                        np.log2(1 + r[g] * 1e6 / r.total),
                    ]
                )
    for run in ["Raw", "Depth", "Batch", "Both"]:
        X = sm.add_constant(q.arm.eq("case").astype(float))
        if run in ["Depth", "Both"]:
            X["depth"] = np.log2(q.depth)
        if run in ["Batch", "Both"]:
            X["batch"] = q.batch.eq("Williams").astype(float)
        out = sm.OLS(np.log2(1 + q[g] * 1e6 / q.total), X).fit(cov_type="HC3", use_t=True)
        fits.append(
            [lin, g, run, len(q), out.params.arm, *out.conf_int().loc["arm"], out.pvalues.arm]
        )
w = pd.DataFrame(
    brackets,
    columns=[
        "lineage",
        "gene",
        "label",
        "low",
        "high",
        "donor",
        "arm",
        "n",
        "total",
        "target",
        "rate",
    ],
)
save(w, "oral_strata")
print(w.query('gene=="MZB1" and n>=10').groupby(["label", "low", "arm"]).rate.agg(["size", "mean"]))
z = pd.DataFrame(fits, columns=["lineage", "gene", "model", "n", "effect", "lo", "hi", "p"])
print(z.to_string(index=False))
save(z, "depth_effects")
u = load("oral_selected").query("lineage=='Endothelial'")
ans = []
dat = []
for f in ["label", "subtype"]:
    for name, v in u.groupby(f):
        if f == "label" and "endothelial cell" not in name:
            continue
        t = v.groupby(["donor", "batch", "arm"])[["n", "CLU", "total"]].sum().reset_index()
        t = t[(t.n >= 20) & (t.total >= 10000)].copy()
        n1 = sum(t.arm == "case")
        n0 = len(t) - n1
        if min(n1, n0) < 3 or len(t) < 9:
            continue
        t["expr"] = np.log2(1 + 1e6 * t.CLU / t.total)
        t["type"] = f
        t["name"] = name
        dat.append(t)
        for k in ["Raw", "Depth", "Williams"]:
            if k == "Williams":
                t = t[t.batch == "Williams"]
                n1 = sum(t.arm == "case")
                n0 = len(t) - n1
                if min(n1, n0) < 3 or len(t) < 9:
                    continue
            X = sm.add_constant(t.arm.eq("case").astype(float))
            if k != "Raw":
                X["depth"] = np.log2(t.total / t.n)

            if (
                np.linalg.matrix_rank(X) != len(X.columns)
                or (np.linalg.qr(X)[0] ** 2).sum(1).max() > 0.9999
            ):
                continue
            r = sm.OLS(t.expr, X).fit(cov_type="HC3", use_t=True)
            ans.append([f, name, k, n0, n1, r.params.arm, *r.conf_int().loc["arm"], r.pvalues.arm])
out = pd.DataFrame(ans, columns="type name model n0 n1 effect lo hi p".split())
out["q"] = out.groupby("model").p.transform(bh)
save(out, "clu_endothelial")
save(pd.concat(dat), "clu_donors")
print(out.query("model=='Williams'").round(4).to_string(index=False))
from itertools import combinations

ana = pd.concat(dat).query("type=='subtype'")
ana = ana.assign(marker=ana.name.str.split("+").str[0], depth=np.log2(ana.total / ana.n))
save(ana, "vascular")
tst = []
for f, g in combinations(["GJA5", "ACKR1", "CA4"], 2):
    tt = (
        ana[ana.marker.isin([f, g])]
        .pivot(index=["arm", "donor", "batch"], columns="marker", values=["expr", "depth"])
        .dropna()
    )
    t = (tt.xs(f, level=1, axis=1) - tt.xs(g, level=1, axis=1)).reset_index()
    for subset in ["full", "Williams"]:
        a = t if subset == "full" else t[t.batch == "Williams"]
        n1 = sum(a.arm == "case")
        if min(n1, len(a) - n1) < 3:
            continue
        X = sm.add_constant(a.arm.eq("case").astype(float))
        X["depth"] = a.depth
        if a.batch.nunique() > 1:
            X["batch"] = a.batch.eq("Williams").astype(float)
        if (np.linalg.qr(X)[0] ** 2).sum(1).max() > 0.9999:
            continue
        r = sm.OLS(a.expr, X).fit(cov_type="HC3", use_t=True)
        tst.append(
            [subset, f, g, len(a) - n1, n1, r.params.arm, *r.conf_int().loc["arm"], r.pvalues.arm]
        )
contrast = pd.DataFrame(tst, columns="scope cell1 cell2 n0 n1 effect lo hi p".split())
if len(contrast):
    contrast["q"] = bh(contrast.p)
    save(contrast, "vascular_delta")
    print(contrast.round(3).to_string(index=False))
