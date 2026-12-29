"""Linked Crohn donors, independent IBDome participants, and longitudinal biopsy pairs."""

from groups import *
import sys

sys.path.insert(0, str(A / "discovery"))
from recovery import gut, read

sets = {
    **g,
    "Cytotoxic": G[U],
    "T lineage": G2["T lineage markers"],
    "Effector": G2["Effector genes"],
}


def score(x, ref=None):
    if ref is None:
        ref = x.index

    def standard(x):
        return (x - x.loc[ref].mean()) / x.loc[ref].std()

    x = standard(x.loc[:, x.loc[ref].std().gt(1e-6)])
    y = pd.DataFrame({k: x.reindex(columns=v).mean(1) for k, v in sets.items()})
    y = standard(y)
    y["Load"] = standard(y.IFN + y.S100)
    y["Balance"] = standard(y.IFN - y.S100)
    return y


def sumcorr(a, b, D=None):
    if D is None:
        D = np.ones((len(a), 1))
    Y = res(D, np.column_stack([a, b]))
    e = corr(*Y.T, len(Y) - np.linalg.matrix_rank(D) - 1)
    lb, ub = np.tanh(np.arctanh(e["r"]) + np.array([-1, 1]) * 1.96 / (e["df"] - 1) ** 0.5)
    return dict(n=len(a), **e, lo=lb, hi=ub)


def paired():
    m, x = load("cell")
    sel = m[m.p.str.startswith("0e5c75") & (m.dx == "02.01") & (m.dn >= 20) & (m.depth >= 10000)]
    assert set(sel.p) == {"0e5c75_blood", "0e5c75_ileum"}

    def pair(site, cl):
        h = sel[(sel.tissue == site) & (sel.cluster == cl)].copy()
        h["idx"] = h.index
        return h.set_index("donor", verify_integrity=True)

    tissues = ["blood", "ileum"]
    idx = pair("blood", "Total").index.intersection(pair("ileum", "Total").index)
    for site in tissues:
        for cl in ["T", "MonoMac"]:
            idx = idx.intersection(pair(site, cl).index)
    ag = []
    zs = []
    features = [
        "Cytotoxic",
        "T lineage",
        "Effector",
        "T fraction",
        "Myeloid fraction",
        "T cytotoxic",
        "T effector",
        "Myeloid load",
    ]
    for site in tissues:
        h, q, j = [pair(site, cl).loc[idx] for cl in ["Total", "T", "MonoMac"]]
        y, b, u = [score(x.loc[t.idx]).reset_index(drop=True) for t in [h, q, j]]
        y["T cytotoxic"] = b.Cytotoxic
        y["T effector"] = b.Effector
        y["Myeloid load"] = u.Load
        y["Myeloid fraction"] = (j.dn / j.n).values
        y["T fraction"] = (q.dn / q.n).values
        y["pair"] = np.arange(len(h)) + 1
        y["site"] = site
        zs.append(y)
        D = np.stack(
            [
                np.ones(len(h)),
                np.log(h.depth),
                np.log(h.n),
                h.inflammation.eq("inflamed"),
                h.age_num,
                h.sex.eq("female"),
            ],
            axis=1,
        )
        for v in features:
            for model, des in [("Unadjusted", None), ("Adjusted", D)]:
                ag.append(dict(site=site, feature=v, model=model, **sumcorr(y.Load, y[v], des)))
            if v not in ["Myeloid fraction", "T fraction"]:
                ag.append(
                    dict(
                        site=site,
                        feature=v,
                        model="Composition",
                        **sumcorr(y.Load, y[v], mat(y, ["Myeloid fraction", "T fraction"])),
                    )
                )
    a = tab("paired_cells", pd.concat(zs, ignore_index=True))
    ans = tab("cell_correlation", bh(pd.DataFrame(ag)))
    print(
        ans.query("model=='Unadjusted'")[["site", "feature", "r", "q"]]
        .round(4)
        .to_string(index=False)
    )
    # Studentized test for dependent correlations by paired delete-one jackknife.
    out = []

    def one(za, zb, feat):
        return np.corrcoef(zb.Load, zb[feat])[0, 1] - np.corrcoef(za.Load, za[feat])[0, 1]

    rng = np.random.default_rng(1968)
    for v in features:
        A0, B0 = zs
        dif = one(A0, B0, v)
        rr = np.array([one(A0.drop(ix), B0.drop(ix), v) for ix in A0.index])
        se = rr.std(ddof=1) * (len(rr) - 1) / np.sqrt(len(rr))
        p = 2 * st.t.sf(abs(dif / se), len(rr) - 1)
        ci = st.t.ppf(0.975, len(rr) - 1) * se
        out.append(dict(feature=v, n=len(rr), delta=dif, se=se, lo=dif - ci, hi=dif + ci, p=p))
    tab("paired_difference", bh(pd.DataFrame(out)))


def mucosa():
    x = pd.read_table(V / "mucosa_expression.tsv")
    m = pd.read_table(V / "mucosa_meta.tsv")
    ag = []
    rows = []
    for dx, h in m.groupby("dx"):
        y = score(x.loc[h.index])
        for model, j in [
            ("Clinical", []),
            ("Lineage", ["PTPRC", "CD68", "EPCAM"]),
            ("Histology", ["PTPRC", "CD68", "EPCAM", "pathology", "IPSS"]),
        ]:
            D = mat(h, ["age", "female", "ileal", "resected", "Berlin"] + j)
            for feat in ["Cytotoxic", "T lineage", "Effector"]:
                ag.append(dict(dx=dx, feature=feat, model=model, **sumcorr(y.Load, y[feat], D)))
            rows.append(
                pd.DataFrame(z(res(D, y.values)), columns=y.columns).assign(dx=dx, model=model)
            )
    tab("mucosa_participants", pd.concat(rows, ignore_index=True))
    tab("mucosa_correlation", bh(pd.DataFrame(ag)))


def treatment(dx):
    genes = sorted(set(sum(sets.values(), [])))
    gut.genes = {"all": genes}
    gut.sgn = {"all": 1}
    if dx in ["UC", "CD"]:
        a, b = {"UC": ["A16", "A15"], "CD": ["A258", "A259"]}[dx]
        X = gut.matrix(dx)
        pairs = (
            gut.members[gut.members.model.isin([a, b])]
            .pivot(index=["model", "pair"], columns="arm", values="sid")
            .reset_index()
        )
        pairs["active"] = pairs.model == a
    else:
        options = {
            "Sec": ["201827", "Secukinumab", "84"],
            "Ixe": ["178228", "Ixekizumab", "28"],
            "Bro": ["268958", "Brodalumab", "84"],
        }
        k, drug, t = options[dx]
        X = pd.read_table(
            A.parent / "program_families/clinical/data" / f"{k}_rank.tsv.gz", index_col=0
        ).T
        d = read(gut.D / "series_pairs.tsv")
        pairs = (
            d[
                d.series.isin(
                    [
                        "GSE" + k + "_" + treatment + "_" + t
                        for treatment in ([drug, "Placebo"] if dx == "Sec" else [drug])
                    ]
                )
            ]
            .copy()
            .rename(columns={"L0": "control", "Lt": "case"})
        )
        pairs["active"] = pairs.series.str.contains(drug)
    assert len(pairs) > 0 and pairs.control.is_unique and pairs.case.is_unique
    X = X.loc[:, X.columns.isin(genes)].copy()
    coverage = {k: len(set(g) & set(X.columns)) for k, g in sets.items()}
    Z = score(X, pairs.control)
    a = Z.loc[pairs.control].reset_index(drop=True)
    b = Z.loc[pairs.case].reset_index(drop=True)
    y = b - a
    y["active"] = pairs.active.values.astype(int)
    o = []
    for feat in ["Cytotoxic", "T lineage", "Effector"]:
        for model in ["Arm", "Baseline", "Active"]:
            keep = (y.active == 1) if model == "Active" else y.active.notna()
            d = (
                mat(y, ["active"])
                if model != "Baseline"
                else np.column_stack([mat(y, ["active"]), a.Load, a[feat]])
            )
            o.append(
                dict(
                    series=dx,
                    feature=feat,
                    model=model,
                    **sumcorr(y.Load[keep], y[feat][keep], d[keep]),
                )
            )
    return (
        o,
        pd.concat([a.add_prefix("pre_"), b.add_prefix("post_"), y], axis=1).assign(series=dx),
        dict(series=dx, **coverage),
    )


def clinical():
    rows = []
    pts = []
    gs = []
    for key in ["UC", "CD", "Ixe", "Sec", "Bro"]:
        d, p, k = treatment(key)
        rows += d
        pts.append(p)
        gs.append(k)
    tab("trial_coverage", gs)
    tab("trial_participants", pd.concat(pts, ignore_index=True))
    out = tab("trial_correlation", bh(pd.DataFrame(rows)))
    print(out.query("feature=='Cytotoxic'").round(5).to_string(index=False))


if __name__ == "__main__":
    paired()
    mucosa()
    clinical()
