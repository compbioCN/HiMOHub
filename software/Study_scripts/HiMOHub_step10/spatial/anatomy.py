from support import *
from scipy.spatial import cKDTree
import statsmodels.api as sm
from statsmodels.stats.multitest import multipletests
from scipy.stats import spearmanr


def bh(a):
    return np.array(st.false_discovery_control(np.nan_to_num(a, nan=1.0)))


def mix(v, k, group, genelist, unit="unit", denom="umi", case="SLE", B=3000, seed=971):
    idx = list(v[unit].unique())
    types = sorted(v[k].unique())
    rng = np.random.default_rng(seed)
    ag = v.groupby([unit, k])[[denom] + genelist].sum()
    cubes = ag.reindex(pd.MultiIndex.from_product([idx, types]), fill_value=0).values.reshape(
        len(idx), len(types), -1
    )
    wc = cubes[:, :, 0].astype(float)
    x = cubes[:, :, 1:].astype(float)
    raw = wc.sum(1)
    vmask = v.groupby(unit)[group].first().reindex(idx).values == case
    per = {}
    for j, sel in enumerate([~vmask, vmask]):
        n = sum(sel)
        wt = np.vstack((np.ones(n), rng.multinomial(n, np.ones(n) / n, B))) / n
        W = wt @ (wc / raw[:, None])[sel]
        rates = (
            np.einsum("ij,jkl->ikl", wt, (x / raw[:, None, None])[sel])
            * 1e6
            / np.maximum(W[:, :, None], 1e-30)
        )
        per[j] = [W, rates]
    (w0, r0), (w1, r1) = per[0], per[1]
    r1[w1 == 0] = r0[w1 == 0]
    r0[w0 == 0] = r1[w0 == 0]
    comp = (w1 - w0)[:, :, None] * (r1 + r0) / 2
    expr = (r1 - r0) * (w1 + w0)[:, :, None] / 2
    full = (w1[:, :, None] * r1 - w0[:, :, None] * r0).sum(1)
    assert np.allclose((comp + expr).sum(1), full)
    out = []
    for g, gn in enumerate(genelist):
        for c, y in (
            [
                ("Total", full[:, g]),
                ("Composition", comp[:, :, g].sum(1)),
                ("State", expr[:, :, g].sum(1)),
            ]
            + [(t + "_state", expr[:, j, g]) for j, t in enumerate(types)]
            + [(t + "_mix", comp[:, j, g]) for j, t in enumerate(types)]
        ):
            with np.errstate(invalid="ignore", divide="ignore"):
                s = np.divide(
                    y, full[:, g], out=np.full(len(y), np.nan), where=abs(full[:, g]) > 1e-9
                )
            out.append(
                [
                    gn,
                    c,
                    y[0],
                    *np.percentile(y[1:], [2.5, 97.5]),
                    s[0],
                    *np.nanpercentile(s[1:], [2.5, 97.5]),
                    int(vmask.sum()),
                    int((~vmask).sum()),
                ]
            )
    return pd.DataFrame(out, columns="gene term effect lo hi fraction flo fhi n1 n0".split())


def kidney():
    r = load("kidney_cross")
    subset = r[(r.fdr_DSP < 0.05) & (r.fdr_Xenium < 0.05) & (r.effect_DSP * r.effect_Xenium > 0)]
    assert len(r) == 355 and len(subset) == 21 and len(r.gene.unique()) == 355
    genes = subset.gene.tolist()
    c = pd.read_pickle(prev / "data/renal_cells.pkl.gz")
    F = load("renal_features").gene
    X = sparse.load_npz(prev / "data/renal_matrix.npz")
    assert np.all(X.sum(1).A1 == c.umi)
    c = c[c.region.isin(["Glom", "Peri"])].copy()
    c[genes] = X[c.index][:, pd.Index(F).get_indexer(genes)].toarray()
    c["C1Q"] = c.C1QB + c.C1QC
    genes.append("C1Q")
    glom = c[c.region == "Glom"].copy()
    glom["class"] = glom.type.where(glom.type != "Myeloid", glom.cell)
    glom["MNP"] = np.where(glom.type.eq("Myeloid"), "MNP", "Rest")
    glom["mac"] = np.where(
        glom.cell == "MAC", "MAC", np.where(glom.type == "Myeloid", "OtherMNP", "Rest")
    )
    dfs = []
    for status, v, k in [
        ("main", glom, "type"),
        ("sub", glom, "class"),
        ("low", glom[glom.batch.astype(int) == 0], "type"),
        ("binary", glom, "MNP"),
        ("mac", glom, "mac"),
    ]:
        z = mix(v, k, "group", genes)
        z["model"] = status
        dfs.append(z)
    save(pd.concat(dfs), "renal_decompose")
    for j, g in enumerate(genes):
        if g == "C1Q":
            continue
    s = []
    for key, sel in [("Glom", glom), ("Peri", c[c.region == "Peri"])]:
        for cat, cc in [
            ("MNP", sel[sel.type == "Myeloid"]),
            ("MAC", sel[sel.cell == "MAC"]),
            ("Mono", sel[sel.cell == "Mono"]),
            ("MDC", sel[sel.cell == "MDC"]),
            ("Rest", sel[sel.type != "Myeloid"]),
            ("Whole", sel),
        ]:
            agg = cc.groupby(["group", "unit", "batch"])[genes + ["umi"]].sum()
            agg["n"] = cc.groupby(["group", "unit", "batch"]).size()
            agg["detected"] = cc.C1Q.gt(0).groupby([cc.group, cc.unit, cc.batch]).mean()
            agg["mac"] = cc.cell.eq("MAC").groupby([cc.group, cc.unit, cc.batch]).mean()
            agg["mono"] = cc.cell.eq("Mono").groupby([cc.group, cc.unit, cc.batch]).mean()
            agg["mdc"] = cc.cell.eq("MDC").groupby([cc.group, cc.unit, cc.batch]).mean()
            agg = agg.reset_index()
            agg["region"] = key
            agg["cell"] = cat
            s.append(agg)
    t = pd.concat(s, ignore_index=True)
    save(t, "renal_units")
    hh = []
    for reg in ["Glom", "Peri", "Contrast"]:
        for lab in t.cell.unique():
            for minc in [5, 10, 20]:
                z = t[(t.cell == lab) & (t.n >= minc)].copy()
                z[genes] = np.log2((z[genes] + 0.5) * 1e5 / z.umi.values[:, None])
                z["mean_umi"] = np.log2(z.umi / z.n)
                if reg == "Contrast":
                    y = (
                        z.drop(columns=["cell"])
                        .set_index(["unit", "group", "batch", "region"])
                        .unstack()
                    )
                    y = (
                        (
                            y.xs("Glom", level="region", axis=1)
                            - y.xs("Peri", level="region", axis=1)
                        )
                        .dropna()
                        .reset_index()
                    )
                else:
                    y = z[z.region == reg]
                for design in ["batch", "mix", "depth", "batch0"]:
                    if design == "mix" and lab != "MNP":
                        continue
                    a = y[y.batch.astype(int) == 0] if design == "batch0" else y
                    case = a.group == "SLE"
                    n0, n1 = sum(~case), sum(case)
                    if min(n0, n1) < 3:
                        continue
                    dm = pd.DataFrame({"intercept": 1, "group": case.astype(float)})
                    if a.batch.nunique() > 1:
                        dm["batch"] = a.batch.astype(int)
                    if design == "mix":
                        dm[["mac", "mono", "mdc"]] = a[["mac", "mono", "mdc"]]
                    if design == "depth":
                        dm["mean_umi"] = a.mean_umi
                    if len(dm) < dm.shape[1] + 5:
                        continue
                    for g in genes + ["detected"]:
                        v = sm.OLS(a[g], dm).fit(cov_type="HC3", use_t=True)
                        hh.append(
                            [
                                reg,
                                lab,
                                design,
                                minc,
                                g,
                                n1,
                                n0,
                                v.params["group"],
                                *v.conf_int().loc["group"],
                                v.pvalues["group"],
                            ]
                        )
    u = pd.DataFrame(hh, columns="region cell model threshold gene n1 n0 beta lo hi p".split())
    u["q"] = u.groupby(["region", "cell", "model", "threshold"]).p.transform(bh)
    save(u, "renal_effects")
    print(
        u.query(
            "gene=='C1Q' and threshold==10 and region=='Glom' and (cell=='MNP' or model=='batch')"
        )
        .round(3)
        .to_string(index=False)
    )
    # fraction of C1Q by broad and fine cell type
    print(
        glom.groupby(["group", "type", "cell"])
        .C1Q.agg(["size", "sum"])
        .query("sum>40", engine="python")
        .to_string()
    )
    loc = []
    for (unit, grp, slide, bio, gg), a in glom.groupby(
        ["unit", "group", "slide", "biopsy", "glom"]
    ):
        if len(a) < 33:
            continue
        pts = a[["x", "y"]].to_numpy()
        dist, ix = cKDTree(pts).query(pts, 33)
        b = a.index.to_numpy()
        for K in [4, 8, 16]:
            if K != 8:
                continue
            d = a[
                [
                    "unit",
                    "group",
                    "slide",
                    "biopsy",
                    "glom",
                    "cell",
                    "type",
                    "x",
                    "y",
                    "umi",
                    "C1Q",
                    "batch",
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
            ].copy()
            kinds = a.type.to_numpy()
            d["neighbors"] = np.sum((kinds == "Myeloid")[ix[:, 1 : K + 1]], axis=1)
            d["neighbors_c1q"] = np.sum(
                ((kinds == "Myeloid") & (a.C1Q.to_numpy() > 0))[ix[:, 1 : K + 1]], axis=1
            )
            d["dist"] = dist[:, K]
            d["neigh"] = np.sum((kinds == "Myeloid")[ix[:, 1:17]], axis=1)
            loc.append(d[dist[:, 16] < 100])
    loc = pd.concat(loc)
    save(loc, "renal_local")


if __name__ == "__main__":
    kidney()
