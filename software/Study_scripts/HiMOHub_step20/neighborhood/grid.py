from test import *

M = {
    "Myeloid": "LST1 CSF1R TYROBP AIF1 FCER1G",
    "T": "TRAC CD3D CD3E CD2",
    "Epithelial": "KRT8 KRT19 EPCAM KRT14 KRT5",
    "Fibroblast": "DCN COL1A2 PDGFRA",
}
G = {
    "S100": P["S100"],
    "C1Q": "C1QB C1QC",
    "CXCL": P["CXCL"],
    "IFN": "OAS3 ICAM1 IFIT1 IFIT3 OAS1",
    "ECM": "COL1A1 COL3A1 LUM",
    "Early": P["Early"],
    "Remodel": "MMP1 MMP9 MMP7",
}
GG = M | G
g = sum([v.split() for v in GG.values()], [])
assert len(g) == len(set(g))
save(
    pd.DataFrame([[k, x] for k, z in GG.items() for x in z.split()], columns=["module", "gene"]),
    "Grid_targets",
)


def analyze():
    rows = []
    scope = []
    for f in sorted((V / "intermediate").glob("*.npz")):
        o = dict(np.load(f))
        meta = {k: str(o[k]) for k in ["src", "study", "group", "dx", "donor", "sec"]}
        if meta["src"] not in ("Gland", "Skin I", "Skin II", "Lung", "Synovium"):
            continue
        xy = np.c_[o["col"], np.sqrt(3) * o["row"]] * 0.5
        t = cKDTree(xy)
        N = t.sparse_distance_matrix(t, 3.01, output_type="coo_matrix")
        a, b, v = N.row, N.col, N.data

        def data(mask):
            A = sp.csr_matrix((np.ones(mask.sum()), (a[mask], b[mask])), shape=(len(xy), len(xy)))
            um = A @ o["umi"]
            rich = A @ o["det"]
            ns = A.sum(1).A1
            count = A @ o["counts"][:, [list(o["genes"]).index(k) for k in g]]
            assert np.isfinite(count).all()
            zz = np.log1p(count * 10000 / np.maximum(um, 1)[:, None])
            X = pd.DataFrame(
                {k: zz[:, [g.index(h) for h in item.split()]].mean(1) for k, item in GG.items()}
            )
            return X, ns, np.c_[np.log(np.maximum(um, 1)), np.log(np.maximum(rich, 1)), ns]

        x, nx, mx = data(v == 0)
        y, ny, my = data((v > 0) & (v <= 1.01))
        z, nz, mz = data((v >= 2.5) & (v <= 3.01))
        sel = (ny >= 3) & (nz >= 4)
        if sel.sum() < 35:
            continue
        for key, h, den in [("Self", x, mx), ("First", y, my), ("Third", z, mz)]:
            ii = sel
            D1 = np.c_[np.ones(ii.sum()), mx[ii], x.loc[ii, list(M)]]
            D2 = np.c_[D1, den[ii], h.loc[ii, list(M)]] if key != "Self" else D1
            scores = fit(np.c_[x.loc[ii, list(G)], h.loc[ii, list(G)]], D2)
            for m in [k for k in ("S100", "C1Q", "CXCL", "Mono") if k in G]:
                xx = scores[:, list(G).index(m)]
                if (x.loc[ii, m] > 0).sum() < 5 or xx.std() < 0.01:
                    continue
                for n in ["IFN", "ECM", "Early", "Remodel"]:
                    yy = scores[:, len(G) + list(G).index(n)]
                    if (h.loc[ii, n] > 0).sum() < 5 or yy.std() < 0.01:
                        continue
                    val = np.mean(xx * yy)
                    rows.append(
                        dict(
                            **meta,
                            state=m,
                            program=n,
                            ring=key,
                            r=val,
                            fisher=np.arctanh(np.clip(val, -0.999999, 0.999999)),
                            n=ii.sum(),
                        )
                    )
        scope.append(dict(**meta, spots=len(xy), eligible=sel.sum()))
    a = pd.DataFrame(rows)
    sc = pd.DataFrame(scope)
    save(
        sc.groupby(["src", "study", "group"])
        .agg(
            samples=("donor", "nunique"),
            sections=("sec", "nunique"),
            spots=("spots", "sum"),
            eligible=("eligible", "sum"),
        )
        .reset_index(),
        "Grid_scope",
    )
    a.to_pickle(I / "grid.pkl")


def grid_tests():
    a = read("grid")
    ix = ["src", "study", "donor", "group", "state", "program"]
    b = a.groupby(ix + ["ring"]).fisher.mean().reset_index()
    b.to_pickle(I / "pooled.pkl")
    c = b[b.group.isin(["lesion", "disease"])]
    assert c[["src", "donor"]].drop_duplicates().donor.is_unique
    x = test(c, ["src", "ring", "state", "program"], "fisher", "Grid", True)
    print(
        x.query('ring=="First" and q<.05').sort_values("q").head(24).round(4).to_string(index=False)
    )
    y = test(c, ["ring", "state", "program"], "fisher", "Grid_combined", True)
    print(y.query('ring=="First"').sort_values("q").round(4).to_string(index=False))
    z = c.pivot(index=ix, columns="ring", values="fisher").reset_index()
    z["drop"] = z.First - z.Third
    d = test(z, ["state", "program"], "drop", "Grid_gradient")
    print(d[d.q < 0.05].round(5))
    p = (
        b[b.src.str.contains("Skin")]
        .pivot(index=[i for i in ix if i != "group"] + ["ring"], columns="group", values="fisher")
        .reset_index()
    )
    p["delta"] = p.lesion - p.reference
    t = test(p, ["ring", "state", "program"], "delta", "Skin_paired")
    print(t.query("q<.05"))


if __name__ == "__main__":
    analyze()
    grid_tests()
