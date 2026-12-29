from common import *
from scipy.spatial import cKDTree

V = R / "regulatory_evidence/spatial"


def colon():
    f = pd.read_pickle(W / "regions/private/manifest.pkl")
    keep = f.loc[f.projects.eq("GEO/GSE234713") & f.name.str.contains("_exprMat")]
    t = []
    scope = []
    maps = []
    for r in keep.itertuples():
        code = r.name.split("_exprMat")[0].split("_", 1)[1]
        v = pd.read_pickle(V / "cosmx" / (code + ".pkl"))
        use = [
            "KRT7",
            "S100P",
            "LCN2",
            "S100A8",
            "S100A9",
            "IL1B",
            "C1QA",
            "C1QB",
            "IGHG1",
            "IGHG2",
            "ICAM1",
            "VCAM1",
            "ACKR1",
            "CXCL10",
        ]
        a = pd.read_csv(r.path, usecols=use + ["fov", "cell_ID"], dtype="int32")
        x = v[["fov", "cell_ID"]].merge(a[a.cell_ID > 0], on=["fov", "cell_ID"], validate="1:1")
        assert len(x) == len(v)
        for j in set(use) & set(v):
            np.testing.assert_array_equal(v[j].to_numpy(), x[j].to_numpy())
        lab = v.SingleR2.fillna("")
        typ = v.subset.fillna("")
        depth = v.n.to_numpy()
        xy = v[["CenterX_local_px", "CenterY_local_px"]].values
        ty = pd.DataFrame(
            {
                "Endothelium": lab.eq("Endothelium"),
                "Plasma": lab.str.startswith("PC "),
                "T cells": typ.eq("tcells") & ~lab.isin(["NK", "ILC4"]),
                "Myeloid": lab.isin(
                    [
                        "M0",
                        "M1",
                        "M2",
                        "Inflammatory monocytes",
                        "Macrophage NRG1",
                        "Cycling myeloid",
                    ]
                ),
                "Fibroblast": lab.isin(
                    [
                        "S1",
                        "S3",
                        "S2a",
                        "S2b",
                        "Myofibroblasts",
                        "FRCs",
                        "Inflammatory fibroblasts",
                        "Fibroblasts",
                    ]
                ),
                "Inflamed fibroblasts": lab.eq("Inflammatory fibroblasts"),
                "Neutrophils": lab.isin(["N1", "N2", "N3"]),
            }
        )
        for k, par, gs in [
            ("Adhesion", "Endothelium", ["ICAM1", "VCAM1"]),
            ("Venous", "Endothelium", ["ACKR1"]),
            ("IgG", "Plasma", ["IGHG1", "IGHG2"]),
            ("C1Q", "Myeloid", ["C1QA", "C1QB"]),
            ("IL1B", "Myeloid", ["IL1B"]),
        ]:
            ty[k] = ty[par] & x[gs].sum(1).gt(0)
        ty["CXCL10"] = x.CXCL10.gt(0)
        epi = np.flatnonzero((typ == "epi") & (depth > 0))
        NN = np.empty((len(epi), 60), dtype=int)
        dist = np.zeros((len(epi), 60))
        for u, ii in v.groupby("fov").indices.items():
            ix = ii[depth[ii] > 0]
            j = np.flatnonzero(v.fov.to_numpy()[epi] == u)
            if not len(j) or len(ix) < 61:
                continue
            d, q = cKDTree(xy[ix]).query(xy[epi[j]], 61)
            z = ix[q]
            yes = z != epi[j, None]
            yes[:, 60] = ~yes[:, :60].all(1)
            NN[j] = z[yes].reshape(-1, 60)
            dist[j] = d[yes].reshape(-1, 60)
        norm = dist[:, 23] / np.maximum(
            1.0e-10,
            pd.Series(dist[:, 23]).groupby(v.fov.to_numpy()[epi]).transform("median").values,
        )
        ok = (dist[:, 11] > 0) & (norm <= 1.5)
        epi = epi[ok]
        n = NN[ok]
        dist = dist[ok]
        assert (n != epi[:, None]).all() and (depth[n] > 0).all()
        near = ty.to_numpy(dtype=float)[n[:, :24]].mean(1)
        outer = ty.to_numpy(dtype=float)[n[:, 36:60]].mean(1)
        grp = "Reference" if code.startswith("HC") else "IBD"
        dx = code.split("_")[0]
        ct = x[["S100A8", "S100A9", "LCN2", "S100P", "KRT7"]].iloc[epi].copy()
        ct["S100 pair"] = ct.S100A8 + ct.S100A9
        ct["Defense subset"] = ct["S100 pair"] + ct.LCN2
        ct = ct[["KRT7", "S100P", "LCN2", "S100 pair", "Defense subset"]]
        maps.append((code, xy, ty, ct, v.fov))
        scope.append(
            dict(
                study="GSE234713",
                dx=dx,
                group=grp,
                tag=code,
                cells=len(v),
                epi=len(epi),
                **ct.gt(0).sum().to_dict(),
            )
        )
        nuisance = np.c_[
            np.log(depth[epi]),
            np.log(np.maximum(1, v.Area.to_numpy()[epi])),
            np.log(dist[:, 23]),
            pd.get_dummies(v.fov.iloc[epi], dtype=float),
        ]
        for model, p in [
            ("Field", nuisance),
            ("Subtype", np.c_[nuisance, pd.get_dummies(lab.iloc[epi], dtype=float)]),
        ]:
            p = np.array(p, dtype=float)
            dat = np.c_[ct.to_numpy() > 0, near * 100, outer * 100]
            res = dat - p @ np.linalg.lstsq(p, dat, rcond=None)[0]
            for j, marker in enumerate(ct):
                if min(ct[marker].gt(0).sum(), ct[marker].eq(0).sum()) < 20:
                    continue
                q = res[:, j]
                co = q @ res[:, len(ct.columns) :] / np.sum(q * q)
                for k, partner in enumerate(ty):
                    if ty[partner].sum() < 20:
                        continue
                    t.append(
                        dict(
                            study="GSE234713",
                            dx=dx,
                            group=grp,
                            tag=code,
                            center=marker,
                            partner=partner,
                            model=model,
                            Near=co[k],
                            Outer=co[k + len(ty.columns)],
                            Local=co[k] - co[k + len(ty.columns)],
                        )
                    )
    pd.to_pickle(maps, Q / "colon_maps.pkl")
    pd.DataFrame(scope).to_pickle(Q / "colon_scope.pkl")
    pd.DataFrame(t).to_pickle(Q / "colon_pairs.pkl")


def test():
    x = pd.read_pickle(Q / "colon_pairs.pkl")
    a = x[x.group == "IBD"]
    rows = []
    for (m, k, p), v in a.groupby(["model", "center", "partner"]):
        if len(v) < 5:
            continue
        for b in ["Near", "Outer", "Local"]:
            rows.append(
                dict(
                    study="GSE234713",
                    group="IBD",
                    center=k,
                    model=m,
                    partner=p,
                    band=b,
                    **summary(v[b]),
                )
            )
    z = write(rows, "colon", ["model", "center", "band"])
    print(pd.read_pickle(Q / "colon_scope.pkl"))
    print(z.sort_values("p").round(4).head(22).to_string(index=False))


if __name__ == "__main__":
    colon()
    test()
