"""Targeted cell-resolution replication within annotated CosMx fields from GSE234713."""

from grid import *
from itertools import combinations
from scipy.spatial import cKDTree

C = D / "cosmx"
L = ["MonoMac", "T", "B", "Epithelial", "Fibroblast", "Endothelial"]
short = ["MNP", "T", "B", "Epi", "Fib", "Endo"]
programs = ["PF004", "PF001", "PF011", "PF021", "PF014", "PF002", "PF019"]


def identify(z):
    n = z.SingleR2
    raw = np.select(
        [
            n.isin(
                ["M0", "M1", "M2", "Inflammatory monocytes", "Macrophage NRG1", "Cycling myeloid"]
            ),
            n.isin(
                [
                    "CD8",
                    "CD4",
                    "Tregs",
                    "MAIT",
                    "T cells CCL20",
                    "gd IEL",
                    "Cycling T cells",
                    "MT T cells",
                    "Ribhi T cells",
                ]
            ),
            n.isin(["B cell", "Memory B cell", "Naïve B cell", "GC B cell"]),
            z.subset.eq("epi"),
            n.isin(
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
            n.eq("Endothelium"),
        ],
        np.arange(len(L)),
        default=-1,
    )
    return raw


def run():
    allrows = []
    scope = []
    distrows = []
    regions = []
    best = 0
    for file in sorted(C.glob("*.pkl")):
        z = pd.read_pickle(file)
        z["type"] = identify(z)
        gsets = [[k for k in G[p] if k in z] for p in programs]
        sigs = [s for y in gsets for s in (y[::2], y[1::2])]
        sigs.extend(
            [
                [g for g in gsets[2] if g not in G["PF001"]],
                [g for g in gsets[1] if g not in G["PF011"]],
            ]
        )
        S = np.column_stack(
            [np.log1p(z[s].values * 1.0e4 / z.n.values[:, None]).mean(1) for s in sigs]
        )
        pos = z[["CenterX_local_px", "CenterY_local_px"]].values
        graph = []
        far = []
        for fov, ix in z.groupby("fov").indices.items():
            if len(ix) < 10:
                continue
            dist, ind = cKDTree(pos[ix]).query(pos[ix], k=41)
            i = np.repeat(ix, 9)
            j = ix[ind[:, :9].flatten()]
            mask = (i != j) & (dist[:, :9].flatten() > 0)
            far.append(np.c_[np.repeat(ix, 8), ix[ind[:, 33:41].flatten()]])
            graph.append(np.c_[i[mask], j[mask]])
        edges = np.unique(np.sort(np.concatenate(graph), axis=1), axis=0)
        types = z.type.values
        a = edges[:, 0]
        b = edges[:, 1]
        sel = (types[a] != types[b]) & (types[a] >= 0) & (types[b] >= 0)
        a, b = a[sel], b[sel]
        sw = types[a] > types[b]
        a, b = np.where(sw, b, a), np.where(sw, a, b)
        assert np.all(z.fov.values[a] == z.fov.values[b])
        scope.append(
            [file.stem, z.fov.nunique(), len(z), len(a)]
            + [(types == i).sum() for i in range(len(L))]
        )
        for mode in ["Local", "Global"]:
            Y = S.copy()
            for lineage in np.unique(types):
                ix = np.flatnonzero(types == lineage)
                if lineage < 0 or not len(ix):
                    continue
                u = z.loc[ix]
                K = np.c_[
                    np.ones(len(ix)),
                    np.log(u.n.values),
                    np.log(u.Area.values),
                    pd.get_dummies(u.SingleR2, drop_first=True, dtype=float).values,
                ]
                if mode == "Local":
                    K = np.c_[K, pd.get_dummies(u.fov, drop_first=True, dtype=float).values]
                Y[ix] -= K @ (np.linalg.pinv(K) @ S[ix])
            if mode == "Local":
                score = z[["fov", "type", "CenterX_local_px", "CenterY_local_px"]].copy()
                for j, p in enumerate(programs):
                    score[labels[p]] = Y[:, j * 2 : (j + 1) * 2].mean(1)
                score.to_csv(
                    C / (file.stem + ".tsv.gz"), index=False, sep="\t", float_format="%.6g"
                )
            if mode == "Local":
                edges2 = np.unique(np.sort(np.concatenate(far), axis=1), axis=0)
                ai, bi = edges2.T
                swap = types[ai] > types[bi]
                ai, bi = np.where(swap, bi, ai), np.where(swap, ai, bi)
            for j, k in combinations(range(len(L)), 2):
                keep = (types[a] == j) & (types[b] == k)
                aa = a[keep]
                bb = b[keep]
                if min(len(np.unique(aa)), len(np.unique(bb))) < 20 or len(aa) < 50:
                    continue
                x = scale(Y[aa])
                y = scale(Y[bb])
                U = (x[:, 0::2] * y[:, 1::2] + x[:, 1::2] * y[:, 0::2]).mean(0) / 2.0
                source = short[j] + "–" + short[k]
                for idx in range(5):
                    allrows.append(
                        [file.stem, mode, len(aa), source, labels[programs[idx]], U[idx]]
                    )
                if mode == "Local":
                    use = (types[ai] == j) & (types[bi] == k)
                    xf = scale(Y[ai[use]])
                    yf = scale(Y[bi[use]])
                    W = (xf[:, 0::2] * yf[:, 1::2] + xf[:, 1::2] * yf[:, 0::2]).mean(0) / 2.0
                    for idx in range(5):
                        distrows.append(
                            [
                                file.stem,
                                source,
                                labels[programs[idx]],
                                len(aa),
                                use.sum(),
                                U[idx],
                                W[idx],
                                U[idx] - W[idx],
                            ]
                        )
                if source == "Epi–Fib":
                    allrows.append(
                        [
                            file.stem,
                            mode,
                            len(aa),
                            source,
                            "Secretion + Matrix",
                            np.corrcoef(Y[aa, 10:12].mean(1), Y[bb, 12:14].mean(1))[0, 1],
                        ]
                    )
                if source in ["MNP–Epi", "MNP–Fib"]:
                    rr = np.corrcoef(Y[aa, 14], Y[bb, 15])[0, 1]
                    allrows.append([file.stem, mode, len(aa), source, "Early + S100", rr])
                if mode == "Local" and source == "MNP–T":
                    for h, members in z.groupby("fov").indices.items():
                        keep = z.fov.values[aa] == h
                        if keep.sum() < 15:
                            continue
                        regions.append([file.stem, h, len(members), keep.sum()])
                        # Select field by contrast-independent number of eligible heterotypic edges
                        if keep.sum() > best:
                            best = keep.sum()
                            mapdata = pd.DataFrame(
                                dict(
                                    x=pos[members, 0],
                                    y=pos[members, 1],
                                    lineage=types[members],
                                    odd=Y[members, 2],
                                    even=Y[members, 3],
                                )
                            )
                            table(mapdata, "Field")
                            numbering = np.full(len(z), -1)
                            numbering[members] = np.arange(len(members))
                            ed = pd.DataFrame(dict(i=numbering[aa[keep]], j=numbering[bb[keep]]))
                            assert ed.min().min() >= 0
                            table(ed, "Edges")
        print(scope[-1], flush=True)
    dd = pd.DataFrame(distrows, columns="specimen pair program m1 m2 near far diff".split())
    table(dd, "nearby")
    tt = pd.DataFrame(
        [
            dict(pair=k, program=p, **summary(w["diff"]))
            for (k, p), w in dd.groupby(["pair", "program"])
        ]
    )
    tt["q"] = st.false_discovery_control(tt.p)
    table(tt, "ColonRadius")
    table(pd.DataFrame(regions, columns="specimen fov cells edges".split()), "region")
    z = pd.DataFrame(allrows, columns="specimen mode edges pair program r".split())
    table(z, "cosmx_pairs")
    scope = pd.DataFrame(scope, columns=["specimen", "fov", "cells", "edges"] + short)
    table(scope, "cosmx_scope")
    table(
        scope.drop(columns="specimen")
        .groupby(scope.specimen.str[:2])
        .sum()
        .reset_index(names="condition"),
        "ColonScope",
    )
    rows = []
    for (mode, pair, program), u in z.groupby(["mode", "pair", "program"]):
        a = summary(u.r)
        if a:
            rows.append(dict(mode=mode, pair=pair, program=program, edges=u.edges.sum(), **a))
    y = pd.DataFrame(rows)
    y["q"] = y.groupby("mode").p.transform(st.false_discovery_control)
    y["qs"] = y.groupby("mode").signed.transform(st.false_discovery_control)
    table(y, "ColonTests")
    print(y.query('mode=="Local"').sort_values("q").head(18).round(5).to_string(index=False))
    table(
        pd.DataFrame(
            [[labels[p], i + 1, g] for p, gs in zip(programs, gsets) for i, g in enumerate(gs)],
            columns=["program", "rank_measured", "gene"],
        ),
        "ColonGenes",
    )


if __name__ == "__main__":
    run()
