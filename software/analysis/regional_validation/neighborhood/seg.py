from features import *
from scipy.spatial import cKDTree
from scipy import stats


def inputs():
    for f in sorted((V / "cosmx").glob("*.pkl")):
        z = pd.read_pickle(f)
        n = z.SingleR2
        c = np.select(
            [
                n.isin(
                    [
                        "M0",
                        "M1",
                        "M2",
                        "Inflammatory monocytes",
                        "Macrophage NRG1",
                        "Cycling myeloid",
                    ]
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
            ],
            np.arange(4),
            default=-1,
        )
        yield (
            "Colon",
            f.stem,
            f.stem.split("_")[0],
            z.fov.values,
            n.values,
            z[["CenterX_local_px", "CenterY_local_px"]].values,
            c,
            z.n.values,
            np.load(I / ("count" + f.stem + ".npy")),
        )
    allz = pd.read_pickle(K / "renal_cells.pkl.gz")
    qc = pd.read_table(R / "assay_comparisons/spatial/renal_key_qc.tsv")
    omit = set(qc.loc[qc.participant_labels > 1, "unit"])
    X = np.load(I / "renal.npy", mmap_mode="r")
    assert all(np.array_equal(X[:, genes.index(g)], allz[g]) for g in ["C1QB", "C1QC"])
    for unit, ix in allz.groupby("unit").indices.items():
        if unit in omit:
            continue
        z = allz.iloc[ix]
        assert z.slide.nunique() == 1
        c = np.select(
            [z.type.eq("Myeloid"), z.cell.eq("T"), z.type.eq("Tubular"), z.cell.eq("FIB")],
            np.arange(4),
            default=-1,
        )
        yield (
            "Kidney",
            unit,
            {"SLE": "LN", "Cntrl": "Ctrl"}[z.group.iloc[0]],
            z.biopsy.values,
            z.cell.values,
            z[["x", "y"]].values,
            c,
            z.umi.values,
            X[ix],
        )


def z(x):
    a = x - x.mean(0)
    s = a.std(0)
    return np.divide(a, s, out=np.zeros_like(a), where=s > 1e-8)


def fit(y, d):
    a = y - d @ np.linalg.lstsq(d, y, rcond=None)[0]
    return z(a)


def dummy(x):
    return pd.get_dummies(x, dtype=float, drop_first=True).values


L = ["Myeloid", "T", "Epithelial", "Fibroblast"]
S = [
    ["S100", "C1Q", "CXCL", "Inflammatory", "IFN"],
    ["Cytotoxic", "Tsignal", "IFN"],
    ["Early", "IFN", "CXCL", "Remodel", "Cycle"],
    ["Early", "IFN", "CXCL", "ECM", "Homing", "Remodel", "Contract"],
]


def analysis():
    roles = []
    events = []
    couple = []
    sc = []
    maps = []
    subs = []
    for org, unit, dx, field, subtype, xy, c, depth, X in inputs():
        info = dict(organ=org, unit=unit, dx=dx)
        vals = np.log1p(10000.0 * X / depth[:, None])
        y = np.column_stack(
            [vals[:, [genes.index(g) for g in v.split()]].mean(1) for v in P.values()]
        )
        K = 24
        near = np.zeros((len(c), 61), np.int32)
        rel = np.zeros(len(c))
        for fid in np.unique(field):
            a = np.where(field == fid)[0]
            if len(a) <= 60:
                continue
            dist, ii = cKDTree(xy[a]).query(xy[a], k=61)
            rel[a] = dist[:, 24] / np.median(dist[:, 24])
            near[a] = a[ii]
        ok = (rel > 0) & (rel <= 1.5)
        B = np.column_stack([(c[near[:, :25]] == u).sum(1) for u in range(4)])
        E, F = B[:, 2:].T > 0
        interface = E & F & ok
        R = np.full(y.shape, np.nan)
        for q, name in enumerate(L):
            ix = np.where((c == q) & ok)[0]
            if len(ix) < 35:
                continue
            a = np.c_[
                np.ones(len(ix)),
                np.log(depth[ix]),
                np.log(rel[ix]),
                dummy(field[ix]),
                dummy(subtype[ix]),
            ]
            R[ix] = fit(y[ix], a)
            for k in S[q]:
                for sid in np.unique(subtype[ix]):
                    ids = ix[subtype[ix] == sid]
                    subs.append(
                        dict(
                            **info,
                            lineage=name,
                            subtype=sid,
                            program=k,
                            cells=len(ids),
                            score=y[ids, list(P).index(k)].mean(),
                        )
                    )
            # Joint presence vs neither at epithelial and fibroblast centers. T present vs absent at myeloid centers.
            for group in ["Joint", "T", "Myeloid"]:
                if (
                    (group == "T" and q == 1)
                    or (group == "Myeloid" and q == 0)
                    or (group == "Joint" and q < 2)
                ):
                    continue
                jj = np.where((c == q) & interface)[0]
                if group == "Joint":
                    m, t = B[jj, 0] > 0, B[jj, 1] > 0
                    jj = jj[m == t]
                    block = field[jj]
                    a = B[jj, 0] > 0
                else:
                    t = int(group == "T")
                    jj = jj[B[jj, 1 - t] > 0]
                    a = B[jj, t] > 0
                    block = np.unique(np.c_[field[jj], B[jj, 1 - t]], axis=0, return_inverse=True)[
                        1
                    ]
                _, w = np.unique(block, return_inverse=True)
                l = np.bincount(w, a)
                r = np.bincount(w, ~a)
                if len(l) == 0:
                    continue
                wt = np.where(a, r[w], -l[w]) / (l + r)[w]
                if min((wt > 0).sum(), (wt < 0).sum()) < 15:
                    continue
                wt = wt / wt[wt > 0].sum()
                for k in S[q]:
                    u = R[jj, list(P).index(k)]
                    if u.std() > 1e-6:
                        roles.append(
                            dict(
                                **info,
                                anchor=name,
                                added=group,
                                program=k,
                                effect=wt @ u,
                                n1=(wt > 0).sum(),
                                n0=(wt < 0).sum(),
                            )
                        )
                if q == 0:
                    for sid in np.unique(subtype[jj]):
                        yes = subtype[jj] == sid
                        events.append(
                            dict(
                                **info, added=group, subtype=sid, effect=100 * wt @ yes, n=yes.sum()
                            )
                        )
        # Center on myeloid cells and trace programs in other lineages with disjoint genes.
        for j, (a, b) in enumerate([(1, 25), (1, 9), (9, 25), (25, 61)]):
            ix = np.flatnonzero((c == 0) & interface)
            for q in [1, 2, 3]:
                nb = near[ix, a:b]
                u, v = np.nonzero((c[nb] == q) & ok[nb])
                m = np.bincount(u, minlength=len(ix))
                sel = m > 0
                if sel.sum() < 40 or len(np.unique(nb[u, v])) < 20:
                    continue
                avg = np.zeros((len(ix), len(P)))
                np.add.at(avg, u, R[nb[u, v]])
                pick = ix[sel]
                # Residualize against shared field, local composition and density, source subtype and anchor depth.
                d = np.c_[
                    np.ones(len(pick)),
                    dummy(field[pick]),
                    dummy(subtype[pick]),
                    np.log(rel[pick]),
                    np.log(depth[pick]),
                    np.log1p(B[pick]),
                    np.log(m[sel]),
                ]
                if len(d) < d.shape[1] + 10:
                    continue
                Z = fit(np.c_[R[pick], avg[sel] / m[sel, None]], d)
                x1 = Z[:, : len(P)]
                x2 = Z[:, len(P) :]
                for x in S[0]:
                    for k in S[q]:
                        if k == x:
                            continue
                        i1, i2 = list(P).index(x), list(P).index(k)
                        if min(x1[:, i1].std(), x2[:, i2].std()) < 1e-6:
                            continue
                        co = np.mean(x1[:, i1] * x2[:, i2])
                        couple.append(
                            dict(
                                **info,
                                partner=L[q],
                                state=x,
                                program=k,
                                ring=["Local", "Near", "Middle", "Far"][j],
                                n=len(pick),
                                r=co,
                                fisher=np.arctanh(np.clip(co, -0.999999, 0.999999)),
                            )
                        )
        sc.append(dict(**info, n=len(c), interface=int((interface & (c == 0)).sum())))
        if dx not in ("Ctrl", "HC"):
            for fid in np.unique(field):
                f = field == fid
                maps.append(
                    dict(**info, field=fid, cells=f.sum(), centers=(f & interface & (c == 0)).sum())
                )
            np.savez_compressed(
                I / ("map" + unit + ".npz"),
                xy=xy,
                c=c,
                subtype=np.array(subtype, dtype=str),
                raw=y,
                adj=R,
                field=field,
                ok=ok,
                B=B,
            )
        print(org, unit, dx, len(c), len(roles), len(couple), flush=True)
    for k, a in [
        ("roles", roles),
        ("subtype", events),
        ("couple", couple),
        ("scope", sc),
        ("maps", maps),
        ("score", subs),
    ]:
        pd.DataFrame(a).to_pickle(I / (k + ".pkl"))


if __name__ == "__main__":
    analysis()
