from inputs import *
from scipy.spatial import cKDTree
from itertools import combinations


def sources():
    for f in sorted(Q.glob("cos_*.pkl")):
        lab = f.stem[4:]
        v = pd.read_pickle(X / "cosmx" / (lab + ".pkl"))
        a = pd.read_pickle(f)
        ids = v.SingleR2.fillna("").to_numpy(str)
        M = v.SingleR2.isin(
            ["M0", "M1", "M2", "Inflammatory monocytes", "Macrophage NRG1", "Cycling myeloid"]
        )
        T = v.SingleR2.isin(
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
        )
        F = v.SingleR2.isin(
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
        )
        P = v.SingleR2.fillna("").str.startswith("PC ")
        yield (
            "Colon",
            lab,
            lab.split("_")[0],
            v.fov.to_numpy(),
            ids,
            v[["CenterX_local_px", "CenterY_local_px"]].values,
            np.select([P, M, T, F], np.arange(4), -1),
            v.n.values,
            a,
        )
    v0 = pd.read_pickle(K / "renal_cells.pkl.gz")
    x = pd.read_pickle(Q / "xen.pkl")
    qc = pd.read_table(R / "assay_comparisons/spatial/renal_key_qc.tsv")
    omit = set(qc.loc[qc.participant_labels > 1, "unit"])
    assert all(np.array_equal(x[g], v0[g]) for g in ["C1QB", "C1QC"])
    for unit, ix in v0.groupby("unit").indices.items():
        if unit in omit:
            continue
        v = v0.iloc[ix]
        # PC denotes tubular principal cells, PL denotes lymphoid plasma cells.
        assert v.loc[v.cell.eq("PL"), "type"].eq("Lymphoid").all()
        yield (
            "Kidney",
            unit,
            {"SLE": "LN", "Cntrl": "Ctrl"}[v.group.iloc[0]],
            v.biopsy.values,
            v.cell.to_numpy(str),
            v[["x", "y"]].values,
            np.select(
                [
                    v.cell.eq("PL"),
                    v.cell.isin(["MAC", "Mono", "cycMNP"]),
                    v.cell.eq("T"),
                    v.cell.eq("FIB"),
                ],
                np.arange(4),
                -1,
            ),
            v.umi.values,
            x.iloc[ix],
        )


def resid(v0, Z):
    h = v0 - Z @ np.linalg.lstsq(Z, v0, rcond=None)[0]
    return h / np.maximum(np.std(h, axis=0), 1e-8)


def design(f, d, r, mask):
    return np.c_[
        np.ones(len(mask)),
        np.log(d[mask]),
        np.log(r[mask]),
        pd.get_dummies(f[mask], drop_first=True, dtype=float).values,
    ]


def build():
    s = []
    ct = []
    states = []
    seq = []
    fov = []
    for index, (organ, unit, dx, f, l, xy, c, depth, x) in enumerate(sources()):
        group = "reference" if dx in ("HC", "Ctrl") else "disease"
        near = np.zeros((len(c), 60), np.int32)
        rel = np.zeros(len(c))
        for fid in np.unique(f):
            ix = np.flatnonzero(f == fid)
            if len(ix) <= 60:
                continue
            d, ii = cKDTree(xy[ix]).query(xy[ix], k=61)
            mask = ii != np.arange(len(ix))[:, None]
            mask[:, 60] = ~mask[:, :60].all(1)
            near[ix] = ix[ii[mask].reshape(-1, 60)]
            rad = d[mask].reshape(-1, 60)[:, 23]
            rel[ix] = rad / np.median(rad)
        ok = (rel > 0) & (rel <= 1.5) & (depth > 0)

        def vec(k):
            return x[[a for a in programs[k] if a in x]].sum(1).to_numpy()

        G = ["C1Q", "Residency", "Fib. inflammation"]
        pc = ["Plasma", "Myeloid", "T cell", "Fibroblast"]
        types = {a: (c == i) & ok for i, a in enumerate(pc)}
        ty = {a: i for i, a in enumerate(pc)}
        for j, k in enumerate(G, 1):
            types[k] = (c == j) & ok & (vec(k) > 0)
            ty[k] = j
        if organ == "Colon":
            # Source isotype calls.
            types["IgG"] = (l == "PC IgG") & ok
            types["IgA"] = np.isin(l, ["PC IgA", "PC IgA heat shock"]) & ok
            ty["IgG"] = ty["IgA"] = 0
            types["Inflam. fibroblasts"] = (l == "Inflammatory fibroblasts") & ok
            ty["Inflam. fibroblasts"] = 3
        for term, v in types.items():
            ct.append([index, organ, group, dx, term, len(x), ok.sum(), v.sum()])
        p = dict(organ=organ, dx=dx, group=group, record=index)
        if organ == "Colon":
            for fid in np.unique(f):
                h = f == fid
                fov.append(
                    dict(**p, field=fid, total=h.sum(), **{k: v[h].sum() for k, v in types.items()})
                )
            np.savez_compressed(Q / f"seg{index}.npz", xy=xy, field=f, c=c, ok=ok, **types)
        # Near versus outer-ring enrichment of unlike cell types. Both orientations, equal edge distances in expectation.
        A = near[ok]
        src = np.flatnonzero(ok)
        for left, right in combinations(types, 2):
            if ty[left] == ty[right] or min(types[left].sum(), types[right].sum()) < 20:
                continue
            nums = np.zeros(2)
            dens = np.zeros(2)
            for a, b in [(left, right), (right, left)]:
                u = near[types[a]]
                for j, w in enumerate([u[:, :24], u[:, 24:60]]):
                    nums[j] += types[b][w].sum()
                    dens[j] += ok[w].sum()
            if min(dens) < 100:
                continue
            val = np.log2((nums + 0.5) / (dens + 1))
            s.append(
                dict(
                    **p,
                    first=left,
                    second=right,
                    close=nums[0],
                    outer=nums[1],
                    excess=val[0] - val[1],
                )
            )
        # State scores are compared across edges, conditional on the two parent lineages already meeting.
        xr = np.full(len(c), np.nan)
        for j, k in enumerate(["IgG", *G]):
            if j == 0 and organ == "Kidney":
                continue
            ix = np.flatnonzero((c == j) & ok)
            if j == 0:
                ix = ix[np.isin(l[ix], ["PC IgG", "PC IgA", "PC IgA heat shock"])]
            if len(ix) < 35:
                continue
            w = (
                (l[ix] == "PC IgG").astype(float)
                if j == 0
                else np.log1p(10000 * vec(k)[ix] / depth[ix])
            )
            if (w > 0).sum() < 10 or (j == 0 and (w == 0).sum() < 10):
                continue
            z = design(f, depth, rel, ix)
            xr[ix] = resid(w, z)
        for i, j in combinations(range(4), 2):
            ix = np.flatnonzero((c == i) & ok & np.isfinite(xr))
            if not len(ix):
                continue
            for band, select in [("Near", slice(0, 24)), ("Outer", slice(24, 60))]:
                u = near[ix, select]
                ii, jj = np.where((c[u] == j) & np.isfinite(xr[u]))
                m, n = ix[ii], u[ii, jj]
                if len(m) < 60 or min(len(np.unique(m)), len(np.unique(n))) < 15:
                    continue
                z = np.c_[design(f, depth, rel, m), np.log(depth[n]), np.log(rel[n])]
                if len(m) - z.shape[1] < 15:
                    continue
                q = resid(np.c_[xr[m], xr[n]], z)
                if min(q.std(0)) < 0.9:
                    continue
                v = np.mean(q[:, 0] * q[:, 1])
                states.append(
                    dict(
                        **p,
                        first=["IgG", *G][i],
                        second=["IgG", *G][j],
                        band=band,
                        edges=len(u[ii, jj]),
                        corr=v,
                        z=np.arctanh(np.clip(v, -0.999999, 0.999999)),
                    )
                )
        if organ not in [i[0] for i in seq]:
            for k in ["IgG", "IgA", *G]:
                seq.append((organ, k, "|".join(m for m in programs[k] if m in x) or "Unavailable"))
        print(index, organ, dx, len(c), len(s), len(states), flush=True)
    for k, t in [
        (
            "meta",
            pd.DataFrame(ct, columns="record organ group dx term cells eligible count".split()),
        ),
        ("events", pd.DataFrame(s)),
        ("fov", pd.DataFrame(fov)),
        ("states", pd.DataFrame(states)),
        ("seg_genes", pd.DataFrame(seq, columns=["source", "signal", "genes"])),
    ]:
        t.to_pickle(Q / (k + ".pkl"))


if __name__ == "__main__":
    build()
