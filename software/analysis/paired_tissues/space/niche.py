"""Direct spatial cell measurements and joint lineage states. Run with python -B."""

from pathlib import Path
import numpy as np, pandas as pd
from scipy import sparse, stats
from scipy.spatial import cKDTree

D = Path(__file__).resolve().parent
R = D.parents[1]
V = R / "regulatory_evidence/spatial"
K = R / "program_discovery/spatial_reg/data"
U = D / "public"
I = D / "local"
I.mkdir(exist_ok=True)
U.mkdir(exist_ok=True)


def read(p):
    return pd.read_table(p)


def save(x, k, p=I):
    x.to_csv(p / (k + ".tsv"), index=False, sep="\t", float_format="%.10g")


P = {
    "Early": "AREG ATF3 CCL2 CCL20 CCL3 CCL4 CSF3 CXCL1 CXCL2 CXCL3 IL1B IL6 PTGS2 RGS1",
    "IFN": "CXCL9 CXCL10 OAS3",
    "S100": "CD14 CXCL8 LYZ S100A9 VCAN",
    "Complement": "C1QB C1QC COL3A1 LUM MGP RAMP3",
}
markers = {
    "M": "LST1 CSF1R TYROBP AIF1 FCER1G",
    "T": "TRAC CD3D CD3E CD2",
    "E": "KRT8 KRT18 KRT19 EPCAM KRT14 KRT5",
    "F": "DCN COL1A1 COL1A2 PDGFRA",
}
names = ["Myeloid", "T", "Epithelial", "Fibroblast"]
gs = sum([s.split() for s in P.values()], [])
assert len(set(gs)) == len(gs)
assert set(gs).isdisjoint(" ".join(markers.values()).split())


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
            z[gs].values,
        )
    allz = pd.read_pickle(K / "renal_cells.pkl.gz")
    qc = read(R / "assay_comparisons/spatial/renal_key_qc.tsv")
    omit = set(qc.loc[qc.participant_labels > 1, "unit"])
    feat = read(K / "renal_features.tsv")
    X = sparse.load_npz(K / "renal_matrix.npz")
    assert all(
        np.array_equal(X[:, feat.gene.tolist().index(k)].toarray().ravel(), allz[k].values)
        for k in ["C1QB", "C1QC"]
    )
    X = X[:, [feat.gene.tolist().index(k) for k in gs]].toarray()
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


def fitres(Y, K):
    a = Y - K @ np.linalg.lstsq(K, Y, rcond=None)[0]
    return np.divide(a, a.std(axis=0), out=np.full(a.shape, np.nan), where=a.std(axis=0) > 1e-8)


def analyze():
    scope = []
    geo = []
    res = []
    maps = []
    grows = []
    for org, unit, dx, field, subtype, xy, c, depth, X in inputs():
        info = dict(organ=org, unit=unit, dx=dx)
        K = 24
        B = np.zeros((len(c), 4), dtype=np.int16)
        dist = np.zeros(len(c))
        eligible = np.zeros(len(c), bool)
        for j in np.unique(field):
            ix = np.flatnonzero(field == j)
            if len(ix) < K + 1:
                continue
            d, i = cKDTree(xy[ix]).query(xy[ix], k=K + 1)
            dist[ix] = d[:, -1] / np.median(d[:, -1])
            eligible[ix] = (dist[ix] > 0) & (dist[ix] <= 1.5)
            B[ix] = np.array([(c[ix[i]] == q).sum(axis=1) for q in range(4)]).T
        joint = (B > 0).all(axis=1) & eligible
        scope.append(
            dict(
                **info,
                fields=len(np.unique(field)),
                cells=len(c),
                eligible=int(eligible.sum()),
                joint=int(joint.sum()),
                **{v: int((c == q).sum()) for q, v in enumerate(names)},
            )
        )
        met = {}
        for q in range(4):
            ix = np.flatnonzero(eligible & (c == q))
            if len(ix) < 25:
                continue
            m, t, e, f = (B[ix] > 0).T
            ef = e & f
            if q >= 2:
                for target, mask in [("Interface", ef), ("Off", ~ef)]:
                    obs = exp = n = 0.0
                    for k in np.unique(field[ix]):
                        a = (field[ix] == k) & mask
                        if not a.any():
                            continue
                        obs += (m[a] & t[a]).sum()
                        exp += m[a].mean() * t[a].sum()
                        n += a.sum()
                    if n >= 25 and exp >= 2:
                        geo.append(
                            dict(
                                **info,
                                center=names[q],
                                zone=target,
                                n=n,
                                observed=obs,
                                expected=exp,
                                observed_pct=100 * obs / n,
                                expected_pct=100 * exp / n,
                                log2oe=np.log2((obs + 0.5) / (exp + 0.5)),
                            )
                        )
            # In epithelial and fibroblast cells, compare both immune types vs neither.
            # In immune cells require the structural interface and test the second immune type.
            case = m & t & ef
            ctrl = ef & (~m if q != 0 else True) & (~t if q != 1 else True)
            if min(case.sum(), ctrl.sum()) < 15:
                continue
            vals = np.log1p(X[ix] * 1e4 / depth[ix, None])
            scores = np.column_stack(
                [vals[:, [gs.index(g) for g in s.split()]].mean(axis=1) for s in P.values()]
            )
            design = np.c_[
                np.ones(len(ix)),
                np.log(depth[ix]),
                np.log(dist[ix]),
                pd.get_dummies(field[ix], dtype=float, drop_first=True).values,
                pd.get_dummies(subtype[ix], dtype=float, drop_first=True).values,
            ]
            z = fitres(np.c_[scores, vals], design)
            for k, gene in enumerate(list(P) + gs):
                if not np.isfinite(z[:, k]).all():
                    continue
                out = res if k < len(P) else grows
                out.append(
                    dict(
                        **info,
                        center=names[q],
                        signal=gene,
                        n_joint=case.sum(),
                        n_ref=ctrl.sum(),
                        joint=z[case, k].mean(),
                        ref=z[ctrl, k].mean(),
                        effect=z[case, k].mean() - z[ctrl, k].mean(),
                    )
                )
        if dx not in ("Ctrl", "HC"):
            for j in np.unique(field):
                good = field == j
                if good.sum() < 100:
                    continue
                maps.append(
                    dict(**info, field=j, cells=good.sum(), joint=(good & joint & (c == 2)).sum())
                )
            np.savez_compressed(
                I / (unit + ".npz"), xy=xy, c=c, joint=joint, field=field, B=B, eligible=eligible
            )
        print(org, dx, len(c), joint.sum(), flush=True)
    for nm, t in [
        ("scope", scope),
        ("geometry", geo),
        ("activity", res),
        ("mapdata", maps),
        ("features", grows),
    ]:
        save(pd.DataFrame(t), nm)


if __name__ == "__main__":
    analyze()


def genes():
    rows = []
    for layer, sets in [("Program", P), ("Lineage", markers)]:
        for key, nm in sets.items():
            for gene in nm.split():
                rows.append(dict(role=layer, signal=key, gene=gene))
    save(pd.DataFrame(rows), "genes", U)


if __name__ == "__main__":
    genes()
