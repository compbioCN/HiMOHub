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


S35 = R / "paired_tissues/space"
Xgenes = ["CXCL9", "CXCL10", "CXCL8", "S100A12"]
Proj = {
    "Local3": " ".join(Xgenes[:3]),
    "Early": P["Early"],
    "S100": P["S100"],
    "Complement": P["Complement"],
    "S100trim": "CD14 LYZ S100A9 VCAN",
}
Signals = {**{g: g for g in Xgenes[:3]}, **Proj}


def matched(cells, ix, case, ctrl, field, nfixed, Z):
    # Compare at identical local abundance in the same field, within the index lineage.
    j = np.flatnonzero(case | ctrl)
    _, lock = np.unique(np.c_[field[ix[j]], nfixed[j]], axis=0, return_inverse=True)
    dd = np.zeros(len(ix))
    a = case[j]
    b = ctrl[j]
    L = np.bincount(lock, weights=a)
    R = np.bincount(lock, weights=b)
    w = L * R / (L + R)
    if w.sum() == 0:
        return
    dd[j] = np.where(a, R[lock], -L[lock]) / (R + L)[lock] / w.sum()
    if min((dd > 0).sum(), (dd < 0).sum()) < 15:
        return
    assert abs(dd.sum()) < 1e-8 and abs(dd @ nfixed) < 1e-8
    return (dd @ Z, (dd > 0).sum(), (dd < 0).sum(), (w > 0).sum())


def analyze():
    details = []
    abundance = []
    for org, unit, dx, field, subtype, xy, c, depth, X in inputs():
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
        cp10k = np.log1p(X * 10000.0 / depth[:, None])
        Y = np.column_stack(
            [cp10k[:, [gs.index(g) for g in s.split()]].mean(axis=1) for s in Signals.values()]
        )
        for q in range(4):
            info = dict(organ=org, unit=unit, dx=dx, center=names[q])
            ix = np.flatnonzero(eligible & (c == q))
            if len(ix) < 25:
                continue
            m, t, e, f = (B[ix] > 0).T
            ef = e & f
            case = ef & m & t
            ref = ef & (~m if q != 0 else True) & (~t if q != 1 else True)
            design = np.c_[
                np.ones(len(ix)),
                np.log(depth[ix]),
                np.log(dist[ix]),
                pd.get_dummies(field[ix], dtype=float, drop_first=True).values,
                pd.get_dummies(subtype[ix], dtype=float, drop_first=True).values,
            ]
            Z = fitres(Y[ix], design)
            for k, signal in enumerate(Signals):
                abundance.append(
                    dict(
                        **info,
                        signal=signal,
                        n=len(ix),
                        positive=(Y[ix, k] > 0).sum(),
                        avg=Y[ix, k].mean(),
                    )
                )

            def collect(out, model):
                if out is None:
                    return
                delta, n1, n0, strata = out
                for key, eff in zip(Signals, delta):
                    if np.isfinite(eff):
                        details.append(
                            dict(
                                **info,
                                signal=key,
                                model=model,
                                n_joint=n1,
                                n_ref=n0,
                                strata=strata,
                                delta=eff,
                            )
                        )

            if min(case.sum(), ref.sum()) >= 15:
                collect((Z[case].mean(0) - Z[ref].mean(0), case.sum(), ref.sum(), 0), "Within")
            if q != 1:
                collect(matched(c, ix, case, ef & m & ~t, field, B[ix, 0], Z), "AddT")
            if q != 0:
                collect(matched(c, ix, case, ef & t & ~m, field, B[ix, 1], Z), "AddM")
        print(org, dx, len(c), flush=True)
    save(pd.DataFrame(details), "segmented")
    save(pd.DataFrame(abundance), "abundance")


if __name__ == "__main__":
    analyze()
