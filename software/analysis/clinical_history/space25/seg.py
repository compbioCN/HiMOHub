"""Conditional immune neighborhoods around segmented endothelial cells."""

from sources import *
from scipy.spatial import cKDTree

combos = ["Adhesion", "Chemokine", "CCL2", "CXCL12", "ICAM1", "VCAM1"]
extras = {"Kidney": ["SELE", "SELP", "CD74"], "Colon": ["ACKR1", "HLA-DRA", "CD74"]}
primary = ["T cells", "Myeloid", "Plasma", "B cells", "Fibroblasts"]


def inputs():
    for src in sorted(Q.glob("cos_*.pkl")):
        k = src.stem[4:]
        v = pd.read_pickle(V / "cosmx" / (k + ".pkl"))
        x = pd.read_pickle(src)
        labels = v.SingleR2.fillna("")
        types = v.subset.fillna("")
        assert (
            len(v) == len(x)
            and np.array_equal(v.fov, x.fov)
            and np.array_equal(v.cell_ID, x.cell_ID)
        )
        c = {
            "Endothelium": labels.eq("Endothelium"),
            "T cells": types.eq("tcells") & ~labels.isin(["NK", "ILC4"]),
            "Myeloid": labels.isin(
                ["M0", "M1", "M2", "Inflammatory monocytes", "Macrophage NRG1", "Cycling myeloid"]
            ),
            "Fibroblasts": labels.isin(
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
            "Plasma": labels.str.startswith("PC "),
            "B cells": labels.isin(["B cell", "GC B cell", "Memory B cell", "Naïve B cell"]),
            "Epithelium": types.eq("epi"),
        }
        yield (
            "Colon",
            k,
            k.split("_")[0],
            v.fov.to_numpy(),
            v[["CenterX_local_px", "CenterY_local_px"]].values,
            np.zeros(len(v)),
            v.n.to_numpy(),
            x,
            pd.DataFrame(c),
            v[["Mean.CD45", "Mean.CD3"]].to_numpy(),
        )
    renal = pd.read_pickle(K / "renal_cells.pkl.gz")
    xr = pd.read_pickle(Q / "xen.pkl")
    assert len(xr) == len(renal)
    qc = pd.read_table(R / "assay_comparisons/spatial/renal_key_qc.tsv")
    omit = set(qc.loc[qc.participant_labels > 1, "unit"])
    for unit, ix in renal.groupby("unit").indices.items():
        if unit in omit:
            continue
        v = renal.iloc[ix]
        x = xr.iloc[ix]
        assert v.group.nunique() == 1
        assert v[v.cell.eq("PL")].type.eq("Lymphoid").all()
        c = {
            "Endothelium": v.cell.eq("EC"),
            "T cells": v.cell.eq("T"),
            "Myeloid": v.cell.isin(["Mono", "MAC", "cycMNP"]),
            "B cells": v.cell.eq("B"),
            "Plasma": v.cell.eq("PL"),
            "Fibroblasts": v.cell.eq("FIB"),
            "Epithelium": v.type.eq("Tubular"),
        }
        yield (
            "Kidney",
            unit,
            {"SLE": "LN", "Cntrl": "Ctrl"}[v.group.iat[0]],
            v.biopsy.to_numpy(),
            v[["x", "y"]].values,
            v.region.to_numpy(),
            v.umi.to_numpy(),
            x,
            pd.DataFrame(c),
            None,
        )


def build():
    for i, (organ, key, dx, f, xy, region, depth, x, labs, stain) in enumerate(inputs()):
        print(i, organ, dx, len(f), flush=True)
        dest = Q / f"graph{i}.pkl"
        if dest.exists():
            continue
        keep = depth > 0
        ec = labs.Endothelium.to_numpy()
        a = np.flatnonzero(ec & keep)
        near = np.zeros((len(a), 60), np.int32)
        dist = np.zeros((len(a), 60))
        for fid in np.unique(f):
            ix = np.flatnonzero((f == fid) & keep)
            j = np.flatnonzero(f[a] == fid)
            if len(ix) <= 60 or len(j) == 0:
                continue
            d, pos = cKDTree(xy[ix]).query(xy[a[j]], k=61)
            z = ix[pos]
            mask = z != a[j, None]
            mask[:, 60] = ~mask[:, :60].all(1)
            near[j] = z[mask].reshape(-1, 60)
            dist[j] = d[mask].reshape(-1, 60)
        rel = dist[:, 23] / np.maximum(
            1e-5, pd.Series(dist[:, 23]).groupby(f[a]).transform("median").values
        )
        ok = (rel <= 1.5) & (rel > 0) & (dist[:, 11] > 0)
        a = a[ok]
        N = near[ok]
        dist = dist[ok]
        r = rel[ok]
        assert not np.any(N == a[:, None]) and np.all(keep[N])

        def gene(k):
            g = G.get(k, [k])
            use = [j for j in g if j in x]
            if not use:
                return None
            return x[use].sum(1).to_numpy()

        features = {k: gene(k) for k in combos + extras[organ]}
        markers = pd.DataFrame({k: z[a] for k, z in features.items() if z is not None})
        p = {
            "C1Q Mac": ("Myeloid", "C1Q"),
            "Resident T": ("T cells", "Residency"),
            "Effector T": ("T cells", "Effector"),
            "CXCR3 T": ("T cells", "CXCR3"),
            "IgG plasma": ("Plasma", "IgG"),
            "S100 myeloid": ("Myeloid", "S100"),
            "Integrin T": ("T cells", "Integrin"),
            "CCR2 myeloid": ("Myeloid", "CCR2"),
        }
        extra = {k: labs[k].values for k in ["Endothelium", "Epithelium"] + primary}
        for k, (parent, g0) in p.items():
            z = gene(g0)
            if z is not None:
                extra[k] = extra[parent] & (z > 0)
        if stain is not None:
            for j, k in enumerate(["CD45 protein", "CD3 protein"]):
                val = np.log1p(np.maximum(stain[:, j], 0))
                assert np.isfinite(val).all()
                extra[k] = (val - val.mean()) / val.std()
        types = pd.DataFrame(extra)
        assert np.all(types[primary + ["Endothelium", "Epithelium"]].sum(1) <= 1)
        rec = dict(
            i=i,
            organ=organ,
            dx=dx,
            group="Disease" if dx not in ["HC", "Ctrl"] else "Reference",
            n=len(x),
            ec_total=int(ec.sum()),
            centers=len(a),
        )
        pd.to_pickle((rec, f, xy, depth, region, a, N, r, dist, markers, types), dest)


if __name__ == "__main__":
    build()
