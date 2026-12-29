from hlib import *
import numpy as np
from scipy.spatial import cKDTree


def load(n):
    with gzip.open(n, "rt") as f:
        return list(csv.DictReader(f))


def panel(x):
    if x == "Inflammatory fibroblasts":
        return "InflamFib"
    if x in ("Fibroblasts", "Myofibroblasts", "FRCs", "S1", "S2a", "S2b", "S3"):
        return "RefFib"
    return "other"


def tag(x, a):
    if a == "NA" or x == "NA":
        return "other"
    return {
        "tcells": "T",
        "myeloids": "Myeloid",
        "epi": "Epithelium",
        "stroma": panel(x),
        "plasmas": "IgG_PC" if x == "PC IgG" else "OtherB",
    }.get(a, "other")


ann = {
    r["id"]: (r["subset"], r["SingleR2"]) for r in load(local("GSE234713_CosMx_annotation.csv.gz"))
}
assert len(ann) == 463967
loc = []
stats = []
cellqc = []
effects = []
expqc = []
signals = []
obs = []
marker = [
    "IL1B",
    "CXCL8",
    "CXCL1",
    "CXCL2",
    "CXCL9",
    "CXCL10",
    "CXCL12",
    "CCL2",
    "IL6",
    "S100A8",
    "S100A9",
    "MMP3",
    "COL1A1",
    "COL3A1",
    "EPCAM",
    "KRT8",
    "PTPRC",
    "CD3D",
    "CD68",
    "CD163",
    "IGKC",
    "IGHA1",
    "IGHG1",
    "SLC2A3",
    "CCL20",
    "TNF",
    "IL17A",
    "CXCL13",
    "IL33",
    "POSTN",
    "VIM",
    "ACTA2",
]
to_code = {}
matrix = []
metadata = []
genes0 = []
for gsm, title, meta in geo("GSE234713"):
    base = title.split("_")[0].replace(" ", "_")
    prefix = gsm + "_" + base
    dat = load(local(prefix + "_metadata_file.csv.gz"))
    lookup = {(int(z["fov"]), int(z["cell_ID"])): i for i, z in enumerate(dat)}
    assert len(lookup) == len(dat)
    ids = [base + "_" + r["cell_ID"] + "_" + r["fov"] for r in dat]
    seen = [ann.get(a, ("NA", "NA")) for a in ids]
    labels = np.array([tag(x, a) for a, x in seen])
    features = {
        k: np.array([float(r[k]) for r in dat])
        for k in (
            "CenterX_local_px",
            "CenterY_local_px",
            "Mean.CD45",
            "Mean.PanCK",
            "Mean.CD3",
            "fov",
        )
    }
    fov = features["fov"].astype(int)
    x = features["CenterX_local_px"]
    y = features["CenterY_local_px"]
    covered = sum(a in ann for a in ids)
    assert covered == sum(a.startswith(base + "_") for a in ann), (base, covered)
    with gzip.open(local(prefix + "_exprMat_file.csv.gz"), "rt") as f:
        rr = csv.reader(f)
        h = next(rr)
        ix = [i for i in range(2, len(h)) if not h[i].startswith("NegPrb")]
        gn = [h[i] for i in ix]
        if not genes0:
            genes0 = gn
        assert gn == genes0 and len(set(gn)) == len(gn)
        M = np.zeros((len(dat), len(gn)), np.int32)
        ok = np.zeros(len(dat), bool)
        for r in rr:
            if int(r[1]) == 0:
                continue
            pos = lookup.get((int(r[0]), int(r[1])))
            if pos is None:
                raise ValueError("missing barcode")
            assert not ok[pos]
            M[pos] = np.asarray(r[2 : 2 + len(gn)], dtype=np.int32)
            ok[pos] = True
        assert ix == list(range(2, 2 + len(ix))) and ok.all() and M.min() >= 0
    ng = (M > 0).sum(1)
    good = (labels != "other") & (ng >= 20)
    group = base.split("_")[0]
    print(
        base,
        len(ids),
        covered,
        sum(good),
        len(set(fov)),
        collections.Counter(labels[good]),
        flush=True,
    )
    cellqc.append(
        [
            gsm,
            group,
            len(dat),
            covered,
            sum(good),
            len(set(fov)),
            sum(labels == "InflamFib"),
            sum(labels == "RefFib"),
        ]
    )
    for lab in sorted(set(labels[good])):
        use = good & (labels == lab)
        prof = M[use].sum(0, dtype=np.int64)
        md = [gsm, group, lab, sum(use), prof.sum()]
        metadata.append(md)
        matrix.append(prof)
        for key in marker:
            if key in gn:
                j = gn.index(key)
                signals.append(
                    [*md, key, prof[j], int(sum(M[use, j] > 0)), 1e4 * prof[j] / prof.sum()]
                )
    for ff in sorted(set(fov)):
        take = np.flatnonzero(good & (fov == ff))
        b = labels[take]
        if len(take) < 15:
            continue
        co = np.column_stack((x[take], y[take]))
        assert np.isfinite(co).all()
        tree = cKDTree(co)
        dist, edge = tree.query(co, k=13, distance_upper_bound=150)
        # Remove self even if a tie occurred.
        me = edge == np.arange(len(take))[:, None]
        order = np.argsort(np.where(me, np.inf, dist), axis=1, kind="stable")[:, :12]
        edge = np.take_along_axis(edge, order, axis=1)
        dist = np.take_along_axis(dist, order, axis=1)
        val = (edge < len(take)) & (edge != np.arange(len(take))[:, None])
        edge[~val] = 0
        targets = {
            lab: (b == lab).astype(float) for lab in ["Myeloid", "T", "IgG_PC", "Epithelium"]
        }
        for k in ("Mean.CD45", "Mean.PanCK", "Mean.CD3"):
            a = np.log1p(features[k][take])
            assert np.isfinite(a).all()
            if a.std() > 0:
                targets[k] = (a - a.mean()) / a.std()
        for nn in [3, 6, 12]:
            nvalid = val[:, :nn].sum(1)
            A = (b == "InflamFib") & (nvalid >= 3)
            B = (b == "RefFib") & (nvalid >= 3)
            if min(sum(A), sum(B)) < 3:
                continue
            weight = min(int(sum(A)), int(sum(B)))
            for lab, score in targets.items():
                fraction = (val[:, :nn] * score[edge[:, :nn]]).sum(1) / np.maximum(1, nvalid)
                e1 = fraction[A].mean()
                e0 = fraction[B].mean()
                stats.append([gsm, group, ff, nn, lab, sum(A), sum(B), weight, e1, e0, e1 - e0])
                if nn == 6 and lab == "Myeloid":
                    for j in np.flatnonzero(A | B):
                        loc.append(
                            [
                                gsm,
                                group,
                                ff,
                                int(x[take[j]]),
                                int(y[take[j]]),
                                b[j],
                                nvalid[j],
                                fraction[j],
                            ]
                        )
write(
    "cosmx_qc.tsv",
    "gsm diagnosis source_cells linked_annotations retained n_fov n_inflamfib n_reffib",
    cellqc,
)
write(
    "cosmx_fov.tsv.gz",
    "gsm diagnosis fov k target n_center n_ref weight near_center near_ref delta",
    stats,
)
write(
    "cosmx_centers.tsv.gz",
    "gsm diagnosis fov x_local_px y_local_px center n_neighbors fraction_myeloid",
    loc,
)
write(
    "cosmx_markers.tsv", "gsm diagnosis lineage n_cells library gene counts positive cp10k", signals
)
write("cosmx_profiles.tsv", "gsm diagnosis lineage n_cells library", metadata)
write(
    "cosmx_counts.tsv.gz",
    "feature " + " ".join(x[0] + "_" + x[2] for x in metadata),
    zip(genes0, *matrix),
)
out = []
for key, z in itertools.groupby(
    sorted(stats, key=lambda s: (s[0], s[1], s[3], s[4])), lambda s: (s[0], s[1], s[3], s[4])
):
    r = list(z)
    w = np.array([q[7] for q in r])
    u, v = np.average(np.array([s[8:10] for s in r]), weights=w, axis=0)
    out.append(["GSE234713", *key, len(r), sum(q[5] for q in r), sum(q[6] for q in r), u, v, u - v])
write(
    "location.tsv.gz",
    "project gsm diagnosis k target n_fov n_center n_ref near_center near_ref delta",
    out,
)
