"""Same-cell protein and repertoire reanalysis, named atlas only."""

from base import *
import immune_pairs as ip
import h5py
from scipy.sparse import csr_matrix, load_npz
from scipy.special import gammaln
from sklearn.metrics import roc_auc_score
from sklearn.linear_model import LogisticRegression
from sklearn.preprocessing import StandardScaler
from sklearn.pipeline import make_pipeline


def metadata(fid, atlas):
    t = ip.obs(fid, atlas)
    cc = []
    for u in ip.units[ip.units.file_id == fid].itertuples():
        lo, hi = ip.sel.searchsorted([u.start, u.stop])
        sl = slice(u.start, u.stop)
        ix = ip.sel[lo:hi] - u.start
        codes = atlas["cluster/codes"][sl][ix]
        assert (codes >= 0).all()
        cc.extend(atlas["cluster/categories"].asstr()[:][codes])
    t["cluster"] = cc
    return t


def cite(atlas):
    z = load(rootdir / "study_harmonization/multi/cite_qc.tsv")
    frames = []
    feats = {
        "CD3": "CD3D",
        "CD4": "CD4",
        "CD8": "CD8A",
        "CD19": "CD19",
        "CD20": "MS4A1",
        "CD14": "CD14",
        "CD56": "NCAM1",
        "CD27": "CD27",
        "CD127": "IL7R",
        "CD197": "CCR7",
        "CD57": "B3GAT1",
        "CD69": "CD69",
        "CD25": "IL2RA",
        "TIGIT": "TIGIT",
        "CXCR5": "CXCR5",
        "CD44": "CD44",
        "HLA-DR": "HLA-DRA",
    }
    for i, r in enumerate(z.itertuples()):
        t = metadata(r.file_id, atlas)
        with ip.source(r.file_id) as f:
            m = f["matrix"]
            a = m["features/feature_type"][:] == b"Antibody Capture"
            assert a.sum() == 42 and len(np.unique(m["barcodes"][:])) == m["shape"][1]
            x = csr_matrix(
                (m["data"][:], m["indices"][:], m["indptr"][:]), shape=m["shape"][:][::-1]
            )
            x.sum_duplicates()
            x.eliminate_zeros()
            y = x[:, ~a]
            ip.check_rna(t, y)
            n = y.sum(1).A1
            ng = np.diff(y.indptr)
            names = m["features/name"][:].astype(str)
            mt = y[:, np.char.startswith(names[~a], "MT-")].sum(1).A1
            joint = (
                (ng >= 200)
                & (ng <= 6000)
                & (n >= 500)
                & (n <= 40000)
                & (mt <= 0.2 * n)
                & (x[:, a].sum(1).A1 >= 100)
            )
            assert joint.sum() == r.retained
            w = t[joint[t.row.values]].reset_index(drop=True)
            frame = w[["cluster", "major"]].copy()
            frame["library"] = i + 1
            frame["batch"] = r.batch
            rnaidx = np.array([np.flatnonzero(names[~a] == k).item() for k in feats.values()])
            assert min(rnaidx) >= 0
            frame[["RNA_" + k for k in feats]] = y[w.row.values][:, rnaidx].toarray()
            adt = x[w.row.values][:, a].toarray()
            channel = [k.split(" ")[0] if not k.startswith("mIgG") else "mIgG1" for k in names[a]]
            assert len(set(channel)) == 42
            if i == 0:
                ref = set(channel)
            assert set(channel) == ref
            frame[channel] = adt
            frames.append(frame)
    d = pd.concat(frames, ignore_index=True)
    assert len(d) == 60213
    d.to_csv(out / "CITE_counts.tsv.gz", sep="\t", index=False)
    print(d.groupby("major").size())
    print(d[d.major == "T"].groupby("cluster").size())
    controls = [k for k in channel if k.startswith("mIgG")]
    assert len(controls) == 1
    adt = np.log1p(d[channel].values)
    adt -= adt.mean(1, keepdims=True)
    a = pd.DataFrame(adt, columns=channel)
    a[["cluster", "major", "library"]] = d[["cluster", "major", "library"]]
    data = []
    for (major, lib), g in d.groupby(["major", "library"]):
        if len(g) < 20:
            continue
        for k in feats:
            data.append(
                [
                    major,
                    lib,
                    len(g),
                    k,
                    feats[k],
                    (g["RNA_" + k] > 0).mean(),
                    g[k].gt(g[controls[0]]).mean(),
                    a.loc[g.index, k].mean(),
                ]
            )
    save(
        pd.DataFrame(
            data,
            columns=[
                "lineage",
                "library",
                "cells",
                "antibody",
                "gene",
                "RNA_positive",
                "gt_isotype",
                "mean_clr",
            ],
        ),
        "cite_summary",
    )
    features = [i for i in channel if i not in controls]
    comparisons = {
        "CD8 vs CD4": (["T.05", "T.07", "T.10"], ["T.01", "T.04", "T.09", "T.16"]),
        "T.07 vs T.05": (["T.07"], ["T.05"]),
        "T.09 vs T.04": (["T.09"], ["T.04"]),
        "T.04 vs T.03": (["T.04"], ["T.03"]),
    }
    rows = []
    for label, (pos, neg) in comparisons.items():
        sub = a[a.cluster.isin(pos + neg)].copy()
        sub["label"] = sub.cluster.isin(pos).astype(int)
        for lib, hold in sub.groupby("library"):
            train = sub[sub.library != lib]
            n1 = hold.label.sum()
            n0 = len(hold) - n1
            if min(n0, n1) < 10:
                continue
            for ftag, ft in [
                ("all", features),
                ("CD4/8", ["CD4", "CD8"]),
                ("CD57", ["CD57"]),
                ("CD25", ["CD25"]),
                ("CD45RO", ["CD45RO"]),
            ]:
                p = make_pipeline(
                    StandardScaler(),
                    LogisticRegression(C=0.1, max_iter=200, class_weight="balanced"),
                )
                p.fit(train[ft], train.label)
                auc = roc_auc_score(hold.label, p.predict_proba(hold[ft])[:, 1])
                rows.append([label, lib, n1, n0, ftag, auc])
    auc = pd.DataFrame(rows, columns=["contrast", "library", "n1", "n0", "features", "auroc"])
    print(auc.groupby(["contrast", "features"]).auroc.agg(["median", "size"]))
    save(auc, "cite_auc")


def rare(n, counts, depth):
    def choose(a, b):
        return gammaln(a + 1) - gammaln(b + 1) - gammaln(a - b + 1)

    return np.sum(1 - np.exp(choose(n - counts, depth) - choose(n, depth)))


def repertoire(atlas):
    z = load(rootdir / "assay_comparisons/extended/tables/SLE_clone_profiles.tsv")
    cy = "NKG7 CTSW GNLY PRF1 GZMA GZMB GZMH CCL5".split()
    ifn = "ISG15 MX1 IFIT1 IFIT2 IFIT3 OAS1 OAS2 RSAD2 IFI44L IFI6".split()
    gene_index = pd.Index(load(ip.base / "core/genes.tsv").gene)
    ids = gene_index.get_indexer(cy + ifn)
    assert min(ids) >= 0
    rows = []
    diff = []
    curves = []
    for (p, fid, mod), tab in z.groupby(["project", "file_id", "modality"]):
        t = metadata(fid, atlas)
        with ip.source(fid) as h:
            o = h["obs"]
            other = "BCR" if mod == "TCR" else "TCR"
            cl = ip.cat(o, "raw_clonotype_id")
            ok = (
                ip.cat(o, "is_primary_data")
                & ip.cat(o, mod + ".contig")
                & ~ip.cat(o, other + ".contig")
                & (cl != b"NA")
            )
            sm = ip.cat(o, "sample").astype(str)
            assert (
                pd.Series(sm[ok]).value_counts().reindex(tab["sample"], fill_value=0).values
                == tab.depth.values
            ).all()
            idx = t.row.values
            lineage = ["T"] if mod == "TCR" else ["B", "Plasma"]
            keep = ok[idx] & t.major.isin(lineage).values
            t["sm"] = sm[idx]
            t["cl"] = cl[idx]
            t = t[keep].copy()
        if mod == "TCR":
            for u in ip.units[ip.units.file_id == fid].itertuples():
                g = t[t.matrix.eq(u.matrix)]
                m = np.load(ip.base / "core/units" / u.unit / "genes.npy")
                take = np.where(np.isin(m, ids))[0]
                assert len(take) == len(ids)
                take = take[pd.Index(m[take]).get_indexer(ids)]
                y = load_npz(ip.base / u.matrix)[:, take][g.idx.values].toarray()
                score = np.log1p(y * 1e4 / g.total.values[:, None])
                t.loc[g.index, "Cyt"] = score[:, : len(cy)].mean(1)
                t.loc[g.index, "IFN"] = score[:, len(cy) :].mean(1)
        for key, sg in t.groupby("sm"):
            obs = tab.set_index("sample").loc[key]
            donor = sorted(tab.donor.unique()).index(obs.donor) + 1
            n = len(sg)
            counts = sg.cl.value_counts().values
            pairs = np.sum(counts * (counts - 1)) / (n * (n - 1)) if n >= 2 else np.nan
            rows.append(
                [
                    mod,
                    donor,
                    obs.visit,
                    n,
                    len(counts),
                    pairs,
                    rare(n, counts, 100) if n >= 100 else np.nan,
                ]
            )
            if n >= 100:
                for depth in np.arange(10, 101, 10):
                    curves.append([mod, donor, obs.visit, depth, rare(n, counts, depth)])
            if mod != "TCR" or n < 100:
                continue
            sg = sg.copy()
            sg["expanded"] = sg.groupby("cl").sm.transform("size") > 1
            for cluster, g in sg.groupby("cluster"):
                pair = g.groupby(["expanded", "cl"])[["Cyt", "IFN"]].mean().reset_index()
                a = pair[pair.expanded]
                b = pair[~pair.expanded]
                if min(len(a), len(b)) < 5:
                    continue
                for sig in ["Cyt", "IFN"]:
                    diff.append(
                        [
                            mod,
                            donor,
                            obs.visit,
                            cluster,
                            sig,
                            len(a),
                            len(b),
                            a[sig].mean(),
                            b[sig].mean(),
                            a[sig].mean() - b[sig].mean(),
                        ]
                    )
    a = pd.DataFrame(
        rows, columns=["assay", "donor", "visit", "cells", "clones", "collision", "expected100"]
    )
    print(a.groupby(["assay", "visit"])["cells"].agg(["sum", "size"]))
    assert a.groupby("assay").cells.sum().to_dict() == {"TCR": 81504, "BCR": 4665}
    save(a, "diversity")
    save(
        pd.DataFrame(curves, columns=["assay", "donor", "visit", "depth", "expected"]),
        "rarefaction",
    )
    t = pd.DataFrame(
        diff,
        columns=[
            "assay",
            "donor",
            "visit",
            "cluster",
            "panel",
            "n_exp",
            "n_single",
            "exp",
            "single",
            "diff",
        ],
    )
    save(t, "expansion")
    print(t[t.visit == "Base"].groupby(["cluster", "panel"])["diff"].agg(["median", "size"]))


if __name__ == "__main__":
    with h5py.File(ip.rel / "HiMOHub.h5ad", "r") as f:
        cite(f["obs"])
        repertoire(f["obs"])
    flow = load(rootdir / "study_harmonization/multi/protein_flow.tsv.gz")
    save(flow, "flow")
