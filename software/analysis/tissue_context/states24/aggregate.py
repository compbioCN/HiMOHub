"""Extract pseudobulks for every named cluster. Verify masks, UMI integer counts and source keys."""

import numpy as np, pandas as pd, json
from pathlib import Path
from concurrent.futures import ThreadPoolExecutor
import scipy.sparse as sp

D = Path(__file__).resolve().parent
W = D.parent
V = W.parent / "patient_outcomes"
P = V / "perstudy"
Q = D / "private"
O = D / "public"
S = W.parent / "reference_atlas"
units = pd.read_table(P / "units.tsv")
cat = (
    pd.read_table(V / "design/public/clusters.tsv")
    .set_index("cluster")
    .join(pd.read_table(S / "release/clusters.tsv").set_index("cluster")[["markers", "kind"]])
)
assert len(cat) == 258 and cat.profiles.sum() == 23031807 and cat.kind.eq("named_cluster").all()
sets = pd.read_table(V / "programs/public/Consensus_genes.tsv")
panel = pd.read_table(V / "cells23/public/Cell23_genes.tsv")
extras = "CD3D CD3E TRAC CD2 CD247 MS4A1 CD79A CD79B CD19 CD37 CD74 CD22 CD40 CD27 SDC1 TNFRSF17 TNFRSF13B GPRC5D JCHAIN PRDM1 CD38 MZB1 XBP1 IGKV1-5 EPCAM KRT8 KRT18 KRT19 CDH1 DSP CLDN3 CLDN4 OCLN TJP1 MUC2 TFF3 CLCA1 FCGBP ZG16 TFF1 KRT20 TPH1 CHGA CHGB PECAM1 CDH5 CLDN5 ESAM EMCN KDR VWF RAMP2 EGFL7 TEK ADGRL4 JAM2 ANGPT1 S1PR1 ENG NOS3 KLF2 CXCR4 POSTN DCN PDGFRA COL1A1 COL1A2 COL6A1 COL3A1 LUM COL6A2 CFD CXCL12 BMP2 GREM1 GREM2 SFRP1 DKK3 BMP7 WNT5A WNT2B RSPO3 BMP4 BMP5 SOX6 FOXL1 MMP2 MMP3 MMP1 TIMP1 IL11 CXCL8 LYZ CSF1R CTSS FCER1G LST1 TYROBP CD68 CD14 C1QA C1QB C1QC APOE GPNMB MRC1 TREM2 GAS6 AXL MERTK MARCO CCL18 IL10 TGFBI ICAM1 SELE VCAM1 SELP IL6 CCL2 CSF3 FOSB TNFAIP3 NFKBIA NFKBIZ CCL20 CXCL1 CXCL2 CXCL3 CXCL5 CXCL9 CXCL10 CXCL11 ISG15 IL1B CXCL16 IL32 STAT1 STAT2 IRF7 IFI44L IFIT2 HLA-DRA IFIT1 CCL3 IL17A IL17F TNF IL22 IL23R IL7R LTB CCR6 FOXP3 TRDC GNLY NKG7".split()


def process(code):
    rn = (P / "genes.txt").read_text().splitlines()
    assert len(rn) == len(set(rn))
    info = pd.read_pickle(V / "follow/private/meta.pkl")
    ids = units[(units.project == "GEO/GSE" + code) & (units.keep > 0)].copy()
    assert ids.id.nunique() == 1 and ids.scale.eq("counts").all()
    category = json.loads((P / "categories.json").read_text())
    ref = np.load(S / "release/analysis_rows.npy", mmap_mode="r")
    assert len(ref) == 23031807
    cell = np.load(P / "data" / str(ids.id.iat[0]) / "cell.npz")
    rows = np.concatenate([ref[a:b] for a, b in zip(ids.a, ids.b)])
    assert np.array_equal(cell["row"], rows) and np.array_equal(
        cell["unit"], np.repeat(ids.index, ids.keep)
    )
    c = cell["cluster"]
    assert np.min(c) >= 0 and len(c) == ids.keep.sum()
    genes = sorted(
        set(
            sets.gene.tolist()
            + extras
            + "|".join(panel.genes).split("|")
            + "|".join(cat.markers).split("|")
        )
    )
    cv = np.load(P / "cover.npy", mmap_mode="r")[ids.index].all(axis=0)
    cols = [g for g in genes if g in rn and cv[rn.index(g)]]
    ix = pd.Index(rn).get_indexer(cols)

    def worker(r):
        unit = S / "core/units" / r.unit
        assert r.a == np.searchsorted(ref, r.start) and r.b == np.searchsorted(ref, r.stop)
        sl = np.load(unit / "final.npy")[ref[r.a : r.b] - r.start]
        x = sp.load_npz(S / r.matrix).tocsr()[sl]
        assert x.shape[0] == r.keep
        assert (x.data >= 0).all() and (x.data == np.floor(x.data)).all()
        mp = np.load(unit / "genes.npy")
        mapping = pd.Index(ix).get_indexer(mp)
        i = np.where(mapping >= 0)[0]
        cl, lab, n = np.unique(
            c[r.local : r.local + r.keep], return_counts=True, return_inverse=True
        )
        group = sp.csr_matrix(
            (np.ones(len(lab)), (lab, np.arange(len(lab)))), shape=(len(cl), len(lab))
        )
        z = group @ x
        depth = z.sum(axis=1).A1
        mat = z @ sp.csr_matrix((np.ones(len(i)), (i, mapping[i])), shape=(x.shape[1], len(ix)))
        v = pd.DataFrame(
            {
                "unit": r.Index,
                "cluster": np.array(category["cluster"])[cl],
                "cells": n,
                "depth": depth,
            }
        )
        return pd.concat([v, pd.DataFrame(mat.toarray().astype("int32"), columns=cols)], axis=1)

    with ThreadPoolExecutor(4) as pool:
        out = pd.concat(list(pool.map(worker, ids.itertuples())), ignore_index=True)
    assert out.cluster.isin(cat.index).all()
    if code == "282122":
        prev = pd.read_pickle(V / "origin22/private/282122.pkl")
        check = out.merge(prev, on=["cluster", "unit", "depth", "cells"], validate="1:1")
        assert len(check) == len(prev) == len(out)
        for g in set(prev) & set(cols):
            np.testing.assert_array_equal(check[g + "_x"], check[g + "_y"])
        labels = prev.drop_duplicates("unit").set_index("unit")[
            ["donor", "site", "diagnosis", "arm", "treatment", "inflammation"]
        ]
    else:
        refmeta = info[info.project == "GEO/GSE" + code].set_index("sample_id")
        keys = pd.DataFrame(
            [json.loads((S / r).with_name("meta.json").read_text()) for r in ids.matrix],
            index=ids.index,
        )
        ids0 = [
            keys[v].str.extract("(GSM[0-9]+)")[0]
            for v in ["name", "source_name", "gsm"]
            if v in keys
        ]
        ids1 = next(a for a in ids0 if a.isin(refmeta.index).all())
        assert ids1.is_unique
        labels = refmeta.loc[ids1, ["title", "characteristics_json"]].set_axis(ids.index)
    assert out.cells.sum() == len(rows)
    pd.to_pickle((out, labels), Q / (code + ".pkl"))
    print(code, len(rows), len(cols), len(labels), out.cluster.nunique(), flush=True)


if __name__ == "__main__":
    for c in ["282122", "209635", "278330", "290220"]:
        process(c)
