"""Extract selected cell UMIs from reference atlas named profiles; verify against V22 units."""

import numpy as np, pandas as pd, scipy.sparse as sp, json
from pathlib import Path
from concurrent.futures import ThreadPoolExecutor

D = Path(__file__).resolve().parent
Q = D / "private"
O = D / "public"
R = D.parents[1]
S = R / "reference_atlas"
V = R / "cell_origin"
P = V / "perstudy"
genesets = {
    "Effector": "GZMA GZMB GZMH PRF1 GNLY CCL5",
    "Residency": "ITGAE CD69 CXCR6 ZNF683 ITGA1",
    "IFN": "IFI44L OAS1 OAS3 IFIT1 IFIT3 ISG15 MX1 STAT1",
    "IgG": "IGHG1 IGHG2 IGHG3 IGHG4",
    "IgA": "IGHA1 IGHA2",
    "Other Ig": "IGHM IGHD IGHE",
    "Inflammatory": "IL6 CXCL1 CCL2 IL11 MMP3 CXCL8",
    "Infiltrate": "S100A8 S100A9 S100A12 IL1B FCN1 VCAN",
    "Chemokine": "CXCL9 CXCL10",
    "T17": "IL17A IL17F IL23R CCL20 IL22",
    "Secretory": "MZB1 XBP1 SEC11C ERN1 DERL3 SSR4 FKBP11",
    "Cycling": "MKI67 TOP2A PCNA STMN1 UBE2C",
    "Complement": "C1QA C1QB C1QC",
    "Antigen presentation": "HLA-DRA HLA-DPA1 HLA-DPB1 HLA-DQA1 HLA-DRB1 CD74",
    "Lipid handling": "APOE LPL LIPA TREM2 CD36 GPNMB",
    "Scavenging": "CD163 MRC1 MERTK MSR1 FOLR2",
    "Stromal": "COL1A1 COL1A2 DCN LUM COL3A1 COL6A1",
    "MMP": "MMP1 MMP3 MMP9 MMP14 TIMP1",
    "Chemotaxis": "CCL19 CXCL13 CXCL12",
    "Niche": "WNT2B RSPO3 BMP4 BMP5",
    "Stress": "DUOX2 DUOXA2 LCN2 IFI27",
}
genesets = {k: g.split() for k, g in genesets.items()}


def export(t, n):
    t.to_csv(O / ("Cell23_" + n + ".tsv"), float_format="%.10g", sep="\t", index=False)
    return t


def run(code):
    ref = np.load(S / "release/analysis_rows.npy", mmap_mode="r")
    assert len(ref) == 23031807
    ids = pd.read_table(P / "units.tsv")
    ids = ids[(ids.project == "GEO/GSE" + code) & (ids.keep > 0)].copy()
    assert ids.id.nunique() == 1 and ids.scale.eq("counts").all()
    category = json.loads((P / "categories.json").read_text())
    ann = pd.read_table(V / "design/public/clusters.tsv").set_index("cluster")
    cell = np.load(P / "data" / str(ids.id.iat[0]) / "cell.npz")
    rows = np.concatenate([ref[a:b] for a, b in zip(ids.a, ids.b)])
    assert np.array_equal(cell["row"], rows) and np.array_equal(
        cell["unit"], np.repeat(ids.index, ids.keep)
    )
    c = cell["cluster"]
    assert np.min(c) >= 0 and len(c) == ids.keep.sum()
    rn = (P / "genes.txt").read_text().splitlines()
    genes = sorted({g for a in genesets.values() for g in a})
    cv = np.load(P / "cover.npy", mmap_mode="r")[ids.index].all(axis=0)
    panel = [g for g in genes if g in rn and cv[rn.index(g)]]
    ix = np.array([rn.index(g) for g in panel])
    print(code, "omissions", set(genes) - set(panel), flush=True)

    def worker(r):
        unit = S / "core/units" / r.unit
        assert r.a == np.searchsorted(ref, r.start) and r.b == np.searchsorted(ref, r.stop)
        sl = np.load(unit / "final.npy")[ref[r.a : r.b] - r.start]
        x = sp.load_npz(S / r.matrix).tocsr()[sl]
        assert x.shape[0] == r.keep
        assert (x.data >= 0).all() and (x.data == np.floor(x.data)).all()
        mp = np.load(unit / "genes.npy")
        i, j = np.where(mp[:, None] == ix)
        y = x @ sp.csr_matrix((np.ones(len(i)), (i, j)), shape=(x.shape[1], len(ix)))
        depth = x.sum(1, dtype="int64").A1
        assert (depth > 0).all()
        v = pd.DataFrame(y.toarray().astype("int32"), columns=panel)
        v["unit"] = r.Index
        v["cluster"] = c[r.local : r.local + r.keep]
        v["depth"] = depth
        return v

    with ThreadPoolExecutor(4) as pool:
        out = pd.concat(list(pool.map(worker, ids.itertuples())), ignore_index=True)
    out["cluster"] = pd.Categorical(np.array(category["cluster"])[out.cluster])
    out = out.join(ann[["lineage", "name"]], on="cluster", validate="m:1")
    assert out.lineage.notna().all()
    orig = pd.read_pickle(V / ("origin22/private/" + code + ".pkl"))
    shared = sorted(set(panel) & set(orig))
    cnt = out.groupby(["unit", "cluster"], observed=True)[shared + ["depth"]].sum()
    cnt.index = cnt.index.set_levels(cnt.index.levels[1].astype(str), level=1)
    cnt = cnt.sort_index()
    known = orig.set_index(["unit", "cluster"]).sort_index()
    assert cnt.index.equals(known.index)
    np.testing.assert_array_equal(cnt, known[cnt.columns])
    if code == "282122":
        out = out.join(
            orig.drop_duplicates("unit").set_index("unit")[
                ["donor", "site", "diagnosis", "arm", "treatment", "inflammation"]
            ],
            on="unit",
            validate="m:1",
        )
    else:
        m = pd.read_pickle(V / "follow/private/meta.pkl")
        ids["gsm"] = [
            json.loads((S / z).with_name("meta.json").read_text())["name"].split("_")[0]
            for z in ids.matrix
        ]
        ids = ids.join(
            m[m.project == "GEO/GSE" + code].set_index("sample_id")[
                ["title", "characteristics_json"]
            ],
            on="gsm",
            validate="1:1",
        )
        out = out.join(ids[["title", "characteristics_json"]], on="unit")
    for field in out.select_dtypes(include=["object"]):
        out[field] = out[field].astype("category")
    out.to_pickle(Q / (code + ".pkl"))
    print(code, len(out), "done", flush=True)


if __name__ == "__main__":
    import sys

    for code in sys.argv[1:]:
        run(code)
