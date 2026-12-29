"""Extract masked UMI-normalised sums by donor, visit and named cluster."""

from pathlib import Path
from concurrent.futures import ThreadPoolExecutor
import json
import pandas as pd, numpy as np
from scipy import sparse as sp

D = Path(__file__).resolve().parent
W = D.parent
S = W.parent / "reference_atlas"
P = W / "perstudy"
Q = D / "private"
O = D / "public"
panels = {
    "Inflammatory pool": "IL6 CXCL1 CCL2 IL11 MMP3 CXCL8",
    "IFN response": "IFI44L ISG15 IFIT1 IFIT3 MX1 OAS1 OAS3 STAT1",
    "CXCR3 ligands": "CXCL9 CXCL10",
    "Cytotoxicity": "GZMA GZMB GNLY PRF1",
    "C1q": "C1QA C1QB C1QC",
    "IgG": "IGHG1 IGHG2 IGHG3 IGHG4",
    "T retention markers": "CD69 CXCR6 ITGAE ITGA1 ZNF683",
    "Vascular adhesion": "SELE SELP ICAM1 VCAM1",
    "Vascular junctions": "CDH5 CLDN5 ESAM JAM2",
    "Matrix synthesis": "COL1A1 COL1A2 COL3A1 COL6A1",
    "IL1 and alarmins": "IL1B S100A8 S100A9 S100A12",
}
genes = list(dict.fromkeys(" ".join(panels.values()).split()))
from atlas import fam

genes = list(
    dict.fromkeys(
        genes
        + "|".join(fam.genes).split("|")
        + "S100A7 PI3 LCN2 SERPINB3 SERPINB4 TFF1 TFF2 MUC5AC MUC6 AQP5 CLDN18 KRT7 PGC".split()
    )
)
units = pd.read_table(P / "units.tsv")
cat = pd.read_table(W / "design/public/clusters.tsv").set_index("cluster")
assert len(cat) == 258 and cat.profiles.sum() == 23031807
codes = ["278330", "228421", "209635", "296117", "302339", "303481", "8322", "282122"]


def process(code):
    u = units[units.project.str.endswith(code) & (units.keep > 0)].copy()
    assert u.id.nunique() == 1 and u.scale.eq("counts").all()
    ref = np.load(S / "release/analysis_rows.npy", mmap_mode="r")
    assert len(ref) == 23031807
    cell = np.load(P / "data" / str(u.id.iat[0]) / "cell.npz")
    assert np.array_equal(cell["row"], np.concatenate([ref[a:b] for a, b in zip(u.a, u.b)]))
    assert np.array_equal(cell["unit"], np.repeat(u.index, u.keep))
    category = json.loads((P / "categories.json").read_text())
    assert np.min(cell["cluster"]) >= 0
    cluster = np.array(category["cluster"])[cell["cluster"]]
    assert np.isin(cluster, cat.index).all()
    tech = np.unique(np.array(category["modality"])[cell["modality"]])
    assert len(tech) == 1
    rn = (P / "genes.txt").read_text().splitlines()
    cv = np.load(P / "cover.npy", mmap_mode="r")[u.index].all(0)
    ix = pd.Index(rn).get_indexer(genes)
    missing = [g for g, v in zip(genes, ix) if v < 0 or not cv[v]]
    if missing:
        print(code, "missing", len(missing), flush=True)
    assert (ix >= 0).all()
    files = pd.DataFrame(
        [json.loads((S / r).with_name("meta.json").read_text()) for r in u.matrix], index=u.index
    )
    if code not in ["296117", "282122", "8322"]:
        info = pd.read_pickle(W / "follow/private/meta.pkl")
        lookup = info[info.project == u.project.iat[0]].set_index("sample_id")
        keys = next(
            y
            for y in [
                files[v].str.extract("(GSM[0-9]+)")[0]
                for v in ["name", "source_name", "gsm"]
                if v in files
            ]
            if y.isin(lookup.index).all()
        )
        assert keys.is_unique
        files = lookup.loc[keys, ["title", "characteristics_json"]].set_axis(u.index)

    def worker(r):
        unit = S / "core/units" / r.unit
        assert r.a == np.searchsorted(ref, r.start) and r.b == np.searchsorted(ref, r.stop)
        sl = np.load(unit / "final.npy")[ref[r.a : r.b] - r.start]
        x = sp.load_npz(S / r.matrix).tocsr()[sl]
        assert len(sl) == r.keep and (x.data >= 0).all() and (x.data == np.floor(x.data)).all()
        depth = x.sum(1).A1
        assert (depth > 0).all()
        mp = np.load(unit / "genes.npy")
        mapping = pd.Index(ix).get_indexer(mp)
        i = np.where(mapping >= 0)[0]
        z = x @ sp.csr_matrix((np.ones(len(i)), (i, mapping[i])), shape=(x.shape[1], len(ix)))
        m = pd.DataFrame(dict(unit=r.Index, cluster=cluster[r.local : r.local + r.keep]))
        if code == "296117":
            a = (
                pd.read_table((S / r.matrix).with_name("obs.tsv.gz"))
                .iloc[sl]
                .reset_index(drop=True)
            )
            m = pd.concat([m, a[["donor", "phase", "drug"]]], axis=1)
        g = m.groupby(m.columns.to_list(), sort=False).ngroup().values
        B = sp.csr_matrix((1e4 / depth, (g, np.arange(len(g)))))
        a = m.drop_duplicates().reset_index(drop=True)
        y = pd.DataFrame((B @ z).toarray(), columns=genes)
        y["profiles"] = np.bincount(g)
        return pd.concat([a, y], axis=1)

    with ThreadPoolExecutor(4) as pool:
        y = pd.concat(list(pool.map(worker, u.itertuples())), ignore_index=True)
    y[missing] = np.nan
    assert y.profiles.sum() == len(cluster)
    if code == "282122":
        b = pd.read_pickle(W / "origin22/private/282122.pkl").set_index(["unit", "cluster"])
        a = y.set_index(["unit", "cluster"]).loc[b.index]
        assert np.array_equal(a.profiles, b.cells)
        for g in panels["Inflammatory pool"].split():
            np.testing.assert_allclose(a[g], b["n_" + g], atol=1e-5, rtol=1e-5)
    pd.to_pickle((y, files, tech[0]), Q / (code + ".pkl"))
    print(code, tech[0], len(cluster), len(y), flush=True)


if __name__ == "__main__":
    for code in codes:
        process(code)
