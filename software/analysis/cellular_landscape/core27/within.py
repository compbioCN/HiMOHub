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
    from members import family, pair

    by = {
        "Pair": pair,
        "Epi": [v for v in family("Epithelial stress") if v not in pair],
        "Myeloid": [v for v in family("S100 response") if v not in pair],
    }
    assert not (set(by["Epi"]) & set(by["Myeloid"]))
    ix = [pd.Index(rn).get_indexer(by[k]) for k in by]
    assert all((v >= 0).all() and cv[v].sum() >= 0.8 * len(v) for v in ix)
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
        z = np.array([x[:, np.isin(mp, v)].sum(1).A1 for v in ix]).T
        t = pd.DataFrame(z, columns=by)
        t["cluster"] = cluster[r.local : r.local + r.keep]
        t["unit"] = r.Index
        t = t[t.cluster.map(cat.lineage).isin(["Epithelial", "MonoMac"])]
        d = depth[t.index]
        t["bin"] = np.floor(np.log2(d) * 4)
        for s in ["Epi", "Myeloid"]:
            t[s] = np.log1p(t[s] * 1e4 / d)
        t["pos"] = (t.Pair >= 1).astype(int)
        return (
            t.groupby(["unit", "cluster", "bin", "pos"])
            .agg(n=("unit", "size"), Epi=("Epi", "mean"), Myeloid=("Myeloid", "mean"))
            .reset_index()
        )

    with ThreadPoolExecutor(5) as pool:
        y = pd.concat(list(pool.map(worker, u.itertuples())), ignore_index=True)
    if code == "282122":
        _, d = pd.read_pickle(W / "core24/private/link.pkl")
        link = pd.concat([d.set_index(c).donor for c in ["unit", "unit_end"]])
    elif code == "302339":
        link = files.characteristics_json.str.extract(
            'subject identity: (.*?)"', expand=False
        ).replace("cood8", "copd8")
    else:
        link = files.title.str.split("-" if code == "228421" else "_").str[0]
    assert link.index.is_unique
    y["donor"] = y.unit.map(link)
    y = y.dropna(subset=["donor"])
    y["lineage"] = y.cluster.map(cat.lineage)
    y.to_pickle(Q / ("joint" + code + ".pkl"))
    print(code, len(y), y.donor.nunique(), flush=True)


if __name__ == "__main__":
    for c in ["278330", "228421", "302339", "282122"]:
        process(c)
