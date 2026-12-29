"""Reconstruct gene expression, complete-case clinical fields and QC for donor populations."""

from pathlib import Path
from concurrent.futures import ThreadPoolExecutor
import pandas as pd, numpy as np
from scipy.sparse import load_npz

wd = Path(__file__).resolve().parent
home = wd.parents[1]
ten = home / "program_families/atlas"
prev = home / "program_discovery/discovery"
b = ten / "foundation"


def read(x):
    return pd.read_table(
        x,
        keep_default_na=False,
        low_memory=False,
        dtype={
            "unit": str,
            "uid": int,
            "donor": str,
            "dx": str,
            "diagnosis_code": str,
            "batch": str,
        },
    )


def save(x, key):
    x.to_csv(wd / f"{key}.tsv", sep="\t", index=False, float_format="%.10g")


cats = read(home / "program_catalog/atlas13/names.tsv").set_index("signature")
fam = read(ten / "families.tsv")
fam = fam[(fam.blocks >= 2) & ~fam.sex_flag]
masks = {
    "UTY",
    "USP9Y",
    "ZFY",
    "TTTY14",
    "TBL1Y",
    "RPS4Y1",
    "DDX3Y",
    "XIST",
    "PRKY",
    "TXLNGY",
    "TSIX",
    "NLGN4Y",
    "KDM5D",
    "EIF1AY",
    "TTTY10",
    "LINC00278",
}
G = {r.family: [g for g in r.genes.split("|") if g not in masks] for r in fam.itertuples()}
genes = sorted(set(sum(G.values(), [])))


def collect():
    assert np.array_equal(
        np.load(prev / "population/archive_row.npy", mmap_mode="r"),
        np.load(home / "reference_atlas/release/analysis_rows.npy", mmap_mode="r"),
    )
    s = read(b / "strata_clinical.tsv.gz")
    r = read(b / "all_rows_lineage.tsv.gz")
    assert s.n.sum() == 23031807 and r.n.sum() == 15742936
    u = read(prev / "strata.tsv.gz")
    labels = "unit block project modality donor tissue reference_class disease diagnosis_code site treatment inflammation source_context scale".split()
    u["uid"] = u.groupby(labels, sort=False).ngroup()
    y = u.groupby(["uid", "lineage"])[["n", "ng_sum", "ng_n", "mt_sum", "mt_n"]].sum().reset_index()
    y["detect"] = y.ng_sum / y.ng_n
    y["mt"] = y.mt_sum / y.mt_n
    r = r.merge(
        y[["uid", "lineage", "n", "detect", "mt"]], on=["uid", "lineage", "n"], validate="1:1"
    )
    assert r.n.sum() == 15742936
    s = s[(s.role == "donor_count") & (s.donor != "") & (s.tissue != "")]
    by = "project modality tissue donor".split()
    s = s.sort_values(["n", "uid"], ascending=[False, True]).drop_duplicates(by)
    h = read(prev / "units.tsv.gz")[by + ["sex", "batch", "age_num"]].drop_duplicates()
    h = h[~h.duplicated(by, keep=False)]
    s = s.merge(h, on=by, how="left", validate="1:1")
    s["age_num"] = pd.to_numeric(s.age_num, errors="coerce")
    s["sex"] = s.sex.fillna("")
    s["batch"] = s.batch.fillna("")
    s["profile_n"] = s.n
    x = r[(r.n >= 20) & (r.mapped >= 10000)].merge(
        s.drop(columns=["n", "mapped"]), on=["uid", "unit"], validate="m:1"
    )
    sel = ["project", "tissue", "modality"]
    x = x[
        x.lineage.isin(
            [
                "MonoMac",
                "Endothelial",
                "Epithelial",
                "Fibroblast",
                "T",
                "B",
                "NK",
                "DC",
                "Mural",
                "Mast",
                "Plasma",
                "Neutrophil",
            ]
        )
        & (~x.tissue.isin(["blood", "PBMC"]))
    ].copy()
    x = x[x.groupby("uid").lineage.transform("nunique") >= 2]
    x = x[x.groupby(sel + ["lineage"]).uid.transform("size") >= 12].reset_index(drop=True)
    print(
        "Selection",
        len(x),
        x.uid.nunique(),
        x.project.nunique(),
        x.block.nunique(),
        x.n.sum(),
        flush=True,
    )
    Z = np.zeros((len(x), len(genes)), dtype="f") * np.nan
    full = read(ten / "cells/genes.tsv").gene
    ids = pd.Index(full).get_indexer(genes)
    assert ids.min() >= 0
    meas = load_npz(ten / "cells/measured.npz").tocsr()
    units = read(home / "reference_atlas/release/units.tsv")

    def process(item):
        k, h = item
        mid = units.index[units.unit == k][0]
        mask = meas.getrow(mid)[:, ids].toarray().flatten().astype(bool)
        cnt = load_npz(b / "by_class" / f"{k}.npz")[h.unit_row.values]
        assert np.allclose(cnt.sum(1).A1, h.mapped)
        Z[np.ix_(h.index, mask)] = np.log2(
            1 + cnt[:, ids[mask]].toarray() * 1e6 / h.mapped.to_numpy()[:, None]
        )

    with ThreadPoolExecutor(6) as pool:
        list(pool.map(process, x.groupby("unit")))
    save(x, "source_rows")
    np.savez_compressed(wd / "logcpm.npz", Z=Z, genes=np.array(genes))
    save(
        pd.DataFrame(
            [(k, cats.loc[k, "name"], j + 1, g) for k, v in G.items() for j, g in enumerate(v)],
            columns=["key", "program", "rank", "gene"],
        ),
        "signatures",
    )


if __name__ == "__main__":
    collect()
