"""Rebuild modality counts without reading or exposing donor keys."""

from pathlib import Path
import numpy as np, pandas as pd

D = Path(__file__).resolve().parent
R = D.parents[1]
V = R / "clinical_validation"
O = D.parent / "output/F1"
U = D / "public"
for d in [U, O, O / "panels"]:
    assert not d.is_symlink()
    d.mkdir(exist_ok=True, parents=True)


def read(p):
    return pd.read_table(p, keep_default_na=False)


def save(z, n):
    z.to_csv(U / (n + ".tsv"), index=False, sep="\t", float_format="%.10g")


def build():
    d = R / "program_families/atlas/foundation"
    meta = read(d / "all_sample_strata.tsv.gz").set_index("uid")
    z = read(d / "composition_cluster.tsv.gz").set_index("uid")
    code = read(R / "reference_atlas/report/Atlas_subtypes_named_key.tsv").set_index("cluster")
    assert z.shape == (23090, 258) and code.index.is_unique and len(code) == 258
    assert (z.sum() == code["count"].reindex(z.columns)).all() and z.sum(1).eq(meta.n).all()
    assert meta.project.nunique() == 260 and meta.block.nunique() == 240
    keys = read(R / "multiomics/overview/tissue_key.tsv").set_index("tissue")
    assert keys.groupby(level=0).site14.nunique().max() == 1
    meta["site"] = meta.tissue.map(keys.site14.to_dict())
    assert meta.site.notna().all()
    k = z.groupby(meta.modality).sum().T.join(code[["lineage", "name"]])
    k.index.name = "cluster"
    k["profiles"] = k.cell + k.nucleus
    k["nuclear_share"] = k.nucleus / k.profiles
    k["class_order"] = k.groupby("lineage").nuclear_share.rank(method="first").astype(int)
    L = z.T.groupby(k.lineage).sum().T
    for data, tab in [(z, k), (L, None)]:
        if tab is None:
            tab = L.groupby(meta.modality).sum().T
            tab["profiles"] = tab.cell + tab.nucleus
            tab["nuclear_share"] = tab.nucleus / tab.profiles
            tab["named_clusters"] = k.groupby("lineage").size()
        q = data.groupby([meta.site, meta.modality]).sum().T
        c = q.xs("cell", level=1, axis=1)
        n = q.xs("nucleus", level=1, axis=1)
        raw = data.groupby(meta.block).sum()
        tab["source_groups"] = (raw > 0).sum()
        tab["regions"] = (
            data.groupby(meta.site).sum().drop(index="No site", errors="ignore") > 0
        ).sum()
        for mode, X in [("cell", c), ("nucleus", n)]:
            tab[mode + "_regions"] = (X.drop(columns="No site", errors="ignore") > 0).sum(axis=1)
        if data is L:
            t = tab.sort_values("profiles", ascending=False)
            assert (
                len(t) == 33
                and t.cell.sum() == 18770949
                and t.nucleus.sum() == 4260858
                and t.named_clusters.sum() == 258
            )
            save(t.reset_index(), "classes")
            xx = q.T.reset_index().rename(columns={"site": "region"})
            save(xx, "byRegion")
        else:
            save(tab.reset_index(), "clusters")
            regional = q.T.reset_index().rename(columns={"site": "region"})
            assert regional.iloc[:, 2:].sum().sum() == 23031807
            save(regional, "clusterRegions")
    print("Named cluster and profile counts by modality dominance")
    h = k.assign(
        dominance=np.select(
            [k.nuclear_share > 0.90, k.nuclear_share < 0.10],
            ["Nuclei >90%", "Cells >90%"],
            default="Mixed",
        )
    )
    print(
        h.groupby("dominance")[["cell", "nucleus", "profiles"]]
        .sum()
        .assign(clusters=h.groupby("dominance").size())
    )
    print(t[["named_clusters", "cell_regions", "nucleus_regions", "source_groups"]].to_string())
    p = V / "atlas_overview/public"
    paired = read(p / "pairedDesign.tsv")
    assert paired.people.tolist() == [186, 64, 60, 28, 44, 9, 12, 5]
    assert paired.study.tolist() == [
        "IBDome",
        "IBDverse",
        "E-MTAB-14509",
        "GSE148877",
        "GSE148871",
        "GSE194078",
        "GSE133028",
        "GSE138266",
    ]
    save(paired.drop(columns=["focus"]), "pairedDesign")
    subset = read(p / "gutSites.tsv")
    assert subset.dual_site_subset.sum() == 49 and subset.participants.sum() == 186
    save(subset, "gutSites")
    assert (
        "Ada, purple, n = 28" in (V / "output/F8/Legend.md").read_text()
        and "Ust, green, n = 32" in (V / "output/F8/Legend.md").read_text()
    )
    groups = pd.DataFrame(
        [("E-MTAB-14509", "Adalimumab", 28), ("E-MTAB-14509", "Ustekinumab", 32)],
        columns=["study", "treatment", "people"],
    )
    assert groups.people.sum() == paired.loc[paired.study == "E-MTAB-14509", "people"].iloc[0]
    save(groups, "psoriasis")
    for nm in ["assays", "specimens"]:
        save(read(R / f"regulatory_evidence/figure1/{nm}.tsv"), nm)
    a = read(U / "specimens.tsv").set_index("site14")
    assert a.profiles.sum() == 23031807 and read(U / "assays.tsv").entries.sum() == 3151
    key = {
        "Oral": ["Gingiva", "Oral mucosa", "Dental pulp"],
        "Joint": ["Synovium", "Joint fluid", "Cartilage"],
        "Lung": ["Lung", "Airway"],
    }
    sites = [
        "Brain",
        "Oral",
        "Lung",
        "Liver",
        "Blood",
        "Colon",
        "Joint",
        "Nose",
        "Glands",
        "Heart",
        "Stomach",
        "Kidney",
        "Skin",
        "Ileum",
    ]
    rows = []
    for site in sites:
        sources = key.get(site, [site])
        total = a.loc[sources, ["cell", "nucleus", "profiles"]].sum()
        rows.append([site, ", ".join(sources), *total.tolist()])
    save(pd.DataFrame(rows, columns=["label", "sources", "cells", "nuclei", "profiles"]), "anatomy")


if __name__ == "__main__":
    build()
