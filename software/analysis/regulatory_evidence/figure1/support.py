"""Verify whether the naming marker is higher within the annotated group than in lineage peers."""

from pathlib import Path
import pandas as pd, numpy as np, scipy.sparse as sp

here = Path(__file__).resolve().parent
root = here.parents[1]
D = root / "program_families/atlas/foundation"
rel = root / "reference_atlas/release"
src = root / "program_discovery/discovery/pseudobulk"
k = pd.read_table(root / "reference_atlas/report/Atlas_subtypes_named_key.tsv").set_index("cluster")
tissue = pd.read_table(root / "multiomics/overview/tissue_key.tsv", keep_default_na=False)
d = pd.read_table(D / "all_sample_strata.tsv.gz", keep_default_na=False).set_index("uid")
d["site"] = d.tissue.map(tissue.set_index("tissue").site14.to_dict())
d = d[(d.role == "donor_count") & (d.modality == "cell")]
v = pd.read_table(D / "all_rows_cluster.tsv.gz", keep_default_na=False)
assert v.n.sum() == 15742936
base = pd.read_table(here / "site_shares.tsv")
base = base[
    base.site.isin(["Airway", "Lung", "Colon", "Ileum", "Gingiva", "Skin", "Endometrium"])
    & ~base.marker.isin(["T.06"])
]
b = base.rename(columns={"class": "group"})
v = v[v.lineage.isin(b.group)].merge(
    d[["block", "site", "donor"]], left_on="uid", right_index=True, how="inner"
)
v = v[v.site.isin(b.site)].copy()
assert v.donor.ne("").all()
k["marker"] = k.name.str.split("+").str[0]
k.loc["T.06", "marker"] = "T.06"
v["tag"] = v.cluster.map(k.marker)
meta = pd.read_table(rel / "units.tsv")
known = sp.load_npz(rel / "measured_genes.npz").tocsr().astype(bool)
features = pd.Index(pd.read_table(root / "reference_atlas/core/genes.tsv").gene)
marks = sorted(set(b.marker) & set(features))
b = b[b.marker.isin(marks)]
cols = features.get_indexer(marks)
assert len(features) == known.shape[1] and cols.min() >= 0
parts = []
for unit, h in v.groupby("unit"):
    u = int(meta.index[meta.unit == unit][0])
    m = sp.load_npz(src / (unit + ".npz")).tocsr()
    ix = h.unit_row.to_numpy()
    assert (m.sum(axis=1).A1[ix] == h.mapped).all()
    tab = h.copy()
    tab[marks] = m[:, cols][ix].toarray().astype(float)
    tab.loc[:, np.array(marks)[~known[u, cols].toarray().ravel()]] = np.nan
    parts.append(tab)
v = pd.concat(parts, ignore_index=True)
records = []
for r in b.itertuples():
    ll = v[(v.site == r.site) & (v.lineage == r.group)].copy()
    ll["inside"] = ll.tag == r.marker
    groups = ll.groupby(["block", "donor"])
    raw = groups.n.sum()
    raw = raw[raw >= 40]
    ids = raw.index
    assert len(ids) == r.donor_ids and raw.sum() == r.cells
    broken = ll.assign(_miss=ll[r.marker].isna()).groupby(["block", "donor"])._miss.any()
    ids = ids.difference(broken.index[broken])
    a = ll.groupby(["block", "donor", "inside"])[["n", "mapped", r.marker]].sum()
    if a.index.get_level_values("inside").nunique() < 2:
        records.append([r.group, r.site, r.marker, r.median, len(ids), 0, np.nan, np.nan, np.nan])
        continue
    inn = a.xs(True, level="inside").reindex(ids, fill_value=0)
    out = a.xs(False, level="inside").reindex(ids, fill_value=0)
    good = (inn.n >= 5) & (out.n >= 5) & (inn.mapped > 0) & (out.mapped > 0)
    inn = inn[good]
    out = out[good]
    c1 = 1e6 * inn[r.marker] / inn.mapped
    c2 = 1e6 * out[r.marker] / out.mapped
    diff = np.log2((1 + c1) / (1 + c2))
    records.append(
        [
            r.group,
            r.site,
            r.marker,
            r.median,
            len(ids),
            len(inn),
            c1.median(),
            c2.median(),
            diff.median(),
        ]
    )
a = pd.DataFrame(
    records,
    columns="lineage site marker median_share assayed_donors paired_donors median_inside_cpm median_outside_cpm median_log2_ratio".split(),
)
a.to_csv(here / "marker_all.tsv", sep="\t", index=False)
print(a[a.median_share >= 10].round(2).to_string(index=False))
