"""Panel B and E summaries from the named, frozen sc/sn population."""

from pathlib import Path
import pandas as pd, numpy as np

here = Path(__file__).resolve().parent
root = here.parents[1]
D = root / "HiMOHub_step10/atlas/foundation"
d = pd.read_table(D / "all_sample_strata.tsv.gz", keep_default_na=False).set_index("uid")
k = pd.read_table(root / "HiMOHub_step8/report/Atlas_subtypes_named_key.tsv").set_index("cluster")
cells = pd.read_table(D / "composition_cluster.tsv.gz").set_index("uid")
canon = pd.read_table(root / "HiMOHub_step14/overview/tissue_key.tsv", keep_default_na=False)
d["site"] = d.tissue.map(canon.set_index("tissue").site14.to_dict())
assert len(d) == len(cells) == 23090 and cells.sum().sum() == 23031807 and d.site.notna().all()
assert cells.sum(1).eq(d.n).all() and (cells.sum() == k["count"].reindex(cells.columns)).all()
assert (
    d.project.nunique() == 260
    and d.block.nunique() == 240
    and len(k) == 258
    and k.lineage.nunique() == 33
)
c = cells.groupby(d.modality).sum().T.join(k[["lineage", "color", "name"]])
c.to_csv(here / "clusters.tsv", sep="\t")
b = c.groupby("lineage")[["cell", "nucleus"]].sum()
b["total"] = b.sum(axis=1)
b["nuclear_fraction"] = b.nucleus / b.total
b["clusters"] = c.groupby("lineage").size()
b = b.sort_values("total", ascending=False)
assert b.cell.sum() == 18770949 and b.nucleus.sum() == 4260858
print(b.to_string())
b.to_csv(here / "classes.tsv", sep="\t")
d = d[(d.role == "donor_count") & (d.modality == "cell") & (d.site != "No site")].copy()
summary = []
support = []
for g in ["T", "MonoMac", "Epithelial", "Fibroblast"]:
    tab = k[k.lineage == g].copy()
    tab["marker"] = tab.name.str.split("+").str[0]
    if g == "T":
        tab.loc["T.06", "marker"] = "T.06"
    z = cells.loc[d.index, tab.index].T.groupby(tab.marker).sum().T
    # Sum by source-specific donor and site. Count only once per site, no pooling across source groups.
    z = z.groupby([d.block, d.donor, d.site]).sum()
    z = z[z.sum(1) >= 40]
    per = z.div(z.sum(1), axis=0) * 100
    for site, q in per.groupby(level="site"):
        med = q.median()
        t = z.loc[q.index]
        support.append(
            [g, site, len(q), q.index.get_level_values("block").nunique(), t.sum().sum()]
        )
        for marker in med.index:
            summary.append(
                [
                    g,
                    site,
                    marker,
                    len(q),
                    q.index.get_level_values("block").nunique(),
                    t.sum().sum(),
                    t[marker].sum(),
                    med[marker],
                    q[marker].quantile(0.25),
                    q[marker].quantile(0.75),
                ]
            )
s = pd.DataFrame(support, columns="class site donor_ids blocks cells".split())
s.to_csv(here / "denominators.tsv", sep="\t", index=False)
for metric in ["donor_ids", "blocks"]:
    print(s.pivot(index="site", columns="class", values=metric).fillna(0).astype(int).to_string())
z = pd.DataFrame(
    summary, columns="class site marker donor_ids blocks cells subset median p25 p75".split()
)
z.to_csv(here / "site_shares.tsv", sep="\t", index=False)
