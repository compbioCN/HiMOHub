"""Count same-donor pairs, without using expression values or fitting a model."""

from pathlib import Path
import sys
import h5py
import pandas as pd

here = Path(__file__).resolve().parent
release = here.parent / "reference_atlas" / "release"
sys.path.insert(0, str(release))
from figure_selection import allowed_clusters, figure_mask

# Freeze the same population for all eligibility checks, including broad classes.
named = allowed_clusters("named")
assert len(named) == 258 and sum(int(r["n"]) for r in named.values()) == 23_031_807

units = pd.read_csv(release / "units.tsv", sep="\t")
units = units.loc[units.block.eq("sc_1fd70461a2174d4bbc87")]
assert units.project.nunique() == 2 and set(units.scale) == {"counts"}
fields = [
    "project",
    "donor",
    "tissue",
    "reference_class",
    "disease",
    "inflammation",
    "lineage",
    "cluster",
]
parts = []
with h5py.File(release / "HiMOHub.h5ad", "r") as f:
    obs = f["obs"]
    for project, group in units.groupby("project"):
        assert (group.stop - group.start).sum() == group.stop.max() - group.start.min()
        sel = slice(group.start.min(), group.stop.max())
        t = pd.DataFrame(
            {k: obs[k + "/categories"].asstr()[:][obs[k + "/codes"][sel]] for k in fields}
        )
        assert t.project.eq(project).all()
        mask = figure_mask("named", sel.start, sel.stop)
        assert (mask == t.cluster.isin(named).to_numpy()).all()
        parts.append(t.loc[mask])
x = pd.concat(parts, ignore_index=True)
x = x[
    x.reference_class.eq("case")
    & x.disease.eq("Crohn disease")
    & x.tissue.isin(["blood", "ileum"])
    & x.donor.ne("")
].copy()
assert x.groupby(["donor", "tissue"]).project.nunique().max() == 1
sources = x.groupby(["donor", "tissue"]).project.first().unstack().dropna()
x = x.loc[x.donor.isin(sources.index)]
labels = x[x.tissue.eq("ileum")].groupby("donor").inflammation
assert labels.nunique().eq(1).all() and set(labels.first()) == {"inflamed", "uninflamed"}
status = labels.first()
assert status.equals(x[x.tissue.eq("blood")].groupby("donor").inflammation.first())
same = sources.blood.eq(sources.ileum)
# The shared status field is an outcome only. No gene scores were computed.
print("Paired profiles in named clusters:", len(x))
rows = []


def report(level, sel, min_n, ok):
    r = status[ok]
    rows.append(
        dict(
            level=level,
            required=sel,
            min_cells_per_population_per_site=min_n,
            paired_donors=len(r),
            inflamed=int(r.eq("inflamed").sum()),
            uninflamed=int(r.eq("uninflamed").sum()),
            same_accession=int(same[ok].sum()),
            linked_accessions=int((~same[ok]).sum()),
        )
    )


report("any_lineage", "blood + ileum", 1, same | ~same)
for level, field in [("lineage", "lineage"), ("named", "cluster")]:
    counts = (
        x.groupby(["donor", "tissue", field])
        .size()
        .unstack([1, 2], fill_value=0)
        .reindex(sources.index, fill_value=0)
    )
    for threshold in [10, 20, 50, 100]:
        ok = counts >= threshold
        shared = sorted(set(ok.blood.columns) & set(ok.ileum.columns))
        for pop in shared:
            both = ok.blood[pop] & ok.ileum[pop]
            if both.any():
                report(level, f"blood {pop} + ileum {pop}", threshold, both)
        if level == "lineage":
            v = ok.blood["T"] & ok.blood.MonoMac & ok.ileum["T"] & ok.ileum.MonoMac
            report(
                level,
                "blood T, MonoMac + ileum T, MonoMac, Epithelial",
                threshold,
                v & ok.ileum.Epithelial,
            )
        else:
            for pop in ["Epithelial.10", "Epithelial.11"]:
                report(
                    level,
                    f"blood T.09, MonoMac.08 + ileum {pop}",
                    threshold,
                    ok.blood["T.09"] & ok.blood["MonoMac.08"] & ok.ileum[pop],
                )
out = pd.DataFrame(rows)
assert out.paired_donors.eq(out.inflamed + out.uninflamed).all()
assert out.paired_donors.eq(out.same_accession + out.linked_accessions).all()
assert (
    out.groupby(["level", "required"])
    .paired_donors.apply(lambda c: c.is_monotonic_decreasing)
    .all()
)
print(out.loc[out.min_cells_per_population_per_site.isin([1, 20])].to_string(index=False))
out.to_csv(here / "IBDverse_pair_coverage.tsv", sep="\t", index=False)
