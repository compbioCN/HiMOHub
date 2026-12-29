"""Matched-donor intensity and allocation are distinct. Reconcile previous source rosters."""

from analyze import *

z = read(D / "contrasts.tsv")
prior = {
    p
    for t in ["studies", "weights"]
    for v in read(path(27, "core27/public/Source27_" + t + ".tsv")).projects
    for p in v.split("|")
}
z["pooled_prior"] = z.source_id.isin(z.loc[z.project.isin(prior), "source_id"])
x = pd.read_pickle(D / "private_scores.pkl")
k = ["contrast", "donor", "group"]
wide = x[x.cluster == "MonoMac"].merge(
    x[x.cluster == "T"], on=k, suffixes=["_M", "_T"], validate="one_to_one"
)
fields = []
for p in ["IFN", "S100"]:
    wide[p + "_intensity"] = (wide[p + "_M"] + wide[p + "_T"]) / 2
    wide[p + "_allocation"] = wide[p + "_M"] / (wide[p + "_M"] + wide[p + "_T"])
    fields.extend([p + "_intensity", p + "_allocation", p + "_M", p + "_T"])
wide = wide.dropna(subset=fields).copy()
wide["gap"] = wide.S100_allocation - wide.IFN_allocation
fields += ["gap"]
f = wide.groupby(["contrast", "group"])[fields].mean()
base = f.xs(0, level="group")
post = f.xs(1, level="group")
n = wide.groupby(["contrast", "group"]).size().unstack()
comp = (
    (post - base)
    .assign(average_gap=(post.gap + base.gap) / 2, n1=n[1], n2=n[0])
    .reset_index()
    .merge(z)
)
comp = comp[comp.control_design & comp.eligible_source & comp.n1.ge(3) & comp.n2.ge(3)]
save(comp, "matched_contrasts.tsv")
out = []
for sub, v in [
    ("All", comp),
    ("Added", comp[comp.added == 1]),
    (
        "Additional donor comparisons outside the discovery and tissue analyses",
        comp[(comp.added == 1) & ~comp.discov_prior & ~comp.pooled_prior],
    ),
]:
    src = (
        v.groupby(["source_id", "id"])[fields + ["average_gap"]].mean().groupby("source_id").mean()
    )
    for col in src.columns:
        out.append(dict(subset=sub, endpoint=col, **test(src[col])))
r = pd.DataFrame(out)
r["q"] = bh(r.p)
save(r, "matched_effects.tsv")
print(r[(r.subset == "All") | (r.endpoint == "average_gap")].to_string(index=False))
print(
    comp[comp.added == 1][
        ["id", "case", "reference", "tissue", "project", "discov_prior", "pooled_prior", "n1", "n2"]
    ].to_string(index=False)
)
# First test each assay separately. A single source may supply both assays.
e = (
    pd.read_table(D / "programs.tsv.gz")
    .merge(read(D / "models.tsv")[["key", "contrast", "cluster"]])
    .merge(z)
)
e = e[
    e.control_design
    & e.eligible_source
    & e.p.notna()
    & e.cluster.isin(["Total", "MonoMac", "T"])
    & e.program.isin(["Interferon response", "S100 inflammatory response"])
]
g = (
    e.groupby(["source_id", "id", "modality", "cluster", "program"])
    .delta.mean()
    .groupby(["source_id", "modality", "cluster", "program"])
    .mean()
    .reset_index()
)
r = pd.DataFrame(
    [
        dict(modality=modality, cluster=cl, program=pr, **test(df.delta))
        for (modality, cl, pr), df in g.groupby(["modality", "cluster", "program"])
    ]
)
r["q"] = bh(r.p)
save(r, "assays.tsv")
print(r.to_string(index=False))
