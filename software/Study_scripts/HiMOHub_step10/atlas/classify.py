"""Report overlapping patterns, with block replication kept separate from diagnosis labels."""

from lib import *

y = df("family_effects.tsv.gz")
f = df("families.tsv")
m = df("membership.tsv")
b = df("refit.tsv")
x = df("foundation/all_sample_strata.tsv.gz")
x["tissue_state"] = (
    x.inflammation.str.lower()
    .replace(
        {"non_inflamed": "uninflamed", "non_pathological": "nonpathological", "healthy": "healthy"}
    )
    .replace("", "unknown")
)
x["role_detail"] = np.select(
    [
        x.treatment.eq("Post"),
        x.reference_class.isin(
            ["same_donor_reference", "disease_reference", "adjacent_cancer_reference"]
        ),
        x.reference_class.eq("control")
        & ((x.disease.str.lower() == "healthy") | (x.tissue_state == "healthy")),
        x.reference_class.eq("control") & x.disease.eq("normal"),
        x.reference_class.eq("control"),
        x.reference_class.eq("case") & x.tissue_state.eq("uninflamed"),
        x.reference_class.eq("case"),
    ],
    [
        "post_treatment",
        "internal_or_adjacent",
        "explicit_healthy",
        "source_normal",
        "study_control",
        "disease_uninflamed",
        "case",
    ],
    default="other_context",
)
write(x, "foundation/strata_clinical.tsv.gz")
write(
    x.groupby(
        ["role_detail", "reference_class", "tissue_state", "treatment", "modality"], as_index=False
    ).agg(strata=("uid", "size"), profiles=("n", "sum")),
    "foundation/role_counts.tsv",
)
counts = x[x.role == "donor_count"]
assert counts.n.sum() == 15742936
print(counts.donor.nunique(), x.groupby("role_detail").n.sum())
print("total", len(x), len(counts), len(b))
used = read(prev / "viz/used.tsv")
print(
    "modelled",
    len(used),
    used.donor.nunique(),
    used.n.astype(int).sum(),
    used.project.nunique(),
    used.block.nunique(),
)
print("types of comparisons", used.modality.value_counts())
u = y.query('split=="disease"').copy()
u = u[(u.cluster != "Total")]
u["sign"] = np.where(u.beta > 0, "+", "-")
s = u[u.q < 0.05]
r = s.groupby(["program", "dx", "cluster", "sign"], as_index=False).agg(
    distinct_source=("block", "nunique"),
    contrasts=("block", "size"),
    min_beta=("beta", "min"),
    max_beta=("beta", "max"),
    min_q=("q", "min"),
)
write(r, "family_associations.tsv")
rows = []
for g in f.itertuples():
    v = m[m.family == g.family]
    a = s[s.program == g.family]
    z = r[r.program == g.family]
    w = b[b.family == g.family]
    t = v[v.cluster.str.contains(r"\.")]
    n = 0
    for _, h in a.groupby(["cluster", "sign"]):
        if h.dx.nunique() >= 2 and h.block.nunique() >= 2:
            n += 1
    rows.append(
        [
            g.family,
            g.lead,
            g.blocks,
            g.factors,
            g.sex_flag,
            g.diseases,
            g.lineages,
            g.tissues,
            t.cluster.nunique(),
            z.dx.nunique(),
            len(z),
            n,
            len(z[z.distinct_source >= 2]),
            g.blocks >= 3 and g.tissues == 1,
            g.blocks >= 3
            and g.lineages == 1
            and t.cluster.nunique() == 1
            and t.block.nunique() >= 3,
            w.jaccard[w.split == "block"].median(),
            w.jaccard[w.split == "dx"].median(),
        ]
    )
out = pd.DataFrame(
    rows,
    columns="family lead groups factors sex_flag dx_tags classes tissues named_clusters significant_dx associations shared_disease_effects replicated_at_fixed_dx one_tissue one_subtype study_stability disease_stability".split(),
)
write(out, "family_patterns.tsv")
print(
    out.loc[
        out.associations.gt(0),
        [
            "family",
            "lead",
            "significant_dx",
            "associations",
            "shared_disease_effects",
            "replicated_at_fixed_dx",
        ],
    ].to_string(index=False)
)
print("restricted", out.one_tissue.sum(), out.one_subtype.sum())
print("contrasts", y.groupby("split").size())
print(df("coupled.tsv").query("pair==0 and q<.05").block.nunique())
