from records import *
from names.ontology import LABEL
import sqlite3, re

release = Path("release")


def tab(k, **kw):
    return pd.read_csv(k, sep="\t", keep_default_na=False, **kw)


def distinct(a):
    return a[a != ""].nunique()


d = tab("core/clinical.tsv.gz", dtype={"diagnosis_code": str})
q = tab("core/atlas.tsv")
ex = {
    v["project"]: v
    for t in ["technical/other_projects.tsv", "rescue/projects.tsv"]
    for v in read(t)
}
p1 = {
    k: next(p for p in projects if p.startswith(m))
    for k, m in [("GEO/GSE137029", "CELLxGENE/218ac"), ("GEO/GSE162183", "CELLxGENE/b796f")]
}
for k, v in p1.items():
    ex[k] = dict(
        status="duplicate_proxy",
        reason="Same cohort reprocessed. Selected the primary release with donor labels. See meta/matches.tsv.",
        canonical=v,
    )
P = []
for p, j in projects.items():
    a = d[d.project == p]
    n = int(a.n.sum())
    z = ex.get(p, {})
    state = "included" if n else z["status"]
    ca = p if n else "|".join(dict.fromkeys(p1.get(x, x) for x in z["canonical"].split("|")))
    P.append(
        dict(
            project=p,
            status=state,
            profiles=n,
            cell=int(a[a["mode"] == "cell"].n.sum()),
            nucleus=int(a[a["mode"] == "nucleus"].n.sum()),
            donor_codes=distinct(a.donor),
            cases=int(a[a.reference_class == "case"].n.sum()),
            controls=int(a[a.reference_class == "control"].n.sum()),
            units=a.unit.nunique(),
            previous=j["level"],
            canonical=ca,
            reason=("" if n else z["reason"]),
            block=j["block"],
            registry_codes=j["registered"],
            title=j["title"],
            url=j["url"],
        )
    )
P = pd.DataFrame(P).sort_values(["profiles", "project"], ascending=[False, True])
P.to_csv("meta/registry_379.tsv", sep="\t", index=False)
print("registration", P.groupby("status").size().to_dict())
print("old", pd.crosstab(P.previous, P.profiles > 0))


def grouping(field):
    r = []
    for k, v in d.groupby(field):
        r.append(
            dict(
                group=k,
                profiles=int(v.n.sum()),
                cell=int(v[v["mode"] == "cell"].n.sum()),
                nucleus=int(v[v["mode"] == "nucleus"].n.sum()),
                projects=len(set(v.project)),
                blocks=v.block.nunique(),
                donor_codes=distinct(v.donor),
                linked=int(v[v.donor != ""].n.sum()),
            )
        )
    return pd.DataFrame(r).sort_values("profiles", ascending=False)


groups = grouping("reference_class")
tech = grouping("mode")
groups.to_csv("meta/reference_class.tsv", sep="\t", index=False)
l = tab("clusters/lineage_summary.tsv")
l.insert(1, "label", l.lineage.map(LABEL))
l0 = tab("names/annotation_qc.tsv")
l = l.merge(
    l0[["lineage", "subtyped_clusters", "subtyped_profiles", "unpartitioned_profiles"]],
    on="lineage",
)
s = tab("clusters/cluster_summary.tsv").merge(tab("names/subtypes.tsv"), on="cluster")
s["kind"] = np.where(
    s.cluster.str.endswith(".00"),
    "unresolved_pool",
    np.where(s.confidence == "low", "provisional_cluster", "named_cluster"),
)
s.loc[s.kind == "unresolved_pool", "name"] = (
    s.loc[s.kind == "unresolved_pool", "lineage"].map(LABEL) + " (unresolved)"
)
s = s.merge(
    tab("names/cluster_support.tsv")[
        ["cluster", "paired_donors", "projects_ge3_donors", "markers_majority_positive"]
    ],
    on="cluster",
    how="left",
)
s = s.merge(
    tab("names/evidence.tsv")[
        [
            "cluster",
            "top_tissue",
            "top_tissue_fraction",
            "top_project",
            "top_project_fraction",
            "lineage_review",
        ]
    ],
    on="cluster",
)
s["support"] = s["support"].round(4)
s = s.sort_values("cluster")
C = s[s.kind != "unresolved_pool"].copy()
print(
    "names",
    s.groupby("kind").n.agg(["sum", "size"]),
    s.groupby("confidence").n.agg(["sum", "size"]),
)
print("n labels", s[s.kind == "named_cluster"].name.nunique(), len(l), len(C))
states = tab("names/marker_support.tsv")
sig = states[
    (states.name_marker == 1)
    & (states.paired_donors >= 3)
    & (states.donor_positive > states.paired_donors * 0.5)
    & (states.projects_positive_ge3 >= 2)
]
print(
    "signal", sig.cluster.nunique(), len(set(sig.cluster) & set(C[C.confidence != "low"].cluster))
)
conf = tab("meta/block_validation.tsv")
print("validation", conf[conf.origin == conf.predicted].n.sum(), conf.n.sum())
ta = tab("clusters/strata.tsv.gz")
print(
    "donor",
    d[d.donor != ""].donor.nunique(),
    d[d.donor != ""].n.sum(),
    "distinct blocks",
    d.block.nunique(),
    "units",
    d.unit.nunique(),
)
print(tech.to_string(index=False))
print(groups.to_string(index=False))
print(
    "scale",
    d.groupby("scale").n.sum().to_dict(),
    "drop",
    q[["same_sample", "removed_context", "removed_matches", "multiplet", "final"]].sum().to_dict(),
)
assert d.n.sum() == P.profiles.sum() == l.n.sum() == s.n.sum() == ta.n.sum() == 27327813
assert len(P) == 379 and len(C) == 324
assert set(C.cluster) == set(states.cluster)
for nm, frame in dict(
    lineages=l, clusters=s, projects=P, clinical_groups=groups, technologies=tech
).items():
    frame.to_csv(release / (nm + ".tsv"), sep="\t", index=False)
con = sqlite3.connect(release / "HiMOHub_atlas.sqlite")
tables = dict(
    project=P,
    profile_stratum=ta,
    source_stratum=d,
    lineage=l,
    cluster=s,
    marker=states,
    cell_state=tab("names/state_support.tsv"),
    unit=tab(release / "units.tsv"),
    evidence=tab("names/evidence.tsv"),
    cross_validation=conf,
)
for name, v in tables.items():
    v.to_sql(name, con, if_exists="replace", index=False, chunksize=15000)
for name, cols in [
    ("profile_stratum", "cluster,project"),
    ("source_stratum", "project,reference_class"),
    ("source_stratum", "donor"),
    ("profile_stratum", "donor"),
    ("marker", "gene"),
    ("marker", "cluster"),
    ("unit", "unit"),
    ("cluster", "cluster"),
]:
    con.execute(
        "CREATE INDEX IF NOT EXISTS "
        + name
        + "_"
        + cols.split(",")[0]
        + " ON "
        + name
        + "("
        + cols
        + ")"
    )
print("sqlite", con.execute("pragma integrity_check").fetchone(), time.ctime())
con.close()
