from base import *

# Historical source workbook. The final registration panel is in figure assembly.
q = WorkbookData(1)
s = get(d, "specimens")
cl = get(d, "classes")
k = get(d, "clusters")
wheel = get(d, "wheel")
p = get(d, "assays")
for z in [s, cl, k, wheel]:
    assert z.profiles.sum() == 23031807
for z in [s, cl, k]:
    assert z.cell.sum() == 18770949 and z.nucleus.sum() == 4260858
assert len(cl) == 33 and len(k) == 258 and len(wheel) == 258
eq(cl.set_index("lineage").profiles.sort_index(), k.groupby("lineage").profiles.sum())
eq(wheel.class_angle, wheel.lineage.map(cl.set_index("lineage").named_clusters) * 360 / 258, 1e-6)
assert wheel.composition.value_counts().to_dict() == {"Cell": 167, "Mixed": 15, "Nucleus": 76}
assert p.entries.sum() == 3151 and len(p) == 25
q.raw(
    "A",
    "A | Selected sites",
    d,
    "anatomy",
    "Fourteen displayed sites or site groups. The sources field lists the anatomical components, not a count of studies.",
)
q.raw(
    "A",
    "A | All sites",
    d,
    "specimens",
    "Unpooled site labels. Counts of source groups and projects are site specific and cannot be added across rows.",
)
q.raw(
    "A, B",
    "AB | Profiles by class",
    d,
    "byRegion",
    "Cell or nucleus counts per anatomical region and class. These are profiles, not study participants.",
)
q.raw(
    "B",
    "B | Classes",
    d,
    "classes",
    "The segment radii encode within-class proportions. The sector spans 360° × named clusters / 258.",
)
q.raw(
    "B, C",
    "BC | Named clusters",
    d,
    "clusters",
    "Only named clusters were analyzed. Group labels can recur. Nuclear share is nuclei / profiles.",
)
q.raw(
    "B",
    "B | Outer ring",
    d,
    "wheel",
    "Clockwise tick centers in degrees. Cell or nucleus denotes >90% for that technology. Mixed denotes ≥10% for both.",
)
q.raw(
    "C",
    "C | Global map",
    rep,
    "Atlas_global_lineages",
    "Colors and display anchors for the global embedding. Anchors identify a dense region and need not coincide with the weighted center.",
)
q.raw(
    "C",
    "C | Local labels",
    r / "regulatory_evidence" / "figure1",
    "map_labels",
    "Individual cluster counts and colors for the four local maps. Anchor indicates which duplicate labels are printed. Positions are plot coordinates.",
)
q.add(
    "C",
    "C | Occupied bins",
    rd(w / "centers.tsv"),
    "reference_atlas/report/global.tsv.gz and within.tsv.gz",
    "Count-weighted mean bin locations. Fig1C_coordinates.zip supplies all occupied bins, summed over assay and sample annotations. Each local map uses its own coordinates.",
)
q.raw(
    "D",
    "D | Assay directory",
    d,
    "assays",
    "Frozen study–assay registrations. Entries overlap across categories. An entry does not imply eligibility for the single-cell atlas or for a specific comparison.",
)
q.raw(
    "E",
    "E | Paired cohorts",
    d,
    "pairedDesign",
    "Counts of participants within each study. A donor match alone does not establish simultaneous sampling.",
)
q.raw(
    "E",
    "E | IBDome",
    d,
    "gutSites",
    "Participants with same-day serum, tissue and histology. The dual-site count is a subset. In 46 of 49 cases the dual-site day coincided with the index visit.",
)
q.raw(
    "E",
    "E | Psoriasis",
    d,
    "psoriasis",
    "Participants with skin and whole blood collected at a shared study visit, by drug.",
)
for code, scope, n, src, note in [
    (
        "A",
        "Atlas sampling",
        "23,031,807 profiles in 260 projects and 240 source groups",
        "anatomy.tsv, specimens.tsv",
        "Selected anatomical groups overlap neither with one another nor with the omitted categories.",
    ),
    (
        "B",
        "Profiles and clusters",
        "18,770,949 cells and 4,260,858 nuclei in 258 named clusters",
        "wheel.tsv, clusters.tsv, classes.tsv",
        "Sector angles count clusters. Radial lengths represent assay fractions within class.",
    ),
    (
        "C",
        "Global and local UMAPs",
        "Global 23,031,807. Local 3,368,528 epithelial, 7,065,374 T, 3,575,700 monocytic/macrophage and 1,317,704 fibroblast profiles",
        "reference_atlas/report/global.tsv.gz and within.tsv.gz",
        "All occupied bins are supplied separately. Four local maps show subsets of the global map.",
    ),
    (
        "D",
        "Assay directory",
        "3,151 registrations, 25 assay categories",
        "assays.tsv",
        "Study–assay entries can share a study.",
    ),
    (
        "E",
        "Clinical matching",
        "8 studies, individually n = 186, 64, 60, 28, 44, 9, 12 and 5 participants",
        "pairedDesign.tsv, gutSites.tsv, psoriasis.tsv",
        "Matched by calendar day, visit or donor code, depending on study.",
    ),
]:
    q.check(
        code,
        scope,
        "Descriptive, no inferential test",
        n,
        "Not applicable",
        ("cellular_landscape/design/public/" if code != "C" else "") + src,
        note,
    )
q.write()
