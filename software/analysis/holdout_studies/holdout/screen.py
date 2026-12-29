"""Local catalog screen. Public output contains project-level totals only."""

from analyze import *

G = R / "source_registry/tables"
g = pd.read_table(G / "geo_samples.tsv.gz", dtype=str, keep_default_na=False).drop_duplicates(
    ["project", "sample_id"]
)
m = pd.read_table(G / "observations.tsv.gz", dtype=str, keep_default_na=False)
s = pd.read_table(G / "studies.tsv", dtype=str, keep_default_na=False)
reg = pd.read_table(
    R / "study_harmonization/bulk/registry.tsv", dtype=str, keep_default_na=False
).set_index("project")
v18 = R / "clinical_validation"
old = set(pd.read_table(v18 / "atlas_overview/public/pairedDesign.tsv").study)
old.update(["E-MTAB-16986", "0e5c75da-7bc9-4a2c-83fc-ef1e378bd5f9"])
used = set(pd.read_table(v18 / "convergence/public/Bulk_pairs.tsv").project)
b = ["blood", "PBMC", "whole_blood", "blood_plasma", "serum"]
mixed = {}
for i, t in g.groupby("project"):
    y = t[t.tissue.isin(b)]
    d = t[~t.tissue.isin(b + [""])]
    if min(len(y), len(d)) >= 3:
        mixed[i] = [
            "GEO mixed samples",
            len(y),
            len(d),
            len(set(y.donor_id) & set(d.donor_id) - {""}),
        ]
for i, t in m[(~m.project.str.startswith("GEO/")) & m.subject_key.ne("")].groupby("project"):
    y = t[t.tissue.str.contains("blood|PBMC|serum|plasma", case=False)]
    d = t[~t.tissue.str.contains("blood|PBMC|serum|plasma", case=False) & t.tissue.ne("")]
    k = len(set(y.subject_key) & set(d.subject_key))
    if k >= 5:
        mixed[i] = ["Other paired sample index", len(y), len(d), k]
q = s[
    s.title.str.contains("blood|PBMC|peripheral", case=False)
    & s.title.str.contains(
        "paired|synovi|liver|muscle|sputum|skin|gingiv|intestin|colon|lung|CSF|cerebrospinal|kidney|fluid|joint|lavage|saliva|tissue",
        case=False,
    )
]
for project in q.project:
    if project not in mixed:
        mixed[project] = ["Title lead", None, None, None]
reason = {
    "GSE100833": "Primary CD paired by subject prefix and visit, age and sex concordant",
    "GSE119314": "Primary COPD paired by study code and visit, sex, age and arm concordant",
    "GSE104468": "Asthma cases with same sample code, PBMC and airway sites",
    "GSE124180": "Six COPD cases with three materials and concordant clinical data",
    "GSE71370": "Eight RA pairs using explicit individual and tissue",
    "E-MTAB-11144": "GPP same individual and treatment time",
    "E-MTAB-3201": "PsA same individual, synovial tissue or fluid terminology varies",
    "E-MTAB-11972": "Serum and urine protein study, Lee grade only, no RNA",
    "GSE126124": "No unique patient key in indexed characteristics, age and sex alone are insufficient",
    "GSE13932": "Blood genotype and airway expression are different assays",
    "GSE65336": "Day and dose available, no reliable matching participant key",
    "GSE345856": "Small RNA panel, no four-marker mRNA",
    "GSE164468": "Methylation rather than mRNA",
    "GSE116486": "Blood only in the indexed series",
    "GSE54837": "Blood only in the indexed series",
    "GSE179153": "No two matched tissue RNA series in the indexed table",
    "GSE104471": "Methylation companion to GSE104468",
    "GSE144521": "No confirmed matched whole-transcriptome assay",
    "GSE71370": "Eight RA pairs using explicit individual and tissue",
}
rows = []
for i, (via, n1, n2, k) in sorted(mixed.items()):
    u = s[s.project.eq(i)]
    if not len(u):
        continue
    r = u.iloc[0]
    acc = i.split("/")[-1]
    status = "Registry candidate only"
    if acc in old:
        status = "Prior paired source"
    if acc in reason:
        status = "Excluded with reason"
    if acc in ["GSE100833", "GSE119314"]:
        status = "External model"
    if acc in ["GSE104468", "GSE124180", "GSE71370", "E-MTAB-11144", "E-MTAB-3201"]:
        status = "Descriptive RNA"
    if acc == "E-MTAB-11972":
        status = "Separate protein data"
    info = reason.get(acc, "")
    if status == "Registry candidate only":
        if "单细胞" in r.modalities or "单核" in r.modalities:
            info = "No additional matched case series established within the eligible reference atlas sample index"
        else:
            info = "No confirmed paired mRNA series retained in this analysis"
    if status == "Prior paired source":
        info = "Previously used in the paired analyses, including alternate accessions"
    rows.append(
        dict(
            project=i,
            source=r.source,
            screen=via,
            blood_records=n1,
            other_records=n2,
            prelinked_codes=k,
            disposition=status,
            reason=info,
            prior_bulk_status=reg.loc[i, "status"] if i in reg.index else "",
            prior_35_sources=int(i in used),
        )
    )
d = pd.DataFrame(rows)
write(d, "screen")
paired = pd.read_table(R / "paired_tissues/study/paired_results.tsv")
t = paired[
    paired.group_A.str.contains("blood|PBMC", case=False)
    ^ paired.group_B.str.contains("blood|PBMC", case=False)
]
z = t.groupby("project").pairs.max().reset_index(name="max_pairs")
z.to_csv(C / "named_pair_sources.tsv", sep="\t", index=False)
print(
    len(g),
    g.project.nunique(),
    len(mixed),
    len(d),
    d.disposition.value_counts().to_dict(),
    z.to_string(index=False),
)
print(
    d[d.disposition.isin(["External model", "Descriptive RNA"])][
        ["project", "prior_35_sources", "prior_bulk_status"]
    ]
)
