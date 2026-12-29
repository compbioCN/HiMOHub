"""Crosswalk for the 61 RNA keys absent from the first reference atlas freeze."""

from other import *

org = [x["project"] for x in read("other_project_keys.tsv")]
assert len(org) == 61
out0 = here.parent / "technical_extra/units"
extra_rows = [json.loads((p.parent / "meta.json").read_text()) for p in out0.glob("*/READY")]
assert len(extra_rows) == 88


def canon(*part):
    y = []
    for x in part:
        (a,) = [p for p in active if p.startswith(x)]
        y.append(a)
    return "|".join(y)


def cx(*keys):
    return canon(*["CELLxGENE/" + k for k in keys])


def row(i, status, reason, canonical=""):
    assert i not in result
    result[i] = dict(project=org[i], status=status, reason=reason, canonical=canonical)


result = {}
restore = {
    0: "nmo25_pbmc.rds from the processed ZIP. RNA counts, original cell annotations and 25 subjects were recovered. No matched controls.",
    1: "Nine unfiltered MTX libraries exceeded the old 200,000-barcode limit. Sepsis and control libraries were recovered with an ambient RNA screen. Mixed isolation procedures limit comparability.",
    2: "Twenty unfiltered MTX libraries exceeded the old 200,000-barcode limit. Lesional and nonlesional skin and treatment times were retained after the ambient RNA screen.",
    3: "Seven 10x archives were outside the old modeled-project extraction list. Author RA patient IDs were used for cartilage counts. No healthy comparator.",
    4: "Eight 10x archives were outside the old modeled-project extraction list. Peri-implantitis and natural-tooth sites were kept distinct. Donors were left blank because replicate numbers alone do not identify patients.",
    5: "Fifteen unfiltered MTX libraries exceeded the old 200,000-barcode limit. Retained SSc and control samples after ambient RNA screening. The earlier analysis was descriptive.",
    18: "The cohort inventory panel extraction skipped the dense MS white-matter matrix. Aligned snRNA counts to the author barcode table and grouped specimens from nine subjects. The matrix lacks mitochondrial features. All 17,799 source barcodes also occur in CELLxGENE. Of 16,046 passing here, 15,714 passed there and 332 were recovered only here. The nine donors are shared.",
    19: "The cohort inventory panel extraction skipped 12 per-sample text count tables. Recovered the separate matrices with their full measured features and excluded the pooled AllSample file. Post-treatment patient linkage is unresolved.",
    20: "The cohort inventory panel extraction skipped 12 per-sample CSV count tables. All 76,246 baseline and healthy profiles match eight GSE244515 libraries by barcode and identical counts across 33,514 shared gene symbols. Four post-treatment files remain distinct. Paired donor IDs are unresolved.",
    22: "The cohort inventory panel extraction skipped the dense WBC count table. Author labels and 15 subject codes were matched by barcode and checked against molecule and feature counts.",
    23: "The cohort inventory panel extraction skipped the RA Seurat object. Restored the RNA counts layer with nine patient IDs across baseline and treated samples. Both visits are RA.",
    24: "The earlier matrix list skipped the compressed Seurat object. Restored singlet RNA counts under the original v3, post-processing and spike-in selection, retaining shared controls once across psoriasis and atopic dermatitis.",
}
for i, why in restore.items():
    x = [a for a in extra_rows if a["project"] == org[i]]
    assert x
    n = sum(a["n_obs"] for a in x)
    row(
        i,
        "matrix_recovered",
        why + f" Restored {n:,} profiles in {len(x)} file(s) before global QC and deduplication.",
        org[i] + ({20: "|GEO/GSE244515", 18: "|" + cx("dc30c3ec")}.get(i, "")),
    )
for i, text in {
    6: "Five RNA matrices from cultured cardiac cells were excluded from the primary tissue atlas.",
    7: "Eleven single-nucleus matrices from induced organoids or fibroblast cultures were excluded from the primary tissue atlas.",
    8: "COVID-19-associated rash in a patient receiving psoriasis treatment. The biopsy does not define a primary psoriasis comparison.",
    34: "The LuCA extended atlas is a lung cancer collection. COPD is a secondary diagnosis, without a qualifying independent inflammatory cohort here.",
    45: "The intestinal development collection has primary rows, but none with the required Crohn disease diagnosis in this release.",
    55: "Bronchial epithelial culture rather than native airway tissue.",
    56: "COVID-19 PBMC resource. Registry matches were secondary diagnoses, with no eligible primary inflammatory comparison.",
    58: "Oral SARS-CoV-2 study. Gingival and salivary tissue labels did not establish a gingivitis cohort.",
    59: "Longitudinal severe COVID-19 study. Comorbidity or symptom labels do not define the registered independent disease cohorts.",
}.items():
    row(i, "context_excluded", text)
row(
    13,
    "context_excluded",
    "COVID-19 lung transplantation study. 24,724 technical barcodes also match the retained Misharin_2021 component of the Human Lung Cell Atlas.",
    cx("9f222629"),
)
for i, key0, n in [
    (9, "153760", 15),
    (10, "207502", 3),
    (11, "180885", 7),
    (12, "164241", 29),
    (14, "168191", 18),
    (15, "152042", 4),
    (16, "165045", 12),
    (17, "163633", 32),
]:
    relation = (
        "identical physical file IDs registered under both accessions"
        if i in (11, 16)
        else "matching ordered expression-panel counts and per-barcode QC"
    )
    suffix = (
        " Oral atlas barcode crosswalks also identify the corresponding CELLxGENE gingiva subset."
        if i in (12, 15)
        else " Only the non-cancer context was retained."
        if i == 17
        else ""
    )
    row(
        i,
        "duplicate_proxy",
        f"{n} HCA libraries link to the GEO source by {relation}." + suffix,
        canon("GEO/GSE" + key0) + ("|" + cx("9fcb0b73") if i in (12, 15) else ""),
    )
for i, n, code in [(21, 28, "220116"), (25, 27, "202052")]:
    src = org[i]
    dest = canon("GEO/GSE" + code)
    links = [
        x
        for x in read(h7 / "additional_cells/disposition.tsv")
        if src == x["project"] and x["decision"] == "repeated_panel_and_qc"
    ]
    assert n == len(links) and all(fs[x["canonical_file_id"]]["project"] == dest for x in links)
    row(
        i,
        "duplicate_proxy",
        f"All {n} MTX libraries have the same ordered 1,509-gene panel, UMI and feature QC as the cited GEO files. cohort inventory records the exact file mapping. Clinical contrasts remain indexed under the original project.",
        dest,
    )
row(
    26,
    "duplicate_proxy",
    "The emphysema publication also provides the retained immune and non-immune CELLxGENE matrices. Expression comparisons identified shared profiles. The HCA version is omitted as a separate source.",
    cx("1e5bd3b8", "4b6af54a"),
)
for i, k in [(27, "0e5c75da"), (28, "5e9d9956")]:
    row(
        i,
        "duplicate_proxy",
        "Overlapping IBDverse secondary release. Retain the annotated primary cells in the corresponding CELLxGENE cohort. This is a cohort-level link, not a one-to-one cell crosswalk.",
        cx(k),
    )
for i, k, text in [
    (54, "b0ef440b", "GEO skin atlas reprocessing"),
    (57, "b61a921b", "The HCA copy of the distal airway atlas"),
    (60, "8e47ed12", "The pediatric gut atlas count object"),
]:
    row(
        i,
        "duplicate_proxy",
        text
        + " overlaps the retained CELLxGENE source by shared expression counts. The project is represented once.",
        cx(k),
    )
O = {x["project"]: x for x in read(h7 / "inventory/obs_index.tsv")}
for i in range(29, 54):
    if i in result:
        continue
    p = org[i]
    assert O[p]["nprimary"] == "0"
    n = int(O[p]["n"])
    why = f"All {n:,} observations are flagged as secondary (is_primary_data=false)."
    c = ""
    if i in (29, 30, 48, 49, 51):
        c = cx("fe7aae")
        why += " Retain the all-cell myocarditis collection."
    elif i in (31, 33, 38, 40, 42, 43, 44, 47, 50, 52, 53):
        c = cx("19053a")
        why += " The primary Extended+ intestinal dataset is retained in the same collection."
    elif i == 35:
        c = cx("789ad8")
        why += " Retain the all-sample ALTRA dataset."
    elif i == 36:
        c = cx("4b6af54")
        why += " The non-immune matrix is the corresponding source for alveolar type 2 cells."
    elif i in (39, 46):
        c = cx("3d8d8c")
        why += " The primary myeloid-cell matrix is retained in the same collection."
    elif i == 41:
        why += " HBCC and MSSM from this collection are separate cohorts. No row-level replacement was established for Aging_Cohort."
    elif i == 32:
        why += " No retained primary file could be assigned to this sorted myeloid subset."
    elif i == 37:
        why += " The related LuCA extended object is outside the disease scope."
    if c:
        assert all(studies[x]["study_url"] == studies[p]["study_url"] for x in c.split("|"))
    row(i, "secondary_only", why, c)
assert len(result) == 61
save("other_projects.tsv", [result[i] for i in sorted(result)])
print(Counter(r["status"] for r in result.values()))
