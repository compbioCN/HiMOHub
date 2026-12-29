from common import *

uu = defaultdict(list)
for r in rows("units.tsv"):
    uu[r["project"]].append(r)
rules = {}


def add(ids, kind, reason, canonical=""):
    for code in ids.split():
        rules[code] = (kind, reason, canonical)


add(
    "109449 127969 146046 b733dc1b",
    "scale_unresolved",
    "TPM expression is supplied. The unit cannot be treated as UMIs or standard log1p(CP10K).",
)
add(
    "134881 152320 160306 294745 66573",
    "not_applicable",
    "Available sample-level FPKM, RPKM or CPM table lacks an established cell-by-gene count axis.",
)
add(
    "142582 163196 205501 235508 250023 292702 294255",
    "not_applicable",
    "The delivered profiles represent individual specimens or sorted bulk groups. No single-cell count matrix was verified.",
)
add(
    "150115",
    "scale_unresolved",
    "Processed matrix contains negative values. Centered data cannot be treated as counts.",
)
add(
    "162335",
    "scale_unresolved",
    "The MTX matrix contains non-integer values. Normalization was not verified.",
)
add(
    "162577",
    "container_unresolved",
    "RAR containers use .gz suffixes. Matrix, feature and barcode members require a RAR reader.",
)
add(
    "164015",
    "droplet_calling_required",
    "Matrix density below 150 nonzero features per input barcode. Require an independently verified cell set.",
)
add(
    "167295 175526 179292 212721 214695 227691 273109 286911 296447 302794",
    "droplet_calling_required",
    "Unfiltered or droplet-scale MTX. Require a cell whitelist or validated ambient-RNA cell calling before inclusion.",
)
add(
    "179268",
    "container_unresolved",
    "Nested RData object and unfiltered MTX. No verified pairing between cellular barcodes and counts.",
)
add(
    "183974",
    "scale_unresolved",
    "Large normalized expression CSV and nested per-library files. The count layer and feature indexing have not been reconciled.",
)
add(
    "202375",
    "container_unresolved",
    "Normalized T-cell object is doubly gzip-compressed. Requires scale and barcode validation after deserialization.",
)
add("249613", "not_applicable", "Coverage tracks are not cell-level expression profiles.")
add(
    "254707",
    "matrix_unresolved",
    "Wide table has explicit NA values. No zero imputation was performed.",
)
add(
    "266239",
    "matrix_unresolved",
    "Gene IDs carry chromosome suffixes such as S100A4__chr1. Strip only after resolving duplicated genes.",
)
add(
    "266265",
    "container_unresolved",
    "EndoAtlas RDS exceeds 41 GB. Object layers and possible overlap with constituent studies were not resolved.",
)
add(
    "283715",
    "matrix_unresolved",
    "Paired ATAC and GEX CSVs have 1,205 barcode columns. GEX scale and the target cell subset remain to be checked.",
)
add(
    "290921",
    "container_unresolved",
    "RNA object is stored as a gzip-wrapped qs file. Count layer not extracted.",
)
add(
    "95450",
    "matrix_unresolved",
    "192 plate identifiers require cell-level annotation and study linkage to the colonic mesenchyme series.",
)
add(
    "DDBJ",
    "container_unresolved",
    "Processed ZIP includes separate sample TAR.GZs containing matrix.mtx.gz, features.tsv.gz and barcodes.tsv.gz. Nested extraction unfinished.",
)
add(
    "34c9a62c",
    "container_unresolved",
    "Nested Seurat RData and alternative normalized representations. Need primary cells separated from culture material.",
)
add(
    "38449aea 5b5f05b7 c41dffbf ce7b12ba",
    "container_unresolved",
    "Multiple loom matrices. Count layers, cell keys and aggregate-versus-per-donor overlap require reconciliation.",
)
add(
    "453d7ee2",
    "not_applicable",
    "Lung tumor microenvironment reference. No isolated inflammatory non-tumor cohort established.",
)
add(
    "474a4229",
    "matrix_unresolved",
    "MTX gene and barcode sidecar names do not match automatically. Confirm identifiers and order for each subset.",
)
add(
    "504e0cee",
    "droplet_calling_required",
    "Unfiltered MTX. The related GEO/GSE134881 record is a bulk expression table, not a substitute for cell calling.",
)
add(
    "7880637a",
    "matrix_unresolved",
    "Transposed space-separated table with barcode, cluster and library fields preceding expression values.",
)
add(
    "b3938158",
    "container_unresolved",
    "Age-specific and pancreatitis RDS and text representations. Count layer and donor overlap not reconciled.",
)
add(
    "c5f46615",
    "container_unresolved",
    "ZIP has a dense arrayexpress_counts.txt instead of a 10x triplet. Validate cell labels and expression scale.",
)
add(
    "cae461de cd61771b",
    "matrix_unresolved",
    "Large compartment-specific MTX matrices. Raw versus normalized layers and common cell identities require reconciliation.",
)
add(
    "f3825dfe",
    "scale_unresolved",
    "Multiple normalized expression files. Scale and per-donor barcode linkage need verification.",
)
for h, g in {
    "0c09fade": "127969",
    "566d00b0": "157477",
    "91674dcf": "162183",
    "c893cb57": "116222",
    "f8aa201c": "114374",
    "c16a754f": "136831",
    "d138a114": "181688",
    "d3ac7c1b": "138266",
}.items():
    add(
        h,
        "duplicate_proxy",
        "HCA mirrors or packages GEO/GSE"
        + g
        + ". Avoid a second contribution from the same study.",
        "GEO/GSE" + g,
    )
details = {
    "137029": "Main and flare matrices have no matching expression fingerprints across 14,841 shared genes. Donor identities unavailable.",
    "282122": "All 216 filtered H5 libraries were linked to GEO metadata. 41 coded donors include 22 UC, 16 CD and 3 healthy individuals.",
    "180759": "Author nucleus barcode, donor, pathology and cell-type labels were matched exactly.",
    "202379": "Patient IDs and liver disease stage were recovered from the RNA assay metadata.",
    "305477": "Eight samples. Author singlet and Keep filters confirmed. Sample IDs are not assumed to be donor IDs.",
    "307512": "Six author sample IDs were mapped to sepsis and controls. Donor linkage not established independently.",
    "159977": "Liver biopsy sources are healthy, borderline NASH or NASH in the human GEO series despite the study title referring to HCC.",
    "171741": "Only one sample carries an explicit matched feature table.",
    "276503": "A subset of MTX records failed coordinate checks or feature validation.",
    "2d559a6e": "ru10 and ru1 represent the same 8,296 source barcodes. Only ru10 is retained.",
    "14213": "Only integer MTX files were accepted. Non-integer MTX values were not rounded.",
}


def audit(p):
    v = uu[p]
    kept = [m for m in v if not m["reason"]]
    x = (
        p.split("/")[-1].split("-")[0]
        if p.startswith("HCA/")
        else p[7:]
        if p.startswith("GEO/")
        else "DDBJ"
        if p.startswith("DDBJ")
        else p.split("-")[-1]
    )
    if kept:
        status = "matrix_recovered"
        canonical = p
        unit_name = "unit" if len(kept) == 1 else "units"
        reason = f"{len(kept)} eligible {unit_name} with {sum(int(m['n']) for m in kept):,} cell or nucleus profiles before atlas QC."
        if x in details:
            reason += " " + details[x]
        if len(v) > len(kept):
            reason += (
                " Additional units excluded. "
                + v[next(i for i, a in enumerate(v) if a["reason"])]["reason"]
            )
    elif v:
        status, reason, canonical = "context_excluded", v[0]["reason"], p
    else:
        status, reason, canonical = rules[x]
    return dict(
        project=p,
        status=status,
        reason=reason,
        canonical=canonical,
        old_level=proj[p]["level"],
        source_files=len(profiles[p]),
        units_recovered=len(v),
        units_eligible=len(kept),
        profiles_eligible=sum(int(s["n"]) for s in kept),
    )


L = [audit(p) for p in sorted(proj)]
assert len(L) == 116
save("projects.tsv", L)
print(Counter(a["status"] for a in L))
print(Counter(a["old_level"] for a in L))
