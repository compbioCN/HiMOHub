from common import *
from repertoire import tasks

m = read("summary.tsv")
models = collections.defaultdict(list)
for r in m:
    models[r["project"]].append(r)
handles = collections.defaultdict(set)
for r in read("tables/repertoire_libraries.tsv"):
    handles[r["project"]].add(r["chain"])
for r in read("tables/SLE_clone_profiles.tsv"):
    handles[r["project"]].add(r["modality"])
pat = re.compile(
    r"(?<![A-Za-z])(?:atac|scatac|snatac|[bt]cr|[bv]dj|airr|igh[vgma]|cdr3|otu|asv|16s|metatran|microbi[o]|kraken|qiime|gutmicro|metaphlan|tcellr|irtools|contig)|clono|clonal|receptor.sequencing|taxon|microbiome|amplicon|metagenom|metatransc|bacterial.species|repertoire|add_d_gene",
    re.I,
)
rg2 = re.compile("ATAC|TCR|BCR|16S|免疫组库|微生")
h5 = {
    x["projects"]
    for x in q(
        "select projects,obs_columns,feature_types from h5_inventory join manifest using(file_id)"
    )
    if re.search(
        "clon|vdj|atac|tcr|bcr|peak", str(x["obs_columns"]) + " " + str(x["feature_types"]), re.I
    )
}
reasons = {
    "GSE121082": "Four TRB libraries available for 106 samples. No comparable arms by CD4, CD8 or PBMC.",
    "GSE128644": "Two control and two 72 h replicates. Other times only one replicate.",
    "GSE148966": "One library per tissue or sorted cell group. No replicated comparison.",
    "GSE156980": "Three TCR libraries available for 24 GEO samples. Incomplete longitudinal pairs.",
    "GSE193260": "Only gene-level RNA FPKM in workbook, no receptor rearrangements.",
    "GSE204764": "Only one lesional ATAC object, no verified control arm.",
    "GSE231584": "Merged white matter peak matrix and motif matrix. Need a barcode-to-subject map and tissue-matched donors. Only two coded controls.",
    "GSE277496": "Five filtered matrices profiled. A raw barcode-count matrix only for the third healthy library. Two comparable controls.",
    "GSE302115": "Healthy never-smokers vs COPD current or former smokers. No comparable smoking stratum. Track summaries only.",
    "GSE302411": "Four coded libraries, one healthy control only. No design separating smoking.",
    "GSE307633": "Seven Crohn donors, 13 samples spanning two gut regions. No healthy group. Same subjects as GSE307632.",
    "GSE208161": "Four treatment recipients. Each repertoire file combines days 1 and 29 without separate verified time-point demultiplexing.",
    "GSE301689": "Three CITE library IDs and rearrangement tables. Confirm HTO and donor identities before comparisons.",
    "GSE283715": "Matrix begins with gene symbols and suffixed cell barcodes. Gene activity cannot substitute for a peak matrix. Cell-to-donor key unverified.",
    "GSE136052": "Peptide array probe intensity, no VDJ sequence count table.",
    "GSE334014": "Host spatial RNA matrix in the workbook. No processed taxonomic table identified.",
    "GSE177250": "Mint-ChIP pseudoreplicated peak label. Not an ATAC assay.",
    "GSE81279": "The term microbiome occurs in NanoString host-expression filenames, no taxonomic matrix identified.",
    "GSE152229": "Processed strand-specific coverage tracks, no taxonomic abundance table identified.",
    "GSE247264": "Expression matrices for sorted cells. No separate TCR rearrangement tables identified.",
    "PRJNA316126": "SSU and fungal label profiles. ENA metadata identify COPD sputum but do not resolve donor and exacerbation pairs.",
    "PRJEB8463": "CHILD gut profiles. ENA run codes have no verified subject, asthma outcome or visit map.",
    "OMIX004638": "Four LC-MS workbooks, no taxonomic matrix in those files.",
    "E-MTAB-17641": "TCR and BCR libraries from one patient across visits. No independent cohort.",
    "c5ca43aa": "Pancreatic receptor tables released as GSE165045. Counted under GEO once.",
    "ec6476ee": "45 BCR libraries profiled. Comorbidity, donor and visit mapping for inflammatory comparisons unresolved.",
    "ee782eb7": "BCR sample profiles. Zero complete pairs at D28 and three at M3 after depth threshold. Same donors as SLE TCR.",
    "56bbabcb": "BCR annotations. Fewer than three verified primary control donors per matched colon segment.",
    "cdabcf0b": "COMBAT scRNA covariates include TCR clone counts and BCR mutation metrics, without a validated library-level repertoire. Sepsis disease field conflicts with Source.",
}
for k in ["GSE157595", "GSE158263", "GSE183970"]:
    reasons[k] = (
        "Single pooled PBMC matrix per arm without donor mapping. Cannot treat barcodes as independent subjects."
    )
reg = []
allfiles = []
coverage = []
for p, r in P.items():
    labels = []
    if rg2.search(r["modalities"]):
        labels.append("registered")
    if pat.search(r["title"]):
        labels.append("title")
    if any(pat.search(f["name"]) for f in F[p]):
        labels.append("filename")
    if p in h5:
        labels.append("HDF5")
    if p in models or p in handles:
        labels.append("verified")
    coverage.append(dict(project=p, files=len(F[p]), match="|".join(labels)))
    if not labels:
        continue
    status = "review"
    why = next(
        (
            v
            for k, v in reasons.items()
            if p.split("/")[-1].startswith(k) and (not k.startswith("GSE") or p == "GEO/" + k)
        ),
        None,
    )
    if p in models:
        status = "modeled"
        why = " / ".join(dict.fromkeys(x["note"] for x in models[p]))
    elif p in handles or p in ["GEO/GSE277496", "GEO/GSE302115"] or p.startswith("ENA/"):
        status = "profiles_only"
    elif "c5ca43aa" in p:
        status = "overlap"
    elif not why:
        why = (
            "Title or metadata hit. Available "
            + r["modalities"]
            + " files do not identify an analyzable chromatin or receptor matrix or microbial taxon profile."
        )
        status = "context_only"
    reg.append(
        dict(
            project=p,
            disease_id=r["disease_ids"],
            registered=r["modalities"],
            screen="|".join(labels),
            status=status,
            n_models=len(models[p]),
            jobs="|".join(x["job"] for x in models[p]),
            reason=why,
            title=r["title"],
            url=r["study_url"],
        )
    )
    for f in F[p]:
        hp = cpath(f).parent / "SHA"
        allfiles.append(
            dict(
                project=p,
                file_id=f["file_id"],
                name=f["name"],
                format=f["source_format"],
                category=f["category"],
                bytes=f["expected_bytes"],
                sha256=hp.read_text() if hp.exists() else "",
                match=int(bool(pat.search(f["name"]))),
            )
        )
save("registry.tsv", reg)
save("tables/file_review.tsv.gz", allfiles)
save("tables/project_screen.tsv.gz", coverage)
print(len(coverage), len(M), len(reg), collections.Counter(r["status"] for r in reg))
print([r["project"] for r in reg if r["status"] == "context_only"])
