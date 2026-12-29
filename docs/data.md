# Data access and provenance

[Home](../README.md) · [Reproduce results](REPRODUCE.md) · [Analysis guide](analysis.md) · [Portal downloads](https://himohub.sklod.top/downloads) · [Study workflow](pipeline.md) · [Server guide](../web/README.md)

## HiMOHub derived data

The [figure crosswalk](figures.md) links the current figure numbers to the original archive keys. The data DOI [10.5281/zenodo.25744494](https://doi.org/10.5281/zenodo.25744494) identifies the HiMOHub aggregate tables. Check the record for file access. For a local copy of `HiMOHub_derived_data.zip`, use [the verification instructions and worksheet index](REPRODUCE.md#find-the-corresponding-zenodo-tables). The DOI is for the data. Record the Git commit separately to identify the software revision.

## Reference population

The public study register lists [260 projects grouped into 240 source groups](../software/Reference_mapping/ref51/studies.tsv). The fixed analysis selection comprises 18,770,949 cells and 4,260,858 nuclei from 258 named clusters. Study-specific eligibility, coverage and donor linkage determine downstream denominators. A project, a study source, a donor and a single cell are different units.

## What ships with the code

* Summary tables at program, cohort, source, assay or study-comparison level, plus the bilingual HiMOAgent benchmark.
* The [program catalog](../software/Reference_mapping/ref51/program_genes.tsv) and [cluster annotations](../software/Reference_mapping/ref51/clusters.tsv). Program membership is shared across analyses. Each assay can measure a different fraction of a program.
* The [portal application](../web/README.md), browser assets and data builders. The browser includes a precomputed 120-cell mapping example with display coordinates and scores. The original input matrix and the study-wide coordinate tables are external.
* Analysis and rendering scripts from Supplementary Software 1–9. The original project layout is retained within each module. Some upstream scripts refer to local intermediate products from preceding pipeline stages. Verify the input paths and output directories before executing a historical stage.
* The mapping import utility expects an author-supplied `HiMOHub_mapping_reference.zip` with the verified `Reference_mapping/ref51/centers51.npz` and `Reference_mapping/ref51/reference51.json`. The general `HiMOHub_derived_data.zip` archive alone cannot initialize cell projection.

## Upstream resources

| Resource | Source |
| --- | --- |
| Reference single-cell and single-nucleus projects | [Study register with links](../software/Reference_mapping/ref51/studies.tsv) |
| MSCCR bowel and blood | [GSE193677](https://www.ncbi.nlm.nih.gov/geo/query/acc.cgi?acc=GSE193677) and [GSE186507](https://www.ncbi.nlm.nih.gov/geo/query/acc.cgi?acc=GSE186507) |
| IBDome | [Original data deposit](https://doi.org/10.5281/zenodo.18153919) |
| IBDverse | [BioStudies S-BSST2922](https://www.ebi.ac.uk/biostudies/studies/S-BSST2922) |
| Synovial chromatin | [GSE243917](https://www.ncbi.nlm.nih.gov/geo/query/acc.cgi?acc=GSE243917) |
| Skin proteomics | [PRIDE PXD021673](https://www.ebi.ac.uk/pride/archive/projects/PXD021673) |
| Additional tissue cohorts | [External source records and checksums](../software/Validation/external/sources.tsv) |

The IBDome DOI identifies an upstream dataset. Use the accession list and source publications in the study’s supplementary tables to locate additional data. Consult the original repository and data provider for access terms. No new license is granted for third-party material here.

## File boundaries

Raw matrices, donor-level records, specimen crosswalks, full atlas coordinate tables, original demonstration matrices, credentials, service configuration and manuscript plates are excluded from this checkout. Keep these resources in a separate directory. Use de-identified input for local analyses. The mapper preserves query cell identifiers in output tables. Do not commit user uploads or their outputs.

The [checksums](../SHA256SUMS) describe the files supplied in this repository. From a clean checkout on Linux, run `sha256sum -c SHA256SUMS`. Use `git rev-parse HEAD` to record the analysis revision. Some original scripts can overwrite derived files, so use the temporary-copy helper for the supported replay tasks.
