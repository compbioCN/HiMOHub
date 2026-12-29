# HiMOHub cell annotation

## Reproduce the cluster labels

Run from `reference_atlas` after projecting the cell and nucleus profiles and pooling expression by cluster.

```bash
python3 names/subtypes.py
python3 names/quality.py
python3 names/replication.py
python3 names/validate.py
```

The input archive `clusters/expression.npz` supplies gene symbols, cluster identifiers, lineages, mean log1p expression per 10,000 counts and the fraction of profiles detecting each gene. The accompanying `clusters/original.tsv.gz` links cluster identifiers to original labels, tissue, source project, assay and profile counts. No donor identifier is needed for these summaries.

## What to count

Use the cluster identifier as the key. Related clusters can share a name. A label ending in `.00` denotes a pooled or unpartitioned group. These groups retain descriptive broad labels and are excluded from the count of fine clusters. “Profiles” counts cells and nuclei. One donor may contribute many profiles.

| File | Contents |
| --- | --- |
| `subtypes.tsv` | English display name, markers, confidence and concise evidence for each group |
| `evidence.tsv` | Identity panel, marker support, alternative panel, total cells and nuclei, source composition and assay background |
| `annotation_qc.tsv` | Counts by lineage, pooled groups and results of withholding original label hints |
| `sensitivity.tsv` | Original label hints withheld from the subtype scorer. Lineage assignments, cluster membership, tissue and assay remain fixed |
| `lineage_review.tsv` | Original labels and sources for clusters with conflicting source lineages in at least 10% of profiles or a mixed immune signal in a rare lineage |
| `observed_aliases.tsv` | Every observed source label within project and assay, initial mapping, reviewed assignment and final lineage counts |
| `state_support.tsv` | Separate cycling, interferon, immediate early and heat shock expression signals. A cluster may have several signals |

The marker panel count is the size of the annotation vocabulary. The number of distinct panels supported by these data appears under `distinct_panels`. The number of distinct English names includes marker variants. Neither number estimates the number of novel cell types.

## Broad lineages

`major.tsv` defines 33 lineages. `Other` denotes an unresolved assignment. `ontology.py` maps earlier author labels to these lineages, preserving ambiguous mixed and sorted populations for expression-based classification. Running it recreates `aliases.tsv` from the two cohort inventory inventories. `context.py` checks tissue compatibility for anatomically restricted lineages. Missing tissue information alone does not exclude profiles. The atlas training and projection scripts use these resources and the reviewed exceptions.

`review.py` checks reference subsamples grouped by study, assay and author label, requiring 20 profiles per group. The screening score averages the five strongest retained panel genes using the geometric mean of detection and mean expression capped at one. Differences between related cell populations were reviewed in their tissue context. The seven clearest cross-lineage discrepancies are tested in `confirm.py`. The underlying detection counts and marker sets are given in `conflicts.tsv`. A reassignment requires co-detection of at least two candidate markers in at least 65% of sampled profiles and co-detection of two original markers in less than 10%. Ambiguous groups return to the classifier. The liver NKT group also returns to the classifier because abundant hepatic transcripts can affect other cells. The diagnostic tables describe the reference subsample before final projection. Use `observed_aliases.tsv` for final profile counts.

## Fine annotation and cell states

The curated `panels.tsv` contains 174 candidate phenotypes within the 33 lineages and four shared transcriptional programs. Each panel has identifying genes, additional supporting genes and optional tissue constraints. A required anatomical site must account for at least 40% of profiles with known tissue. For missing sites, assignment requires a distinctive marker panel or matching source labels. The program checks tissue context for oral, skin, lung, bowel, liver, kidney, uterus, brain and joint populations.

1. A group is classified as cell-dominant or nucleus-dominant when at least 70% of its profiles have the corresponding assay. Other groups are mixed. Within-lineage references use the matching assay class when at least four partitioned groups are available. Otherwise, the reference pools that lineage across assays. Each cluster contributes once to the reference distribution.
2. A marker must be detected in at least 1.5% and at least three profiles, with mean log expression of at least 0.002. The ranking score combines expression strength, elevation over the lineage median and 80th percentile, and elevation over the global median. The upper percentile is used for lineages with at least five reference groups. Each comparison averages log2 ratios for mean expression and detection frequency with a 0.012 offset. The within-lineage comparisons include a correction for general shifts in detection estimated from shared genes. The reported `marker_lift` is a ranking statistic. It does not measure differential expression between patients.
3. Each panel requires an identifying gene and at least one other detected marker. Some closely related phenotypes require specific combinations, listed in `REQUIRE` in `subtypes.py`. The strongest anchor and up to three additional markers receive weights of 0.45, 0.29, 0.17 and 0.09. Matching source labels contribute up to 0.10. Shared lineage labels alone cannot supply the expression requirement.
4. High confidence requires at least 50 profiles, at least three supporting genes, a marker in at least 7.5% of profiles, an expression score of at least 0.53 and limited disagreement with source lineages. The panel also needs specificity or substantial label support and a clear lead or strong agreement with source labels. Moderate confidence indicates a plausible expression-supported subtype. Low confidence retains the broad lineage. This includes groups where at least 10% of profiles have conflicting source lineage labels after the seven project-specific reviews. CCR6-dominant groups with IL7R and limited IL17A, IL17F, IL23R and RORC detection retain a memory-like T cell name. The perivascular macrophage panel requires two of FOLR2, TIMD4 and LYVE1. These categories are descriptive, with no calibrated probability attached.
5. The four shared programs are scored separately. A distinct cycling or interferon signature can precede a subtype in the display name when at least four genes are enriched, the lead gene is detected in at least 20% of profiles, its adjusted ranking statistic is at least 2 and the program score reaches 0.62. The separate identity remains in `evidence.tsv`. Immediate early and heat shock responses may reflect processing conditions and stay in the state table.

The sensitivity check repeats the subtype assignment without source label hints. Its agreement rate measures sensitivity to those hints. The same expression matrix and broad lineage assignments contribute to both calls. These annotations support exploration of the existing atlas. Disease differences, reproducibility across donors and independent replication require separate analyses.

## Reference material

The panels are project-specific human marker lists. Background resources include [CellMarker 2.0](https://academic.oup.com/nar/article/51/D1/D870/6775381), [Tabula Sapiens](https://pmc.ncbi.nlm.nih.gov/articles/PMC9812260/) and human tissue atlases for [oral mucosa](https://pmc.ncbi.nlm.nih.gov/articles/PMC8359928/), [teeth](https://pmc.ncbi.nlm.nih.gov/articles/PMC8099559/), [synovium](https://pmc.ncbi.nlm.nih.gov/articles/pmid/31061532/), [intestine](https://www.nature.com/articles/s41586-021-03852-1), [lung](https://www.nature.com/articles/s41591-023-02327-2), [kidney](https://www.nature.com/articles/s41586-023-05769-3) and [brain](https://www.nature.com/articles/s41467-020-17876-0). The label crosswalk also uses the Cell Ontology entries for [fibroblast](https://bioportal.bioontology.org/ontologies/CL?conceptid=CL%3A0000057&p=classes) and [effector B cell](https://amigo.geneontology.org/amigo/term/CL%3A0000968).

The hepatic stellate and odontoblast lineages have dedicated graphs fitted to all eligible profiles. The two rare lineages use project marker panels informed by the [human liver single-cell atlas](https://pmc.ncbi.nlm.nih.gov/articles/PMC8121977/) and the [human tooth atlas](https://pmc.ncbi.nlm.nih.gov/articles/PMC8099559/). When at least 30% of a rare cluster detect PTPRC and at least 30% detect one or more of CD2, CD3D, CD3E, NKG7, CCL5 or LST1 individually, the designation remains broad with a mixed immune signal. This is a cluster-level observation. It does not establish co-expression in individual cells.

## Marker direction across donors and studies

After generating the subtype table, run `python3 names/replication.py` from `reference_atlas`. This step uses graph training profiles with explicit cluster assignments. The reference_scope column identifies landmark-based assignments and the two full rare-lineage graphs. For these rare graphs the original landmark contribution is replaced by the full set of directly clustered profiles. Their donor codes already reflect the linkage table. It omits every pooled `.00` group. Within each lineage it compares one cluster with the other partitioned clusters. Genes must be detected in at least three profiles and 1.5% of the cluster. Both mean expression and detection must be higher inside the cluster. A filter removes common housekeeping, mitochondrial, ribosomal and variable receptor genes. Rank is based on the geometric mean of the two positive differences multiplied by a log-transformed detection ratio. Up to ten genes are retained. The first gene in the display name is checked separately whenever it falls outside that list.

- `cluster_support.tsv` reports reference profile counts, known donor counts, project counts and the number of candidate genes higher in most matched donors. A donor can contribute to multiple clusters. Never sum the per-cluster donor counts.
- `marker_support.tsv` contains gene-specific direction counts and the donor median of differences in mean log-normalized expression. A blank rank identifies an additional naming marker.
- `marker_projects.tsv.gz` records paired donor counts and median differences for each project and gene without disclosing donor codes.

Donor comparisons require three or more reference profiles on each side within the same donor, source project, tissue and assay. Repeated eligible strata are averaged within donor. Donors use the linked pseudonymous identifiers in `core/linked_donors.tsv`. Each donor has equal weight. A positive direction means higher expression inside the cluster. Counts of supporting projects use the median paired donor difference. The columns ending in `ge3` or `ge3_donors` require at least three matched donors in each project. A separate pooled project comparison requires ten profiles on each side in matched tissue and assay strata and allows missing donor labels. Pooled comparisons are descriptive only.

The same graph training data contribute to marker selection and direction checks. These checks describe consistency within the atlas. They do not establish independent replication or disease effects. The training records for CELLxGENE project `dc30c3ec-46d6-4cd8-8ec1-b544a3d0f503` use the corrected nucleus designation from the atlas. The supplementary projected matrices change the atlas summaries without contributing extra global landmarks.
