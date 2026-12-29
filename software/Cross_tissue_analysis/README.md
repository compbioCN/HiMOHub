# Cross-tissue analysis

Supplementary Software 5 provides aggregate checks and the original plotting scripts for tissue composition, protein changes, chromatin accessibility, spatial measurements and metabolism. The [52-figure index](../analysis/publication_figures/figures.tsv) identifies the panels contributed by each script. The historical PDF names below are the names the commands actually write.

To run the aggregate checks in a temporary directory, use `python -B tools/replay.py cross-tissue` from the repository root. Full model fitting requires the original study-specific inputs. Participant-level matrices, donor identifiers, individual section maps and fonts are excluded.

## Environment and directory layout

Run the commands below from a writable copy of `software/Cross_tissue_analysis`. Preserve the relative layout. The `cross_tissue` directory holds the analysis modules. The `source_tables` directory contains plotting code for the protein comparisons and Supplementary Figs. 23 and 24. Smaller sibling directories supply gene lists, module definitions, summary slopes and local promoter helpers. Names are case sensitive.

The numerical checks used Python 3.13.11 on Linux. requirements.txt records the installed package versions. Plotting requires licensed Arial regular and bold files named ARIAL.TTF and ARIALBD.TTF in a local folder. Set ARIAL_DIR to the absolute path of that folder. Use MPLBACKEND=Agg on a headless machine. The optional peak extraction step uses R 4.5.3 with EnsDb.Hsapiens.v86 2.99.0, rtracklayer 1.64.0 and data.table 1.17.8. It calls an internal rtracklayer function and uses Linux multiprocessing.

## Checks with the supplied aggregates

Verify the module checksum file before rerunning plots. Recomputed tables may differ in serialization. Scripts write outputs in their own directories.

```sh
sha256sum -c SHA256SUMS.txt
python -B check_results.py
```

The numerical check verifies the 498 one-to-one protein matches, 15 concordant hits, 250 complete directional tests and the heatmap column map. It recomputes four gene-level permutation tests with 200,000 draws each. It checks the coefficients of the paired contrasts and multiple-testing adjustments. It repeats directional tests on 1,242 proteins and 184 metabolites from assay-level case–control estimates. It also checks selected spatial, lung and metabolic adjustments and the number of genes with strict colocalization support. These checks do not refit patient-level models or establish independent clinical replication.

The following commands produce five historical PDF files from the supplied aggregates. Set `ARIAL_DIR` first.

```sh
export MPLBACKEND=Agg
python cross_tissue/organ/draw.py
python cross_tissue/skinprotein/prepare_heatmap.py
python source_tables/fig8/fig8.py
python source_tables/supp/draw.py
python cross_tissue/metabolism/plot.py
```

| Current figure or panels | Original output path | Statistical inputs |
| --- | --- | --- |
| Figure 4A–G | `cross_tissue/organ/Organ_reconstruction.pdf` | 59 source aggregates across 82 programs |
| Figure 5A–B and Extended Data Fig. 6 | `source_tables/fig8/Fig8.pdf` | Skin and gut protein contrasts, RNA slopes and paired regression summaries |
| Figure 3F–G and Extended Data Fig. 5 | `cross_tissue/regulation/Regulation.pdf` | Chromatin scores, lineage differences, genetic interactions and colocalization probabilities |
| Supplementary Fig. 28 | `cross_tissue/spatial/Spatial.pdf` | Spatial transcriptomics, immunofluorescence and paired contrasts |
| Supplementary Fig. 23 | `source_tables/supp/SupFig23.pdf` | Lung proteomic contrasts |
| Supplementary Fig. 24 | `source_tables/supp/SupFig24.pdf` | Circulating protein and metabolite effects |
| Supplementary Fig. 25 | `cross_tissue/metabolism/Metabolism.pdf` | Tissue regressions and circulation contrasts |

Figures 3–5 combine these results with other analyses. For Figure 3A–E, see the [cellular recurrence checks](../analysis/Additional_checks/recurrence/Methods.md) and [donor estimates](../Program_evidence/donor/). Figure 4H–I uses the [lineage analysis](../Shared_responses/README.md). Figure 5C–G uses [spatial and donor evidence](../Program_evidence/README.md) and [validation](../Validation/README.md).

### Redraw the chromatin and imaging figures with their separate source workbooks

Pass the current Source Data directory containing `EDFig5.xlsx` and `SupFig28.xlsx`. The helper reads `A paired scores` from the first workbook and `RNA_map`, `IF_map`, `units` and `IF_specimens` from the second. It writes five reduced TSVs for drawing. Use a separate working copy because the reduced tables omit fields needed by the original model fits.

```sh
python prepare_extended.py /path/to/Source_Data
(cd cross_tissue/regulation && python plot.py)
python cross_tissue/spatial/draw.py
```

### Tissue reconstruction in Figure 4A–G

The axes of organ/components.npz follow sources.tsv, clusters.tsv and programs.tsv in row order. W is the mean cluster fraction, C the corresponding contribution to program abundance and N the number of profiles contributing to that entry. These arrays contain source-level aggregates. The matched and additional sources represent different panels. Each cell label is a named atlas cluster.

The numerical source reconstruction and common-support analyses can be repeated locally. Run the following commands in cross_tissue/organ.

```sh
python test_transfer.py
python support.py
python partition.py
python contrasts.py
python draw.py
```

To rebuild components.npz, use build.py after recreating the reference atlas high-confidence row selection, program discovery archive index and cellular landscape count-based score and block caches from the original expression resources. The code checks 23,031,807 retained profiles and the identical row selection in the two archives. The reconstruction uses the eligible single-cell subset. It requires cellular_landscape/design/public/clusters.tsv and figure_assembly/tissue/direct_scores.tsv and programs.tsv. The companion analysis archive contains additional tissue calculations. Keep the relative paths expected in build.py. Recreate all pickle files locally from trusted inputs.

### Protein comparisons in Figure 5A–B and Extended Data Fig. 6

The skinprotein folder includes the 17 contrast labels and 16 analysis blocks. prepare_heatmap.py restores the unsorted block key from the source labels. fig8.py uses the block identifiers to order Skin 1–10 and Gut 1–6, checks positive directions and missingness within each tissue, then writes the two ordered files beside Fig8.pdf. The two studies sharing the Skin 8 control group contribute one column. The intestinal RNA correlations use 12 S100 program genes per study and a shared UC protein reference.

To repeat the full analysis use the public UC workbook (DOI 10.1186/s12014-019-9224-6, additional file 2) as gutprotein/proteome.xlsx. Within gutprotein run extract.py then analysis.py. The aggregation of the UC ratios is supplied as all.tsv. The RNA slopes are in clinical_and_agent_studies/biology29/public/Inflammation29_histogenes.tsv. Use the psoriasis workbook PXD021673 (DOI 10.1371/journal.pone.0240956, supplementary file s003) as skinprotein/supp2.zip, preserving its original workbook bytes. Reconstruct the bulk contrasts.tsv and evidence.tsv.gz in the bulk folders of study_harmonization and assay_comparisons. Run rna.py, integrate.py and prepare_heatmap.py from skinprotein. Then run fig8.py as above.

For the paired serum analyses in protein/paired.py rebuild the cellular landscape phenotype IBD.pkl and response endotype bridge.pkl on matching rows. The models use the earliest visit with paired tissue RNA and serum, the injury score, ileal fraction, diagnosis, sex, age and study center. Reconstruct these private files locally from the IBDome release, using the companion analysis scripts for the bridge and tissue preprocessing. Regenerate the two atlas row indexes named in protein/analysis.py. The supplied paired.tsv and paired_contrasts.tsv contain regression and bootstrap summaries only.

### Chromatin and genetic evidence in Figure 3F–G and Extended Data Fig. 5

Run the scripts from cross_tissue/regulation. Full recomputation requires rebuilding assay_comparisons/extended from the ATAC source projects, including summary.tsv, sample designs, feature lists, input matrices, tracks, promoter references and synovial peak counts. peaks.R processes the local BigWig files listed in tracks.tsv. For calls.py the supplied local peaks.py adapter reads extended/peak_files.tsv. Its columns are projects, name and path. Use GEO/GSE112654 and GEO/GSE282992 study labels, original peak filenames and locally available paths relative to extended. For synovial.py rebuild the synovium_counts.npz, synovium_peaks.tsv.gz and synovium_atac.tsv files from GSE243917 under extended/tables with the GRCh38 reference. The local multiome helper retains the nearest-promoter assignment.

Recreate the aggregate QTL source index and qtl.tsv.gz under assay_comparisons/genetics, together with the Ensembl mapping and coloc.tsv.gz under bulk_contrasts/genetic. Use the published summary and colocalization results. The scripts require no individual genetic records. Run peaks.R with Rscript, followed by calls.py, synovial.py, qtl_extract.py, atac.py, depth.py, genetics.py and plot.py with Python. verify.py checks the full local analysis after the two atlas row indexes have been restored. The distributed summaries give the paired statistics, interaction candidates and colocalization candidates. The paired points in panel A require additional source data.

### Supplementary Figure 28

For the full analysis rebuild the 126 section arrays in regulatory_evidence/spatial/intermediate from the source matrices and measured coordinates. The required NPZ keys are study, src, group, dx, donor, sec, row, col, counts, genes, umi and det. The marker sets and exclusions are defined in spatial/analysis.py. Recreate the local microscopy file manifest at source_registry/tables/manifest.tsv and if_specimen.tsv and if_fov.tsv.gz in assay_comparisons/spatial from GSE234713, GSE283625 and GSE314158. From cross_tissue/spatial run analysis.py, if_radius.py, maps.py and draw.py in that order. The files units.tsv, IF_specimens.tsv, IF_map.tsv and RNA_map.tsv are excluded from this software archive.

### Supplementary Figures 23–25

Run jointprotein/analysis.py using the lung study PMC13853923. Place supplementary file 6 (clinical group labels in DOCX) and file 7 (XLSX protein intensities) in jointprotein with their publisher filenames. Only the lung analysis from that script is included. The aggregate inputs allow redrawing all contrasts without individual measurements.

The file protein/subjects.tsv contains one test per protein target. The unit column in protein_input.tsv describes the original contrast model. Each row represents an assay-level contrast with its group sizes. The distributed input is limited to the non-salivary comparisons modeled at participant level. Repeating the full extraction in protein/analysis.py requires the atlas and discovery row indexes, the study_atlas, shared_controls and study_harmonization multi/evidence.tsv.gz tables, assay_comparisons/protein/evidence.tsv.gz and the bulk comparison protein mapping. The broader recurrence summary, recurrent_blood.tsv, supplies annotations for the lung analysis. It is separate from the participant-based test family in Supplementary Fig. 24.

Rebuild assay_comparisons/metabolite from the original assays, including features, evidence, model sample tables, registry, sample metadata and local feature matrices. Regenerate protein/metabolism.py outputs, then run integrate.py, score.py and plot.py from cross_tissue/metabolism. The full metabolic calculations also read the original IBDome database, the cellular landscape and response endotype caches, the study registry metadata, the protein file inventory and the local AN002681.mwTab.txt file. Locally reconstructed manifests must point to valid files. The tissue and circulating measurements come from different studies.

See the accompanying Methods, Supplementary Methods and figure-specific source tables for study accessions, eligibility, denominators and the statistical families.

For historical analysis keys and current workbook names, see [Figure_numbers.tsv](Figure_numbers.tsv).
