# Human single-cell and single-nucleus atlas

Start downstream work with **23,031,807 profiles** in 258 numbered high- or moderate-confidence clusters across 33 lineages. The same selection covers 18,770,949 cells and 4,260,858 nuclei in both the global and within-lineage views. The full 27,327,813-row archive includes 4,296,006 additional profiles retained for quality control. Do not use the archive size as an analysis denominator.

The [cluster catalogue](release/clusters.tsv) includes QC categories so readers can inspect exclusions. The [analysis counts](release/analysis_counts.json) and [global lineage totals](report/Atlas_global_lineages.tsv) describe the selected records. The 176 display names can repeat across clusters. Join on the cluster identifier.

## Run the offline checks

Run commands from this directory. The first command checks the catalogue, plot totals and a synthetic SQLite database with the Python standard library. The full suite adds synthetic AnnData tests for row selection, missing blocks and coordinate alignment.

```bash
python3 -B tests/test_atlas.py AtlasTests.test_published_selection AtlasTests.test_analysis_views
python3 -m pip install -r requirements.txt
python3 -B tests/test_atlas.py -v
```

[Read an existing release](release/README.md) with the default filtered reader. [Annotation methods](names/README.md) describe the lineage crosswalk, panel scoring, sensitivity tests and donor checks. [Figure methods](report/atlas_figure_methods.md) describe the two count grids.

## Reconstruct individual stages

These are the study scripts. A complete rebuild depends on the corresponding source inventories, matrix files, curated decisions and intermediate states. The repository omits observations, specimen identifiers, linked donor tables, model objects, logs and compiled binaries. It includes the gene dictionary and original marker panels. Scripts can read inputs at import time and overwrite outputs. Use separate processes in a **private working copy** on Linux, with trusted local pickle and RDS inputs. Keep generated logs and review bundles private.

Use Python 3.11 or later with [requirements.txt](requirements.txt) and leave assertions enabled. The native helpers need GNU Make, a C++17 compiler, zlib and libdeflate development headers, gzip and pigz. The R readers and graph fit use Matrix, data.table, RcppHNSW, igraph and uwot. The Makefile locates hnswlib.h through RcppHNSW. Override HNSW_INCLUDE if needed. Production scripts use fork pools of up to 40 workers and substantial RAM and disk. Review worker counts before running them.

```bash
export HIMOHUB_PROJECT_ROOT="/path/to/workspace"
export OPENBLAS_NUM_THREADS=1 OMP_NUM_THREADS=1 MKL_NUM_THREADS=1
unset HIMOHUB_REFERENCE_ATLAS_RELEASE
mkdir -p .cache incoming/units meta/h5 core/units logs clusters/parts atlas models
make -j2
```

HIMOHUB_PROJECT_ROOT defaults to the parent of this directory. Use an absolute path to the folder containing the following upstream directories. The reference atlas working directory itself stays beside its scripts. Preserve file IDs and row order, and set the manifest's path field to local absolute filenames.

| Input relative to the project root | Required material |
| --- | --- |
| source_registry/tables | manifest.tsv, mtx_qc.tsv, studies.tsv and geo_samples.tsv.gz |
| study_atlas/inventory | files.tsv and h5ad_check.tsv |
| cohort_inventory/inventory | projects.tsv, obs_index.tsv, obs_profiles.tsv.gz, files.tsv.gz, geo_samples.tsv.gz, jobs.tsv and table_preview.tsv |
| cohort_inventory | cells/shards.tsv, matrix/author_labels.tsv.gz, expanded_cells and additional_cells indexes, technical arrays, member offsets and disposition records |
| Registry snapshot | Set HIMOHUB_REGISTRY_ZIP to the ZIP with hca_records.tsv and geo_projects.tsv for technical/resolve_modes.py, or supply the verified technical/resolved_mode.tsv |

### Input preparation

1. Stage primary H5AD files with `scripts/stage.py` and extract selected rows with `scripts/h5.py`. The reader waits for `logs/staged`. Review failed or partial units. Recompute the dictionary with `scripts/genelist.py` only with the corresponding complete set of gene maps.
2. The `technical` branch consumes cohort inventory library indexes. Run staging, stats, build, evidence, SDRF, deduplication, ambient RNA checks, publish, context and enrichment in that directory. Mark `technical/STAGED` after staging is complete. The additional lung metadata and mode review use `lung.py` and `resolve_modes.py`.
3. The `rescue` directory contains the dense, Matrix Market, archive and RDS readers plus enrichment and context checks. The optional `rebuild.py` and `verify_freeze.py` assume a local 659-unit roster in units.tsv and the duplicate exclusion list in excluded_ids.txt. These files contain source-specific keys. The original run used separate ingestion passes. The combined clean rebuild has not been validated end to end.
4. Prepared unit directories contain X.npz, genes.tsv, obs.tsv.gz, meta.json and a READY marker. Run `scripts/units.py` on staged inputs and use `logs/stop.qc` to finish its queue. Check errors before continuing. QC requires at least 200 detected genes, 100 common genes and 500 total counts for count matrices. The mitochondrial fraction ceilings are 20% for cells and 5% for nuclei. A missing mitochondrial gene panel leaves the fraction unavailable.

### Integration and release order

The historical run made several passes through intermediate data. This table records dependencies for rerunning a stage from a matching snapshot. Run Python entry points in scripts/ unless a different folder is specified.

| Stage | Entry points and dependencies |
| --- | --- |
| Initial overlap screen | match.py → stagefit.py → stable.py → stable2.py → pairs.py. The second stable-feature screen needs the preliminary fit. Preserve the unit order in core/index.tsv. |
| Library checks | In technical/ run overlap_hlca, barcodes, confirm_hlca, ident, scan_lung, validate_pairs, technical_overlap and within. These need staged files and meta/library_qc.tsv. |
| Reference | consolidate.py writes core/final.tsv. fit.py and assign.py estimate the initial reference. exclude.py updates final row arrays and core/atlas.tsv for reviewed duplicates and multiplets. Run `python3 -u scripts/graph.py > logs/graph_final.log` before project.py. Projection checks the graph completion message. |
| Supplemental projects | technical_extra/stage.py uses the fixed order in technical/other_project_keys.tsv. Run extract, publish_extra, seurat, raw, verify, oral_check and oral_expression in technical_extra/. Run extra.py, extra_links.py and `extra.py apply` to add these units without refitting global axes. Check ms_overlap.py in technical_extra/. |
| Metadata and rare graphs | Run records.py and clinical.py against the updated core/atlas.tsv. Apply finalize_meta.py after projection and linkage. Run `grids.py --archive-strata`, rare.py and patchrare.py, then rebuild archive strata. The two rare graphs use all eligible odontoblast and hepatic stellate profiles. Archive strata support annotation and QC. |
| Naming | Run names/subtypes.py, names/quality.py, names/replication.py and names/validate.py. The seven reviewed exceptions in names/conflicts.tsv are inputs to the classifier. |
| Storage | expression.py writes sparse blocks. release.py writes annotations, then `release.py attach` links the blocks. verify.py compares source rows and the virtual matrix. Generate the reviewed project tables with rescue/projects.py and technical/other_report.py before catalog.py assembles the SQLite database. |
| Analysis and figures | analysis_grids.py writes the filtered row index and both grids. check_analysis_reader.py cross-checks the default views. Run report/atlas_figures.R and report/atlas_validate.R with Rscript, then report/check_figure_pdfs.py. The palette is in the parent directory. Rendering needs R.utils, Ghostscript, Fontconfig, Arial Regular and Bold. |

The original workbook and release checks are archival QC tools. Their archive totals include excluded rows. A small number of non-English source keys and workbook labels are retained for exact historical joins. Generated review archives can contain row-level QC and are unsuitable for redistribution.

The source export keeps the original scientific calculations. It resolves upstream input paths at runtime, includes the dense parser locally and reads the GSE305477 control assignments from the study's series metadata. It matches the combined GSE208161 archive by filename pattern. Both rules were checked against the original inventory. The global projection and rare-lineage fits have not been rerun at full scale for this source release.
