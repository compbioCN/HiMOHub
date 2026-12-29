# HiMOHub study analyses

[Study workflow](../../docs/pipeline.md) · [Data access](../../docs/data.md) · [Numerical checks](../../docs/REPRODUCE.md) · [Source workbooks](Source_workbooks.md) · [Portal](../../web/README.md)

The [52-figure index](publication_figures/figures.tsv) covers 7 main figures, 10 Extended Data figures and 35 supplementary figures. It links each current Source Data workbook to the analysis and drawing scripts. The [figure guide](publication_figures/README.md) explains the index. Use the [analysis keys](Figure_numbers.tsv) and [workbook guide](Source_workbooks.md) to trace older filenames across revisions.

Run the examples from `software/analysis` with Python 3.11 or later and assertions enabled. Use a writable copy for scripts that generate tables. The [input inventory](INPUTS.tsv) lists the files needed to rebuild models.

## Verify the reference population and program catalog

The first command checks the released counts and synthetic SQLite views with the Python standard library. The program check uses the [pinned environment](requirements.txt) and the neighboring [bulk analysis](../Bulk_module_replay/README.md) directory.

```bash
python -B reference_atlas/tests/test_atlas.py AtlasTests.test_published_selection AtlasTests.test_analysis_views
python -m pip install -r requirements.txt
python -B program_catalog/atlas13/calculate.py --verify
```

The [reference atlas](reference_atlas/README.md) contains **23,031,807 selected profiles** across 33 lineages and 258 named clusters. Both global and lineage-specific analyses start with the same 18,770,949 cells and 4,260,858 nuclei. Use the [filtered reader](reference_atlas/release/README.md) and its `analysis_*` SQLite views. For direct H5AD access, apply `figure_mask()` or `analysis_rows.npy` first. Recalculate denominators after each study-specific restriction.

The [program check](program_catalog/README.md) reconstructs 85 programs from fitted factors and overlap statistics. It checks 1,370 ranked memberships spanning 1,132 genes. Join studies by the stable `signature` key and use the [final catalog](cellular_landscape/landscape/catalog.tsv) for names.

## Check figure workbooks

The [combined checker](check_source_data.py) reads **nine current Source Data workbooks**. Place them together in `../Source_Data` or pass the path to the submission’s `Supporting_files/Source_Data` directory. The checker lists any missing files before it starts. It runs offline on published estimates and summary tables. Refitting participant models and regenerating resampling distributions require additional inputs.

```bash
python -m pip install -r requirements-replay.txt
python -B check_source_data.py ../Source_Data
```

| Workbook | What the checker recalculates |
| --- | --- |
| `Fig1.xlsx` | Disease and assay registrations in panel E, counting shared registrations once per listed disease |
| `Fig3.xlsx` | Recurrence across 3,034 cellular and 77 bulk tests, adjustments for 14,911 donor-model coefficients, 2,629 site tests and full-panel IFN versus S100 contrasts |
| `SupFig34.xlsx` | Panel A source effects and 49 contrasts across the full and exclusive IFN and S100 gene sets, checked alongside `Fig3.xlsx` |
| `EDFig4.xlsx` | Lineage shares, rank transfer after anatomical and diagnostic exclusions, sign tests, six program summaries and within-source case–control contrasts |
| `SupFig20.xlsx` | Relative and direct lineage rankings for the same 4,261 source–program pairs, tissue means and Welch contrasts |
| `SupFig4.xlsx` | Monocyte and macrophage contrasts |
| `SupFig7.xlsx` | Paired lesional and adjacent skin contrasts by source and in the pooled sample |
| `SupFig11.xlsx` | Correlations between matched blood and bowel ranks for IFN and S100 and the difference between them |
| `SupFig15.xlsx` | Local and remote AUROC gaps and differences between gaps. See `EF_Gap_differences` for remission |

The last four checks repeat Benjamini–Hochberg adjustment within each tested family. See the [MSCCR replay](../MSCCR_replay/README.md) for the within-study analysis. The following four scripts can also run independently. The recurrence script reads `SupFig34.xlsx` from the directory containing `Fig3.xlsx`.

```bash
python -B Additional_checks/coverage/verify.py ../Source_Data/Fig1.xlsx
python -B Additional_checks/recurrence/verify.py ../Source_Data/Fig3.xlsx
python -B Additional_checks/lineage_audit/verify.py ../Source_Data/EDFig4.xlsx
python -B Additional_checks/tissue/verify.py ../Source_Data/SupFig20.xlsx
```

For Supplementary Fig. 20, the checker uses a temporary directory. To retain its tables, run these scripts in a working copy. They use the supplied scores to check relative rankings, direct scores, subset choices and single-program omissions. The alternative selections are exploratory.

```bash
(
  cd Additional_checks/tissue
  python -B geometry.py
  python -B differences.py
  python -B direct_test.py
  python -B restricted.py
)
```

## Reproduce Supplementary Table 2

These scripts use the included aggregate inputs and NumPy, pandas and SciPy. Several write tables beside the scripts.

```bash
python -B Additional_checks/recurrence/recurrence.py
python -B Additional_checks/lineage_audit/transfer_strict.py
python -B Additional_checks/lineage_audit/programs.py
python -B Additional_checks/lineage_audit/groups.py
python -B Additional_checks/axes_check/compare_axes.py
python -B Organ_status/check_status.py
```

The recurrence analysis uses directional partial conjunction tests on summary coefficients. The [lineage audit](Additional_checks/lineage_audit/README.md) uses source means. The bulk comparison applies 1,999 common random partitions across studies and omissions. Reported inference uses paired disease contrasts. The printed permutation tail fraction is descriptive. The [gut and lung analysis](Organ_status/README.md) checks six exploratory case–control comparisons.

## Rebuild from study inputs

Use a private Linux working copy with the same relative layout. The checkout omits raw matrices, participant records and large intermediate files. Rebuild the file index with local paths and preserve study and donor nesting, leading zeros in disease codes, column names and matrix order. Only load trusted local pickle and RDS files. Some modules read data on import, share module names or overwrite cached results. Run each entry point in a fresh process with a clean output directory and review worker counts first.

| Scientific question | Starting points |
| --- | --- |
| Which studies and controls were eligible? | [Source registry](source_registry/README.md), [discovery cohorts](discovery_cohort/README.md), [initial atlas](study_atlas/README.md), [shared controls](shared_controls/README.md), [harmonization](study_harmonization/README.md) and [cohort screening](cohort_design/README.md) |
| How were inputs assembled? | [Assay comparisons](assay_comparisons/README.md), [bulk contrasts](bulk_contrasts/README.md), [program transfer](program_transfer/README.md) and [study inventory](cohort_inventory/README.md) |
| How were donor comparisons defined? | [Donor design](differential_expression/differential/design.py), [model preparation](differential_expression/cellstate/donor.py) and [contrast catalog](differential_expression/differential/prepare_index.py) |
| How were programs discovered? | [Donor matrices and factor fitting](program_discovery/README.md), [cross-source families](program_families/README.md) and [membership and labels](program_catalog/README.md). The [program](program_history/sources.tsv) and [network](network_history/sources.tsv) indexes trace earlier implementations. |
| Which programs transfer across tissues? | [Cellular landscape](cellular_landscape/README.md), [cross-tissue comparisons](../Cross_tissue_analysis/README.md), [shared responses](../Shared_responses/README.md) and [regional figures](shared_response_figures/README.md) |
| How were results evaluated? | [Molecular and spatial evidence](../Program_evidence/README.md), [validation studies](../Validation/README.md), [clinical replay](../MSCCR_replay/README.md) and [assistant benchmark](../Benchmark29/README.md) |

The [contrast index](differential_expression/molecular/contrast_index.py) combines the study registry with estimates from the [donor service](../../web/cellular_landscape/differential/service.py). When building this index, add the prepared runtime’s `cellular_landscape` directory to `PYTHONPATH` and stage the matching registry at `differential_expression/portal/explorer/registry.json`.

For the clinical and multicellular analyses, prepare the `private` and `public` subdirectories of each branch. Set the import paths and limit numerical libraries to one thread per worker.

```bash
export PYTHONPATH="$PWD/cell_origin:$PWD/patient_outcomes:$PWD/response_endotypes:$PWD/clinical_and_agent_studies"
export OMP_NUM_THREADS=1 OPENBLAS_NUM_THREADS=1 MKL_NUM_THREADS=1
```

- [Multicellular tests](response_endotypes/modules28/run.sh) check the reference row selection before donor screening, matching and subset analyses.
- [Bulk gradients](response_endotypes/endotypes28/) use `extract`, `tree`, `cross`, `transfer28` and `health` with screened bulk matrices. Branch labels identify continuous axes.
- [Clinical models](response_endotypes/clinical28/) supply [transfer analyses](response_endotypes/core28/). Use `bridge` for matched genes and `space_extract`, `space` and `spatial_pair` for spatial tests.
- [Localization and reversal](clinical_and_agent_studies/biology29/run.sh) depend on the original lineage and comparator definitions. [Longitudinal analyses](clinical_and_agent_studies/clinical29/) require linked visits. Run the matched panel with `CLINICAL29_FULL=0` and the expanded panel with `CLINICAL29_FULL=1`.

To rebuild the Supplementary Fig. 20 inputs, set `PROJECT_ROOT` to the absolute directory containing the reference atlas, donor matrices, program families and cellular landscape. These commands require the original cached lineage counts and overwrite aggregate inputs.

```bash
(
  cd Additional_checks/tissue
  python -B extract.py "$PROJECT_ROOT"
  python -B direct_build.py "$PROJECT_ROOT"
)
```

For Supplementary Table 2, place copies of `lineage_audit` and `axes_check` under `figure_drawing/work/` in that project tree. Run `audit.py` then `transfer.py` in the former and `extract.py` in the latter. Recurrence inputs come from the disease-exclusion and full-panel fits.

Use the study keys in the workbooks to locate source records in [GEO](https://www.ncbi.nlm.nih.gov/geo/) and [CELLxGENE](https://cellxgene.cziscience.com/). Examples include [MSCCR biopsies](https://www.ncbi.nlm.nih.gov/geo/query/acc.cgi?acc=GSE193677), [MSCCR blood](https://www.ncbi.nlm.nih.gov/geo/query/acc.cgi?acc=GSE186507), [GSE73661](https://www.ncbi.nlm.nih.gov/geo/query/acc.cgi?acc=GSE73661) and [GSE150961](https://www.ncbi.nlm.nih.gov/geo/query/acc.cgi?acc=GSE150961). The mappings and derived objects listed in [INPUTS.tsv](INPUTS.tsv) are project-specific.
