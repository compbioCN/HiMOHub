# HiMOHub study analysis scripts

[Study workflow](../../docs/pipeline.md) · [Reference atlas](HiMOHub_step8/README.md) · [Program discovery](HiMOHub_step9/README.md) · [Program replay](HiMOHub_step13/README.md) · [Source workbooks](Source_workbooks.md)

Use the [current 53-figure index](HiMOHub_step56/figures.tsv) for publication numbering. Historical scripts and earlier workbooks retain their original figure keys.

## Offline source checks

Run in the extracted Study_scripts directory with Python 3.11 or newer, NumPy, pandas, SciPy and openpyxl. A tested environment is recorded in requirements.txt. Versions of other historical modules may differ. The following commands read only the supplied aggregate data and the eight workbook files in Source_Data.

    python -m pip install -r requirements-replay.txt
    python -B check_source_data.py ../Source_Data

The argument is the directory containing Fig1.xlsx, Fig3.xlsx, EDFig5.xlsx, SupFig20.xlsx, SupFig4.xlsx, SupFig7.xlsx, SupFig11.xlsx and SupFig15.xlsx. Do not use Python optimization flags. The checker exits on an inconsistent result. No network connection or graphics packages are needed after installation.

### Figures 1 and 3, Extended Data Figure 5 and Supplementary Fig. 20

The scripts work independently. Run the following commands from Study_scripts.

    python -B Additional_checks/coverage/verify.py ../Source_Data/Fig1.xlsx
    python -B Additional_checks/recurrence/verify.py ../Source_Data/Fig3.xlsx
    python -B Additional_checks/lineage_audit/verify.py ../Source_Data/EDFig5.xlsx
    python -B Additional_checks/tissue/verify.py ../Source_Data/SupFig20.xlsx

* Figure 1E recounts registrations per disease and assay using the Rules sheet and four fields from the Supplementary Table 4 study index. Shared registrations contribute once per listed disease.
* Figure 3 replays recurrence from source regression coefficients, including 3,034 cellular tests and 77 bulk tests. It recalculates the adjustment over 14,911 donor-model coefficients, the 2,629 site tests and the full and exclusive IFN versus S100 contrasts. The coefficients and individual model intervals are inputs. The script does not refit models to participant data.
* Extended Data Figure 5 reconstructs the share matrix from source estimates, excludes matched anatomical groups and disease labels, recomputes rank correlations, tests their signs and checks the six program summaries. It reproduces the three-lineage and within-source case versus control contrasts. The workbook contains the source estimates and the adjustment families.
* Supplementary Fig. 20A–D shows relative epithelial and T cell rankings with monocytes and macrophages as a common comparator. Panels E and F use the three direct lineage scores. The script checks the same 4,261 source and program combinations in both analyses. It also reconstructs the tissue means and Welch contrasts in panels G–J.

Run geometry.py and differences.py from Additional_checks/tissue to save the relative-score results as TSV files using allocation.tsv and programs.tsv. Run direct_test.py there to recheck the direct score rankings and the six contrasts from direct_scores.tsv against direct_lineage.tsv. Run restricted.py to reproduce the comparisons for the subsets, changes relative to the full set and single-program omissions in the Supplementary Fig. 20 workbook. It requires only aggregate inputs. The combined checker runs these scripts in a temporary directory and verifies the results against SupFig20.xlsx. The alternative selections are exploratory.

To reconstruct the source aggregates separately from the original research objects, first run python extract.py PROJECT_ROOT and then python direct_build.py PROJECT_ROOT from a working copy of Additional_checks/tissue. Replace PROJECT_ROOT with the directory containing the numbered project steps. Reconstruction requires the Step 8 analysis selection, the Step 9 archive row order, Step 10 program families and the Step 27 catalogue and cached lineage counts. These individual-level caches are excluded from the archive.

### Supplementary Figs. 4, 7, 11 and 15

The combined check also reconstructs the monocyte/macrophage contrast in Supplementary Fig. 4, the paired lesional versus adjacent contrast in Supplementary Fig. 7 and the blood and bowel rank correlations in Supplementary Fig. 11. For Supplementary Fig. 15, it checks the arithmetic of local and remote AUROC gaps and the contrasts between gaps. It recalculates Benjamini–Hochberg adjustments in each tested family. It does not refit individual AUROCs or regenerate resampling distributions. For the remission comparison use EF_Gap_differences. The separate MSCCR replay evaluates the within-study implementation.

## Scope of the analysis code

The directories preserve the analysis workspace layout. Each number below corresponds to HiMOHub_step followed by that number. Scripts are supplied to inspect the original analysis and to rerun individual stages with matched inputs. They require previously assembled data products. Raw study matrices, private clinical records, host settings and large intermediate objects are external. See the [portal source](../../web/README.md) for the web application and data builders. The interactive local preview block was removed from the Step 22 metadata reader.

Use an isolated working copy with the original relative layout and exact column names. Stage the inputs in INPUTS.tsv. Rebuild the local file index with paths on your system. Many intermediate files use pandas pickle, which should be read only when generated by a trusted local process. Preserve leading zeros in disease codes and nesting by study and donor. A table of aggregate effect estimates cannot replace the original paired observations.

### Execution conventions

From the root of this extracted directory, the analysis scripts expect Linux, local writable output paths and Python modules from Steps 22, 23, 28 and 29. For example, after staging the data, use the following environment.

    export PYTHONPATH="$PWD/HiMOHub_step22:$PWD/HiMOHub_step23:$PWD/HiMOHub_step28:$PWD/HiMOHub_step29"
    export OMP_NUM_THREADS=1 OPENBLAS_NUM_THREADS=1 MKL_NUM_THREADS=1

Run each entry point as a separate process in its own directory. Several modules read data at import time and different directories have modules with the same name. Create private and public subdirectories in the Step 28 and Step 29 analysis directories before use. Inspect multiprocessing pool sizes before running. Some analyses fork up to 28 workers. Work in an empty output copy to avoid reading cached fits from a different run. Do not disable Python assertions.

### Analysis map

* **Cell selection and expression matrices.** The Step 8 selection helper defines the 23,031,807 named cell and nucleus profiles. Step 9 discovery uses assemble, specimen, prepare and matrices in sequence. Rows and feature indices must preserve their archive order. Downstream models can require donors, counts, adequate lineage depth or specific tissues.
* **Program discovery.** Step 9 factors fits non-negative matrix factorization models. Step 10 atlas contains the ledger, additional lineage counts, extended fitting, family matching, exclusions and refitting. These modules share common and lib. The published membership and program naming tables must accompany the fits to retain the original split and labels.
* **Multicellular tests.** Step 28 modules28 uses prepare, screen, specific and matched. subcounts and subtests support subset analyses. shuffle, specific_pair, visits and cases cover additional tests. Prepare checks selection masks against the Step 9 population before extracting eligible donors.
* **Bulk gradients.** Step 28 endotypes28 uses extract, tree, cross, transfer28 and health. Transfer relies on Step 13 and the existing screened bulk matrices. Branch labels refer to continuous axes.
* **Clinical and spatial transfer.** Step 28 clinical28 uses extract and model to construct a reference and scored tissue data. The core28 analysis draws on those objects, the bulk tree and external matrices. bridge generates matched gene sets for subsequent analyses. space_extract uses the Step 16 readers, followed by space and spatial_pair.
* **Selected programs and localization.** Step 29 biology29 uses prep_clin, triplet, regions, localization, switch and reversal. Read the Methods for the lineage, anatomical and comparator definitions. Historical program keys serve as joins to the named catalog.
* **Longitudinal and clinical studies.** Step 29 clinical29 uses longitudinal, msccr, bridge and extent. Run downstream analyses separately with CLINICAL29_FULL=0 for the matched panel and CLINICAL29_FULL=1 for the expanded gene sets. The base code writes different prefixes and separates intermediate directories. The Step 22 and 23 readers require preassembled clinical and visit records.

The cross-tissue reconstruction in Fig. 5 and the molecular comparisons in Extended Data Figs. 6 and 7 and Supplementary Figs. 23–25 and 28 are in Supplementary Software 5. The clinical replay, benchmark and bulk module analysis are in Supplementary Software 2–4.

## Public source records

Use the GEO accession search at https://www.ncbi.nlm.nih.gov/geo/ and the collection browser at https://cellxgene.cziscience.com/ with the accessions and study keys in the source workbooks. Examples include [MSCCR biopsies](https://www.ncbi.nlm.nih.gov/geo/query/acc.cgi?acc=GSE193677), [MSCCR blood](https://www.ncbi.nlm.nih.gov/geo/query/acc.cgi?acc=GSE186507), [GSE73661](https://www.ncbi.nlm.nih.gov/geo/query/acc.cgi?acc=GSE73661) and [GSE150961](https://www.ncbi.nlm.nih.gov/geo/query/acc.cgi?acc=GSE150961). File layouts and mapped intermediate objects in INPUTS.tsv are project-specific. Public source records alone will not supply these derived objects.

## Supplementary Table 2

The Additional_checks folder contains aggregate inputs and scripts. Python with numpy, pandas and scipy is sufficient for the commands below. Run them from the directory containing this README. They create new output tables next to the scripts.

    python Additional_checks/recurrence/recurrence.py
    python Additional_checks/lineage_audit/transfer_strict.py
    python Additional_checks/lineage_audit/programs.py
    python Additional_checks/lineage_audit/groups.py
    python Additional_checks/axes_check/compare_axes.py

The first command applies directional partial conjunction tests to source effect estimates. The next three use source means. The last uses standardized cross-products of complete program panels. The 1,999 random partitions each use the same assignments across all studies and omissions. The reported inference uses paired contrasts over diseases. The permutation tail fraction printed for orientation is a different quantity.

To recreate inputs in the original workspace, place lineage_audit and axes_check under HiMOHub_step32/work next to the earlier numbered project directories. The extraction scripts audit.py, transfer.py and extract.py require the original study intermediates. The supplied aggregate replays work without those files. The recurrence input tables comprise summary coefficients and P values from the disease-exclusion vote in Step 10 and the full-panel fits in Step 13.

## Case and control rankings in gut and lung

From Study_scripts, run python -B Organ_status/check_status.py. See Organ_status/README.md for input definitions.

The analysis directories retain their internal names. Figure_numbers.tsv records historical numbering. See [figures.tsv](HiMOHub_step56/figures.tsv) for the final figure keys. The joint response scores, blood and tissue contrasts and regional comparisons are in Supplementary Software 6.
