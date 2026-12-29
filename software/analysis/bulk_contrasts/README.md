# Bulk contrasts and supporting analyses

These historical scripts define the bulk eligibility, study blocks and analysis units that [Program discovery](../program_discovery/evaluation/rebuild.py) reuses. The eight prespecified gene sets are in [scripts/programs.tsv](scripts/programs.tsv). The [comparison registry](cells/registry.tsv) supplies the lineage and contrast keys for program transfer.

Run each stage in a private Linux working copy. Place source_registry, discovery_cohort, study_atlas, shared_controls, study_harmonization and assay_comparisons beside `bulk_contrasts`. Update the file index to point to local copies of the corresponding source matrices. The bulk readers in scripts/shared.py also accept HIMO_SOURCE_REGISTRY, HIMO_DISCOVERY_COHORT, HIMO_STUDY_ATLAS, HIMO_SHARED_CONTROLS, HIMO_STUDY_HARMONIZATION and HIMO_ASSAY_COMPARISONS. Use HIMO_OBJECTS for the object store and HIMO_KIDNEY to select the renal H5AD directly.

1. Review scripts/run.sh for the original sequence. The stage, derived and inputs modules verify files. The plan, legacy, extract, units, checkmeta and review modules define comparisons and tissue classes. The main.sh driver continues through donor resolution, scoring, synthesis and stability checks.
2. Each of cells, genetic, therapy and bridge has its own run.sh. With matched inputs use `RERUN_MODULES=1 EXTRACT_KIDNEY=1 bash scripts/run.sh` from this directory. The default assumes those branches have already been built. Therapy input checksums refer to local study files.
3. The paired scripts, database, tests and workbook provide the historical output checks. The staged source paths and unit tables required by later reconstruction stay local.

Use Python 3.11+ with NumPy, SciPy, h5py, openpyxl and DuckDB, R with data.table, matrixStats, edgeR and limma, and a C++17 compiler with zlib headers. The optional original HTML-to-PDF renderer uses Node.js and Playwright Chromium. These early reports retain the original figure numbers and language.

Source matrices, local databases, membership lists and patient-level results are excluded. Do not treat historical single-cell sample counts as the current atlas denominator. Use the [reference selection](../reference_atlas/README.md) for all new cell and nucleus analyses.
