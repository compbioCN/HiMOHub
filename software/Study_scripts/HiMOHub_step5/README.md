# Step 5 | Bulk contrasts and supporting analyses

These historical scripts define the bulk eligibility, study blocks and analysis units that [Step 9](../HiMOHub_step9/evaluation/rebuild.py) reuses. The eight prespecified gene sets are in [scripts/programs.tsv](scripts/programs.tsv). The [comparison registry](cells/registry.tsv) supplies the lineage and contrast keys for Step 6.

Run each stage in a private Linux working copy. Place HiMOHub_phase1, HiMOHub_phase2, HiMOHub_phase3, HiMOHub_phase3b, HiMOHub_phase3_final and HiMOHub_steps34 beside the numbered steps. Update the file index to point to local copies of the corresponding source matrices. The bulk readers in scripts/shared.py also accept HIMO_PHASE1, HIMO_PHASE2, HIMO_PHASE3, HIMO_PHASE3B, HIMO_PHASE3_FINAL and HIMO_34. Use HIMO_OBJECTS for the object store and HIMO_KIDNEY to select the renal H5AD directly.

1. Review scripts/run.sh for the original sequence. The stage, derived and inputs modules verify files. The plan, legacy, extract, units, checkmeta and review modules define comparisons and tissue classes. The main.sh driver continues through donor resolution, scoring, synthesis and stability checks.
2. Each of cells, genetic, therapy and bridge has its own run.sh. With matched inputs use `RERUN_MODULES=1 EXTRACT_KIDNEY=1 bash scripts/run.sh` from this directory. The default assumes those branches have already been built. Therapy input checksums refer to local study files.
3. The paired scripts, database, tests and workbook provide the historical output checks. The staged source paths and unit tables required by later reconstruction stay local.

Use Python 3.11+ with NumPy, SciPy, h5py, openpyxl and DuckDB, R with data.table, matrixStats, edgeR and limma, and a C++17 compiler with zlib headers. The optional original HTML-to-PDF renderer uses Node.js and Playwright Chromium. These early reports retain the original figure numbers and language.

Source matrices, local databases, membership lists and patient-level results are excluded. Do not treat historical single-cell sample counts as the current atlas denominator. Use the [Step 8 selection](../HiMOHub_step8/README.md) for all new cell and nucleus analyses.
