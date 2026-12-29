# Phase 3b · Additional cohorts and shared controls

This historical extension tracks cohort eligibility, pairing, reused controls, bulk
contrasts and orthogonal evidence. For new cell analyses use the
[Step 8 selection](../HiMOHub_step8/README.md) of 23,031,807 profiles.

Use a private copy with completed Phases 1, 2 and 3 as sibling directories. The main
runner reads `HIMO_PHASE1` and `HIMO_PHASE3`. The module runners instead accept
`HIMOHUB_PHASE1`, `HIMOHUB_PHASE2` and `HIMOHUB_PHASE3`. Use absolute paths.
Dependencies include Python 3.11+, h5py, NumPy, SciPy, openpyxl, Bash, coreutils, gzip,
a C++ compiler and R with data.table, matrixStats, edgeR and limma. Optional browser
checks use Playwright with Chromium.

1. Review `scripts/cohorts.tsv`. In private working copies, rebuild the component tables
   with `geo/run.sh`, `bulk/scripts/run.sh` and `multi/run.sh`. Each takes a new output
   directory. Preserve the original references required by their comparison checks.
   The optional `multi/fetch.py` contacts GEO and PRIDE for the files in `multi/platforms.sha256`.
2. Restore the matching component outputs under `geo/`, `bulk/` and `multi/` before
   launching `bash scripts/run.sh --from-h5ad ../replay-phase3b`. The runner also needs
   `geo/analysis/summary.tsv` and the corresponding job tables. Use `--from-counts` for
   private archived aggregate inputs in `analysis/`.
3. Inspect `scripts/08_verify.py` and `scripts/07_test.py` for the checks on shared
   controls and the rebuilt SQLite queries.

The GSE10406 bulk exclusion is recomputed from the original matrix using the documented
threshold of more than 10% missing probes. The rule checks for exactly one excluded CRS
column. The next [consolidation stage](../HiMOHub_phase3_final/README.md) consumes the outputs.
