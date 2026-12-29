# Consolidation of evidence

The scripts assemble the historical study database. Use the
[reference atlas reader](../reference_atlas/README.md) for current analyses of the 23,031,807
high-confidence cell and nucleus profiles.

Keep the earlier phases as siblings in a private working tree. Database assembly accepts
absolute roots in `HIMO_SOURCE_REGISTRY`, `HIMO_STUDY_ATLAS` and `HIMO_SHARED_CONTROLS`. Individual module runners
also use `HIMOHUB_SOURCE_REGISTRY`, `HIMOHUB_DISCOVERY_COHORT`, `HIMOHUB_STUDY_ATLAS` and `PREVIOUS_GEO`.
Use Python 3.11+, h5py, NumPy, SciPy, openpyxl, Bash, coreutils, gzip, C++17 and R
with Matrix, data.table, matrixStats, edgeR, limma and ragg. Optional browser checks use
Playwright and Chromium. Retrieval scripts can contact public repositories.

| Directory | Role |
| --- | --- |
| `bulk/` | Stage the four GEO accession lists and verify `array_map.tsv.gz` before fitting. |
| `geo/`, `combat/`, `extra/`, `fine/` | Select and aggregate historical cohorts, fit models and assess sensitivity. |
| `multi/`, `repair/` | Process additional modalities and verify replacement archives before sensitivity analyses. |
| `scripts/` | Build programs, test transfer, analyze methylation and genetics, assemble SQLite and audit evidence queries. |

For an assembly replay, restore fitted module outputs, previous databases,
`methyl/`, `genetics/`, `ibd/`, `inventory/h5review.tsv` and the original reference
tables used for comparisons. Run `python3 scripts/replay.py` from the phase root.
It uses a fresh temporary directory. For module-level runs inspect each `run.sh` first.
Some work in place and need a clean copy. The release excludes original matrices,
archives, fitted databases and subject records. Continue with [assay comparisons](../assay_comparisons/README.md).
