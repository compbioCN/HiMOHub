# Initial study-level atlas

These historical models document the origin of the study comparisons. For current
single-cell or single-nucleus analyses use the [reference atlas reader](../reference_atlas/README.md)
and its 23,031,807 named high-confidence profiles.

Work in a separate private copy with registry and discovery as sibling directories, including
their SQLite files and source data. Override the roots with `HIMO_SOURCE_REGISTRY` and `HIMO_DISCOVERY_COHORT`
using absolute paths. Use Python 3.11+, h5py, NumPy, SciPy, openpyxl, GNU Bash, coreutils
and R with data.table, matrixStats, edgeR and limma.

* `inventory/` inspects the file inventory and count layers.
* `scripts/cohorts.tsv` lists study contrasts. The numbered scripts select records, fit
  pseudobulk models, summarize states and build the historical `HiMOHub_atlas.sqlite`.
* `bulk/scripts/run.sh NEW_DIRECTORY` handles expression matrices and platform mapping
  with its local `bulk/sources/` snapshot.
* `multi/run.sh` checks `multi/annotation.sha256` and analyzes methylation, protein and
  spatial evidence. Supply both reference files. The annotation helper can access GEO.

From the phase root, use `bash scripts/run.sh --from-h5ad ../replay-study_atlas` to stage the
original H5AD inputs, or use `--from-counts` to supply the historical per-job count,
feature, QC and design tables under `analysis/`. Both routes require the original
`analysis/summary.tsv` for comparison and the other modules' outputs for database assembly.
The data snapshots are excluded from Git. Continue with [shared controls](../shared_controls/README.md).
