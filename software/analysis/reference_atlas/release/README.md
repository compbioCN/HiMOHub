# Read a frozen reference release

The repository contains the reader, the aggregate catalogue and the frozen counts. To read expression values, supply the complete local release directory with HiMOHub.h5ad, clusters.tsv, expression_blocks.tsv and the expression/ directory. The H5AD virtual matrix links 180 blocks by relative path. Keep that layout intact. SQLite queries require HiMOHub_atlas.sqlite.

From the reference atlas directory set the data path **before importing** the reader. Without this override the reader looks beside open_atlas.py. The override applies to read-only access. Rebuilds use a separate working copy.

```bash
export HIMOHUB_REFERENCE_ATLAS_RELEASE="/path/to/reference_atlas/release"
python3 -B release/open_atlas.py
```

```python
from contextlib import closing
from release.open_atlas import fetch, summary

block = fetch(0, 1000)
print(block.shape)
with closing(summary()) as db:
    print(db.execute("SELECT COUNT(*), SUM(n) FROM analysis_clusters").fetchone())
    print(db.execute("SELECT lineage, n FROM analysis_lineages ORDER BY n DESC").fetchall())
```

* `fetch(start, stop)` takes zero-based, half-open **archive** coordinates and then filters the result. The next start is the previous stop, even when the result is empty. Clip the final stop at 27,327,813.
* `open_atlas()` returns a backed view. Metadata and coordinates still require substantial memory. Close the backing file with `atlas.file.close()`. Use `archive=True` only to audit the underlying records.
* With direct H5AD access, first apply `figure_selection.figure_mask()` or index the original rows using analysis_rows.npy. All three level arguments select the same cohort. Avoid applying the mask a second time to filtered objects.
* Use the connection-local analysis_clusters, analysis_strata, analysis_lineages and analysis_projects views. Count distinct nonempty donor codes within the eligible comparison. Codes can recur across clusters. Classification uses reference_class for case and control comparisons.
* X contains log1p expression after per-10,000 normalization. A zero may indicate an unmeasured feature. Check measured_genes.npz using the units.tsv row order. For count-based pseudobulk, restrict the selected records to inputs with scale equal to counts, then locate rows in the source count matrices with unit and source_index. Recalculate the denominator after each study-specific restriction.

The filtered view has 23,031,807 profiles, 25,870 harmonized genes, 258 numbered clusters, 33 lineages and 260 projects. Run `python3 -B scripts/check_analysis_reader.py` from the reference atlas directory to compare the index, mask, all four views and backed reads. This full check also requires analysis_rows.npy and enough memory for the annotations.
