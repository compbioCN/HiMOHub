# Additional modalities and study comparisons

This stage extends the [historical evidence database](../study_harmonization/README.md).
Its exploratory integration compares study effects. The early cell models are archived
for provenance. For new work select the 23,031,807 high-confidence profiles through
[reference atlas construction](../reference_atlas/README.md).

Use a separate private tree with the previous phase directories, their reference snapshots
and staged public study objects. `scripts/base.py` supports absolute overrides through
`HIMO_SOURCE_REGISTRY`, `HIMO_STUDY_ATLAS`, `HIMO_SHARED_CONTROLS` and `HIMO_STUDY_HARMONIZATION`. Some checksum manifests
require the original sibling layout. Use an empty writable `SC_CACHE` outside the checkout.
Several retrieval utilities use network access. Run each module in a fresh working copy.

* `bulk/scripts/run.sh` and `rescue/scripts/run.sh` verify inputs and fit supplementary comparisons.
* `spatial/run.sh`, `metabolite/run.sh`, `more_methyl/run.sh` and `extended/run.sh` cover
  spatial profiling, metabolites, methylation, chromatin, repertoire and microbiome data.
* `scripts/` contains protein, methylation and genetic evidence processing, database
  compilation and consistency checks. `scripts/integrate.py` reads the historical and
  extended SQLite databases. After assembly, try `python3 scripts/query.py coverage --limit 60`.

Use Python 3.11+, NumPy, SciPy with `false_discovery_control`, h5py, openpyxl,
Pillow, DuckDB and requests. The modules use GNU Bash, coreutils, gzip, curl, C++17
and R with data.table, edgeR, limma, matrixStats, EnsDb.Hsapiens.v86 and rtracklayer.
The source list and checksum files describe the external inputs. Matrices, subject tables
and derived databases are excluded. [bulk comparison](../bulk_contrasts/README.md) uses the resulting evidence.
