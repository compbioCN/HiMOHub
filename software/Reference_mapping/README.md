# Reference mapping

[Home](../../README.md) · [Methods and validation](METHODS.md) · [Reference construction](build/BUILD.md)

Map a local human RNA query to the HiMOHub reference, score up to 85 programs and compare class-specific activity with case references. The caller reports the nearest matches, coverage and ambiguity flags. Similarity has no diagnostic or treatment interpretation.

### Inputs for this checkout

The [gene sets](ref51/program_genes.tsv), [study accessions](ref51/studies.tsv) and [cluster index](ref51/clusters.tsv) are included. For projection, request the separately distributed mapping reference from the authors. The importer verifies the exact file sizes and SHA-256 digests of the required aggregate centers and reference metadata. It installs only those files and preserves existing data. The loader accepts a local ZIP or its extracted root.

From the repository root, after installing [requirements.txt](../../requirements.txt), run

```bash
python -B tools/import_reference.py /path/to/HiMOHub_mapping_reference.zip
python -B tools/test_mapping.py
python -B software/Reference_mapping/map_cells.py /path/to/query.h5ad --out results --json
```

The synthetic test checks 258 centroid self-matches, aggregate source-removal counts, three synthetic profiles with 255 program scores and an empty query. It compares H5AD and zipped 10x input paths. These are software checks. They provide no independent estimate of accuracy.

Without the mapping reference, use `python -B tools/score_demo.py` for a standalone scoring example. The historical `replay.py` and construction notes document the original supplementary archive. Replaying the historical 120-cell example also needs those separate example and background files. Run the remaining module-specific commands from this directory.


### Input

Use trusted, de-identified matrices of human RNA expression. Provide unique cell identifiers and human gene symbols. The program retains the supplied cell identifiers in local output files. Supply every measured RNA feature, including genes with zero expression. Omit unmeasured features. The query has one common feature panel. Submit different panels separately. Marker-only data can bias library normalization and overlap. The mapper does not perform raw-droplet filtering, doublet detection or sample-level quality control.

| Input | Matrix selection and orientation |
|---|---|
| AnnData H5AD | Cells by genes, dense, CSR or CSC. The reader prefers `layers/counts`, then `X`, then `raw/X`. It looks for `gene_symbols`, `gene_symbol`, `feature_name`, `symbol` or `gene_name` in the corresponding variable table before using its index. |
| h5Seurat | The RNA assay supplies `counts` or, if absent, `data`. It requires `cell.names` and RNA `features`. R sparse counts use features by cells in CSC storage. |
| 10x H5 | A v3-style feature-barcode matrix at `matrix` with feature names, barcodes and integer counts. |
| 10x ZIP | A single folder with `matrix.mtx`, `features.tsv` or `genes.tsv`, and `barcodes.tsv`. Each member may be gzip-compressed. Use Matrix Market coordinate general format with features in rows, cells in columns and integer counts. |

When supplied, 10x feature types restrict the matrix to Gene Expression. The count layer must be nonnegative and integral. In other eligible HDF5 matrices, integral data are treated as counts. Fractional data must already be natural log1p of counts per 10,000. Check the detected scale in `summary.json`. Scaled residuals, negative expression, imputed missing measurements and arbitrary log scales are unsuitable. A file must be self-contained. Use regular local files with gzip, LZF or uncompressed HDF5 data.

Limits are 128 MiB per file, 20,000 cells, 80,000 features and 30 million stored entries or dense elements. Matrix Market text must expand to at most 512 MiB. Use printable UTF-8 identifiers of at most 256 bytes. Sparse matrices must have unique coordinates.

### Optional Seurat RDS conversion

Convert a trusted RDS on your computer with R, SeuratObject v4 or v5, Matrix and the R package zip. For a split RNA assay the converter joins the count layers first. By default the output uses sequential cell aliases in the order of the joined columns. To preserve already de-identified identifiers, add `--keep-cell-ids` to the R command.

```sh
Rscript --vanilla seurat_to_10x.R input.rds query.zip
python -B map_cells.py query.zip --out local_results --json
```

### Results

All tables use UTF-8 and tab separators. Blank values mean unavailable. Import identifiers and disease codes as text to preserve leading zeros. Use a text-aware importer when inspecting user-supplied IDs in spreadsheet software.

| File | Contents |
|---|---|
| `summary.json` | Matrix type, scale, dimensions, shared marker count, assignment and program totals, reference denominators and software versions. Written after the other files. |
| `cells.tsv` | One row per input cell in original order, nearest label and code, similarity, class gap, subtype gap, status, global UMAP coordinates, detected features and markers, and leading case comparison when available. |
| `types.tsv` | Number of projected cells per nearest class and the reference class color. Includes ambiguity flags. |
| `programs.tsv` | Program names, themes, measured and total member counts, coverage eligibility, number of valid scores and mean activity. |
| `scores.tsv` | One row per cell and one column per program. Values are arithmetic means of log-normalized expression over measured members. A measured zero differs from an unavailable score. |
| `diseases.tsv` | Within-class ranking, number of query cells, common programs, underlying reference profiles, donor codes, studies, sources and study IDs. Study IDs are separated by vertical bars and link to `ref51/studies.tsv`. |
| `report.json` | Optional full report with ordered program and cluster metadata. JSON null represents missing values. |

`Matched` denotes a nearest assignment passing the separation rules. `Ambiguous class` and `Ambiguous subtype` retain the closest label and position for review. `Low similarity` and `Insufficient markers` withhold the assignment. Only resolved cell classes enter case comparisons. Scores can be available even when assignment is withheld.

The [reference notes](build/BUILD.md) describe the source tables, the measured expression and coordinate references, the public examples, and the optional reconstruction scripts. The [methods and validation summary](METHODS.md) give the exact thresholds, counts and limitations.
