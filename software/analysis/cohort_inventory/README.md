# Study inventory and early cell atlas

The [methods](METHODS.md) describe the historical donor models, factor discovery, state transfer and reconstruction order. reference atlas uses the study inventory and technical library indexes produced here. The early expression layers overlap. Always start current downstream work from the [filtered reference release](../reference_atlas/release/README.md).

The source includes [disease registration totals](inventory/diseases.tsv), [63 expression programs](atlas/programs.tsv) and matching copies of the [1,509-gene panel](cells/panel.tsv) in both technical branches. The therapy input manifest checks the distributed versions of the bulk comparison scripts. Its three Python file checksums reflect source formatting. The study data checksums retain their original values.

Use a private Linux working copy beside the study catalog and harmonized inputs, assay_comparisons and bulk_contrasts and program_transfer. This requires the source file index with local paths, original study files and matching pseudobulk job outputs. Individual profile arrays, therapy pairs, barcodes and metadata are excluded. Some modules read data and change the working directory at import, so invoke them as separate processes.

* Start with `bash inventory/run.sh --full`. Without the flag, the driver reuses local inventory arrays and annotation summaries. Run the index, discovery and scoring scripts in the order described in METHODS.md.
* Use `bash expanded_cells/run.sh --extract` for the first technical panel branch. The second branch, `bash additional_cells/run.sh`, needs the first index and cells/shards.tsv from primary extraction. Preserve the supplied gene order. Use H7_TMP for primary H5AD staging if needed.
* Run `bash scripts/fullstates.sh` from the step directory after primary extraction and the first technical branch. Rebuild the joint view after adding the second branch. Run `bash multi/run.sh` and `bash therapy/run.sh --all` separately for multi-omic and treatment analyses.

The Python and R packages are listed in METHODS.md. Native readers also require a C++17 compiler and zlib development headers. Shell drivers assume Bash, gzip and sha256sum. Use a clean output copy to avoid reusing stale intermediates.
