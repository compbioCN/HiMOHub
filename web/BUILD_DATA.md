# Building the portal data

To **serve an existing release**, use [prepare.py](prepare.py) and the [server guide](README.md). To **rebuild a data product**, work in a separate writable copy of the portal source tree. Many builders write beside their source, reuse completed partitions and overwrite indexes. Keep the production data store and the prepared runtime separate from this work. Some runtime files are symlinks to the store.

## Verify a project index

This small rebuild needs Python and NumPy. From the working copy of `web/`, provide the following matching files.

- `reference_atlas/release/HiMOHub_atlas.sqlite`
- `cellular_landscape/perstudy/subtype_index.json`
- `single_cell/gene_index/HiMOHub30_projects.tsv` and `HiMOHub30_groups.tsv`

```bash
python3 -B immune_atlas/atlas/make_index.py
```

The [index builder](immune_atlas/atlas/make_index.py) checks 260 projects against 21,492 project and group records. It joins the filtered cluster and stratum views, checks each project and subtype count, then writes `immune_atlas/atlas/projects.json`. The release contains 18,770,949 cells and 4,260,858 nuclei. Its 258 named cluster IDs map to 176 distinct subtype names within 33 classes.

## Rebuild the program landscape

Run `python3 -B single_cell/workbook/build_programs.py` with pandas, NumPy and openpyxl. Supply the two family matching tables `atlas/cluster_coverage.tsv` and `atlas/cluster_score.tsv`. cellular landscape provides `landscape/data.json`, `landscape/catalog.tsv`, `release/Program_landscape.xlsx`, `perstudy/subtype_index.json` and each project's `perstudy/data/<id>/info.json`.

The builder weights each cluster score by the number of measured profiles and checks pooled coverage. Expect 14,827 measured combinations across 85 programs and 176 subtype names. It writes `landscape.json` and `Program_landscape.xlsx` beside the builder. The server reads the [interactive view](single_cell/workbook/workspace.js) directly. The standalone HTML download is a separate resource.

## Inputs and build order

Use [open_atlas.py](reference_atlas/release/open_atlas.py) for backed access, block reads and the SQLite `analysis_*` views. Direct archive readers use the same `analysis_rows.npy` selection. Keep the study order, feature coverage, source units and row offsets from that release together. Recompute denominators after each subset. A feature missing from a panel is distinct from a measured zero.

| Stage | Main code | Inputs and products |
| --- | --- | --- |
| 1. Project matrices | [Project initialization, matrix conversion and embedding](cellular_landscape/perstudy/) | Run `init.py`, `matrix.py`, then `fit.py`. These require the reference atlas unit matrices, gene maps, measured-gene mask, selected rows and archive, plus the earlier project and label tables. They produce project-local sparse columns, group summaries, coordinates and markers. |
| 2. Search and assay indexes | [Gene index](backend/portal/build30.py), [marker ranks](backend/sc30/build.py), [bulk](backend/bulk31/), [other assays](backend/multi31/), [spatial](backend/spatial30/) | Supply the registry catalog and file manifests, cellular landscape registry, public assay files and study-specific annotations. Preserve accession and matrix keys across products. |
| 3. Labels and comparisons | [Metadata](matrix_catalog/meta/), [matrix groups](matrix_catalog/matrix/), [clinical joins](study_models/clinical/), [group overlays](matrix_workspace/groups/), [array mappings](microarrays/), [array summaries](literature_search/arrays/) | Use the source-specific clinical rules, reviewed group keys and platform annotations before assembling contrast inventories. Some later builders import a working server snapshot to read earlier tables. |
| 4. Canonical cell labels | [Source evidence](matrix_qc/), [annotation tables](cluster_annotations/build63.py), [merged markers](single_cell/markers/), [gene browser](single_cell/build_index.py) | Reconcile source labels with the measured project profiles. Build marker overlays before calculating ranks. Generate the annotation tables and gene-major index from the same merged labels. |
| 5. Browser tools | [Rank reference](matrix_workspace/refs/build47.py), [examples](site_templates/build_sources50.py), [mapping reference](reference_mapping/portal/build_ref51.py), [workspace packaging](FRONTEND.md) | The worker rank reference and the single-cell mapping reference are separate products. Packaging uses the 16 checksummed public input files. |
| 6. Feature tables | [Program summaries](immune_atlas/build_data.py), [spatial units](HiMOAgent/units335/generate.py), [panel coverage](HiMOAgent/cellcover395/prepare.py), [lookup ranges](HiMOAgent/finder400/prepare.py) | These refresh specific endpoints from previously prepared contrast, panel or section data. Run only after the source tables for that endpoint exist. |

With the corresponding inputs, QC files and prior study products in place, this sequence rebuilds the study ranks and canonical indexes on Linux. The numeric arguments after `build`, `overlay` and `rank` control worker counts.

```bash
g++ -O3 -std=c++17 -fPIC -shared backend/sc30/rank.cpp -o backend/sc30/rank.so
python3 -B backend/sc30/build.py audit
python3 -B backend/sc30/build.py build 2
python3 -B single_cell/markers/build67.py overlay 2
python3 -B single_cell/markers/build67.py rank 2
python3 -B single_cell/markers/leaders67.py
python3 -B single_cell/build_annotations.py
python3 -B single_cell/build_index.py
```

## Requirements and limits

The builders cover selected portal products. The repository omits study matrices, subject-level tables, archived service snapshots, source workbooks, precompiled libraries and intermediate data. The startup inventory covers server initialization. A fresh scientific rebuild also requires the upstream release directories and curated tables named by each builder. Some scripts use paths relative to their own directory as the working directory. Keep Python assertions enabled.

The matrix pipeline uses NumPy, SciPy, pandas, h5py, igraph, umap-learn and threadpoolctl. Compile the matching C++ helpers as shared libraries beside their source. The earlier embedding stage needs `measure.so`, `nn.so` with hnswlib headers, and `grouped.so`. Assay-specific exports may additionally need R, Bioconductor, openpyxl, anndata, libdeflate or a Linux fork-based process pool. Review storage and memory requirements before scheduling a full study pass.

For optional workbook-backed views, set `HIMOHUB_PROGRAM_WORKBOOK`, `HIMOHUB_PROTEIN_WORKBOOK` or `HIMOHUB_SPATIAL_WORKBOOK` to the matching local source workbook. Optional plot exports use `HIMOHUB_ARIAL_DIR` containing licensed `ARIAL.TTF` and `ARIALBD.TTF`. The optional spatial family annotation reader uses `HIMOHUB_TISCH_REFERENCE` for its reference directory. Platform annotation downloaders contact public repositories only when run explicitly.
