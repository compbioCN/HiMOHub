# Reference provenance and verification

## Portable files

The local mapper reads the frozen expression reference, class-specific case references, annotations and program definitions from this archive. It has no dependency on the author data tree. All coordinates refer to the global reference atlas UMAP.

| Resource | Origin and contents |
|---|---|
| `ref51/studies.tsv` | All 260 public projects with source groups, public accession links, named profile counts and case-reference inclusion. The integer study IDs index the projection and case references. |
| `ref51/reference51.json` | The 1,378 marker names, 85 consensus programs with their original gene order and support weights, 258 cluster descriptions, 218 case-reference program vectors and denominators. Gene weights describe support during discovery. Each measured gene contributes equally to query program activity. |
| `ref51/centers51.npz` | The 258 × 1,378 array `means` contains cluster expression means. The 8,993 × 1,378 array `local` contains project-specific anchors. Each row maps to `cluster` and `study` indices and its coordinate median in `xy`. Read with NumPy and allow_pickle=False. |
| `ref51/background51.json` | A deterministic sample of 30,862 original UMAP points. Each entry in `points` gives x, y and the zero-based cluster index, in that order. This is a display sample. Use the full cluster counts for denominators. |
| `ref51/clusters.tsv` | Cluster indices, codes, subtype names, classes, counts, colors, annotation confidence and median positions. Query positions use the more granular project anchors. |
| `ref51/program_genes.tsv` | Program, theme, rank and member symbol for all 1,370 consensus entries. |
| `validation/source_removal.tsv` | Aggregate counts by study, modality, assignment status, target availability and agreement indicators. No query expression or donor identifiers are included in this table. |
| `validation/source_removal.json` | Agreement counts overall and by modality, class and status. |
| `validation/checks.json` | Author-side checks, including comparison of one case profile against the full filtered atlas. That direct case check requires the original data and is recorded separately from the portable replay. |

## Public example

[The CELLxGENE collection](https://cellxgene.cziscience.com/collections/75e35754-bd21-4562-a4f8-39eaa4dfce36) contains dataset `56bbabcb-3968-4206-8e0b-4a7d6bda5195`, a study of colonic mucosa in healthy controls, ulcerative colitis and primary sclerosing cholangitis with ulcerative colitis. Its HiMOHub study ID is 0. We selected 120 cells without replacement from the 1,672 named cells in the first processed unit with NumPy default_rng seed 51. We recovered the corresponding raw counts, summed repeated gene symbols and retained all measured genes. We replaced cell barcodes with sequential aliases and omitted donor and clinical metadata.

`examples/demo.h5ad` and `examples/demo.zip` contain the same 120 × 37,478 expression matrix in different storage orientations. `examples/labels.tsv` contains public demonstration aliases and original atlas cluster codes. The original labels are used only for retrospective agreement checks. The example contributes to the atlas and informed evaluation of alternative marker transformations.

## Offline numerical replay

Run `python -B replay.py` from the extracted package. The script verifies every distributed file against SHA256SUMS, checks source and profile denominators, groups the source-removal counts, and runs both demonstration formats in temporary directories. It checks the full score matrix using a separate dense expression calculation, recomputes marker cosine distances and weighted anchor interpolation, and recalculates both individual and class-level case comparisons. It also checks that all 258 frozen cluster means recover their own code. A replay does not retrain the original atlas.

## Optional rebuilding from the separate HiMOHub analysis tree

The two Python files in this directory record the author-side procedure. They are provided for inspection and for rebuilding with separately reconstructed HiMOHub study indices. The full input matrices and intermediate indices are outside this archive. Set the environment variable `HIMOHUB_DATA` to the existing directory containing the following analysis releases. The public accession list alone does not recreate these curated intermediate files.

- `reference_atlas/release` contains the expression archive and shards, named analysis row indices, read-only summary views and measured feature masks.
- `cellular_landscape/perstudy` contains the project index, feature universe, marker labels and assay coverage. Its project-level sparse inputs derive from the filtered reference atlas rows.
- `paired_tissues/study/index` contains the verified row indices, group and donor codes, subtype partitions and aggregate program sums.
- `backend/index` contains the disease catalogue, labels and measured expression totals for every project and cluster.
- `matrix_workspace/refs` contains the fixed marker panel, consensus program lists, expression totals and measured denominators.

From this package's root run the following commands with assertions enabled. The scripts require NumPy, SciPy and h5py, and read the supplied HiMOHub study service and atlas reader.

```sh
python -B build/build_ref51.py
python -B build/holdout51.py
```

The first script writes the three frozen engine files under `build/rebuilt`. The second writes aggregate agreement counts to `build/new_validation/holdout51.json`. Both expect new output directories. In the author environment the two scripts reproduced the distributed reference files and validation summary byte for byte. The numerical replay remains usable with only the software and files in this archive.
