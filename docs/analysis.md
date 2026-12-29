# Analyses and inputs

[Home](../README.md) · [Data and provenance](data.md) · [Reference mapping](../software/Reference_mapping/README.md) · [Study workflow](pipeline.md) · [Server guide](../web/README.md)

## Replays in this checkout

Run `python -B tools/replay.py TASK` from the root after installing [requirements.txt](../requirements.txt). Use normal Python with assertions enabled. Each task uses a temporary copy and prints its checks. `all` runs the six tasks below.

| Task | Inputs and operation | Scope |
| --- | --- | --- |
| `benchmark` | Re-score the 120 fixed tasks for each of three execution strategies, including the paired comparisons and checker tests | Stored structured responses. No online model calls |
| `bulk` | Recompute directional replication and conditional overlap from module weights, gene background and study effects | Independent of the single-cell program definition during bulk module discovery |
| `cross-tissue` | Revisit protein matching, selected gene-level permutation tests and multi-assay contrasts | Aggregate assay estimates |
| `shared` | Recompute cross-lineage tests, lineage-order reversals, spatial recurrence, gut–blood criteria and regional injury contrasts | Sources contribute equally within a split |
| `reliability` | Re-estimate the coordination gap, agreement matching and sensitivity contrasts | Source blocks preserve dependence among programs |
| `validation` | Reconstruct summary inference for the additional donor-linked series | Primary canonical group includes four studies outside discovery and screening, with atlas overlap |

## Supplementary Software crosswalk

The original script names and the numbered directories that connect analysis stages are preserved. The software number identifies a module. Use the figure references in this guide when older plotting scripts describe earlier panel arrangements.

| No. | Module | Entry point and additional requirements |
| --- | --- | --- |
| 1 | [Study scripts](../software/Study_scripts/README.md) | `check_source_data.py` takes a directory of eight compatible source workbooks. See [input map](../software/Study_scripts/INPUTS.tsv) for upstream steps. The archived plotting keys refer to the source release used to write each check. |
| 2 | [MSCCR](../software/MSCCR_replay/README.md) | `replay.py --input /path/to/geo` needs the four compressed GEO files listed with [checksums](../software/MSCCR_replay/tables/Clinical28_sources.tsv). Retain the original filenames. |
| 3 | [HiMOAgent version 29](../software/Benchmark29/README.md) | `benchmark` uses the internal bilingual tests. The endpoint is correct tool execution on fixed questions. |
| 4 | [Bulk modules](../software/Bulk_module_replay/README.md) | `bulk` uses the four compressed tables supplied here. |
| 5 | [Cross-tissue analysis](../software/Cross_tissue_analysis/README.md) | `cross-tissue` covers summary checks. Original association models require study-specific molecular inputs. |
| 6 | [Shared responses](../software/Shared_responses/README.md) | `shared` uses aggregate tests for Figs. 4, 6, 7 and 8. Module 9 extends these analyses. |
| 7 | [Lineage and spatial evidence](../software/Program_evidence/README.md) | `tools/check.py` includes the myeloid share in Fig. 3 and RNA allocation in Fig. 7. Plate rendering needs the archived workbooks, spatial inputs and local fonts. |
| 8 | [Reference mapping](../software/Reference_mapping/README.md) | `tools/score_demo.py` uses only the gene catalog. Projection requires a verified mapping reference. |
| 9 | [Validation](../software/Validation/README.md) | `reliability` and `validation` check source-level inputs for Fig. 4. Additional code and tables cover tissue-specific spatial and regional analyses for Figs. 7 and 8. |

## Read the comparisons

* **Lineages.** Fig. 3 uses the combined monocyte–macrophage population and T cells measured within a donor and site. The myeloid share is computed relative to these two lineages. The S100–IFN gap is measured in percentage points.
* **Program pairs.** Fig. 4 separates the sum of two standardized scores (joint intensity) from their signed difference (relative bias). In historical tables, `PF004` denotes IFN and `PF068` or `Vascular response` denotes the ICAM1-associated program. The unadjusted mean gap in coordination narrowed after matching the scores by gene-panel agreement. The matched exact test and bootstrap interval are separate summaries.
* **Spatial assays.** In Fig. 7, keratin-rich and CD45-high cells are compared within fields. An odds ratio above one indicates a larger S100A8/A9 fraction of the measured S100 RNA program in keratin-rich cells. Total protein abundance in whole tissue does not identify the cells that produced that protein.
* **Clinical sites.** Fig. 8 compares intestinal sites at the same visit, weighting participants equally. `regional.tsv` lists site-ranking concordance for `combined` and `signed`. The continuous injury contrasts use [separate estimates](../software/Shared_responses/HiMOHub_step40/core/public/local_magnitude.tsv). Cross-sectional blood–gut associations do not establish within-person tracking over time.

## Environment

The top-level requirements pin the numerical replay and mapping stack tested with CPython 3.13. Optional source reanalysis and plotting scripts have module-specific requirements. Use separate environments for historical workflows with different versions. R and commercial fonts are unnecessary for the six aggregate replays. Consult the corresponding module before attempting the original pipeline against large matrices.
