# Lineage, methylation and spatial evidence

[Home](../../README.md) · [Analysis guide](../../docs/analysis.md)

| Module | Available inputs |
| --- | --- |
| [Donor-linked comparisons](donor) | Source weights, program definitions and study-level contrasts for IFN and S100 |
| [Methylation](methyl) | Summary estimates for individual programs, their contrasts and shared panels |
| [Spatial analysis](spatial) | Study-level RNA allocation, data linkage and paired-site summaries |

Run `python -B tools/check.py` from the repository root to recalculate the mean gap in relative myeloid share and to convert log₂ spatial contrasts to odds ratios. See the [source weights](donor/source_weights.tsv), [matched estimates](donor/matched_effects.tsv) and [allocation table](spatial/allocation.tsv).

### Current figures and archived plotting inputs

The [52-figure index](../analysis/publication_figures/figures.tsv) records the current workbooks. The original `replay.py` and `draw49.py` use a separate set of workbooks bundled inside Supplementary Software 7 (`Program_evidence.zip`). The following filenames refer to that archive’s `Source_Data` directory.

| Archived workbook | Where to find the results in the current figures |
| --- | --- |
| `Fig3.xlsx` | Figure 3 uses donor-level comparisons and lineage shares. The [recurrence checker](../analysis/Additional_checks/recurrence/Methods.md) also checks the current `Fig3.xlsx` and `SupFig34.xlsx` together. |
| `Fig7.xlsx` | The selected spatial fields and transcript allocation contribute to Figure 5. The current `Fig7.xlsx` covers intestinal injury. |
| `SupFig34.xlsx` | Supplementary Fig. 34 reports gene panel sensitivity, methylation contrasts and spatial allocation. |

Run the original plotting workflow in an extracted working copy of Supplementary Software 7 with its matching workbooks, spatial fields and specimen summaries. The repository contains a subset of these inputs. The source-level scripts can also require the original harmonized matrices, accession metadata, program definitions, R dependencies or locally licensed Arial fonts.

### Original workflow

Inspect the input paths in `donor/score.py`, `methyl/inventory.py` and `spatial/analyze.py`. Once the harmonized inputs are available, the donor workflow runs `score.py`, `analyze.py` and `sensitivity.py` from `donor`. The regional methylation refits follow `methyl/run.sh`, then `donor/crosscheck.py`. The spatial workflow uses `analyze.py`, `check.py` and `panel.py` from `spatial`, followed by `paired_skin.py` at the module root. `workbook48.py` documents the additional inputs used in workbook assembly.
