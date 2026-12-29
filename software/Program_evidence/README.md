# Lineage, methylation and spatial evidence

[Home](../../README.md) · [Analysis guide](../../docs/analysis.md)

| Module | Available inputs |
| --- | --- |
| [Donor-linked comparisons](donor) | Source weights, program definitions and study-level contrasts for IFN and S100 |
| [Methylation](methyl) | Summary estimates for individual programs, their contrasts and shared panels |
| [Spatial analysis](spatial) | Study-level RNA allocation, data linkage and paired-site summaries |

Run `python -B tools/check.py` from the repository root to recalculate the mean gap in relative myeloid share and to convert log₂ spatial contrasts to odds ratios. See the [source weights](donor/source_weights.tsv), [matched estimates](donor/matched_effects.tsv) and [allocation table](spatial/allocation.tsv).

The study’s original `replay.py` and plotting scripts need additional inputs from Supplementary Software 7, including source workbooks and the selected spatial fields. These materials are separate from this repository. The source-level scripts can also require the original harmonized matrices, accession metadata, program definitions, R dependencies or locally licensed Arial fonts.

### Original workflow

Inspect the input paths in `donor/score.py`, `methyl/inventory.py` and `spatial/analyze.py`. Once the harmonized inputs are available, the donor workflow runs `score.py`, `analyze.py` and `sensitivity.py` from `donor`. The regional methylation refits follow `methyl/run.sh`, then `donor/crosscheck.py`. The spatial workflow uses `analyze.py`, `check.py` and `panel.py` from `spatial`, followed by `paired_skin.py` at the module root. `workbook48.py` documents the additional inputs used in workbook assembly.
