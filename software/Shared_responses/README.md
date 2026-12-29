# Shared inflammatory responses and regional tissue injury

Supplementary Software 6 supplies study-level analyses for Figures 4–7, Extended Data Fig. 9 and Supplementary Figs. 31–33. Use the [52-figure index](../analysis/publication_figures/figures.tsv) to locate the current workbooks and the [drawing guide](../analysis/shared_response_figures/README.md) to identify historical plate names.

## Offline replay

Run `python -B tools/replay.py shared` from the repository root or `python -B replay41.py` from `software/Shared_responses`.
The check reads only the accompanying aggregate tables. No network connection,
atlas download or subject-level input is needed. The Python environment used for
verification had Python 3.13.11, NumPy 2.5.5, pandas 2.3.3 and SciPy 1.18.1.
Run without Python's optimization flag to enable all assertions. To check file
integrity on Linux, run `sha256sum -c SHA256SUMS` in the same directory.

The replay counts programs in the atlas index. It recomputes source-level
contrasts of intensity and relative bias, including the held-out interval and
correction over eight tests. It evaluates replication for 54 measurable pairs in the discovery and held-out sets. The correction includes all 55 candidate pairs, assigning P = 1 to the unavailable pair. The replay also reconstructs lineage order reversals from source means. Spatial replication uses directional partial conjunction tests
on tissue summaries. The regional injury and paired gut–blood checks combine
reported coefficients and P values. The script compares results with
the supplied tables, allowing for decimal rounding. The reported program
names follow the original analysis tables. Vascular response refers to the
ICAM1-associated program in the text.

## Current source workbooks

The paths below are relative to [shared_response_figures](shared_response_figures/). Supplementary Table 6 contains further source and study details.

| Current workbook | Aggregate inputs | Analysis |
| --- | --- | --- |
| `Fig4.xlsx` | `origin` | Differences between lineages and reversal of their ranking in panels H–I. Each source difference requires at least five donors. |
| `Fig5.xlsx`, `SupFig31.xlsx` | `spatial` | Spatial gene sets, tissue estimates and recurrence tests. Within compares panels for one program. Between compares panels for distinct programs. See the [spatial evidence](../Program_evidence/README.md) for transcript localization. |
| `Fig6.xlsx` | `core/public` | Intensity and bias by source, program-pair replication and tissue contrasts. [Reliability matching](../Validation/reliability/design.md) supplies panel E. |
| `Fig7.xlsx` | `core/public` | Regional injury and intestinal and blood measurements. [Regional comparisons](../Validation/regional/regional.tsv) supply site rankings. |
| `EDFig9.xlsx` | `blood/public` | Gut and blood estimates and the seven conditions of their joint test. |
| `SupFig32.xlsx`, `SupFig33.xlsx` | `core/public` | Definitions and evidence across the 85 programs. |

## Original analysis workflow

Reanalysis from primary data needs earlier processing steps, including
the 23,031,807 named profiles selected in the [reference atlas](../analysis/reference_atlas/README.md), lineage pseudobulk
matrices, the response endotype screen module, the program catalog transfer module, aligned
spatial sections, the longitudinal clinical data and derived matrices.
The archive excludes individual records, cached matrices and plotting scripts.
The upstream inputs and study accessions are described in the Methods and
Supplementary Tables 1, 3 and 6. Use trusted local intermediate files when
running scripts that load Python objects. Work in a separate copy because
the original scripts write new tables.

### Script order within each directory

Each name below refers to a Python script.

1. blood  prepare, analysis, summary.
2. spatial  analyze, infer, components, c1q, heterogeneity.
3. origin  build, analyze, gene_core, partition, checks.
4. core  inputs, learn, validate, contrast, cases, shuffle, clinical,
   transport, synthesis, contexts, followup, comparisons, stability,
   bridge, verify, profiles, serum.

The standalone replay uses the supplied aggregates. Refitting the participant-level models requires the study inputs described above.
