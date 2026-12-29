# Supplementary Software 6
## Shared inflammatory responses and regional tissue injury

### Offline replay

Extract the archive. In the Shared_responses directory, run `python -B replay41.py`.
The check reads only the accompanying aggregate tables. No network connection,
atlas download or subject-level input is needed. The Python environment used for
verification had Python 3.13.11, NumPy 2.5.5, pandas 2.3.3 and SciPy 1.18.1.
Run without Python's optimization flag to enable all assertions. To check file
integrity on Linux, run `sha256sum -c SHA256SUMS` in the same directory.

The replay counts programs in the atlas index. It recomputes source-level
contrasts of intensity and relative bias, including the held-out interval and
correction over eight tests. It evaluates replication in the discovery and
held-out sets for 55 pairs and reconstructs lineage order reversals from
source means. Spatial replication uses directional partial conjunction tests
on tissue summaries. The regional injury and paired gut–blood checks combine
reported coefficients and P values. The script compares results with
the supplied tables, allowing for decimal rounding. The reported program
names follow the original analysis tables. Vascular response refers to the
ICAM1-associated program in the text.

### Analysis files

The shared_response_figures directory contains the original statistical analysis
scripts and selected tab-separated aggregate outputs. File names in the
scripts follow the analysis workspace. Figures 4, 6, 7 and 8 and Extended
Data Fig. 8 use these analyses. Additional results are in Supplementary
Table 6 and the corresponding figure source data.

* core/public contains program definitions, source-level contrasts and
  replication, and estimates of regional injury.
* origin contains source-level differences in program expression between
  lineages. A source contributes a difference only if at least five donors
  contribute to the comparison.
* spatial contains pairs of gene sets, tissue estimates and recurrence
  tests. Within denotes two panels for the same program. Between denotes
  panels for distinct programs.
* blood/public contains the gut and blood estimates and the seven
  conditions for their joint test.

Reanalysis from primary data needs earlier processing steps, including
the 23,031,807 named profiles selected in reference atlas, lineage pseudobulk
matrices, the response endotype screen module, the program catalog transfer module, aligned
spatial sections, the longitudinal clinical data and derived matrices.
The archive excludes individual records, cached matrices and plotting scripts.
The upstream inputs and study accessions are described in the Methods and
Supplementary Tables 1, 3 and 6. Use trusted local intermediate files when
running scripts that load Python objects. Work in a separate copy because
the original scripts write new tables.

The order of the analytical scripts in each directory, with .py omitted, is

1. blood  prepare, analysis, summary.
2. spatial  analyze, infer, components, c1q, heterogeneity.
3. origin  build, analyze, gene_core, partition, checks.
4. core  inputs, learn, validate, contrast, cases, shuffle, clinical,
   transport, synthesis, contexts, followup, comparisons, stability,
   bridge, verify, profiles, serum.

Only replay41.py runs directly from this archive. It tests aggregate
results and does not refit the patient-level models.
