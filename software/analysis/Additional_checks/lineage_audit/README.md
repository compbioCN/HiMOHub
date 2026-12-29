# Lineage expression in the inflammation atlas

This exploratory analysis uses the original source blocks and donor strata. It tests whether the relative expression of fixed programs in monocytes and macrophages (M) and T cells (T) follows a similar order in different studies. The study-level analysis does not identify directly interacting cell types, count RNA molecules attributable to a lineage in whole tissue or estimate effects of disease.

## Reproduce the source-level analyses

To check Extended Data Fig. 4 directly, run `python -B verify.py /path/to/Source_Data/EDFig4.xlsx` with pandas, NumPy, SciPy and openpyxl. The [source data checker](../../check_source_data.py) runs this same test.

To regenerate the aggregate summaries, run the following scripts in a writable copy of this directory with the supplied input tables.

    python transfer_strict.py
    python programs.py
    python groups.py

The first script reads transfer_all_sources.tsv and source_labels.tsv. It writes rank_transfer.tsv and rank_summary.tsv. The second script reads transfer_all_sources.tsv and writes inflammation_six.tsv. The third script generates the case and control summaries. The six programs belong to the pre-existing Inflammation theme in the atlas dictionary. The reported order is the order of source-weighted means for each partition. Each interval is a two-sided 95% t interval across equally weighted sources.

## Inputs and eligibility

To reconstruct the source-level tables from the project workspace, run audit.py and then transfer.py from the original lineage_audit directory. These scripts require the reference selection and program discovery archive index, the program family definitions, the cellular landscape program catalogue, response endotype private products of modules28/prepare.py and the triplet roster, and clinical and agent public signatures and source means. The private objects are not included. The six fields in source_labels.tsv were taken from Module28_index.tsv.

Both analyses use the selected atlas rows and single-cell counts. The source roster defined one triplet of T cells, M and another lineage per source. The triplets had at least eight donor codes. Each lineage had at least ten cells and 5,000 mapped counts per donor. No donor contributes twice within a source. Aggregation of a source with many donors has the same weight as aggregation of one with fewer donors.

## Source-level comparison for two selected programs

For the IFN and S100 contrast in Extended Data Fig. 4, audit.py reconstructs scores for two disjoint gene sets of 29 and 28 genes, respectively. It checks the results against the published source means. For each donor and lineage, average log2(1 + counts per million) over measured genes. Divide the M score by the sum of the lineage scores in the matched triplet. The paired contrast is 100 times the S100 share minus 100 times the IFN share. The same quantity was recalculated with only M and T in the denominator. Nonpositive denominators are undefined. These comparisons are limited to the 43 sources meeting both panel coverage requirements.

* source.tsv contains one row per source.
* case_diagnosis.tsv contains only cases with a recorded diagnosis code. The minimum was eight cases per source per diagnosis. The same source can cover multiple diagnoses. No control inherited a project diagnosis.
* case_control.tsv includes status groups with eight or more donor codes. Case and control do not imply active disease and confirmed healthy status, respectively. In the 11 sources with both groups, mean lineage contrasts in patients and controls were calculated separately and then subtracted within each source. All 11 sources were drawn from the discovery partition.
* summary.tsv reports means in percentage points. Two-sided one-sample t tests and 95% intervals require at least three distinct sources. The 34 tests in the exploratory summary form one Benjamini–Hochberg family. The original analysis used its own test families. Small disease strata receive descriptive source estimates only.

## Rank transfer for the program dictionary

The dictionary and source folds were fixed before this follow-up analysis. The response endotype sex-associated gene mask was applied. Of 85 programs, 3 flagged for sex effects were excluded and 82 retained at least 6 genes. The original disjoint IFN and S100 restriction was used only for the two-program contrast. In the dictionary analysis every source was evaluated program by program, including GSE277276 where it qualified. The roster included 31 discovery and 13 held-out sources.

A program was scored in a source if both lineages had at least 80% of its genes measured for every donor. The proportion expressed among the measured genes, averaged over donors, had to be at least 10% in each lineage. For each donor we divided the M score by the sum of the M and T scores. The denominator had to be positive in at least eight donors and at least 75% of the source. We averaged the resulting fractions across donors with positive denominators.

For each held-out source we excluded all discovery sources assigned to the same anatomical group. Groups were blood (including PBMC and white blood cells), intestine, respiratory tract, skin, endometrium, synovial samples (membrane and fluid), carotid artery, cerebrospinal fluid, gingiva and labial gland. In the stricter comparison, we also excluded every discovery source sharing any registered or sample-level disease code with the held-out source. These codes define exclusions at the level of source records. They do not assign individual diagnoses to all participants.

We averaged each program's M fraction across at least four eligible remaining discovery sources. We compared this reference order with the observed order in the held-out source using Spearman correlation over the common programs, requiring at least eight programs. Each held-out source contributed one correlation. We also repeated both exclusions after dropping IFN and S100 and removing genes shared by multiple programs in the 82-program dictionary. A minimum of six genes was again required. We tested the direction of the 13 correlations using a two-sided exact sign test against 0.5, with Benjamini–Hochberg correction over four tests. This test assesses directional agreement conditional on the fixed reference. It does not assess independence of all program genes. Different held-out sources may use overlapping training sources. Anatomical and diagnostic exclusions were applied when constructing the reference ranking, without re-estimating the original program dictionary.

The 43-source contrast, the 44-source rank analysis, and the 15 programs passing the previous concordance screen answer different questions. The 81 programs that could be compared in at least one held-out source are not 81 independent confirmations.
