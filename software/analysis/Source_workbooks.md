# Source data workbooks

These scripts assemble historical figure and supplementary tables. Figure numbers changed during revision. Use the [publication guide](publication_figures/README.md) to trace the final plates. The earlier [figure assembly methods](figure_assembly/bridge/README.md) cover bulk overlaps and the paired tissue and serum models.

Start in a writable copy of `software/analysis`. Use Python 3.10 or later, NumPy, pandas 2.x, SciPy 1.11 or later and openpyxl 3.1. The scripts replace their generated workbooks on rerun. Keep all unpublished inputs and any local sample-level output outside the release.

## Rebuild one workbook using only the released tables

```bash
HIMO_STUDY_ROOT="$PWD/../Shared_responses" python -B figure_workbooks/sources41/newdata.py shared
```

The output `figure_workbooks/Submission/Source_Data/Fig4.xlsx` contains the figure workbooks version of Figure 4 with 18 worksheets. The reader uses the shared response public results and four additional aggregate tables in `figure_workbooks/sources41/aggregate` when the corresponding uncompressed tables are absent. These are the bulk context estimates, source estimates, paired comparisons and retained program lists. The validation revision adds validation results.

## Rebuild from the original study tree

Set `HIMO_STUDY_ROOT` to the absolute path of a working tree containing the input directories below. The remaining commands depend on historical workbooks or locally regenerated intermediates. Each stage can run independently with its own inputs. The workbook builders read the supplied input tree and write under their script directories. The cross-tissue intermediate is written in the input tree.

### Cross-tissue analyses and source tables

```bash
python -B cross_tissue/regulation/source.py
python -B source_tables/sources/build.py reg spatial organ fig8 sup
python -B source_tables/sources/table5.py
```

Select individual tasks such as `organ` and `fig8` to build just those workbooks. Only `reg` needs the cross-tissue regulatory intermediate, which contains paired sample labels and must remain local. The [cross-tissue workflows](../Cross_tissue_analysis/README.md) produce the underlying cross-tissue tables and source tables plotting tables. The source index also uses the reference atlas project register, the study harmonization gland donor table and the Study index sheet in tissue comparison Supplementary Table 4. The builders save XLSX files and JSON sheet counts under `source_tables/sources`.

### figure workbooks

```bash
python -B figure_workbooks/sources41/old.py
python -B figure_workbooks/sources41/sheets.py
python -B figure_workbooks/sources41/newdata.py shared lineage spatial outcomes blood maps
```

The optional first command renumbers the earlier source tables Submission workbooks according to [map.json](figure_workbooks/map.json) and copies the two coordinate and density archives. The remaining commands assemble Supplementary Table 6 and selected figure workbooks under `figure_workbooks/Submission`. They use the [shared response results](../Shared_responses/README.md) and the Projects sheet of source tables Supplementary Table 1. The blood panel requires a trusted, locally generated shared response `blood/private/scores.pkl` for the residual calculations.

### spatial workbooks

```bash
python -B spatial_workbooks/sources49.py
python -B spatial_workbooks/maps49.py
```

Supply donor contrasts `release/Submission/Source_Data/Fig3.xlsx` and `Fig7.xlsx` plus the donor, methylation and spatial TSVs from [Program_evidence](../Program_evidence/README.md). The first script writes Fig3, Fig7 and SupFig34 workbooks under `spatial_workbooks/release/Submission/Source_Data`. The second adds the two selected fields to Fig7 using `cells.tsv`, `selected.tsv`, `specimens.tsv` and `fields.tsv` from the input tree's `spatial_workbooks/spatial` directory. See [field selection](../Program_evidence/fields/select_fields.py).

### validation

```bash
python -B figure_revision/tables55.py
```

This reads Figures 4, 7 and 8 from the portal figure `release/Submission/Source_Data` directory and the validation `reliability`, `validation/public`, `spatial` and `external/public` results. See [Validation](../Validation/README.md). The outputs are the three revised figure workbooks and Supplementary Table 9 under `figure_revision/release/Submission`.
