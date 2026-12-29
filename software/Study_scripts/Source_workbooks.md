# Source data workbooks

These scripts assemble historical figure and supplementary tables. Figure numbers changed during revision. Use the [Step 56 guide](HiMOHub_step56/README.md) to trace the final plates. The earlier [Step 35 methods](HiMOHub_step35/bridge/README.md) cover bulk overlaps and the paired tissue and serum models.

Start in a writable copy of `software/Study_scripts`. Use Python 3.10 or later, NumPy, pandas 2.x, SciPy 1.11 or later and openpyxl 3.1. The scripts replace their generated workbooks on rerun. Keep all unpublished inputs and any local sample-level output outside the release.

## Rebuild one workbook using only the released tables

```bash
HIMO_STUDY_ROOT="$PWD/../Shared_responses" python -B HiMOHub_step41/sources41/newdata.py shared
```

The output `HiMOHub_step41/Submission/Source_Data/Fig4.xlsx` contains the Step 41 version of Figure 4 with 18 worksheets. The reader uses the Step 40 public results and four additional aggregate tables in `HiMOHub_step41/sources41/aggregate` when the corresponding uncompressed tables are absent. These are the bulk context estimates, source estimates, paired comparisons and retained program lists. The Step 55 revision adds validation results.

## Rebuild from the original study tree

Set `HIMO_STUDY_ROOT` to the absolute path of a working tree containing the input directories below. The remaining commands depend on historical workbooks or locally regenerated intermediates. Each stage can run independently with its own inputs. The workbook builders read the supplied input tree and write under their script directories. The Step 37 intermediate is written in the input tree.

### Steps 37 and 38

```bash
python -B HiMOHub_step37/regulation/source.py
python -B HiMOHub_step38/sources/build.py reg spatial organ fig8 sup
python -B HiMOHub_step38/sources/table5.py
```

Select individual tasks such as `organ` and `fig8` to build just those workbooks. Only `reg` needs the Step 37 regulatory intermediate, which contains paired sample labels and must remain local. The [cross-tissue workflows](../Cross_tissue_analysis/README.md) produce the underlying Step 37 tables and Step 38 plotting tables. The source index also uses the Step 8 project register, the Phase 3 final gland donor table and the Study index sheet in Step 36 Supplementary Table 4. The builders save XLSX files and JSON sheet counts under `HiMOHub_step38/sources`.

### Step 41

```bash
python -B HiMOHub_step41/sources41/old.py
python -B HiMOHub_step41/sources41/sheets.py
python -B HiMOHub_step41/sources41/newdata.py shared lineage spatial outcomes blood maps
```

The optional first command renumbers the earlier Step 38 Submission workbooks according to [map.json](HiMOHub_step41/map.json) and copies the two coordinate and density archives. The remaining commands assemble Supplementary Table 6 and selected figure workbooks under `HiMOHub_step41/Submission`. They use the [Step 40 results](../Shared_responses/README.md) and the Projects sheet of Step 38 Supplementary Table 1. The blood panel requires a trusted, locally generated Step 40 `blood/private/scores.pkl` for the residual calculations.

### Step 49

```bash
python -B HiMOHub_step49/sources49.py
python -B HiMOHub_step49/maps49.py
```

Supply Step 48 `release/Submission/Source_Data/Fig3.xlsx` and `Fig7.xlsx` plus the donor, methylation and spatial TSVs from [Program_evidence](../Program_evidence/README.md). The first script writes Fig3, Fig7 and SupFig34 workbooks under `HiMOHub_step49/release/Submission/Source_Data`. The second adds the two selected fields to Fig7 using `cells.tsv`, `selected.tsv`, `specimens.tsv` and `fields.tsv` from the input tree's `HiMOHub_step49/spatial` directory. See [field selection](../Program_evidence/fields/select_fields.py).

### Step 55

```bash
python -B HiMOHub_step55/tables55.py
```

This reads Figures 4, 7 and 8 from the Step 54 `release/Submission/Source_Data` directory and the Step 55 `reliability`, `validation/public`, `spatial` and `external/public` results. See [Validation](../Validation/README.md). The outputs are the three revised figure workbooks and Supplementary Table 9 under `HiMOHub_step55/release/Submission`.
