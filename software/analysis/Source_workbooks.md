# Source Data workbooks

## Check the current figure collection

The [52-figure index](publication_figures/figures.tsv) identifies one Source Data workbook for each of 7 main figures, 10 Extended Data figures and 35 supplementary figures. Look up the current filename under `source_workbook` and the analysis and drawing scripts under `analysis_sources` and `sources`. The [figure guide](publication_figures/README.md) explains the additional archive fields.

From `software/analysis`, pass the directory containing the nine workbooks listed in the [numerical checks](README.md#check-figure-workbooks). In the submission these files are in `Supporting_files/Source_Data`. The following example uses a local copy in `software/Source_Data`.

```bash
python -m pip install -r requirements-replay.txt
python -B check_source_data.py ../Source_Data
```

The combined check reads released estimates and aggregate fits. The [recurrence script](Additional_checks/recurrence/verify.py) reads `Fig3.xlsx` and `SupFig34.xlsx` together. The [lineage audit](Additional_checks/lineage_audit/README.md) uses `EDFig4.xlsx`. A separate [cross-tissue plotting helper](../Cross_tissue_analysis/prepare_extended.py) uses `EDFig5.xlsx` for chromatin and `SupFig28.xlsx` for spatial measurements.

## Trace historical workbooks to current figures

The builders below reproduce intermediate tables saved before the final figure assembly. The same filename can refer to different analyses at different stages. Use the input from the stage named in the first column and keep its output separate from the current Source Data directory.

| Builder | Archived file | Current destination of the results |
| --- | --- | --- |
| `source_tables/sources/build.py` | `Fig7.xlsx` | Tissue reconstruction in Figure 4A–G |
| `source_tables/sources/build.py` | `Fig8.xlsx` | Protein comparisons in Figure 5A–B and Extended Data Fig. 6 |
| `source_tables/sources/build.py` | `EDFig5.xlsx`, `EDFig6.xlsx` | Chromatin and genetics in Figure 3F–G and Extended Data Fig. 5, spatial measurements in Supplementary Fig. 28 |
| `figure_workbooks/sources41/newdata.py` | `Fig4.xlsx`, `Fig6.xlsx` | Joint intensity and relative bias in Figure 6, lineage rankings in Figure 4H–I |
| `figure_workbooks/sources41/newdata.py` | `Fig7.xlsx`, `Fig8.xlsx`, `EDFig8.xlsx` | Spatial results in Figure 5, regional injury in Figure 7 and blood analyses in Extended Data Fig. 9 |
| `spatial_workbooks/sources49.py` | `Fig3.xlsx`, `Fig7.xlsx`, `SupFig34.xlsx` | Donor comparisons in Figure 3, spatial results in Figure 5 and sensitivity analyses in Supplementary Fig. 34 |
| `figure_revision/tables55.py` | `Fig4.xlsx`, `Fig7.xlsx`, `Fig8.xlsx` | Reliability in Figure 6, transcript allocation in Figure 5 and regional analyses in Figure 7 |

## Rebuild the archived shared-response workbook

Start in a writable copy of `software/analysis` beside `software/Shared_responses`. Use Python 3.11 or later with the packages in [requirements-replay.txt](requirements-replay.txt). The builder replaces its generated workbook on rerun.

```bash
HIMO_STUDY_ROOT="$PWD/../Shared_responses" python -B figure_workbooks/sources41/newdata.py shared
```

This example runs with the released tables. The output `figure_workbooks/Submission/Source_Data/Fig4.xlsx` contains 18 worksheets for the shared-response analysis now in **Figure 6**. The builder reads the public shared-response results and falls back to four aggregate tables in `figure_workbooks/sources41/aggregate` for bulk context estimates, source estimates, paired comparisons and retained program lists. The later validation revision adds the reliability and additional-study results.

## Rebuild from the original study inputs

For each of the remaining commands, set `HIMO_STUDY_ROOT` to the absolute path of the working tree with the stated inputs. The paths below are relative to that tree unless a script output directory is specified. Several builders read trusted local intermediates and save workbooks beside their scripts. Keep sample-level products outside the release.

### Cross-tissue analyses

```bash
python -B cross_tissue/regulation/source.py
python -B source_tables/sources/build.py reg spatial organ fig8 sup
python -B source_tables/sources/table5.py
```

Select individual tasks such as `organ` and `fig8` as needed. Only `reg` requires the first command. That command creates `cross_tissue/regulation/Source_data_Regulation.xlsx` with paired sample labels. It requires the full local score table including the sample column. The reduced table made by `prepare_extended.py` omits this column.

The [cross-tissue workflows](../Cross_tissue_analysis/README.md) supply the underlying estimates and plotting tables. The source index also reads the reference atlas project register, the study harmonization gland donor table and the Study index sheet in the original Supplementary Table 4. The builders save XLSX files and JSON sheet counts under `source_tables/sources`.

### Shared responses and Supplementary Table 6

```bash
python -B figure_workbooks/sources41/old.py
python -B figure_workbooks/sources41/sheets.py
python -B figure_workbooks/sources41/newdata.py shared lineage spatial outcomes blood maps
```

The optional first command translates the preceding collection under `source_tables/Submission` using the historical [map.json](figure_workbooks/map.json). It also copies the coordinate and density archives. The other commands assemble Supplementary Table 6 and selected workbooks under `figure_workbooks/Submission`. They use the [shared response results](../Shared_responses/README.md) under `shared_response_figures` and the Projects sheet in `source_tables/Submission/Supplementary_Table_1.xlsx`. The blood analysis needs a trusted, locally generated `shared_response_figures/blood/private/scores.pkl` for the residual calculations.

### Donor and spatial workbooks

```bash
python -B spatial_workbooks/sources49.py
python -B spatial_workbooks/maps49.py
```

Supply the archived `Fig3.xlsx` and spatial `Fig7.xlsx` under `donor_contrasts/release/Submission/Source_Data` and the donor, methylation and spatial TSVs from [Program_evidence](../Program_evidence/README.md) under `donor_contrasts`. The first script writes three workbooks under `spatial_workbooks/release/Submission/Source_Data`. The second adds two selected fields to the archived `Fig7.xlsx` using `cells.tsv`, `selected.tsv`, `specimens.tsv` and `fields.tsv` in `spatial_workbooks/spatial`. See [field selection](../Program_evidence/fields/select_fields.py). These fields now appear in Figure 5C–D.

### Validation and Supplementary Table 9

```bash
python -B figure_revision/tables55.py
```

This reads the archived `Fig4.xlsx`, `Fig7.xlsx` and `Fig8.xlsx` from `portal_figure/release/Submission/Source_Data`. Stage the [validation results](../Validation/README.md) under `figure_revision` in the `reliability`, `validation/public`, `spatial` and `external/public` directories. The script writes the three revised historical workbooks and Supplementary Table 9 under `figure_revision/release/Submission`.
