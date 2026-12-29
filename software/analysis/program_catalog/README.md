# Program membership, labels and evidence

## Verify the 85 programs offline

From `software/analysis`, keep the neighboring `software/Bulk_module_replay` directory in place. This command uses only aggregate data and a temporary output directory.

```bash
python -m pip install -r requirements.txt
python -B program_catalog/atlas13/calculate.py --verify
```

The check reads the cross-study factor catalogue and pair statistics. It recalculates BH adjustment across 12,116,403 cross-source tests, restores the 19,944-edge graph and reruns Louvain with seed 23 and resolution 1.55. It checks all 2,257 factor assignments, repeats source-balanced voting and compares the final names, genes, ranks and source counts with `Bulk_module_replay/programs.tsv.gz`. Expected totals are 85 programs, 1,370 ranked gene memberships and 1,132 distinct genes. The original NMF fits and pairwise overlap estimates are inputs at this level. Use the pinned NetworkX version to preserve community ordering.

[labels.txt](atlas13/labels.txt) contains the historical long name, short name and theme for each program family in key order. [namebook.py](atlas13/namebook.py) joins this file to the supplied family table and checks the original local index if present. The key `PF036` acquired the name **CHI3L2-associated response** in [cellular landscape](../cellular_landscape/README.md). Use `signature` for joins and [the final catalogue](../cellular_landscape/landscape/catalog.tsv) for display.

## Rebuild the program atlas from aggregates

Use a working copy. The commands regenerate local outputs and overwrite the historical name and plate tables. Install Matplotlib, PyMuPDF, fonttools and Pillow in addition to the pinned packages. Stage licensed Arial regular and bold as described in [Program discovery](../program_discovery/README.md). Run from `analysis` on Linux.

```bash
source program_catalog/env.sh
cd program_catalog
python -B atlas13/namebook.py
python -B atlas13/calculate.py --consensus-only
python -B atlas13/road.py
python -B atlas13/plates.py
python -B atlas13/publish.py
```

The 19-page `release/Program_atlas.pdf` and 11-sheet `release/Program_catalog.xlsx` use the supplied source-balanced localization summaries and historical recurrence tests. The 17 detail plates contain five programs each. The source views are keyed by the historical labels.

## Rebuild the original models

Use the [Program discovery](../program_discovery/README.md) and [Family matching](../program_families/README.md) study products, including local source mappings, study designs, pseudobulk and expression shards, differential results and analyzed clinical records. Keep the 23,031,807-profile reference selection and preserve the original factor, gene and source order. The code retains the program and network history calculations in their final locations. The [program history](../program_history/sources.tsv) and [network history](../network_history/sources.tsv) indexes trace those implementations.

From this directory, source `env.sh` and create `core/data`, `portal/explorer`, `portal/derived`, `tissue/data`, `clinical/data`, `release` and `review`. Use separate processes for each entry point. The full analysis requires preassembled local inputs and has several independent branches.

| Branch | Entry points and products |
| --- | --- |
| Core | With the family matching derived index and DE database in place, run `core/registration.py`, `core/maps12.py`, `core/precalculate.py`, `core/abundance.py` and `core/rec.py`. Precalculation creates the source expression cache. Running `atlas13/calculate.py` without flags recomputes localization from this cache. |
| Recurrence and networks | `bash program/run.sh --compute` uses family matching source- and disease-exclusion coefficients and the core abundance tables. `program/recur.py` computes the 3,034 disease-exclusion tests separately from the source and fixed-panel branches. |
| Regional and clinical evidence | Use `bash tissue/run.sh` and `bash clinical/run.sh` with program discovery regional and family matching clinical inputs. `tissue/context.py` builds the original restricted transfer table in `tissue/data`. These branches need external participant-level data and original study mappings. |
| Program catalogue | Run `atlas13/namebook.py`, `atlas13/calculate.py`, `atlas13/plates.py`, `atlas13/road.py` and `atlas13/publish.py`. |
| Extensions | Run `bash phenotype/run.sh`, `bash coordination/run.sh` and `bash discovery/run.sh`. The triad analysis supplies `coordination/arm_definitions.tsv`. `discovery/transfer.py` tests full and program-exclusive panels against program discovery bulk expression and checks agreement with the restricted tissue estimates. |

The extension drivers combine statistics, reports and historical plots. Some report writers require the original panel indexes. Run the underlying analysis files separately if those indexes are unavailable. The `portal` paths denote local analytical tables. Server deployment, participant files and the original caches are excluded.
