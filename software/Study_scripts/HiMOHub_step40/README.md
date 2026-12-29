# Figures for shared responses and regional injury

Use the analysis scripts and exported tables in [Shared_responses](../../Shared_responses/README.md). The drawing scripts here use the same internal layout as the analysis branch. In a disposable copy of `Study_scripts`, stage the original Step 40 sources and data by merging `../Shared_responses/HiMOHub_step40/` into `HiMOHub_step40/` while retaining the drawing scripts. Use the [plot environment](../HiMOHub_step56/README.md).

Run each entry point in its own directory with `python -B`. Each branch resolves data paths relative to the script.

| Entry point | Required products and output |
| --- | --- |
| `core/plots.py` | Step 40 coordination and held-out summaries in `core/public` produce the earlier shared-response plate for Figure 4. |
| `core/endpoints_figure.py` | Step 40 regional and clinical estimates produce the earlier Figure 8 plate. |
| `origin/figure.py` | Lineage estimates and the `analyze.py` reader produce Figure 6. |
| `blood/figure.py` | Blood cohort summaries and the `prepare.py` and `analysis.py` readers produce Extended Data Fig. 8. |
| `spatial/figure.py` | Spatial neighborhood and component estimates plus the local `components.py` reader produce the earlier spatial plate and Supplementary Fig. 31. Later Figure 7 uses the [revised script](../../Program_evidence/draw49.py). |
| `core/overview.py` | The Step 28 module atlas and Step 40 summaries produce the two program maps used for Supplementary Figs. 32 and 33. |

Some readers also require original project paths and preassembled input matrices. The [Step 55](../HiMOHub_step55/README.md) code replaces selected panels after the earlier plates are assembled. The [crosswalk](../HiMOHub_step56/figures.tsv) records the final source workbook for each plot.
