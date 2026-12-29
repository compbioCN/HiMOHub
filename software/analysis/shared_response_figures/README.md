# Figures for shared responses and regional injury

Use the analysis scripts and exported tables in [Shared_responses](../../Shared_responses/README.md). The drawing scripts here use the same internal layout as the analysis branch. In a disposable copy of `analysis`, stage the original shared response sources and data by merging `../Shared_responses/shared_response_figures/` into `shared_response_figures/` while retaining the drawing scripts. Use the [plot environment](../publication_figures/README.md).

Run each entry point in its own directory with `python -B`. Each branch resolves data paths relative to the script.

| Entry point | Required products and output |
| --- | --- |
| `core/plots.py` | shared response coordination and held-out summaries in `core/public` produce the earlier shared-response plate for Figure 4. |
| `core/endpoints_figure.py` | shared response regional and clinical estimates produce the earlier Figure 8 plate. |
| `origin/figure.py` | Lineage estimates and the `analyze.py` reader produce Figure 6. |
| `blood/figure.py` | Blood cohort summaries and the `prepare.py` and `analysis.py` readers produce Extended Data Fig. 8. |
| `spatial/figure.py` | Spatial neighborhood and component estimates plus the local `components.py` reader produce the earlier spatial plate and Supplementary Fig. 31. Later Figure 7 uses the [revised script](../../Program_evidence/draw49.py). |
| `core/overview.py` | The response endotype module atlas and shared response summaries produce the two program maps used for Supplementary Figs. 32 and 33. |

Some readers also require original project paths and preassembled input matrices. The [validation](../figure_revision/README.md) code replaces selected panels after the earlier plates are assembled. The [crosswalk](../publication_figures/figures.tsv) records the final source workbook for each plot.
