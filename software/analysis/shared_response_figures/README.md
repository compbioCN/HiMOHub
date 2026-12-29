# Figures for shared responses and regional injury

The [52-figure index](../publication_figures/figures.tsv) identifies current panels and Source Data workbooks. The scripts here render the earlier plates used during assembly. Their original keys appear in the middle column.

| Entry point | Archived analysis | Current figure and required inputs |
| --- | --- | --- |
| `origin/figure.py` | `Reversal` | Figure 4H–I uses lineage estimates and the `analyze.py` reader. |
| `spatial/figure.py` | `Spatial`, `C1Q` | Figure 5 and Supplementary Fig. 31 use spatial neighborhood and component estimates and the local `components.py` reader. The [spatial revision](../../Program_evidence/draw49.py) adds transcript localization. |
| `core/plots.py` | `Shared` | Figure 6 uses coordination and held-out estimates from `core/public`. |
| `core/endpoints_figure.py` | `Regional` | Figure 7 uses regional injury and clinical estimates from `core/public`. |
| `blood/figure.py` | `Blood` | Extended Data Fig. 9 uses blood cohort summaries and the `prepare.py` and `analysis.py` readers. |
| `core/overview.py` | `MapA`, `MapB` | Supplementary Figs. 32 and 33 use the response endotype atlas and shared-response summaries. |

In a writable copy of `software/analysis`, merge the contents of [the analysis directory](../../Shared_responses/shared_response_figures/) into `shared_response_figures/` while retaining the drawing scripts. Use the [plot environment](../publication_figures/README.md). Run each entry point in its own directory with `python -B`. Each branch resolves data paths relative to the script.

Some readers require original project paths and preassembled input matrices. The [validation scripts](../figure_revision/README.md) replace selected panels in the archived plates. The [shared-response replay](../../Shared_responses/README.md) checks aggregate results without drawing figures.
