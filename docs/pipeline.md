# From source matrices to the portal

[Home](../README.md) · [Analysis modules](analysis.md) · [Data access](data.md) · [Numerical checks](REPRODUCE.md) · [Web application](../web/README.md)

## Choose a starting point

| Goal | Inputs | Instructions |
| --- | --- | --- |
| Inspect cell counts and the selection rule | Included cluster catalog and synthetic SQLite tables | [Check the reference population](../software/analysis/reference_atlas/README.md#run-the-offline-checks) |
| Reconstruct program membership | Included candidate factors, overlap statistics, gene rankings and curated labels | [Replay the 85 programs](../software/analysis/program_catalog/README.md) |
| Verify downstream findings | Included study summaries and example inputs | [Run the analysis replays](REPRODUCE.md) |
| Trace a figure to its source | Included crosswalk and code, external workbooks and plot inputs for rendering | [53-figure index](../software/analysis/publication_figures/figures.tsv) |
| Try a matrix comparison | Eight synthetic samples and the browser worker | [Local workspace](../web/FRONTEND.md) |
| Serve the complete study catalog | External data store matching the portal manifests | [Runtime preparation](../web/README.md) |

The study scripts resolve inputs relative to their analysis directories. Many write intermediate files beside their inputs, so use a separate writable working copy for a rebuild. Figure numbers refer to the final manuscript unless marked as historical.

## Source studies and integration

The [source register](../software/analysis/source_registry/README.md) leads to the [discovery panel](../software/analysis/discovery_cohort/README.md), [initial study atlas](../software/analysis/study_atlas/README.md), [shared controls](../software/analysis/shared_controls/README.md) and [consolidated evidence](../software/analysis/study_harmonization/README.md). Earlier work on [assay comparisons](../software/analysis/assay_comparisons/README.md), [bulk contrasts](../software/analysis/bulk_contrasts/README.md), [program transfer](../software/analysis/program_transfer/README.md) and [study inventories](../software/analysis/cohort_inventory/README.md) documents how the inputs were selected.

For the published reference, follow [reference atlas construction](../software/analysis/reference_atlas/README.md). The [fit](../software/analysis/reference_atlas/scripts/fit.py), [graph](../software/analysis/reference_atlas/scripts/graph.py), [projection](../software/analysis/reference_atlas/scripts/project.py) and [annotation](../software/analysis/reference_atlas/names/) stages depend on the original matrices and study-level curation.

Read the analysis population through [open_atlas.py](../software/analysis/reference_atlas/release/open_atlas.py). Use the same 23,031,807 selected profiles for global and lineage-specific views, then apply the eligibility rules for each analysis. The 258 cluster identifiers distinguish populations that can share one of 176 display names.

## Program discovery

1. [Program discovery](../software/analysis/program_discovery/README.md) constructs donor matrices and fits [local factors](../software/analysis/program_discovery/discovery/factors.py). This is the place to start when refitting from expression matrices.
2. [Family matching](../software/analysis/program_families/README.md) links related factors across sources. Inspect [the expanded factor fits](../software/analysis/program_families/atlas/expand.py) and [overlap testing and family assignment](../software/analysis/program_families/atlas/families.py). [Program history](../software/analysis/program_history/README.md) and [network history](../software/analysis/network_history/README.md) describe the corresponding analysis branches.
3. [Catalog assembly](../software/analysis/program_catalog/README.md) ranks genes by source support and applies the curated names. The following check starts from stored factor and overlap summaries. It reconstructs 85 programs and compares 1,370 ranked memberships spanning 1,132 distinct genes. It does not refit the upstream factor models.

```bash
cd software/analysis
python3 -m pip install -r requirements.txt
python3 -B program_catalog/atlas13/calculate.py --verify
```

Use the stable identifier in the [final catalog](../software/analysis/cellular_landscape/landscape/catalog.tsv) to connect results across releases. The [bulk replay](../software/Bulk_module_replay/README.md) addresses reproducibility in bulk tissue, a separate question from discovery in cell populations.

## Figures and online analyses

The [figure guide](../software/analysis/publication_figures/README.md) connects the eight main, ten Extended Data and 35 supplementary figures to their scripts and input tables. See [source workbooks](../software/analysis/Source_workbooks.md) for assembly details. The [analysis guide](analysis.md) groups follow-up tests by scientific question.

The portal reads precomputed results and runs user-selected analyses. Follow the [data builders](../web/BUILD_DATA.md) to trace an index to its source, the [route table](../web/frontend.tsv) to identify the browser code, and the [server guide](../web/README.md) to trace requests through the Python handlers.
