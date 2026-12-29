# From source matrices to the portal

[Home](../README.md) · [Analysis modules](analysis.md) · [Data access](data.md) · [Numerical checks](REPRODUCE.md) · [Web application](../web/README.md)

## Choose a starting point

| Goal | Inputs | Instructions |
| --- | --- | --- |
| Inspect cell counts and the selection rule | Included cluster catalog and synthetic SQLite tables | [Check the reference population](../software/Study_scripts/HiMOHub_step8/README.md#run-the-offline-checks) |
| Reconstruct program membership | Included candidate factors, overlap statistics, gene rankings and curated labels | [Replay the 85 programs](../software/Study_scripts/HiMOHub_step13/README.md) |
| Verify downstream findings | Included study summaries and example inputs | [Run the analysis replays](REPRODUCE.md) |
| Trace a figure to its source | Included crosswalk and code, external workbooks and plot inputs for rendering | [53-figure index](../software/Study_scripts/HiMOHub_step56/figures.tsv) |
| Try a matrix comparison | Eight synthetic samples and the browser worker | [Local workspace](../web/FRONTEND.md) |
| Serve the complete study catalog | External data store with matching numbered directories | [Runtime preparation](../web/README.md) |

The study scripts use paths relative to their numbered directories. Keep the directory names intact. Many write intermediate files beside their inputs, so use a separate writable working copy for a rebuild. Scripts numbered by step describe when an analysis was developed. Figure numbers refer to the final manuscript unless marked as historical.

## Source studies and integration

The [source register](../software/Study_scripts/HiMOHub_phase1/README.md) leads to the [discovery panel](../software/Study_scripts/HiMOHub_phase2/README.md), [initial study atlas](../software/Study_scripts/HiMOHub_phase3/README.md), [shared controls](../software/Study_scripts/HiMOHub_phase3b/README.md) and [consolidated evidence](../software/Study_scripts/HiMOHub_phase3_final/README.md). Earlier work on [assay comparisons](../software/Study_scripts/HiMOHub_steps34/README.md), [bulk contrasts](../software/Study_scripts/HiMOHub_step5/README.md), [program transfer](../software/Study_scripts/HiMOHub_step6/README.md) and [study inventories](../software/Study_scripts/HiMOHub_step7/README.md) documents how the inputs were selected.

For the published reference, follow [Step 8](../software/Study_scripts/HiMOHub_step8/README.md). The [fit](../software/Study_scripts/HiMOHub_step8/scripts/fit.py), [graph](../software/Study_scripts/HiMOHub_step8/scripts/graph.py), [projection](../software/Study_scripts/HiMOHub_step8/scripts/project.py) and [annotation](../software/Study_scripts/HiMOHub_step8/names/) stages depend on the original matrices and study-level curation.

Read the analysis population through [open_atlas.py](../software/Study_scripts/HiMOHub_step8/release/open_atlas.py). Use the same 23,031,807 selected profiles for global and lineage-specific views, then apply the eligibility rules for each analysis. The 258 cluster identifiers distinguish populations that can share one of 176 display names.

## Program discovery

1. [Step 9](../software/Study_scripts/HiMOHub_step9/README.md) constructs donor matrices and fits [local factors](../software/Study_scripts/HiMOHub_step9/discovery/factors.py). This is the place to start when refitting from expression matrices.
2. [Step 10](../software/Study_scripts/HiMOHub_step10/README.md) links related factors across sources. Inspect [the expanded factor fits](../software/Study_scripts/HiMOHub_step10/atlas/expand.py) and [overlap testing and family assignment](../software/Study_scripts/HiMOHub_step10/atlas/families.py). [Step 11](../software/Study_scripts/HiMOHub_step11/README.md) and [Step 12](../software/Study_scripts/HiMOHub_step12/README.md) describe the corresponding analysis branches.
3. [Step 13](../software/Study_scripts/HiMOHub_step13/README.md) ranks genes by source support and applies the curated names. The following check starts from stored factor and overlap summaries. It reconstructs 85 programs and compares 1,370 ranked memberships spanning 1,132 distinct genes. It does not refit the upstream factor models.

```bash
cd software/Study_scripts
python3 -m pip install -r requirements.txt
python3 -B HiMOHub_step13/atlas13/calculate.py --verify
```

Use the stable identifier in the [final catalog](../software/Study_scripts/HiMOHub_step27/landscape/catalog.tsv) to connect results across releases. The [bulk replay](../software/Bulk_module_replay/README.md) addresses reproducibility in bulk tissue, a separate question from discovery in cell populations.

## Figures and online analyses

The [figure guide](../software/Study_scripts/HiMOHub_step56/README.md) connects the eight main, ten Extended Data and 35 supplementary figures to their scripts and input tables. See [source workbooks](../software/Study_scripts/Source_workbooks.md) for assembly details. The [analysis guide](analysis.md) groups follow-up tests by scientific question.

The portal reads precomputed results and runs user-selected analyses. Follow the [data builders](../web/BUILD_DATA.md) to trace an index to its source, the [route table](../web/frontend.tsv) to identify the browser code, and the [server guide](../web/README.md) to trace requests through the Python handlers.
