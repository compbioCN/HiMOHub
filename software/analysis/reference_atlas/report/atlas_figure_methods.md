# HiMOHub atlas figures

From the reference atlas directory run `python3 scripts/analysis_grids.py` to generate both grids from the frozen H5AD using the original model coordinates. Run `Rscript --vanilla report/atlas_figures.R` for the global, standalone and local maps. R requires data.table and R.utils. Ghostscript renders the 300 dpi PNGs.

Arial Regular and Bold are required. Set `HIMOHUB_ARIAL_DIR` if the local fonts are unavailable through Fontconfig. Run `Rscript --vanilla report/atlas_validate.R` to compare per-lineage and per-cluster counts against the complete archive and generate `Atlas_inclusion.tsv`.

## Selection for analysis figures

All figures and downstream analyses start with exactly the same 23,031,807 profiles from 258 high- or moderate-confidence named clusters across 33 lineages. The full archive retains the 4,296,006 excluded profiles. The mask in `../release/figure_selection.py` matches each profile to its cluster, subtype, lineage and confidence. The original UMAP coordinates are unchanged. Selection precedes grid aggregation, anchor placement, color mixing, density scaling and normalization. The standalone figure shows panel A of the integrated atlas.

## Integrated atlas

Each populated input grid position contributes its full count. At a shared position, the color is the count-weighted mean of the lineage RGB colors. Saturation increases with total count up to the 97.5th percentile of occupied positions. A label points to a high-density region enriched for that lineage. Sparse projected connections between reference neighborhoods do not establish a trajectory. It need not coincide with a global centroid.

The four comparisons use the same coordinate domain and spatial resolution. Each bin combines three by three of the original grid positions on a 900-position axis. Counts are divided by the total profiles in that panel and multiplied by one million. Blue intensity uses a shared log(1 + rate/4) scale. The pale outline shows the resolved lineages in locations with no observations from that panel. Disease status is optional for inclusion in the global and assay panels. A disease and control comparison includes only observations marked case or control. The maps describe cell or nucleus profiles and are not estimates of subject-level prevalence.

## Lineage views

Each panel displays the available local embedding for a single lineage. The horizontal and vertical axes use the same spatial scale within that panel. Coordinates across lineages are independent. Colors and numbers identify expression clusters within the panel, ordered by profile count. The complete names, original cluster IDs, plotted numbers, profile counts, confidence levels and colors are in `Atlas_subtypes_named_key.tsv`. The two local PDF paths point to identical copies. Colors follow the original palette assignment to retain continuity with older versions. Circular points show occupied bin centers for sparse maps. Denser maps use rasterized colors.

The categorical and blue-scale colors derive from `../../HiMOHub_palette.R`. Additional related hues distinguish lineages without a predefined reference color.
