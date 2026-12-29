# Reliability, spatial analysis and external validation

[Home](../../README.md) · [Analysis guide](../../docs/analysis.md)

Run these from the repository root with [requirements.txt](../../requirements.txt).

```bash
python -B tools/replay.py reliability
python -B tools/replay.py validation
```

The reliability analysis uses covariance summaries and split-count precision estimates. The 54 measurable program pairs share genes, lineages and studies. Inference on the average gap uses study sources. See the [design](reliability/design.md) and [summary table](reliability/overall.tsv).

The additional donor-linked studies are [documented here](validation/README.md). The additional series were outside the recorded discovery and screening sets but share the reference atlas. The average intensity advantage was not significant in these four series. Their endpoint differs from the [external tissue analysis](external/README.md). Fetching those external matrices is optional and requires Internet access. The aggregate replays do not fetch any data.

### Additional materials

* [Regional concordance](regional/regional.tsv) records participant-weighted comparisons. The historical regional replay requires the separate score histograms.
* [Spatial program table](spatial/panel.tsv) and [study summaries](spatial/study_summary.tsv) describe relative transcript allocation. The original spatial replay requires specimen and spatial measurement tables from the supplementary software. The optional metadata script accepts the path to a locally supplied spreadsheet.
* `figure/draw55.py` expects earlier figure plates, companion plotting inputs, PyMuPDF and licensed Arial files. The original plates and fonts are excluded.
* Full refitting from raw files requires the upstream atlas and clinical metadata described in the study methods. Preserve the input layout when following historical scripts.
