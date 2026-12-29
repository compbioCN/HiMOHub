<p align="center">
  <a href="https://himohub.sklod.top/"><img src="assets/himohub.svg" alt="HiMOHub" width="280"></a>
</p>
<h1 align="center">Human Inflammation Multi-Omics Hub</h1>
<p align="center">
  <a href="https://himohub.sklod.top/"><strong>Explore HiMOHub</strong></a> ·
  <a href="https://himohub.sklod.top/research">Ask HiMOAgent</a> ·
  <a href="docs/figures.md">Figure guide</a> ·
  <a href="docs/pipeline.md">Study workflow</a> ·
  <a href="web/README.md">Web application</a> ·
  <a href="docs/REPRODUCE.md">Reproduce results</a> ·
  <a href="https://doi.org/10.5281/zenodo.25744494">Zenodo data</a> ·
  <a href="CITATION.cff">Cite</a>
</p>

Inflammatory diseases often share molecular signals. HiMOHub traces those signals to the cells that express them, the tissues where they occur and the individuals in whom they vary. The [portal](https://himohub.sklod.top/) lets you explore these relationships across studies. This repository contains the analyses, reference tables and web application for *A multi-omic atlas reveals the cellular architecture of inflammation across human diseases*.

| Reference atlas | Cellular resolution | Transcriptional programs | Portal catalog |
| --- | --- | --- | --- |
| **23,031,807** profiles across [260 projects](software/Reference_mapping/ref51/studies.tsv) | **33** cell classes and [258 named clusters](software/Reference_mapping/ref51/clusters.tsv) | [**85** gene sets](software/Reference_mapping/ref51/program_genes.tsv) · 77 measurable in bulk tissue · 11 recurrent across diseases | [**2,998** assay records](https://himohub.sklod.top/datasets) across 59 diseases |

The atlas includes 18,770,949 single cells and 4,260,858 nuclei. Its 260 projects represent 240 source groups. The broader portal catalog counts assay records, so one study can contribute several entries.

## Findings and supporting data

**Shared responses differ in their cellular distribution.** Of 77 programs measurable in bulk tissue, 11 repeatedly increased across diseases. The S100 response was more concentrated in myeloid cells than the interferon response in both controls and cases. Across organs, changes in epithelial subtype proportions reproduced much of the tissue specificity in the relative activity of epithelial programs.

**Local injury and variation between people can be distinguished.** In intestinal biopsies, the combined strength of interferon and ICAM1-associated responses tracked regional injury. Their relative balance was correlated across lineages and between blood and gut across individuals. Longitudinal changes in the two compartments did not consistently track each other.

| Figure | Observation | Inspect the evidence |
| --- | --- | --- |
| [1 · Reference atlas](docs/figures.md#main-figures) | The same reference supports comparisons across projects and mapping of external profiles. | [Study catalog](software/Reference_mapping/ref51/studies.tsv) · [Mapping](software/Reference_mapping/README.md) |
| [2 · Recurrent responses](docs/figures.md#main-figures) | Interferon and S100 responses each recurred in 14 disease–site combinations. | [Program genes](software/Reference_mapping/ref51/program_genes.tsv) · [Program discovery](software/analysis/program_catalog/README.md) |
| [3 · Lineage preferences](docs/figures.md#main-figures) | The myeloid share of S100 exceeded that of interferon by 18.9 percentage points in controls and 18.7 in cases. | [Lineage contributions](software/Program_evidence/donor/source_weights.tsv) · [Matched estimates](software/Program_evidence/donor/matched_effects.tsv) |
| [4 · Tissue composition](docs/figures.md#main-figures) | Varying subtype proportions alone reproduced a 0.240 gap in program rank correlation, compared with 0.250 observed. | [Composition analysis](software/analysis/Additional_checks/tissue/) |
| [5 · Tissue localization](docs/figures.md#main-figures) | S100A8 and S100A9 proteins rose in skin and colon. Within the S100 program, their transcripts were relatively enriched in keratin-rich cells in psoriatic skin and CD45-high cells in colitis. | [Spatial estimates](software/Program_evidence/spatial/allocation.tsv) · [Other tissues](software/Validation/spatial/study_summary.tsv) |
| [6 · Cross-lineage responses](docs/figures.md#main-figures) | Among 54 measurable pairs, 42 replicated for combined activity and four for relative bias. Matching measurement reliability narrowed the difference. | [Worked example](docs/REPRODUCE.md#trace-a-figure-6-result) · [Pair estimates](software/Validation/reliability/replication.tsv) · [Sensitivity analysis](software/Validation/reliability/design.md) |
| [7 · Intestinal injury](docs/figures.md#main-figures) | Combined activity ranked the more injured site correctly in 79% of comparisons in IBDome and 83% in MSCCR, compared with 55% for bias in each. Only the MSCCR difference survived multiple-testing correction. | [Participant-weighted estimates](software/Validation/regional/regional.tsv) · [Study design](docs/analysis.md#read-the-comparisons) |

## Reproduce a result

Choose any of the [7 main figures](docs/figures.md#main-figures), [10 Extended Data figures](docs/figures.md#extended-data) or [35 supplementary figures](docs/figures.md#supplementary-figures). Each entry identifies the workbook, calculation, plotting code and expected PDF. The [machine-readable index](software/analysis/publication_figures/figures.tsv) preserves both the manuscript numbers and the filenames in the [Zenodo archive](https://doi.org/10.5281/zenodo.25744494).

Run these commands from a clean checkout. The first two use the Python standard library. For the six numerical replays, install the [analysis dependencies](docs/environment.md#offline-checks).

```bash
python3 -B tools/check_source.py --compile
python3 -B tools/verify_submission.py --figure Fig6
python3 -B tools/replay.py all
```

For example, Figure 6 uses the archived key `Fig4`. The [worked example](docs/REPRODUCE.md#trace-a-figure-6-result) recovers a mean correlation of 0.302 for the interferon–ICAM1 balance in 13 held-out sources. With the current [Source Data](docs/REPRODUCE.md#submission-files), you can also check every workbook and run the statistical tests on nine of them. Run `python3 -B tools/main_results.py --source-data /path/to/Source_Data` to inspect the seven main findings, including the counts behind Figure 6. [PDF assembly](software/analysis/publication_figures/README.md) uses separate inputs.

## Navigate the source

The [analysis directory](software/analysis/README.md) groups scripts by research question. The [web guide](web/README.md) pairs each portal feature with its browser and server code.

| Task | Guide | Code |
| --- | --- | --- |
| Integrate single-cell and single-nucleus data | [Study workflow](docs/pipeline.md) | [Reference construction and annotations](software/analysis/reference_atlas/README.md) |
| Identify inflammatory programs | [Local factor models](software/analysis/program_discovery/README.md) · [Cross-study families](software/analysis/program_families/README.md) | [Recompute the 85 programs from aggregate inputs](software/analysis/program_catalog/README.md) |
| Reproduce a reported result | [Numerical checks](docs/REPRODUCE.md) · [Source workbooks](software/analysis/Source_workbooks.md) | [Figure and script index](software/analysis/publication_figures/figures.tsv) |
| Run the portal | [Offline example](web/FRONTEND.md) · [Server setup](web/README.md) | [Browser code](web/frontend/) · [Routes](web/frontend.tsv) · [API](web/backend/portal31/server31.py) · [Data builders](web/BUILD_DATA.md) |
| Trace a HiMOAgent response | [Question benchmark](software/Benchmark29/README.md) | [HiMOAgent modules](web/HiMOAgent/) · [Benchmark engine](web/clinical_and_agent_studies/agents29/engine29.py) · [Evidence retrieval](web/agent_tools/agent/evidence426.py) |

Use `python3 -B tools/check_source.py` to verify the release files and source indexes. The included examples work offline. The full atlas build and live catalog require [external inputs](docs/data.md).

## Explore the portal

| Research task | Where to start | What to inspect |
| --- | --- | --- |
| Identify relevant cohorts | [Diseases](https://himohub.sklod.top/diseases) · [Datasets](https://himohub.sklod.top/datasets) | Filter by disease, tissue and assay. Open a study to inspect sample annotations and available comparisons. |
| Locate a cellular signal | [Cell Atlas](https://himohub.sklod.top/classic#atlas) · [Gene](https://himohub.sklod.top/gene) | Compare cell classes and subtypes, then examine a marker in individual studies. |
| Compare responses | [Programs](https://himohub.sklod.top/classic#landscape) · [Analysis](https://himohub.sklod.top/analysis) | Inspect program membership, cell-type activity and disease contrasts. Check whether the comparison uses donors or samples. |
| Resolve tissue context | [Spatial RNA](https://himohub.sklod.top/spatial) · [Spatial protein](https://himohub.sklod.top/spatial-protein) | Examine transcript localization, protein distributions and cellular neighborhoods in available tissue sections. |
| Analyze a query | [Upload &amp; Analyze](https://himohub.sklod.top/workspace) · [Reference mapping](https://himohub.sklod.top/mapping) | Try a matrix example in the browser or project de-identified single-cell profiles onto the reference atlas. |
| Trace a result | [HiMOAgent](https://himohub.sklod.top/research) · [Downloads](https://himohub.sklod.top/downloads) · [Documentation](https://himohub.sklod.top/documentation) | Ask a question in English or Chinese, inspect the supporting records and download the corresponding tables. |

**Try a study exclusion in [HiMOAgent](https://himohub.sklod.top/research)**

> Recalculate S100 coordination without GSE163314.

Compare the returned estimate with the full analysis and inspect the sources used in the recalculation. The [benchmark](software/Benchmark29/README.md) evaluates stored tool executions on 120 bilingual tasks. It can be rerun offline, independently of the live assistant.

## Score two example profiles

Use Python 3.11 or later. After cloning, the checks and scoring demo need only the standard library. The demo scores two synthetic profiles across all 85 programs.

```bash
git clone --branch v1.0.0 https://github.com/compbioCN/HiMOHub.git
cd HiMOHub
python3 -B tools/check.py
python3 -B -m unittest discover -s tests -v
python3 -B tools/score_demo.py > synthetic_scores.tsv
```

The check prints the atlas counts and the results above. In the demo, the interferon scores should be **4.1045014** and **2.2000233**. For the six offline analyses, use the [pinned Python 3.13 environment](requirements.txt) and the [reproduction guide](docs/REPRODUCE.md).

## Code and resources

The nine directories under [software](software/) follow the study's Supplementary Software numbering. The [analysis guide](docs/analysis.md) lists entry points, inputs and units of inference.

| Module | Contents | Local entry point or prerequisite |
| --- | --- | --- |
| 1 · [Study scripts](software/analysis/README.md) | Source-data checks and original analysis scripts | [Spreadsheet and upstream inputs](software/analysis/INPUTS.tsv) |
| 2 · [MSCCR](software/MSCCR_replay/README.md) | Matched blood and intestinal measurements | [Four GEO source files](software/MSCCR_replay/tables/Clinical28_sources.tsv) |
| 3 · [HiMOAgent](software/Benchmark29/README.md) | Questions, tool plans and scoring rules | `python3 -B tools/replay.py benchmark` |
| 4 · [Bulk modules](software/Bulk_module_replay/README.md) | Tissue-level replication and gene-set overlap | `python3 -B tools/replay.py bulk` |
| 5 · [Cross-tissue analyses](software/Cross_tissue_analysis/README.md) | Protein matching and multi-assay comparisons | `python3 -B tools/replay.py cross-tissue` |
| 6 · [Shared responses](software/Shared_responses/README.md) | Coordination across lineages and tissue sites | `python3 -B tools/replay.py shared` |
| 7 · [Program evidence](software/Program_evidence/README.md) | Donor, methylation and spatial summaries | `python3 -B tools/check.py` for selected contrasts |
| 8 · [Reference mapping](software/Reference_mapping/README.md) | Cell annotation, projection and program scores | [Mapping reference and file formats](software/Reference_mapping/README.md#inputs-for-this-checkout) |
| 9 · [Validation](software/Validation/README.md) | Reliability matching and additional cohorts | Run `python3 -B tools/replay.py reliability` and `python3 -B tools/replay.py validation` |

### Data access and privacy

- **Study data** · [Zenodo 10.5281/zenodo.25744494](https://doi.org/10.5281/zenodo.25744494) identifies the derived data archive. The [data guide](docs/data.md) distinguishes these summaries from the original studies and the separate mapping reference.
- **Query data** · Matrix analysis in [the workspace](https://himohub.sklod.top/workspace) runs in the browser. The [online mapper](https://himohub.sklod.top/mapping) transfers de-identified input to the server for temporary processing. For local processing, follow the [mapping guide](software/Reference_mapping/README.md).
- **Reproducibility** · The supplied tables support selected checks and six replays. Rebuilding the reference atlas or refitting donor models requires the original matrices and additional intermediates. Keep participant-level files and query outputs outside the checkout.

## Citation

Zhao G, Mei L, Lian Y, et al. *A multi-omic atlas reveals the cellular architecture of inflammation across human diseases*. Manuscript.

Use [CITATION.cff](CITATION.cff) for the software, include the Git commit used for your analysis and cite the [derived data](https://doi.org/10.5281/zenodo.25744494) when applicable. Cite the original studies when reusing their data.
