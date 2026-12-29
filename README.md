<p align="center">
  <a href="https://himohub.sklod.top/"><img src="assets/himohub.svg" alt="HiMOHub" width="280"></a>
</p>
<h1 align="center">Human Inflammation Multi-Omics Hub</h1>
<p align="center">
  <a href="https://himohub.sklod.top/"><strong>Explore HiMOHub</strong></a> ·
  <a href="https://himohub.sklod.top/research">Ask HiMOAgent</a> ·
  <a href="docs/pipeline.md">Study code</a> ·
  <a href="web/README.md">Web application</a> ·
  <a href="docs/REPRODUCE.md">Reproduce results</a> ·
  <a href="https://doi.org/10.5281/zenodo.25744494">Zenodo data</a> ·
  <a href="CITATION.cff">Cite</a>
</p>

HiMOHub connects inflammatory responses across diseases to the cells and tissue sites in which they occur. Start with a disease, a gene or a transcriptional program. Follow its signal from a tissue measurement to a cell population, then check how consistently the pattern appears across studies.

The [web portal](https://himohub.sklod.top/) provides interactive analyses. This repository contains the atlas construction and analysis code, web application, reference tables and reproducible examples for *A multi-omic atlas reveals the cellular architecture of inflammation across human diseases*.

| Reference atlas | Cellular resolution | Transcriptional programs | Portal catalog |
| --- | --- | --- | --- |
| **23,031,807** profiles across [260 projects](software/Reference_mapping/ref51/studies.tsv) | **33** cell classes and [258 named clusters](software/Reference_mapping/ref51/clusters.tsv) | [**85** gene sets](software/Reference_mapping/ref51/program_genes.tsv) · 77 measurable in bulk tissue · 11 recurrent across diseases | [**2,998** assay records](https://himohub.sklod.top/datasets) across 59 diseases |

The atlas includes 18,770,949 single cells and 4,260,858 nuclei. Its 260 projects represent 240 source groups. The broader portal catalog counts assay records, so one study can contribute several entries.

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

## Follow a result from observation to evidence

**Joint activity and relative bias capture different aspects of inflammation.** In the study, joint intensity measures how strongly two programs rise together. Relative bias measures which of the two predominates. Across lineages, 42 of 54 measurable program pairs replicated for joint intensity and four replicated for relative bias. Matching measurement reliability reduced the average gap between the two measures.

| Evidence | Inspect the underlying values |
| --- | --- |
| The myeloid share of S100 activity exceeded that of interferon by 18.8 percentage points on average across 42 sources. | [Lineage contributions](software/Program_evidence/donor/source_weights.tsv) · [Matched estimates](software/Program_evidence/donor/matched_effects.tsv) |
| The relative balance of interferon and ICAM1-associated responses showed a mean cross-lineage correlation of 0.302 in 13 held-out sources. | [Worked example](docs/REPRODUCE.md#trace-a-figure-4-result) · [Pair-level results](software/Validation/reliability/replication.tsv) · [Reliability analysis](software/Validation/reliability/design.md) |
| Within the S100 program, S100A8 and S100A9 transcripts were relatively enriched in keratin-rich cells in psoriatic skin and in CD45-high cells in ulcerative colitis mucosa. | [Spatial estimates](software/Program_evidence/spatial/allocation.tsv) · [Other programs and tissues](software/Validation/spatial/study_summary.tsv) |
| Across intestinal sites within individuals, joint intensity agreed more often with the ordering of histological injury than signed bias did. | [Participant-weighted comparisons](software/Validation/regional/regional.tsv) · [Study design](docs/analysis.md#read-the-comparisons) |

## Run a local check

Use Python 3.11 or later. After cloning, the checks and scoring demo need only the standard library. The demo scores two synthetic profiles across all 85 programs.

```bash
git clone https://github.com/compbioCN/HiMOHub.git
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
