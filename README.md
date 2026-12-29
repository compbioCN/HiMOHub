# HiMOHub

**Human Inflammation Multi-Omics Hub** · [Analysis guide](docs/analysis.md) · [Cell mapping](software/Reference_mapping/README.md) · [Data and provenance](docs/data.md) · [Citation](CITATION.cff)

Analysis code for *A multi-omic atlas reveals the cellular architecture of inflammation across human diseases*.

HiMOHub links 23,031,807 human single-cell and single-nucleus profiles across 260 projects to bulk, spatial, epigenomic and protein measurements. Use this repository to examine how inflammatory responses vary across cell lineages, individuals and tissue sites.

| Start here | What you can inspect |
| --- | --- |
| [Reference atlas](software/Reference_mapping/ref51/studies.tsv) | Public accessions for 260 projects, 240 source groups and [258 named clusters](software/Reference_mapping/ref51/clusters.tsv) across 33 cell classes |
| [Program genes](software/Reference_mapping/ref51/program_genes.tsv) | Membership of 85 programs, including interferon (IFN), S100 and ICAM1-associated responses |
| [Lineage preferences](software/Program_evidence/donor/source_weights.tsv) | Relative myeloid contribution to S100 and IFN in 42 study sources |
| [Response coordination](software/Validation/reliability/replication.tsv) | Replication of joint intensity and relative bias across lineages, with [reliability analyses](software/Validation/reliability/overall.tsv) |
| [Spatial evidence](software/Program_evidence/spatial/allocation.tsv) | Relative enrichment of S100A8 and S100A9 transcripts within the measured S100 program |
| [Regional tissue injury](software/Validation/regional/regional.tsv) | Participant-weighted concordance of scores and histological injury across intestinal sites |
| [HiMOAgent benchmark](software/Benchmark29/README.md) | Frozen bilingual questions, stored tool executions and scoring rules |

## Quick start

From the repository root, run the following commands with Python 3.11 or later. They need only the standard library and work offline.

```bash
python -B tools/check.py
python -B tools/score_demo.py > synthetic_scores.tsv
python -B -m unittest discover -s tests -v
```

The first command checks study counts and selected results against the supplied summary tables. The second scores two artificial profiles with higher counts for either IFN or S100 genes. The resulting file has 85 program rows. The IFN row should read 4.1045014 and 2.2000233. These scores illustrate the transformation on a synthetic panel. They have no clinical interpretation. The last command runs the checkout tests.

## Recompute summary analyses

The following commands use a Python 3.13 environment. Dependency installation needs access to a package index or local wheels. The six replay tasks run offline in separate temporary directories.

```bash
python3.13 -m venv .venv
source .venv/bin/activate
python -m pip install -r requirements.txt
python -B tools/replay.py shared
python -B tools/replay.py all
```

The `shared` task replays source-level tests for 85 programs. Of 55 candidate pairs, 54 had sufficient distinct genes. The multiple-testing family retained all 55. At the study threshold, 42 evaluable pairs replicated for joint intensity and four for relative bias. The [analysis guide](docs/analysis.md) explains the roles of the remaining modules and the units of inference.

## Map cells locally

With the separately supplied, verified mapping reference, run

```bash
python -B tools/import_reference.py /path/to/HiMOHub_mapping_reference.zip
python -B tools/test_mapping.py
python -B software/Reference_mapping/map_cells.py /path/to/query.h5ad --out results
```

The [mapping guide](software/Reference_mapping/README.md) covers H5AD, h5Seurat, Seurat RDS conversion, 10x H5 and compressed Matrix Market files. Files and outputs remain local. The reference archive is separate from the aggregate-data release. The quick start and the six summary replays work without it.

## Research outputs

The nine [software modules](docs/analysis.md) include analysis code and selected study-level inputs. Rebuilding the atlas or refitting donor models requires original source data and additional intermediates. See [data access and scope](docs/data.md) for what each workflow uses. Keep any individual-level inputs and query results outside the repository.

For citation, use [CITATION.cff](CITATION.cff) and record the Git commit used for your analysis. Cite the original studies when reusing their data. This research code accompanies the manuscript. The online service and its deployment configuration are maintained separately.
