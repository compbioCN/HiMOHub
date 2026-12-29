# Reproduce HiMOHub results

[Repository](../README.md) · [HiMOHub portal](https://himohub.sklod.top/) · [Derived data on Zenodo](https://doi.org/10.5281/zenodo.25744494) · [Data sources](data.md) · [Study workflow](pipeline.md) · [Server guide](../web/README.md)

Use the portal to explore the atlas and the archived tables to check a reported result. The repository includes enough data to verify selected figures, score two synthetic profiles and rerun six analyses offline. Each analysis starts from a specified set of summary tables. Rebuilding the atlas and fitting the original donor models require additional inputs.

## Check the repository

Run these commands from the repository root with Python 3.11 or later. They use only the standard library. No data download, mapping reference or portal account is required.

```bash
python -B tools/check.py
python -B -m unittest discover -s tests -v
python -B tools/score_demo.py > synthetic_scores.tsv
```

[The summary checks](../tools/check.py) compare the [project register](../software/Reference_mapping/ref51/studies.tsv) with the [cluster counts](../software/Reference_mapping/ref51/clusters.tsv). Both sum to **23,031,807 profiles** in 258 named clusters across 33 cell classes. The 260 projects belong to 240 source groups. For analyses that use these cells and nuclei, coverage and donor linkage can narrow the eligible population.

[The scoring example](../tools/score_demo.py) increases the counts of interferon (IFN) genes in one synthetic profile and S100 genes in the other. It scales each profile to 10,000 counts, applies the natural logarithm of one plus each scaled count, then averages over the [genes in each program](../software/Reference_mapping/ref51/program_genes.tsv). The output has 85 data rows. The first two provide a quick check.

| program | synthetic_IFN | synthetic_S100 |
| --- | ---: | ---: |
| Interferon response | 4.1045014 | 2.2000233 |
| S100 inflammatory response | 2.2000233 | 4.1045014 |

## Rerun the six analyses

The [pinned environment](../requirements.txt) uses CPython 3.13. In a Bash shell, create the environment once. Installation needs a package index or a local collection of compatible wheels.

```bash
python3.13 -m venv .venv
source .venv/bin/activate
python -m pip install -r requirements.txt
python -B tools/replay.py all
```

To run one analysis, replace `all` with its task name. [The runner](../tools/replay.py) copies each module into a temporary directory, prints its results and deletes that copy on exit. A successful run prints a `passed` line for each selected task. Keep Python assertions enabled and save the terminal output if you need a record.

| Task | Code and inputs | What to look for |
| --- | --- | --- |
| `benchmark` | [Score saved tool responses](../software/Benchmark29/replay.py) and [test the checker](../software/Benchmark29/test_checker.py) | Across 60 Chinese and 60 English tasks, the single model, team and rules score 103, 82 and 74 respectively. This evaluates stored executions without calling a model. |
| `bulk` | [Compare module weights, expression effects, gene backgrounds and program membership](../software/Bulk_module_replay/replay.py) | 442 modules, 1,134 held-out projections and 37,570 module–program overlap tests |
| `cross-tissue` | [Check protein matches and assay-level contrasts](../software/Cross_tissue_analysis/check_results.py) | Four permutation tests and directional tests for 1,242 proteins and 184 metabolites |
| `shared` | [Recompute tests from source and tissue summaries](../software/Shared_responses/replay41.py) | Cross-lineage coordination, reversals in lineage order, spatial recurrence, regional injury and gut–blood comparisons |
| `reliability` | [Estimate agreement from covariance summaries](../software/Validation/reliability/stats55.py) and [check sensitivity](../software/Validation/reliability/check.py) | Across 13 held-out sources, the mean coordination gap falls from 0.117 to 0.032 after matching for measurement reliability. |
| `validation` | [Recompute study means from lineage correlations](../software/Validation/validation/replay55.py) | In the four additional studies that share the atlas, the mean gap is 0.022 with an exact two-sided P value of 0.625. |

## Submission files

The [figure guide](figures.md) follows the paper. In the following commands, `Source_Data` contains the original XLSX files as supplied with the submission. `Submission` contains the three folders of individual PDFs. Use an unmodified download for hash checks. Opening and resaving an Excel file can change its digest.

```bash
python -B tools/verify_submission.py --figure Fig6
python -B tools/verify_submission.py --source-data /path/to/Source_Data --submission /path/to/Submission
python -B tools/verify_submission.py --source-data /path/to/Source_Data --replay
python -B tools/verify_submission.py --zenodo /path/to/HiMOHub_derived_data.zip
```

The first command resolves a figure without downloading anything. The second checks 52 workbooks and 52 PDFs against the recorded hashes. The third reruns the [nine-workbook checks](../software/analysis/Source_workbooks.md) and prepares the extended analyses in a temporary directory. The last verifies the unchanged ZIP and 56 worksheet references. A matching digest establishes file identity. For statistical replication, use the replays above. The [export guide](../software/analysis/publication_figures/README.md) lists the additional inputs for figure rendering.

### Check the main findings

With `openpyxl` installed, use the [main results script](../tools/main_results.py) to inspect the evidence for each main figure. It checks file identity before opening each workbook, distinguishes recalculations from recorded estimates and reports discrepancies. Add `--figure Fig6` to work from `Fig6.xlsx` alone.

```bash
python -B tools/main_results.py --source-data /path/to/Source_Data
```

## Trace a Figure 6 result

Figure 6 compares how strongly two measures of program activity correlate across lineages. **Joint intensity** uses the sum of two standardized program scores. **Relative bias** uses the first score minus the second. To recover the held-out bias correlation for IFN and the ICAM1-associated response, run this example from the repository root.

```bash
python -B - <<'PY'
import csv
from pathlib import Path
from statistics import fmean

folder = Path("software/Shared_responses/shared_response_figures/core/public")
with (folder / "contrast_sources.tsv").open(encoding="utf-8", newline="") as stream:
    rows = [r for r in csv.DictReader(stream, delimiter="\t")
            if r["split"] == "Held out" and (r["first"], r["second"]) == ("PF004", "PF068")]
assert len(rows) == len({r["block"] for r in rows}) == 13
print(round(fmean(float(r["bias"]) for r in rows), 3))
PY
```

The result is **0.302**. Each source contributes once. In [replication.tsv](../software/Validation/reliability/replication.tsv), find `PF004` and `PF068` with `metric` set to `bias`, then read `r_test`. The archived label for PF068 is “Vascular response”.

The [gene-set table](../software/Shared_responses/shared_response_figures/core/public/contrast_genes.tsv) also explains why the checks print different denominators. After removing shared genes, 54 of 55 pairs retained enough genes for both scores. The analysis kept the remaining pair, PF001 and PF075, in the multiple-testing correction with P = 1. For each metric, `shared` reports all 55 candidates and `tools/check.py` reports 54 measurable pairs. Both count **42 intensity pairs and 4 bias pairs** at `q_joint < 0.05`.

## Find the corresponding Zenodo tables

Extract `HiMOHub_derived_data.zip` from the [versioned data record](https://doi.org/10.5281/zenodo.25744494) into a separate directory. In the directory containing `table_index.tsv`, run the archive’s own verifier.

```bash
python3 -B verify_release.py
```

The verifier checks file digests, dimensions and selected numerical results. In `table_index.tsv`, filter `key` to `Fig4` and use the `relative_path` column. The archive stores identical tables once, so a path can point to a different figure or supplementary table.

| Worksheet | File in the extracted archive |
| --- | --- |
| AC replication | `tables/Fig4/05_AC_replication.tsv` |
| AC gene sets | `tables/T6/17_Gene_sets_for_contrasts.tsv` |

Read tab-separated files as UTF-8, preserve identifiers as text and keep blanks distinct from zero. Record the Git commit, data DOI and table paths when reporting a reproduced result.

## Workflows with additional inputs

| Goal | What to prepare |
| --- | --- |
| Map a local RNA query | The [mapping guide](../software/Reference_mapping/README.md) describes the separate `HiMOHub_mapping_reference.zip` required by [the importer](../tools/import_reference.py). The Zenodo summary archive omits the projection anchors. Use de-identified input and keep query results outside the checkout. |
| Recompute tissue and blood scores | [MSCCR](../software/MSCCR_replay/README.md) requires the four compressed GEO files listed in the [source manifest](../software/MSCCR_replay/tables/Clinical28_sources.tsv). Preserve the original names and verify the checksums. |
| Check current source workbooks | [Study scripts](../software/analysis/README.md) require nine current Excel workbooks for the combined check. The selected TSV exports cover only part of those workbooks. |
| Refit study models | Follow the [input inventory](../software/analysis/INPUTS.tsv) and [module guide](analysis.md) to identify source matrices, study metadata and upstream intermediates. Use a separate working copy because some historical scripts overwrite outputs. |
