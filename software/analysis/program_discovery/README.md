# Donor matrices, local factors and independent bulk modules

Use a writable copy of `software/analysis` as the project root for program discovery, catalog construction and cell profiling. The figure codes in these scripts identify the original working plots. See [the analysis guide](../../../docs/analysis.md) for publication numbering.

## Run two checks from aggregate tables

Start in `software/analysis`. These commands write summary tables alongside their inputs. The first recalculates directional support using independently refitted coefficients. The second tests alternative reference and platform restrictions.

```bash
python -m pip install -r requirements.txt
cd program_discovery/evaluation
python -B -c 'import audit; print(audit.bulk())'
python -B sensitivity.py
```

Expect 442 training modules and 1,134 held-out projections, including 386 across platforms. Of the 442 modules, 38 have directional support from at least two other source groups at BH q below 0.05. Restricting both training and validation to explicit healthy comparisons leaves 22. The five scenarios reuse data. Per-unit scores, expression and participant-level refits are excluded. The [bulk module replay](../../Bulk_module_replay/README.md) also covers structured omissions and overlap with the 85 cellular programs.

## Rebuild from the study workspace

Use Python 3.11 or newer on Linux and the [pinned packages](../requirements.txt). Some stages use forked workers, memory-mapped arrays and large temporary files. Inspect pool sizes before execution. Install Matplotlib, fonttools, PyMuPDF and Pillow for graphics, and R with data.table, matrixStats, edgeR and limma. Use a licensed Arial installation with `ARIAL.TTF` and `ARIALBD.TTF` under `analysis/fonts` or set `HIMOHUB_ARIAL_DIR`. Fonts are checked before drawing. Keep Python assertions active.

Read [INPUTS.tsv](../INPUTS.tsv) and complete the [screens](../cohort_design/README.md). Use a fresh copy for each input version. Private working products such as donor matrices, hashes used to link units, fitted scores and archived specimens must stay outside a public release. Rebuild the local paths in each manifest first.

### Bulk training

```bash
source program_discovery/env.sh
cd program_discovery/evaluation
python -B rebuild.py
python -B modules.py
python -B verify.py
python -B sensitivity.py
```

* `rebuild.py` reads bulk comparison scripts and `atlas/{contrasts,plan,staged}.tsv`, discovery design and normalized R objects, study atlas array mapping, registered expression files and the assay comparisons bulk mappings. The all-gene variants of the bulk comparison readers are supplied as `bulk/scripts/legacy.py` and `full.R`. They use the paths set by the driver. With existing `bulk/contexts.tsv`, `model_units.tsv` and matched `expr/<idx>.{genes,samples,f32}` files, start at `modules.py`. bulk comparison `atlas/units.tsv.gz` supplies the independent unit check.
* `modules.py` selects one comparison per source block in a disease and compartment, using the largest smaller arm, total units and contrast name to break ties. It clusters 1,500 residual-variation candidates, retains positive-loading cores of up to 30 genes and freezes their weights before projection. The original 274 comparisons yielded modules in 47 settings. Projections require at least 80% measured genes. The script records training, coverage, weights, stability, effects and multiple-testing results.
* `verify.py` also reads the GSE193174 source files for a qPCR check. To run only the regression check, use `python -B -c 'import verify; verify.bulk_check()'`. It uses the per-unit scores to reconstruct paired and HC3 fits with statsmodels. Rebuild `bulk/comparisons.tsv` from the design audit via `S12.py` for an updated source inventory.
* Run `oral.py` for the noncoding RNA comparison and the R normalization step. The reader derives specimen keys from the original files, checks the group order and aligns measured columns. Use [Family matching](../program_families/README.md) for gene-removal tests.

### Single-cell and single-nucleus branch

Stage the reference release, core, names and report files, source feature maps, cohort inventory gene panels and the program discovery bulk weights. From `analysis` run the following blocks in order.

```bash
source program_discovery/env.sh
(
  cd program_discovery/discovery
  for task in assemble specimen prepare matrices model; do python -B "$task.py" || exit 1; done
  Rscript model.R || exit 1
  for task in validate_counts factors score atlas contrasts evidence robustness bridge; do
    python -B "$task.py" || exit 1
  done
)
(
  cd program_discovery/evaluation
  python -B mixtures.py && python -B downsample.py
)
bash program_discovery/discovery/run.sh --plot
```

`assemble.py` verifies the exact 23,031,807 named reference atlas rows before aggregation. The downstream eligibility filters change denominators. Preserve the archive row order, per-unit gene order, count scale, donor nesting and source blocks. `model.R` uses edgeR and limma-voom. The local NMF fits feed [Family matching](../program_families/README.md). The score and bridge stages also read the bulk results. The combined `--all` driver assumes the parallel evaluation inputs have already been staged.

### Other study branches

From the project root run `bash program_discovery/clinical/run.sh --all` and `bash program_discovery/spatial_reg/run.sh --all` with the indexed matrices, paired clinical and therapy records, coordinates, methylation and genetic summaries. These scripts also render the historical panels. In `evaluation`, the optional local evidence-index sequence is `build.py`, `freeze.py`, `evaluate.py`, `F8.py`, `S11.py`, `S12.py`, then `audit.py`. It needs the cohort inventory pairs, reference atlas analysis database, registration and pilot outputs, preassembled study tables and original benchmark inputs. Use the bulk-only command above for the independent replication check.
