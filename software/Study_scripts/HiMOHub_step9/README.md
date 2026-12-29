# Donor matrices, local factors and independent bulk modules

Use a writable copy of `software/Study_scripts` as the project root for Steps 9–13 and 27. The figure codes in these scripts identify the original working plots. See [the analysis guide](../../../docs/analysis.md) for publication numbering.

## Run two checks from aggregate tables

Start in `software/Study_scripts`. These commands write summary tables alongside their inputs. The first recalculates directional support using independently refitted coefficients. The second tests alternative reference and platform restrictions.

```bash
python -m pip install -r requirements.txt
cd HiMOHub_step9/evaluation
python -B -c 'import audit; print(audit.bulk())'
python -B sensitivity.py
```

Expect 442 training modules and 1,134 held-out projections, including 386 across platforms. Of the 442 modules, 38 have directional support from at least two other source groups at BH q below 0.05. Restricting both training and validation to explicit healthy comparisons leaves 22. The five scenarios reuse data. Per-unit scores, expression and participant-level refits are excluded. The [bulk module replay](../../Bulk_module_replay/README.md) also covers structured omissions and overlap with the 85 cellular programs.

## Rebuild from the study workspace

Use Python 3.11 or newer on Linux and the [pinned packages](../requirements.txt). Some stages use forked workers, memory-mapped arrays and large temporary files. Inspect pool sizes before execution. Install Matplotlib, fonttools, PyMuPDF and Pillow for graphics, and R with data.table, matrixStats, edgeR and limma. Use a licensed Arial installation with `ARIAL.TTF` and `ARIALBD.TTF` under `Study_scripts/fonts` or set `HIMOHUB_ARIAL_DIR`. Fonts are checked before drawing. Keep Python assertions active.

Read [INPUTS.tsv](../INPUTS.tsv) and complete the [screens](../HiMOHub_step9_design/README.md). Use a fresh copy for each input version. Private working products such as donor matrices, hashes used to link units, fitted scores and archived specimens must stay outside a public release. Rebuild the local paths in each manifest first.

### Bulk training

```bash
source HiMOHub_step9/env.sh
cd HiMOHub_step9/evaluation
python -B rebuild.py
python -B modules.py
python -B verify.py
python -B sensitivity.py
```

* `rebuild.py` reads Step 5 scripts and `atlas/{contrasts,plan,staged}.tsv`, Phase 2 design and normalized R objects, Phase 3 array mapping, registered expression files and the Steps 3–4 bulk mappings. The all-gene variants of the Step 5 readers are supplied as `bulk/scripts/legacy.py` and `full.R`. They use the paths set by the driver. With existing `bulk/contexts.tsv`, `model_units.tsv` and matched `expr/<idx>.{genes,samples,f32}` files, start at `modules.py`. Step 5 `atlas/units.tsv.gz` supplies the independent unit check.
* `modules.py` selects one comparison per source block in a disease and compartment, using the largest smaller arm, total units and contrast name to break ties. It clusters 1,500 residual-variation candidates, retains positive-loading cores of up to 30 genes and freezes their weights before projection. The original 274 comparisons yielded modules in 47 settings. Projections require at least 80% measured genes. The script records training, coverage, weights, stability, effects and multiple-testing results.
* `verify.py` also reads the GSE193174 source files for a qPCR check. To run only the regression check, use `python -B -c 'import verify; verify.bulk_check()'`. It uses the per-unit scores to reconstruct paired and HC3 fits with statsmodels. Rebuild `bulk/comparisons.tsv` from the design audit via `S12.py` for an updated source inventory.
* Run `oral.py` for the noncoding RNA comparison and the R normalization step. The reader derives specimen keys from the original files, checks the group order and aligns measured columns. Use [Step 10](../HiMOHub_step10/README.md) for gene-removal tests.

### Single-cell and single-nucleus branch

Stage the Step 8 release, core, names and report files, source feature maps, Step 7 gene panels and the Step 9 bulk weights. From `Study_scripts` run the following blocks in order.

```bash
source HiMOHub_step9/env.sh
(
  cd HiMOHub_step9/discovery
  for task in assemble specimen prepare matrices model; do python -B "$task.py" || exit 1; done
  Rscript model.R || exit 1
  for task in validate_counts factors score atlas contrasts evidence robustness bridge; do
    python -B "$task.py" || exit 1
  done
)
(
  cd HiMOHub_step9/evaluation
  python -B mixtures.py && python -B downsample.py
)
bash HiMOHub_step9/discovery/run.sh --plot
```

`assemble.py` verifies the exact 23,031,807 named Step 8 rows before aggregation. The downstream eligibility filters change denominators. Preserve the archive row order, per-unit gene order, count scale, donor nesting and source blocks. `model.R` uses edgeR and limma-voom. The local NMF fits feed [Step 10](../HiMOHub_step10/README.md). The score and bridge stages also read the bulk results. The combined `--all` driver assumes the parallel evaluation inputs have already been staged.

### Other study branches

From the project root run `bash HiMOHub_step9/clinical/run.sh --all` and `bash HiMOHub_step9/spatial_reg/run.sh --all` with the indexed matrices, paired clinical and therapy records, coordinates, methylation and genetic summaries. These scripts also render the historical panels. In `evaluation`, the optional local evidence-index sequence is `build.py`, `freeze.py`, `evaluate.py`, `F8.py`, `S11.py`, `S12.py`, then `audit.py`. It needs the Step 7 pairs, Step 8 analysis database, registration and pilot outputs, preassembled study tables and original benchmark inputs. Use the bulk-only command above for the independent replication check.
