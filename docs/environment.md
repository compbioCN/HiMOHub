# HiMOHub software environments

[Home](../README.md) · [Study workflow](pipeline.md) · [Results](REPRODUCE.md) · [Figures](figures.md) · [Web server](../web/README.md)

Run the commands below from the repository root in Bash. Python 3.11 or later suffices for the standard-library examples. The pinned Python packages target CPython 3.13 on Linux. Keep assertions enabled and run each script in a fresh process.

| Task | Python requirements | Other inputs |
| --- | --- | --- |
| Check files, count profiles, score two synthetic profiles or preview the workspace | Standard library | Node.js 18+ enables the numerical browser-worker test |
| Rerun the six aggregate analyses | [requirements.txt](../requirements.txt) | All six use included tables |
| Map a query or test the mapper | [requirements.txt](../requirements.txt) | Separate [mapping reference](../software/Reference_mapping/README.md#inputs-for-this-checkout) |
| Verify the atlas reader, 85 programs, workbooks and PDF exports | [checks.txt](../requirements/checks.txt) includes the root requirements | Atlas and program tests use included data. Workbooks, original figure inputs and fonts are external |
| Prepare study inputs, fit models or draw panels | [analysis.txt](../requirements/analysis.txt) includes the checks | [Study inputs](../software/analysis/INPUTS.tsv), R and native tools according to the module |
| Run the optional Spectra comparison | [spectra.txt](../requirements/spectra.txt) | Separate PyTorch environment, fitted strata and single-cell inputs |
| Build portal data and exports | [web-build.txt](../requirements/web-build.txt) includes the analysis packages | [Data builder inputs](../web/BUILD_DATA.md) and module-specific native tools |
| Serve the portal | [web/requirements.txt](../web/requirements.txt) in a separate environment | Matching data store and C++17 compiler |

## Standard-library examples

```bash
python3 -B tools/check_source.py --compile
python3 -B tools/check.py
python3 -B -m unittest discover -s tests -v
python3 -B tools/score_demo.py > synthetic_scores.tsv
python3 -B web/test_preview.py -v
```

The source check compares files against the release manifests. Run it on a clean checkout before generating tables. The [workspace preview](../web/FRONTEND.md) uses a loopback HTTP server and a browser. Its tests need permission to bind a local port.

## Offline checks

Create the environment once with access to a package index or a compatible local wheel collection. When using a wheel collection, append `--no-index --find-links "$WHEELS"` to the installation command.

```bash
python3.13 -m venv .venv-checks
source .venv-checks/bin/activate
python -m pip install -r requirements/checks.txt
python -m pip check
python -B tools/replay.py all
python -B software/analysis/reference_atlas/tests/test_atlas.py -v
python -B software/analysis/program_catalog/atlas13/calculate.py --verify
```

Expect six successful [analysis replays](REPRODUCE.md), three atlas tests and a program catalog with 1,370 ranked memberships across 1,132 distinct genes. These checks run without downloading study data. For small reads from a complete local atlas, follow the [reader guide](../software/analysis/reference_atlas/release/README.md).

### External workbooks, figures and mapping reference

Set `SOURCE_DATA` to the directory containing the current manuscript workbooks. Use the [figure index](../software/analysis/publication_figures/figures.tsv) to match filenames and SHA-256 digests. Earlier submissions can have identical filenames and different worksheet names.

```bash
python -B software/analysis/check_source_data.py "$SOURCE_DATA"
```

This checks nine workbooks, including both `Fig3.xlsx` and `SupFig34.xlsx`. The [figure guide](figures.md) covers the [complete submission check](../tools/verify_submission.py) and [PDF export](../tools/export_figures.py). Export uses openpyxl and PyMuPDF (imported as `pymupdf`). Set `ARIAL_DIR` to an external directory containing licensed Arial regular and bold files. The earlier panel scripts read `HIMOHUB_ARIAL_DIR`.

```bash
export HIMOHUB_ARIAL_DIR="$ARIAL_DIR"
python -B - <<'PY'
import os
from pathlib import Path
import pymupdf

for filename, expected in (("ARIAL.TTF", "Arial Regular"), ("ARIALBD.TTF", "Arial Bold")):
    font = pymupdf.Font(fontfile=str(Path(os.environ["ARIAL_DIR"]) / filename))
    if font.name != expected:
        raise ValueError(f"{filename} resolved to {font.name}, expected {expected}")
    print(filename, font.name)
PY
```

For mapping, set `MAPPING_ZIP` to the local `HiMOHub_mapping_reference.zip`. The importer verifies and adds two files under the mapping module. The test checks synthetic H5AD and 10x queries.

```bash
python -B tools/import_reference.py "$MAPPING_ZIP"
python -B tools/test_mapping.py
```

## Study analyses

Create a fresh environment for source analyses. Use a writable copy of the study tree and keep generated matrices, donor records and caches outside the public checkout.

```bash
python3.13 -m venv .venv-analysis
source .venv-analysis/bin/activate
python -m pip install -r requirements/analysis.txt
python -m pip check
export OPENBLAS_NUM_THREADS=1 OMP_NUM_THREADS=1 MKL_NUM_THREADS=1
export MPLBACKEND=Agg
```

The analysis environment adds project embeddings, signal tracks, Parquet readers, regression, plotting and document assembly. The module-specific requirements describe narrower workflows and sometimes use different versions. Install only the file for the task. Record the actual resolved packages with `python -m pip freeze` when reporting results.

For the [optional factor comparison](../software/analysis/program_families/atlas/spectral.py), install `requirements/spectra.txt` in a separate environment with a compatible PyTorch build. Check that the Spectra installation contains `data/default_gene_sets.json`. This optional environment was identified from the original analysis dependencies. Its full model fit was not retested.

### R and native tools

Use the [R package checker](../requirements/r-packages.R) to print installed versions and test loading. Select one or more groups. Use `all` to check every group. To install missing packages from CRAN and Bioconductor into a writable R library, append `--install`.

| Group | Use |
| --- | --- |
| `atlas` | Sparse readers, nearest neighbors, graph clustering and embedding |
| `mapping` | [Local Seurat conversion](../software/Reference_mapping/seurat_to_10x.R) |
| `models` | Cohort design, count models, differential expression and methylation |
| `plots` | Graphics and labeling |
| `tracks` | Genomic ranges, annotations and motifs |

```bash
Rscript --vanilla requirements/r-packages.R atlas mapping
Rscript --vanilla requirements/r-packages.R models plots tracks
```

The [atlas build](../software/analysis/reference_atlas/Makefile) uses GNU Make, a C++17 compiler, zlib and libdeflate development files, and the HNSW header supplied by the R package RcppHNSW. Data staging also uses gzip and pigz. In a writable working copy, compile with `make -C software/analysis/reference_atlas -j2`. The [atlas construction guide](../software/analysis/reference_atlas/README.md) lists the required input directories and processing order.

## Portal environments

Use a dedicated runtime environment because the server pins different versions of NumPy, SciPy and Pillow. Set `STORE` to the external store containing the resources in the two [portal manifests](../web/README.md#run-the-full-portal). The check below verifies input paths and sizes without creating a runtime.

```bash
python3.13 -m venv .venv-web
source .venv-web/bin/activate
python -m pip install -r web/requirements.txt
python -m pip check
python -B web/prepare.py --data-root "$STORE" --check
```

Follow the [server guide](../web/README.md) to stage a new runtime, launch the server and check its routes. The optional [mapping worker](../web/reference_mapping/portal/worker51.py) uses Linux Landlock and libseccomp. Set `HIMO_MAPPING_PY` to the separate mapper interpreter. To use the program evidence server helper, set `HIMOHUB_WEB_RUNTIME` to the prepared runtime directory.

For [data builders](../web/BUILD_DATA.md), install `requirements/web-build.txt` in a new environment. Work in a separate data tree with the matching release snapshots. For example, the [model audit](../web/HiMOAgent/coverage342/audit.py) reads the local study model catalog, reference atlas, selected population arrays, GEO manifests, clinical indexes, donor models and RNA catalog. With these inputs in the build tree, generate its tables before the [cross-study agreement index](../web/HiMOAgent/agreement348/build.py).

```bash
python -B web/HiMOAgent/coverage342/audit.py --write
python -B web/HiMOAgent/agreement348/build.py
```

## Verification scope

The six replays, program catalog, synthetic atlas tests, nine-workbook check and local mapping checks ran on Linux with CPython 3.13.11. The preview included the worker test on Node.js 18.20.5. The R package groups loaded under R 4.5.3, and the graph and Seurat conversion scripts ran on synthetic inputs. The native atlas helpers and portal kernel compiled. These checks cover selected workflows. Rebuilding every atlas matrix, fitting all historical models and regenerating every portal index require additional inputs.
