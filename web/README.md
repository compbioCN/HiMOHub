# HiMOHub web portal

[Live portal](https://himohub.sklod.top/) · [Browser applications](FRONTEND.md) · [Data builders](BUILD_DATA.md) · [Study methods](../docs/pipeline.md)

Use the **offline preview** to try a matrix comparison with the files in this repository. To browse studies, query the API or serve downloads, follow the [full portal setup](#run-the-full-portal) with a matching data store. Run all commands from the repository root.

## Try the offline preview

Use Python 3.11 or later and a modern browser. The preview uses the Python standard library. If Node.js 18 or later is available, the tests also run the numerical checks for the browser worker.

```bash
python3 -B web/test_preview.py -v
python3 -B web/preview.py --port 8080
```

Open [Upload & Analyze](http://127.0.0.1:8080/workspace) and select **Run** beside **Synthetic protein abundances**. The worker compares two groups of four simulated samples. Check that the Group A minus Group B estimate for `Marker_01` is **−1.975** and that **five** of the 12 markers have a BH-adjusted q value below 0.05. The preview supports protein matrices only. It processes the data in the browser and accepts no uploads. Press Ctrl+C to stop the server.

## Find the code for a feature

Start with [frontend.tsv](frontend.tsv) to match a browser URL to the file the server uses. Its paths are relative to `web/`. The [frontend directory](frontend/) groups scripts and styles by feature. Some templates and assets live alongside their server modules. The browser uses plain JavaScript and CSS without a build tool.

| Feature | Browser code | Server code and data |
| --- | --- | --- |
| Page routing | [Home template](site_templates/assets/index.html), [router](frontend/portal/main.js) | [HTTP entry point](backend/portal31/server31.py), [base portal](cellular_landscape/portal/portal.py) |
| Dataset and study pages | [Catalog](frontend/studies/catalog.js), [study detail](frontend/studies/study44.js) | [Study queries](backend/portal/browse30.py), [metadata](matrix_catalog/meta/) |
| Assay comparisons | [Assays](frontend/assays/), [comparisons](frontend/comparisons/), [models](frontend/models/) | [Bulk expression](backend/bulk31/), [multi-omics](backend/multi31/), [spatial data](backend/spatial30/) |
| Cell atlas and programs | [Atlas view](immune_atlas/public/atlas52.js), [program landscape](single_cell/workbook/workspace.js) | [Atlas queries](single_cell/atlas/atlas67.py), [markers](single_cell/markers/), [trajectories](single_cell/trajectory/) |
| Matrix analysis | [Workspace](frontend/workspace/workspace47.js), [calculation worker](frontend/workspace/workcalc47.js) | [Preview](preview.py), [reference and example packaging](build_workspace.py) |
| Reference mapping | [Mapping interface](frontend/mapping/map51.js) | [API](reference_mapping/portal/api51.py), [worker](reference_mapping/portal/worker51.py), [input readers](reference_mapping/portal/formats51.py), [mapping engine](reference_mapping/portal/engine51.py) |
| HiMOAgent | [Research view](agent_tools/public/agent65.js), [chat](frontend/portal/chat66.js), [conversation context](frontend/agent_context/) | [Engine](clinical_and_agent_studies/agents29/engine29.py), [query tools](HiMOAgent/), [search](literature_search/agent/search65.py), [research context](research_context/agent/context66.py), [evidence](agent_tools/agent/evidence426.py) |

## Run the full portal

Use Linux, CPython 3.13 and a C++17 compiler available as `c++`. The [Zenodo archive](https://doi.org/10.5281/zenodo.25744494) contains derived study results. The full service also needs precomputed matrices, indexes and reference files from the matching portal release.

Set `STORE` to the directory containing the paths listed in [startup.tsv](startup.tsv) and [workspace_inputs.tsv](workspace_inputs.tsv). Together the manifests list 7,116 files totaling about 38.1 GiB. Additional study files are loaded on demand. Set `RUNTIME` to a new directory outside the checkout.

```bash
python3 -m venv .venv-web
. .venv-web/bin/activate
python3 -m pip install -r web/requirements.txt
STORE=/path/to/portal-data
RUNTIME=/path/to/new-runtime
python3 -B web/prepare.py --data-root "$STORE" --check
python3 -B web/prepare.py --data-root "$STORE" --output "$RUNTIME"
(
  cd "$RUNTIME/backend/portal31" || exit 1
  OPENBLAS_NUM_THREADS=1 OMP_NUM_THREADS=1 python3 -Bu server31.py --port 18780
)
```

[prepare.py](prepare.py) checks the input paths and byte counts. When given `--output`, it copies the files listed in [source.tsv](source.tsv), links the data, compiles the [C++ kernel](backend/portal/partners30.cpp) and builds the [workspace resources](build_workspace.py). Keep the data store mounted and preferably read-only. To attach additional files, pass `--extra /path/to/export` with a trusted data-only export that follows the same directory layout. Run [data builders](BUILD_DATA.md) in a separate writable copy.

Open [the local portal](http://127.0.0.1:18780/). In a second terminal at the repository root, run the read-only checks.

```bash
python3 -B web/check_server.py --port 18780
```

The [server check](check_server.py) tests 196 routes, including pages, scripts, downloads and API responses. It also verifies that the retired manuscript download returns HTTP 404. The checks submit no user data, mapping jobs or model requests. Press Ctrl+C in the server terminal to stop it.

## Optional services and hosting

- **Reference mapping** requires a mapping reference and a separate worker for de-identified query files. Set `HIMO_MAPPING_PY` to the worker's Python interpreter. Review the worker's Linux isolation requirements before accepting uploads. For local analysis, see the [mapping guide](../software/Reference_mapping/README.md).
- **HiMOAgent** can use a compatible local inference service. Set `HIMOHUB_MODEL_PORT` and `HIMOHUB_MODEL` to its port and model identifier. Supply model weights and any credentials separately. Literature queries require network access.
- **Hosting.** The local server listens on the loopback interface. Keep data and runtime directories outside the public document root. Route requests through the application. Configure TLS, request limits and process supervision before deployment. Exclude query contents and credentials from logs.
