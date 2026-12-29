# Running the HiMOHub portal

[Live site](https://himohub.sklod.top/) · [Browser code](FRONTEND.md) · [Building the data](BUILD_DATA.md) · [Study methods](../docs/pipeline.md)

## Try a matrix analysis

From the repository root, run `python3 -B web/preview.py --port 8080`. Open [Upload & Analyze](http://127.0.0.1:8080/workspace) and select **Run** beside **Synthetic protein abundances**. The comparison uses the portal's JavaScript worker with eight simulated samples. No account, reference database or model server is needed. See [expected results and tests](FRONTEND.md).

## Run the study browser and API

The full service reads precomputed study matrices, indexes and reference tables. The [Zenodo archive](https://doi.org/10.5281/zenodo.25744494) contains derived study results. A deployment also needs the matching numbered data store. The two manifests [startup.tsv](startup.tsv) and [workspace_inputs.tsv](workspace_inputs.tsv) describe the required paths and byte counts. Some additional features open study files on demand. See [BUILD_DATA.md](BUILD_DATA.md) for the corresponding builders.

Use Linux, Python 3.13 and a C++17 compiler. Run these commands from the repository root. Set `STORE` to the directory containing the numbered folders and `RUNTIME` to a new directory outside the checkout.

```bash
python3 -m venv .venv-web
. .venv-web/bin/activate
python3 -m pip install -r web/requirements.txt
STORE=/path/to/numbered-store
RUNTIME=/path/to/new-runtime
python3 -B web/prepare.py --data-root "$STORE" --check
python3 -B web/prepare.py --data-root "$STORE" --output "$RUNTIME"
(
  cd "$RUNTIME/HiMOHub_step30/portal31" || exit 1
  OPENBLAS_NUM_THREADS=1 OMP_NUM_THREADS=1 python3 -Bu server31.py --port 18780
)
```

[prepare.py](prepare.py) checks paths and sizes, copies the files in [source.tsv](source.tsv), links the data, builds the [C++ kernel](HiMOHub_step30/portal/partners30.cpp) and generates the [workspace resources](build_workspace.py). Keep the store mounted. Use a read-only store to protect the original data. Supply `--extra /path/to/export` at preparation time to attach supplementary files from a trusted data-only export with the same directory layout. Run data builders in a separate writable working tree.

Open [the portal](http://127.0.0.1:18780/). In a second terminal at the repository root run the read-only checks.

```bash
python3 -B web/check_server.py --port 18780
```

The check covers 196 distinct pages, assets, downloads and API requests. It checks the assay catalog, program dimensions, file signatures and exclusion of a historical manuscript PDF. It sends no user data, mapping jobs or model requests. Stop the server with Ctrl+C.

## Source map

| Task | Start here |
| --- | --- |
| Inspect request dispatch and resource selection | [HTTP entry point](HiMOHub_step30/portal31/server31.py), [base portal](HiMOHub_step27/portal/portal.py), [browser routes](frontend.tsv) |
| Look up a dataset or its available comparisons | [Study browser](HiMOHub_step30/portal/browse30.py), [bulk expression](HiMOHub_step30/bulk31/), [multi-omics](HiMOHub_step30/multi31/), [spatial](HiMOHub_step30/spatial30/) |
| Inspect single-cell results | [Markers](HiMOHub_step67/markers/), [trajectories](HiMOHub_step67/trajectory/), [atlas](HiMOHub_step67/atlas/atlas67.py) |
| Run a matrix comparison in the browser | [Workspace](HiMOHub_step67/workbook/workspace.js), [browser tests](test_preview.py) |
| Map a query to the reference | [API](HiMOHub_step51/portal/api51.py), [worker](HiMOHub_step51/portal/worker51.py), [input readers](HiMOHub_step51/portal/formats51.py), [mapping engine](HiMOHub_step51/portal/engine51.py) |
| Trace a HiMOAgent answer | [Engine](HiMOHub_step29/agents29/engine29.py), [search](HiMOHub_step65/agent/search65.py), [context](HiMOHub_step66/agent/context66.py), [research tools](HiMOHub_step66/agent/research66.py), [evidence](HiMOHub_step426/agent/evidence426.py) |

The numbered directories preserve imports across the original project. Follow the entry point and manifests to find the active implementation. The browser applications use plain JavaScript and CSS.

## Optional services and operation

- **Reference mapping.** The online mapper passes de-identified query files to a separate worker. Provide the reference files and a compatible Python interpreter through `HIMO_MAPPING_PY`. Inspect the worker's Linux isolation requirements before accepting uploads. For local analysis see the [mapping guide](../software/Reference_mapping/README.md).
- **HiMOAgent.** Set `HIMOHUB_MODEL_PORT` and `HIMOHUB_MODEL` to the port and model identifier of a compatible local inference service. Model weights, credentials and a running inference service are external dependencies. Literature queries require network access.
- **Hosting.** The commands above run a loopback service. Keep data and runtime directories outside the public document root. Route HTTP requests through the application. Configure TLS, request limits, process supervision and logging for the target installation. Exclude query contents and credentials from logs.
