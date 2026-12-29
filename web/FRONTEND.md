# HiMOHub browser applications

## Try the matrix workspace offline

Run these commands from the repository root with Python 3.11 or later. The preview uses only the Python standard library and a modern browser.

```bash
python3 -B web/test_preview.py -v
python3 -B web/preview.py --port 8080
```

Open [the local workspace](http://127.0.0.1:8080/workspace) and choose **Run** beside **Synthetic protein abundances**. The same JavaScript worker used by the portal compares two independent groups of four samples. The [12 simulated markers](demo/protein.tsv) and [sample assignments](demo/protein-groups.tsv) contain no study observations. Check that the Group A minus Group B estimate for Marker_01 is **−1.975** and that **five** markers have BH q below 0.05. Try **Feature explorer**, **Heatmap** and **Samples & PCA**, or download the example as a ZIP.

The preview serves an explicit collection of local files on the loopback interface. It accepts no uploads. It supports protein matrices only. Analysis runs in a browser worker with network connections disabled by the page policy. Stop the server with Ctrl+C. The tests check the asset manifest, HTTP responses and downloadable example. With Node.js 18 or newer installed, they also run the numerical [worker check](demo/check_worker.cjs).

## Find the source for a page

The [route manifest](frontend.tsv) maps each canonical resource URL to the source selected by the Python server. Paths are relative to this directory. The [frontend](frontend/) directory groups browser code by task. Each route has one active version. The portal uses plain JavaScript and CSS with no npm build step.

| Page or feature | Source | How it works |
| --- | --- | --- |
| Home, catalog, gene, analysis and study pages | [Template](site_templates/assets/index.html), [router](frontend/portal/main.js), [catalog](frontend/studies/catalog.js), [study](frontend/studies/study44.js) | The server supplies a shared HTML shell. The URL selects the view and the client loads data through same-origin API calls. |
| Cell Atlas and Programs | [Classic template](cellular_landscape/portal/public/index.html), [hash router](cellular_landscape/portal/public/app.js), [atlas](immune_atlas/public/atlas52.js), [program landscape](single_cell/workbook/workspace.js) | Use `/classic#atlas` or `/classic#landscape`. The separate [cluster wheel](cellular_landscape/release/Atlas_clusters_19.html) supplies HTML and a script for the grouped subtype view. |
| HiMOAgent | [Research and replay](agent_tools/public/agent65.js), [chat](frontend/portal/chat66.js), [drawer](frontend/portal/agent37.js), [memory](frontend/agent_context/memory66.js) | The research page and slide-out panel share the answer renderer. The [earlier agent interface](clinical_and_agent_studies/portal/index.html) remains at `/agent`. |
| Matrix analysis | [Template](reference_mapping/portal/workspace.html), [interface](frontend/workspace/workspace47.js), [worker](frontend/workspace/workcalc47.js), [scores](matrix_workspace/refs/score47.js) | The dedicated worker parses local files, calculates QC summaries and runs comparisons. The full portal also provides RNA scoring and cluster matching. |
| Single-cell mapping | [Template](reference_mapping/portal/mapping.html), [client](frontend/mapping/map51.js), [server](reference_mapping/portal/api51.py) | This feature requires a server-side mapping reference. The user must consent before submitting a de-identified file for temporary processing. |
| Spatial and molecular views | [Spatial RNA](frontend/portal/spatial30.js), [spatial protein and tools](frontend/models/tools46.js), [bulk assays](frontend/assays/bk31.js) | The client reads the selected study, section or contrast from the URL and queries the corresponding data service. |

The [HTTP handler](backend/portal31/server31.py) and [navigation frame](annotations/navigation58.py) assemble pages and add shared controls. [Server-side packaging](clinical_queries/perf/perf70.py) combines compatible scripts and styles in memory. Edit the component files in the manifest. Preserve the load order, script tags and worker URLs. The lookup files include small public reference summaries used by browser tools. Some are fetched as JSON despite their `.js` suffix. Their bytes may be checked by the client.

## Prepare the full portal

Follow the [server guide](README.md) for the Python environment and matching data release. For a local data store containing the module directories, prepare a fresh runtime outside the checkout.

```bash
python3 -B web/prepare.py --data-root /path/to/data --output /path/to/runtime
python3 -B /path/to/runtime/backend/portal31/server31.py --port 8080
```

Start the portal on a different port if the preview is still running. Open the server URL in a browser. HTML files opened directly from disk lack the server's routing, script injection and API responses.

Preparation invokes [build_workspace.py](build_workspace.py) to turn the [16 public workspace inputs](workspace_inputs.tsv) into 11 worker resources. These include the rank reference, eight examples and two compatibility aliases. The script verifies every input against its pinned SHA-256 value. To populate just these inputs and scripts in a separate directory from the public portal, use the optional command below.

```bash
python3 -B web/build_workspace.py /path/to/workspace-data --download
```

The command fetches only missing files. Existing mismatched files cause an error. This command supplies the browser reference and examples only. The atlas, study APIs, HiMOAgent backend, mapping model and downloadable archives require their own resources. The optional public examples, study-specific data and generated archives are separate from the synthetic offline preview.
