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

The [route manifest](frontend.tsv) maps each canonical resource URL to the source selected by the Python server. Paths are relative to this directory. The numbered directories preserve the server's import paths and resource names. Each route has one active version. The portal uses plain JavaScript and CSS with no npm build step.

| Page or feature | Source | How it works |
| --- | --- | --- |
| Home, catalog, gene, analysis and study pages | [Template](HiMOHub_step50/assets/index.html), [router](HiMOHub_step425/public/main.js), [catalog](HiMOHub_step390/public/catalog.js), [study](HiMOHub_step398/public/study44.js) | The server supplies a shared HTML shell. The URL selects the view and the client loads data through same-origin API calls. |
| Cell Atlas and Programs | [Classic template](HiMOHub_step27/portal/public/index.html), [hash router](HiMOHub_step27/portal/public/app.js), [atlas](HiMOHub_step69/public/atlas52.js), [program landscape](HiMOHub_step67/workbook/workspace.js) | Use `/classic#atlas` or `/classic#landscape`. The separate [cluster wheel](HiMOHub_step27/release/Atlas_clusters_19.html) supplies HTML and a script for the grouped subtype view. |
| HiMOAgent | [Research and replay](HiMOHub_step426/public/agent65.js), [chat](HiMOHub_step425/public/chat66.js), [drawer](HiMOHub_step425/public/agent37.js), [memory](HiMOHub_step205/public/memory66.js) | The research page and slide-out panel share the answer renderer. The [earlier agent interface](HiMOHub_step29/portal/index.html) remains at `/agent`. |
| Matrix analysis | [Template](HiMOHub_step51/portal/workspace.html), [interface](HiMOHub_step323/public/workspace47.js), [worker](HiMOHub_step323/public/workcalc47.js), [scores](HiMOHub_step47/refs/score47.js) | The dedicated worker parses local files, calculates QC summaries and runs comparisons. The full portal also provides RNA scoring and cluster matching. |
| Single-cell mapping | [Template](HiMOHub_step51/portal/mapping.html), [client](HiMOHub_step201/public/map51.js), [server](HiMOHub_step51/portal/api51.py) | This feature requires a server-side mapping reference. The user must consent before submitting a de-identified file for temporary processing. |
| Spatial and molecular views | [Spatial RNA](HiMOHub_step425/public/spatial30.js), [spatial protein and tools](HiMOHub_step243/public/tools46.js), [bulk assays](HiMOHub_step424/public/bk31.js) | The client reads the selected study, section or contrast from the URL and queries the corresponding data service. |

The [HTTP handler](HiMOHub_step30/portal31/server31.py) and [navigation frame](HiMOHub_step58/navigation58.py) assemble pages and add shared controls. [Server-side packaging](HiMOHub_step70/perf/perf70.py) combines compatible scripts and styles in memory. Edit the component files in the manifest. Preserve the load order, script tags and worker URLs. The lookup files include small public reference summaries used by browser tools. Some are fetched as JSON despite their `.js` suffix. Their bytes may be checked by the client.

## Prepare the full portal

Follow the [server guide](README.md) for the Python environment and matching data release. For a local data store containing the numbered directories, prepare a fresh runtime outside the checkout.

```bash
python3 -B web/prepare.py --data-root /path/to/data --output /path/to/runtime
python3 -B /path/to/runtime/HiMOHub_step30/portal31/server31.py --port 8080
```

Start the portal on a different port if the preview is still running. Open the server URL in a browser. HTML files opened directly from disk lack the server's routing, script injection and API responses.

Preparation invokes [build_workspace.py](build_workspace.py) to turn the [16 public workspace inputs](workspace_inputs.tsv) into 11 worker resources. These include the rank reference, eight examples and two compatibility aliases. The script verifies every input against its pinned SHA-256 value. To populate just these inputs and scripts in a separate directory from the public portal, use the optional command below.

```bash
python3 -B web/build_workspace.py /path/to/workspace-data --download
```

The command fetches only missing files. Existing mismatched files cause an error. This command supplies the browser reference and examples only. The atlas, study APIs, HiMOAgent backend, mapping model and downloadable archives require their own resources. The optional public examples, study-specific data and generated archives are separate from the synthetic offline preview.
