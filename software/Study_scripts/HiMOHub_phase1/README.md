# Phase 1 · Source registry and file QC

Start in a private working copy of this directory. The registry links public project accessions,
files and disease labels. It retains ambiguous links and distinguishes a planned file from a
readable object. Treat inputs as read-only. Use Python 3.11+, h5py, NumPy, openpyxl, GNU
Bash, gzip and bsdtar. Keep Python assertions enabled.

## Input layout

Set `HIMOHUB_SOURCE` to the absolute directory containing the original inventory snapshots
(the default is the parent directory). The scripts expect the following files.

* `HiMOHub_bamboo_root_v3.tar.gz` contains `hi_download/manifest.jsonl.gz`.
* `HiMOHub_resume_v4.pyz` supplies `targets.json` as a ZIP member.
* The three inventory and disease ZIPs match `*仅下游*.zip`, `HiMOHub_60病种*zip`
  and `HiMOHub_下载文件与*zip`. Supply one matching file for each pattern.
* `HIMOHUB_DOWNSTREAM` points to the local object store containing `objects/`.
  The default is `HiMOHub_downstream` beneath the source directory.

The snapshots, downloaded objects and generated records are external to this repository.
Recreate a clean working directory before each run. Never publish generated tables or logs.

```bash
bash scripts/run.sh
python3 scripts/inspect_registry.py --table coverage
```

The runner orders registration, inspection, GEO and HDF5 metadata extraction, study links,
paired-design checks, matrix and assay review, then SQLite and report generation.
The main outputs are `tables/manifest.tsv`, `tables/links.tsv` and `HiMOHub_phase1.sqlite`.
Keep the database together with its tables and the input locations it references.
Continue with [bulk discovery](../HiMOHub_phase2/README.md).
