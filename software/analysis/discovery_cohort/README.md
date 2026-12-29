# Discovery panel and within-study validation

The original [analysis plan](design/analysis_plan.md) and its checksum precede differential
testing. The discovery cohorts cover colon, synovium and skin. Genes must pass each
study's BH threshold of 0.05 and absolute log2 effect threshold of 0.5 in a common
direction. The resulting [101-gene panel](design/frozen_panel.tsv) is fixed before
scoring the other cohorts. Scores use within-sample expression percentiles.

Use a private copy with the [registry registry](../source_registry/README.md) and its
source objects available. Set `HIMO_REGISTRY` to the absolute SQLite path if the registry
is outside the adjacent phase folder. Supply the original `annotation/sources/` platform
files. The optional `annotation/fetch_platforms.py` retrieves GEO platform data over the
network. The intake step can rebuild its header cache. Exact replay also compares
`design/sources.tsv`, `design/samples.tsv` and `design/analyses.tsv` with the original
snapshot. Those private files must be restored before invoking the full runner.

Use Python 3.11+, NumPy, SciPy, openpyxl, GNU Bash, coreutils and R with data.table, DBI,
RSQLite, digest, edgeR, limma and matrixStats. Leave Python assertions enabled.

```bash
sha256sum -c design/plan.sha256
bash scripts/run.sh ../replay-discovery_cohort
```

The runner requires an unused output path. It prepares designs and the gene reference,
fits discovery and validation models, checks the panel, runs sensitivity analyses
and builds `HiMOHub_bulk.sqlite`. The generated files stay outside the code release.
For the next stage see [study atlas](../study_atlas/README.md).
