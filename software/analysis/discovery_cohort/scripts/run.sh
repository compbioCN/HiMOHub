#!/usr/bin/env bash
# Fixed 2026-12-17 inputs. Keep the source snapshot and existing analyses intact.
set -euo pipefail
umask 077
src=$(cd "$(dirname "$0")/.." && pwd -P)
if [[ $# != 1 ]]; then
  echo "Usage: bash scripts/run.sh NEW_DIRECTORY" >&2
  exit 2
fi
registry="${HIMO_REGISTRY:-$src/../source_registry/source_registry.sqlite}"
test -r "$registry"
HIMO_REGISTRY=$(realpath "$registry")
HIMOHUB_SOURCE_REGISTRY=$(dirname "$HIMO_REGISTRY")
export HIMO_REGISTRY HIMOHUB_SOURCE_REGISTRY
test -r "$HIMOHUB_SOURCE_REGISTRY/tables/diseases.tsv"
export PYTHONDONTWRITEBYTECODE=1 TZ=UTC OPENBLAS_NUM_THREADS=1 OMP_NUM_THREADS=1
mkdir -- "$1"
cd -- "$1"
mkdir -p annotation design evidence intake logs report results work
cp -R "$src/scripts" .
cp "$src"/intake/*.py intake/
if [[ -f "$src/intake/header_cache.jsonl.gz" ]]; then
  cp "$src/intake/header_cache.jsonl.gz" intake/
fi
cp -R "$src"/annotation/{*.py,sources} annotation/
cp "$src"/evidence/*.py evidence/
cp "$src"/design/{analysis_plan.md,plan.sha256} design/
if [[ -f "$src/README.md" ]]; then cp "$src/README.md" .; fi
export HIMO_CACHE="$PWD/work"
sha256sum -c design/plan.sha256
echo "Checking the registry registry, headers and array annotations"
(cd intake && python3 scan.py >scan.log && python3 inventory.py >inventory.log && python3 overlap.py >overlap.log)
(cd annotation && python3 build_mapping.py && python3 control_overlap.py) >logs/annotation.log
python3 evidence/verify_paired_sources.py --source_registry-db "$HIMO_REGISTRY" >logs/paired_sources.log
python3 scripts/01_design.py >logs/design.log
cmp "$src/design/sources.tsv" design/sources.tsv
cmp "$src/design/samples.tsv" design/samples.tsv
cmp "$src/design/analyses.tsv" design/analyses.tsv
echo "Fitting discovery subsets"
Rscript scripts/02_models.R UC_colon RA_synovium PSO_lesion >logs/discovery.log 2>&1
Rscript scripts/03_freeze.R >logs/freeze.log
sha256sum design/frozen_panel.tsv results/discovery_universe.tsv.gz > design/freeze.sha256
# Check membership and weights. Save new (platform-specific) numerical hashes alongside the new results.
python3 - "$src" <<'PY'
import csv,sys
from pathlib import Path
def panel(p):
    with (p/'design/frozen_panel.tsv').open() as f:
        return {r['symbol']:(r['direction'],r['weight']) for r in csv.DictReader(f,delimiter='\t')}
if panel(Path('.'))!=panel(Path(sys.argv[1])):raise RuntimeError('Panel changed. Review before scoring.')
PY
echo "Fitting context, longitudinal and gingival subsets"
Rscript scripts/02_models.R RA_tx UC_tx PSO_tx_skin PSO_tx_blood PSO_tx_repeat >logs/paired.log 2>&1 &
paired_pid=$!
Rscript scripts/02_models.R UC_baseline CD_rectum HS_blood PSO_blood ASTH_central ASTH_peripheral PD_RNA PD_RNA_2 PD_sites PD_replace >logs/other.log 2>&1
wait "$paired_pid"
sha256sum -c design/freeze.sha256
echo "Scoring and auditing"
Rscript scripts/04_score.R >logs/score.log
Rscript scripts/05_sensitivity.R >logs/norm.log
python3 scripts/06b_sensitivity.py >logs/sensitivity.log
Rscript scripts/06c_influence.R >logs/influence.log
Rscript scripts/06d_panel_dependence.R >logs/panel_dependence.log
python3 scripts/06_verify.py >logs/independent_verify.log
Rscript scripts/07_qc_figures.R >logs/qc_plots.log
python3 scripts/08_workbook.py
Rscript scripts/09_overview.R
python3 scripts/10_database.py
python3 scripts/query.py --joint
echo "Rebuilt in $PWD. Extracted input tables for local reruns are under work/."
