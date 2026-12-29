#!/usr/bin/env bash
# Run in a new folder. Use the frozen registry and discovery inputs and original files.
set -eu -o pipefail
umask 077
here=$(cd "$(dirname "$0")/.." && pwd -P)
if [[ $# -ne 1 ]]; then echo "Usage: bash scripts/run.sh NEW_DIR" >&2; exit 2; fi
export HIMOHUB_SOURCE_REGISTRY="${HIMOHUB_SOURCE_REGISTRY:-$here/../../source_registry}"
export HIMOHUB_DISCOVERY_COHORT="${HIMOHUB_DISCOVERY_COHORT:-$here/../../discovery_cohort}"
export OPENBLAS_NUM_THREADS=1 OMP_NUM_THREADS=1 TZ=UTC PYTHONDONTWRITEBYTECODE=1
mkdir -- "$1"
cd -- "$1"
cp -R "$here"/{scripts,sources} .
mkdir logs work
python3 scripts/map.py >logs/map.log
cmp platforms.tsv "$here/platforms.tsv"
python3 scripts/stage.py >logs/stage.log
cmp staged.tsv "$here/staged.tsv"
python3 scripts/design.py >logs/design.log
cmp design.tsv "$here/design.tsv"
pids=()
for n in {0..4}; do
 Rscript scripts/models.R "$n" 5 >"logs/fit$n.log" 2>&1 &
 pids+=($!)
done
for pid in "${pids[@]}"; do wait "$pid"; done
python3 scripts/summarize.py >logs/summary.log
python3 scripts/verify.py >logs/verify.log
echo "Built new bulk results. Private intermediates are in work/."
