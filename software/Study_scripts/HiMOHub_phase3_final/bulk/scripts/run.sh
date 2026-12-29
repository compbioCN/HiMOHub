#!/usr/bin/env bash
set -euo pipefail
umask 077
cd "$(dirname "$0")/.."
export PYTHONDONTWRITEBYTECODE=1 OMP_NUM_THREADS=1 OPENBLAS_NUM_THREADS=1 NUMPY_MADVISE_HUGEPAGE=0
export HIMO_WORK="${HIMO_WORK:-$(mktemp -d -t himohub_bulk.XXXXXXXX)}"
mkdir -p "$HIMO_WORK" logs
if [ -n "$(find "$HIMO_WORK" -mindepth 1 -maxdepth 1 -print -quit)" ]; then echo 'HIMO_WORK must be empty to avoid stale fits' >&2; exit 2; fi
printf 'Working directory %s\n' "$HIMO_WORK"
sha256sum -c scripts/input.sha256
gzip -dc array_map.tsv.gz > "$HIMO_WORK/array_map.tsv"
for kind in priority extra wide tail; do
 python3 scripts/stage.py "$kind" >"logs/$kind.log"
done
python3 scripts/matrix.py > logs/screen.log
sha256sum -c scripts/staged.sha256
python3 scripts/design.py
unset SKIP_DONE LOAD_ONLY
bash scripts/fit.sh
python3 scripts/overlap.py > logs/overlap.log
python3 scripts/summarize.py > logs/summary.log
python3 scripts/reuse.py > logs/reuse.log
python3 scripts/candidates.py
Rscript scripts/controlled.R > logs/controlled.log
python3 scripts/verify.py | tee logs/verify.log
