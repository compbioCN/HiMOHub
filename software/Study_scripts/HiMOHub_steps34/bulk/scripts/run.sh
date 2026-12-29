#!/usr/bin/env bash
# Run inside a replica of the bulk directory at the same directory depth.
set -euo pipefail
umask 077
cd "$(dirname "$0")/.."
export PYTHONDONTWRITEBYTECODE=1 OMP_NUM_THREADS=1 OPENBLAS_NUM_THREADS=1 NUMPY_MADVISE_HUGEPAGE=0
export HIMO_WORK="$(mktemp -d -t himohub34bulk.XXXXXXXX)"
mkdir -p logs
printf '%s\n' "$HIMO_WORK"
sha256sum -c scripts/inputs.sha256
gzip -dc ../../HiMOHub_phase3_final/bulk/array_map.tsv.gz > "$HIMO_WORK/array_map.tsv"
python3 scripts/screen.py >logs/screen.log
python3 scripts/profile.py
python3 scripts/stage.py all >logs/stage.log
python3 scripts/matrix.py >logs/matrix.log
python3 scripts/new.py
python3 scripts/design.py
sha256sum -c scripts/staged.sha256
cp "$HIMO_WORK/samples.tsv" all_design_members.tsv
bash scripts/fit.sh >logs/failed.log
python3 scripts/overlap.py >logs/overlap.log
python3 scripts/summarize.py >logs/summary.log
python3 scripts/verify.py >logs/verify.log
python3 scripts/descriptive.py >logs/descriptive.log
python3 scripts/refresh.py >logs/refresh.log
