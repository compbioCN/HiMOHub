#!/usr/bin/env bash
set -euo pipefail
cd "$(dirname "$0")"/..
export OPENBLAS_NUM_THREADS=1 OMP_NUM_THREADS=1 PYTHONDONTWRITEBYTECODE=1 NUMPY_MADVISE_HUGEPAGE=0
for k in donors scores synthesis subtypes transfer checks; do
 python3 scripts/launch.py python3 -u scripts/"$k".py >logs/"$k".log 2>&1 || { tail logs/"$k".log;exit 1; }
done
