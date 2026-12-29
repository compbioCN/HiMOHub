#!/usr/bin/env bash
set -euo pipefail
cd "$(dirname "$0")"
mkdir -p logs
export OPENBLAS_NUM_THREADS=1 OMP_NUM_THREADS=1 NUMPY_MADVISE_HUGEPAGE=0 PYTHONDONTWRITEBYTECODE=1
for src in scans oral_spatial oral_score oral_lipids specificity finalize
do
  python3 -u "$src.py" >"logs/$src.log" 2>&1 || { tail "logs/$src.log" >&2; exit 1; }
done
cat verification.json
