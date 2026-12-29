#!/usr/bin/env bash
set -euo pipefail
cd "$(dirname "$0")"
export NUMPY_MADVISE_HUGEPAGE=0 OPENBLAS_NUM_THREADS=1 OMP_NUM_THREADS=1 PYTHONDONTWRITEBYTECODE=1
mkdir -p input logs
for part in catalog descriptive review audit; do
 python3 "$part.py" > "logs/$part.log" 2>&1 || { tail -30 "logs/$part.log" >&2; exit 1; }
done
cat verification.json
