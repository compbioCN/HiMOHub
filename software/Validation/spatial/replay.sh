#!/usr/bin/env bash
set -euo pipefail
cd "$(dirname "$0")"
export OPENBLAS_NUM_THREADS=1 OMP_NUM_THREADS=1
python -B analyze.py
python -B specificity.py
python -B lineage.py
python -B audit.py
