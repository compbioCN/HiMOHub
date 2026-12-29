#!/bin/bash
set -euo pipefail
umask 077
cd "$(dirname "$0")"
export NUMPY_MADVISE_HUGEPAGE=0 OPENBLAS_NUM_THREADS=1 OMP_NUM_THREADS=1 PYTHONDONTWRITEBYTECODE=1 TZ=UTC
python3 -c 'import h5py'
export GEOCACHE="${GEOCACHE:-$(mktemp -d -t himo_combat.XXXXXXXX)}"
export SC_CACHE="$GEOCACHE"
echo "$GEOCACHE"
mkdir -p analysis logs
python3 -u select_combat.py
python3 -u fit.py
python3 -u summarize.py analysis
python3 -u export.py
Rscript --vanilla scripts/04_state.R
python3 -u robustness.py
python3 -u verify.py
