#!/usr/bin/env bash
set -euo pipefail
cd "$(dirname "$0")"
umask 077
export PYTHONDONTWRITEBYTECODE=1 OPENBLAS_NUM_THREADS=1 OMP_NUM_THREADS=1 MKL_NUM_THREADS=1 NUMPY_MADVISE_HUGEPAGE=0
module(){ python3 ../scripts/launch.py python3 -u "$1.py"; }
module jobs
if [ "${1:-}" = "--full" ]; then
 module libraries >h5.log
 module market >mtx.log
 module obs >obs.log
 module preview
fi
test -s h5_counts.npz
test -s mtx_counts.npz
test -s obs_profiles.tsv.gz
test -s table_preview.tsv
module catalog
module scores
module qa
