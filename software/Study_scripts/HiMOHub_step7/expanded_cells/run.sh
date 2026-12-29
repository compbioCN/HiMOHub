#!/usr/bin/env bash
set -euo pipefail
cd "$(dirname "$0")"
umask 077
export PYTHONDONTWRITEBYTECODE=1 OPENBLAS_NUM_THREADS=1 OMP_NUM_THREADS=1 MKL_NUM_THREADS=1 NUMPY_MADVISE_HUGEPAGE=0
module(){ python3 ../scripts/launch.py python3 -u "$@"; }
if [ "${1:-}" = "--extract" ];then
 module extract.py mtx "${MTX_WORKERS:-8}" >mtx.log
 module extract.py h5 "${H5_WORKERS:-4}" >h5.log
fi
module audit.py >audit.log
module links.py
module spotcheck.py
module test.py
