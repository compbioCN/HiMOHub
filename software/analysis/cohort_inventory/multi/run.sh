#!/bin/bash
set -euo pipefail
cd "$(dirname "$0")"
umask 077
export OPENBLAS_NUM_THREADS=1 MKL_NUM_THREADS=1 OMP_NUM_THREADS=1 PYTHONDONTWRITEBYTECODE=1 NUMPY_MADVISE_HUGEPAGE=0
python3 -c 'import h5py'
MM_CACHE="$(mktemp -d -t himo7multi.XXXXXXXX)"
export MM_CACHE
trap 'rm -rf -- "$MM_CACHE"' EXIT
run_stage(){ python3 ../scripts/launch.py "$@"; }
run_stage Rscript cg.R
for args in "" "--new";do
 for stage in layers spatial genetics protein spot; do run_stage python3 "$stage.py" $args;done
done
run_stage python3 combine.py
run_stage python3 sensitivity.py --new
