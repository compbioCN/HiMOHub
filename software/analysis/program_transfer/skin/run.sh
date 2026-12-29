#!/bin/bash
set -euo pipefail
cd "$(dirname "$0")"
umask 077
export OPENBLAS_NUM_THREADS=1 OMP_NUM_THREADS=1 PYTHONDONTWRITEBYTECODE=1 NUMPY_MADVISE_HUGEPAGE=0 TZ=UTC
DK=$(mktemp -d -t himo6skin.XXXXXXXX)
export DK
trap 'rm -rf -- "$DK"' EXIT
run_step() { python3 ../../bulk_contrasts/scripts/launch.py "$@"; }
run_step python3 stage.py
run_step python3 ae.py
run_step python3 samples.py
run_step Rscript expr.R
run_step Rscript ranks.R
run_step python3 train.py
run_step python3 analysis.py
run_step python3 sensitivity.py
run_step Rscript logcheck.R
run_step python3 secondary.py
run_step python3 verify.py
run_step Rscript plot.R
