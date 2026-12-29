#!/usr/bin/env bash
set -euo pipefail
cd "$(dirname "$0")"
umask 077
export PYTHONDONTWRITEBYTECODE=1 OPENBLAS_NUM_THREADS=1 OMP_NUM_THREADS=1 NUMPY_MADVISE_HUGEPAGE=0
unset EXTRA WORK
mkdir -p work logs
sha256sum -c inputs.sha256
python3 stage.py >logs/stage.log 2>&1
python3 prep.py >logs/prep.log 2>&1
Rscript rank.R >logs/rank.log 2>&1
if grep -q "^ERROR" logs/rank.log;then grep '^ERROR' logs/rank.log;exit 1;fi
python3 design.py
python3 stats.py >logs/analysis.log
python3 controls.py >logs/controlled.log
python3 replicate.py >logs/rep.log
python3 response.py >logs/response.log
python3 additional.py >logs/additional.log
python3 extra_ad.py >logs/extra_ad.log
python3 extra_ra.py >logs/extra_ra.log
python3 audit.py >logs/audit.log
cat audit.json
