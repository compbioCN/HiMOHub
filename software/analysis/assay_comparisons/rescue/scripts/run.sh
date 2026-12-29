#!/usr/bin/env bash
set -euo pipefail
cd "$(dirname "$0")/.."
umask 077
export PYTHONDONTWRITEBYTECODE=1 OPENBLAS_NUM_THREADS=1 OMP_NUM_THREADS=1 NUMPY_MADVISE_HUGEPAGE=0
unset HIMO_WORK HIMOHUB_DISCOVERY_COHORT
mkdir -p work logs
python3 scripts/check.py
python3 scripts/screen.py
sha256sum -c scripts/dependencies.sha256
python3 scripts/extract_nmo.py >logs/extract.log
python3 scripts/design.py
Rscript scripts/fit.R >logs/R.log 2>&1
python3 scripts/ko.py >logs/ko.log
Rscript scripts/ko.R >>logs/ko.log
python3 scripts/oc_proxy.py >logs/proxy.log
python3 scripts/diversity.py
python3 scripts/assemble.py >logs/report.json
python3 scripts/audit.py
