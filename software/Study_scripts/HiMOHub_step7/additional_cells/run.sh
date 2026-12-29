#!/usr/bin/env bash
set -euo pipefail
cd "$(dirname "$0")"
umask 077
export PYTHONDONTWRITEBYTECODE=1 OPENBLAS_NUM_THREADS=1 OMP_NUM_THREADS=1 MKL_NUM_THREADS=1 NUMPY_MADVISE_HUGEPAGE=0
unset MISSING RETRY_CRC
for step in extract_new archive zipped final; do
  python3 ../scripts/launch.py python3 -u "${step}.py"
done
python3 ../scripts/launch.py python3 verify.py
