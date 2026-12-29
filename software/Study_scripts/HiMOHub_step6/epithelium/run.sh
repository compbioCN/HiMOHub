#!/usr/bin/env bash
set -euo pipefail
cd "$(dirname "$0")"
umask 077
export TMP="$(mktemp -d -t himo-epi.XXXXXXXX)"
trap 'rm -f "$TMP/donors.json"; rmdir "$TMP"' EXIT
export PYTHONDONTWRITEBYTECODE=1 NUMPY_MADVISE_HUGEPAGE=0 OPENBLAS_NUM_THREADS=1 OMP_NUM_THREADS=1
python3 -c 'import h5py'
for script in donors sc sensitivity serum catalog clinical; do
    python3 -u "$script.py"
done
python3 -u verify.py --record
python3 -u verify.py
