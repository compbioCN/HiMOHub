#!/usr/bin/env bash
# Always build in a new directory. Treat all input archives as read-only.
set -euo pipefail
umask 077
cd "$(dirname "$0")/.."
if [[ -e source_registry.sqlite || -e tables/manifest.tsv ]]; then
  printf '%s\n' 'Outputs already exist. Copy scripts into a new working directory.' >&2
  exit 1
fi
export HIMOHUB_SOURCE="${HIMOHUB_SOURCE:-$(cd .. && pwd -P)}"
export PYTHONDONTWRITEBYTECODE=1
export OPENBLAS_NUM_THREADS=1
mkdir -p logs report tables
python3 -c 'import h5py, numpy, openpyxl, sys; assert sys.version_info >= (3,11) and __debug__'
command -v bsdtar >/dev/null
for s in 01_register 02_probe 03_geo 05_h5 06_public_samples 04_studies 07_repair 08_pairs 08b_pilot_qc 08c_oral 09_mtx 09b_mtx_names 10_assays 11_registry 12_database 13_report; do
  echo "$(date -u '+%F %T') UTC   $s"
  options=()
  if [[ "$s" = 05_h5 ]]; then options+=(--workers 6); fi
  python3 -u "scripts/$s.py" "${options[@]}" 2>&1 | tee "logs/$s.log"
done
