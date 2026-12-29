#!/usr/bin/env bash
set -eu -o pipefail
cd "$(dirname "$0")"
mkdir -p logs
export PYTHONHASHSEED=1 OPENBLAS_NUM_THREADS=1 OMP_NUM_THREADS=1 NUMPY_MADVISE_HUGEPAGE=0 PYTHONDONTWRITEBYTECODE=1
one(){ local src="$1"; python3 -u "${src}.py" >"logs/${src}.log" 2>&1 || { tail -30 "logs/${src}.log" >&2; exit 1; }; }
one genome
one donors
one lineages
one transfer
if [ "${EXTRACT_KIDNEY:-0}" = 1 ] || [ ! -f renal.npz ]; then one kidney_extract; fi
one renal_design
Rscript --vanilla renal.R > logs/renal.log 2>&1
one renal_focus
one audit
cat verification.json
