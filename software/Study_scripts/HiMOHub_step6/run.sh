#!/usr/bin/env bash
set -euo pipefail
umask 077
cd "$(dirname "$0")"
mkdir -p logs report atlas
export OPENBLAS_NUM_THREADS=1 MKL_NUM_THREADS=1 OMP_NUM_THREADS=1 PYTHONDONTWRITEBYTECODE=1 NUMPY_MADVISE_HUGEPAGE=0 TZ=UTC
execute_module(){ python3 scripts/launch.py python3 -u "scripts/$1.py"; }
if [[ "${1:-}" == "--all" ]];then
  bash reference/run.sh
  bash epithelium/run.sh
  bash skin/run.sh
  for name in base discover disjoint transfer coordination robust continuum ileum; do
    execute_module "$name" >"logs/$name.log"
  done
  execute_module repeat >logs/repeat.log
elif [[ "${1:-}" != "--report" ]];then
  echo 'bash run.sh --report or bash run.sh --all'
  exit 2
fi
if [[ "${1:-}" == "--all" ]];then Rscript scripts/verify.R;fi
execute_module database
execute_module check
execute_module workbook
execute_module figures
bash scripts/versions.sh >report/software.txt
if [[ "${RENDER_PDF:-0}" == 1 ]];then node scripts/render.cjs;fi
