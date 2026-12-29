#!/bin/bash
set -euo pipefail
cd "$(dirname "$0")"
umask 077
export OPENBLAS_NUM_THREADS=1 OMP_NUM_THREADS=1 MKL_NUM_THREADS=1 NUMPY_MADVISE_HUGEPAGE=0 PYTHONDONTWRITEBYTECODE=1
lp(){ python3 ../scripts/launch.py python3 -u "$@"; }
case "${1:-}" in
 --audit) lp audit.py; exit ;;
 --all) unset TXWORK;mkdir -p logs;sha256sum --quiet -c inputs.sha256
  if test -e work;then echo 'Use a clean working copy with no existing work/';exit 2;fi
  bash matrices.sh
  bash skinrank.sh >work/skin.log 2>&1
  lp extend.py
  python3 ../scripts/launch.py Rscript work/supp.R >work/supp.log
  lp common.py >work/cache.log
  cp work/{rank,supp,skin,cache,stage,prep}.log logs/
  mv old_markers.tsv work/
  ;;
 --rerank) test -d "${TXWORK:-work}" ;;
 *) echo 'bash run.sh --all | --rerank | --audit';exit 2 ;;
esac
for panel in '' --cohort_inventory;do
  lp scores.py $panel
  lp recovery.py $panel
  lp tests.py $panel
done
lp audit.py
