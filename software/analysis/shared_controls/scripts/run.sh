#!/usr/bin/env bash
# Restore in an empty working directory. The frozen source folders stay untouched.
set -euo pipefail
umask 077
if [[ $# != 2 || ( $1 != --from-counts && $1 != --from-h5ad ) ]]; then
 echo 'Usage: bash scripts/run.sh --from-counts|--from-h5ad NEW_DIRECTORY' >&2
 exit 2
fi
src=$(cd "$(dirname "$0")/.." && pwd -P)
export HIMO_SOURCE_REGISTRY="${HIMO_SOURCE_REGISTRY:-$src/../source_registry}" HIMO_STUDY_ATLAS="${HIMO_STUDY_ATLAS:-$src/../study_atlas}"
HIMO_SOURCE_REGISTRY=$(realpath "$HIMO_SOURCE_REGISTRY")
HIMO_STUDY_ATLAS=$(realpath "$HIMO_STUDY_ATLAS")
export OPENBLAS_NUM_THREADS=1 OMP_NUM_THREADS=1 NUMPY_MADVISE_HUGEPAGE=0 PYTHONDONTWRITEBYTECODE=1 TZ=UTC
python3 -c 'import h5py'
python3 -c 'import numpy,scipy,openpyxl;assert __debug__'
mkdir -- "$2"
cd "$2"
export SC_CACHE="$PWD/work"
mkdir work analysis logs report inventory
cp -R "$src"/{geo,bulk,multi,scripts} .
python3 scripts/00_review.py
mapfile -t jobs < <(awk -F '\t' 'NR>1{print $1}' scripts/cohorts.tsv)
mapfile -t other < <(awk -F '\t' 'NR>1{print $1}' geo/analysis/summary.tsv)
if [[ $1 == --from-h5ad ]];then
 mapfile -t files < <(awk -F '\t' 'NR>1{print $2}' scripts/cohorts.tsv|sort -u)
 python3 scripts/sources.py "${files[@]}" >logs/stage.log
 gzip -dc work/03ae2c.h5ad >work/03ae2c.unpacked
 python3 scripts/01_cells.py "${jobs[@]}" >logs/cells.log
 python3 scripts/filter_controls.py ADem_cortex Park_cortex
else
 for j in "${jobs[@]}";do python3 scripts/prepare.py "$src/analysis/$j";done
fi
for j in "${other[@]}";do python3 scripts/prepare.py "geo/analysis/$j";done
Rscript scripts/02_fit.R "${jobs[@]}" "${other[@]}" >logs/fit.log
python3 scripts/03_summary.py
Rscript scripts/04_state.R >logs/state.log
python3 scripts/05_shared.py >logs/shared.log
python3 scripts/08_verify.py
python3 scripts/06_database.py
python3 scripts/07_test.py
Rscript scripts/09_figure.R
Rscript scripts/10_matrix.R
python3 scripts/11_report.py
python3 scripts/12_reader.py
echo "Rebuilt in $PWD"
