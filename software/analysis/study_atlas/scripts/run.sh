#!/usr/bin/env bash
# Rebuild in a new directory. Existing source objects are read-only.
set -euo pipefail
umask 077
src=$(cd "$(dirname "$0")/.." && pwd -P)
if [[ $# != 2 || ( $1 != --from-counts && $1 != --from-h5ad ) ]]; then
 echo 'Usage: bash scripts/run.sh --from-counts|--from-h5ad NEW_DIRECTORY' >&2
 exit 2
fi
export OPENBLAS_NUM_THREADS=1 OMP_NUM_THREADS=1 NUMPY_MADVISE_HUGEPAGE=0 PYTHONDONTWRITEBYTECODE=1 TZ=UTC
export HIMO_SOURCE_REGISTRY="${HIMO_SOURCE_REGISTRY:-$src/../source_registry}" HIMO_DISCOVERY_COHORT="${HIMO_DISCOVERY_COHORT:-$src/../discovery_cohort}"
HIMO_SOURCE_REGISTRY=$(realpath "$HIMO_SOURCE_REGISTRY")
HIMO_DISCOVERY_COHORT=$(realpath "$HIMO_DISCOVERY_COHORT")
export HIMOHUB_SOURCE_REGISTRY="$HIMO_SOURCE_REGISTRY" HIMOHUB_DISCOVERY_COHORT="$HIMO_DISCOVERY_COHORT"
python3 -c 'import h5py'
python3 -c 'import h5py, numpy, scipy, openpyxl;assert __debug__'
mkdir -- "$2"; cd "$2"
mkdir analysis report logs work
export SC_CACHE="$PWD/work"
cp -R "$src"/{scripts,bulk,multi,inventory} .
mapfile -t jobs < <(awk -F '\t' 'NR>1{print $1}' scripts/cohorts.tsv)
if [[ $1 == --from-h5ad ]]; then
 mapfile -t tags < <(awk -F '\t' 'NR>1{print $2}' scripts/cohorts.tsv | sort -u)
 python3 scripts/sources.py "${tags[@]}" > logs/sources.log
 python3 -u scripts/01_cells.py "${jobs[@]}" >logs/cells.log
else
 python3 - "$src" <<'PY'
import csv,shutil,sys,numpy as np
from pathlib import Path
from scipy.sparse import load_npz
for r in csv.DictReader(open('scripts/cohorts.tsv'),delimiter='\t'):
 j=r['job'];a=Path('analysis',j);a.mkdir()
 for name in ('counts.npz','cell_types.tsv','pseudobulk.tsv','features.tsv.gz','qc.tsv','summary.tsv'):
  shutil.copyfile(Path(sys.argv[1])/a/name,a/name)
 data=load_npz(a/'counts.npz')
 with open('work/'+j+'.bin','wb') as dest:
  for i in range(0,data.shape[0],96):data[i:i+96].toarray().astype('<i4').tofile(dest)
PY
fi
Rscript scripts/02_fit.R "${jobs[@]}" > logs/fit.log
python3 scripts/03_summarize.py
cmp "$src/analysis/summary.tsv" analysis/summary.tsv
Rscript scripts/04_state.R > logs/state.log
python3 scripts/05_database.py
python3 scripts/06_check_queries.py > logs/query_checks.json
python3 scripts/07_audit.py
python3 scripts/08_workbook.py
Rscript scripts/09_figure.R
echo "Rebuilt in $PWD"
