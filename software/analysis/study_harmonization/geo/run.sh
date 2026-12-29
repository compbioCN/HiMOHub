#!/bin/bash
# Recompute in a fresh output directory. Source snapshots stay read only.
set -euo pipefail
umask 077
root="$(cd "$(dirname "$0")" && pwd -P)"
export HIMOHUB_SOURCE_REGISTRY="${HIMOHUB_SOURCE_REGISTRY:-$root/../../source_registry}"
export HIMOHUB_STUDY_ATLAS="${HIMOHUB_STUDY_ATLAS:-$root/../../study_atlas}"
export PREVIOUS_GEO="${PREVIOUS_GEO:-$root/../../shared_controls/geo/geo_projects.tsv}"
export NUMPY_MADVISE_HUGEPAGE=0 OPENBLAS_NUM_THREADS=1 OMP_NUM_THREADS=1 PYTHONDONTWRITEBYTECODE=1 TZ=UTC
python3 -c 'import h5py'
python3 -c 'import h5py,numpy,scipy;assert __debug__'
mkdir -- "${1:?Pass an unused directory as output path}"
cd "$1"
cp -r "$root"/*.py "$root"/scripts "$root"/dense.cpp "$root"/sfr.R "$root"/contrasts.tsv "$root"/refresh.sh .
export GEOCACHE="$PWD/work" SC_CACHE="$PWD/work"
mkdir work logs analysis descriptive
g++ -std=c++17 -O3 dense.cpp -o "$GEOCACHE/dense"
python3 survey.py
python3 - <<'PY'
from joined import *
for g in ('267033','296117','179590'):
 for r in configs(g):cp(r['file_id'])
PY
Rscript --vanilla sfr.R > work/ra.log
python3 joined.py ra wbc ms
python3 pouch.py
python3 libraries.py $(awk -F '\t' 'NR>1 && !a[$1]++{print $1}' contrasts.tsv)
python3 - <<'PY'
from joined import *
for row in csv.DictReader(open('contrasts.tsv'),delimiter='\t'):
 assert (here/row['mode']/row['job']/'summary.tsv').exists(),row['job']
PY
python3 stage.py 151177 183047 > work/extras.log
python3 duplicates.py
bash refresh.sh
python3 registry.py
python3 verify.py
