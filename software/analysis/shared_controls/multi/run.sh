#!/usr/bin/env bash
set -euo pipefail
umask 077
here=$(cd "$(dirname "$0")" && pwd -P)
export HIMOHUB_SOURCE_REGISTRY="${HIMOHUB_SOURCE_REGISTRY:-$here/../../source_registry}"
export HIMOHUB_DISCOVERY_COHORT="${HIMOHUB_DISCOVERY_COHORT:-$here/../../discovery_cohort}"
export HIMOHUB_STUDY_ATLAS="${HIMOHUB_STUDY_ATLAS:-$here/../../study_atlas}"
export OPENBLAS_NUM_THREADS=1 OMP_NUM_THREADS=1 NUMPY_MADVISE_HUGEPAGE=0 PYTHONDONTWRITEBYTECODE=1 TZ=UTC
export HDF5_PLUGIN_PRELOAD=::
if [[ $# != 1 ]]; then echo 'Usage: bash run.sh NEW_OUTPUT_DIR' >&2; exit 2; fi
mkdir -- "$1"
cd "$1"
cp "$here"/*.py "$here"/*.soft "$here"/PXD043901.json "$here"/platforms.sha256 "$here"/model.R .
mkdir work
export B2WORK="$PWD/work"
sha256sum --quiet -c platforms.sha256
python3 -u stage.py
cmp "$here/sources.tsv" sources.tsv
python3 -u space.py > space.log
python3 -u panels.py > panels.log
python3 -u saliva.py > saliva.log
Rscript model.R > model.log
python3 audit.py
cmp "$here/summary.tsv" summary.tsv
cmp <(gzip -cd "$here/evidence.tsv.gz") <(gzip -cd evidence.tsv.gz)
echo 'Rebuilt and compared all evidence rows.'
