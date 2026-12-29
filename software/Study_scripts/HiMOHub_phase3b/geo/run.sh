#!/usr/bin/env bash
# Rebuild GEO aggregated inputs in a separate fresh work directory.
set -euo pipefail
umask 077
src=$(cd "$(dirname "$0")" && pwd -P)
if [[ $# -ne 1 ]]; then echo 'Usage: bash run.sh NEW_DIRECTORY' >&2; exit 2; fi
export HIMOHUB_PHASE1="${HIMOHUB_PHASE1:-$src/../../HiMOHub_phase1}"
export HIMOHUB_PHASE3="${HIMOHUB_PHASE3:-$src/../../HiMOHub_phase3}"
HIMOHUB_PHASE1=$(realpath "$HIMOHUB_PHASE1")
HIMOHUB_PHASE3=$(realpath "$HIMOHUB_PHASE3")
export OPENBLAS_NUM_THREADS=1 OMP_NUM_THREADS=1 NUMPY_MADVISE_HUGEPAGE=0 PYTHONDONTWRITEBYTECODE=1 TZ=UTC
python3 -c 'import h5py'
python3 -c 'import h5py,scipy,numpy; assert __debug__'
mkdir -- "$1"
cd "$1"
cp "$src"/*.py "$src"/dense.cpp .
export GEOCACHE="$PWD/work"
mkdir -p "$GEOCACHE"
g++ -O3 -std=c++17 dense.cpp -o "$GEOCACHE/dense"
python3 stage.py 213849 268626 309906 231993 168191 171213 174609 196150 335977 153760 >work/stage.log
python3 textcounts.py >work/dense.log
python3 lung.py
python3 nuclei.py ms vat
python3 by_sample.py 268626 213849 309906 231993 168191 196150 335977 153760
python3 oral.py
python3 paired.py
python3 summarize.py analysis descriptive
python3 registry.py
python3 verify.py "$src"
