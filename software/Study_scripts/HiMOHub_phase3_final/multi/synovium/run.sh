#!/bin/bash
set -euo pipefail
umask 077
src=$(cd "$(dirname "$0")" && pwd -P)
mkdir "${1:?pass a new directory}"
export SYNOVIUM_OUT=$(cd "$1" && pwd -P)
export B2WORK="$SYNOVIUM_OUT/work"
mkdir "$B2WORK"
export OMP_NUM_THREADS=1 OPENBLAS_NUM_THREADS=1 NUMPY_MADVISE_HUGEPAGE=0 PYTHONDONTWRITEBYTECODE=1
python3 -c 'import h5py'
python3 "$src/build.py"
for n in "$src"/*.tsv "$src"/*.tsv.gz; do
 if [[ "$n" == *.gz ]]; then cmp <(gzip -cd "$n") <(gzip -cd "$SYNOVIUM_OUT/$(basename "$n")")
 else cmp "$n" "$SYNOVIUM_OUT/$(basename "$n")"
 fi
done
echo 'All tabular checks passed'
