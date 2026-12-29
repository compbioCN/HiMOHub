#!/bin/bash
set -euo pipefail
umask 077
cd "$(dirname "$0")"
export EXTCACHE="${EXTCACHE:-$(mktemp -d -t himoext.XXXXXXXX)}"
export NUMPY_MADVISE_HUGEPAGE=0 OPENBLAS_NUM_THREADS=1 OMP_NUM_THREADS=1 PYTHONDONTWRITEBYTECODE=1
python3 -c 'import h5py'
echo "$EXTCACHE"
mkdir -p logs tables input tracks
python3 fetch.py
python3 atmeta.py
Rscript ref.R
Rscript bw.R
python3 unpack.py
python3 peaks.py
python3 multiome.py
python3 repertoire.py
python3 paired_sle.py
Rscript gsa.R
python3 micro.py
python3 responses.py
python3 qualify.py
Rscript fit.R
python3 registry.py
python3 verify.py
