#!/usr/bin/env bash
set -euo pipefail
umask 077
cd "$(dirname "$0")"
export OPENBLAS_NUM_THREADS=1 OMP_NUM_THREADS=1 HDF5_PLUGIN_PRELOAD='::' PYTHONDONTWRITEBYTECODE=1 TZ=UTC
python3 -c 'import h5py'
sha256sum -c annotation.sha256
mkdir -p work
python3 catalog.py > catalog.log
python3 sources.py
python3 methyl.py >methyl.log
python3 protein.py >protein.log
python3 space.py >space.log
Rscript model.R protein methyl space >model.log
Rscript evidence.R >evidence.log
Rscript triangulate.R >triangulate.log
