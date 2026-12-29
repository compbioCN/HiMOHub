#!/usr/bin/env bash
set -euo pipefail
cd "$(dirname "$0")"
umask 077
: "${SC_CACHE:=$(mktemp -d -t himo-more-methyl-XXXXXX)}"
export SC_CACHE OMP_NUM_THREADS=1 OPENBLAS_NUM_THREADS=1
mkdir -p logs models
python3 stage.py
python3 make.py
python3 launch.py --all
python3 freeze.py
python3 registry.py
Rscript validate.R
