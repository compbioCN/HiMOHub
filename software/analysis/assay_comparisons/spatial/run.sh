#!/usr/bin/env bash
set -euo pipefail
cd "$(dirname "$0")"
umask 077
: "${W34:=$(mktemp -d -t space-XXXXXX)}"
export W34 OMP_NUM_THREADS=1 OPENBLAS_NUM_THREADS=1 NUMPY_MADVISE_HUGEPAGE=0 PYTHONDONTWRITEBYTECODE=1
printf 'Temporary work directory %s\n' "$W34"
for task in stage fileaudit kidney ambiguity xenium spots ms morphology multiplex dsp effects
do python3 -u "$task.py" > "$task.log" 2>&1
done
Rscript model.R >model.log 2>&1
Rscript extra.R >extra.log 2>&1
Rscript finish.R
python3 registry.py >qa.log
cat qa.log
