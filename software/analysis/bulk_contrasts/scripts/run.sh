#!/usr/bin/env bash
# Run in a new sibling folder containing the bulk comparison scripts and design files.
set -euo pipefail
cd "$(dirname "$0")"/..
umask 077
if [[ -f bulk_contrasts.sqlite || -e atlas.tmp ]]; then echo 'Use a separate fresh analysis copy without the output database.'; exit 1; fi
export S5="$(mktemp -d -t himohub-bulk_contrasts.XXXXXXXX)"
export PYTHONDONTWRITEBYTECODE=1 OPENBLAS_NUM_THREADS=1 OMP_NUM_THREADS=1 NUMPY_MADVISE_HUGEPAGE=0
mkdir -p logs report atlas
printf 'Expression matrix scratch %s\n' "$S5"
for k in stage derived inputs plan legacy extract;do python3 scripts/launch.py python3 -u scripts/"$k".py >logs/"$k".log;done
bash scripts/rebuild.sh
python3 scripts/launch.py Rscript scripts/verify.R
if [[ "${RERUN_MODULES:-0}" == 1 ]];then
 for k in cells genetic therapy bridge;do bash "$k/run.sh";done
fi
python3 scripts/launch.py Rscript scripts/paired.R
python3 scripts/launch.py python3 scripts/paired.py
python3 scripts/database.py core
python3 scripts/database.py final
python3 scripts/launch.py python3 scripts/tests.py
python3 scripts/figures.py
python3 scripts/workbook.py
bash scripts/versions.sh >report/versions.txt
