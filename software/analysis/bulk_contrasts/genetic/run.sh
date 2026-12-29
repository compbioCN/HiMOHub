#!/usr/bin/env bash
set -euo pipefail
cd "$(dirname "$0")"
umask 077
: "${G5:=$(mktemp -d -t himogenetics-XXXXXX)}"
export G5 OPENBLAS_NUM_THREADS=1 OMP_NUM_THREADS=1 PYTHONDONTWRITEBYTECODE=1
printf 'Private data cache %s\n' "$G5"
python3 common.py
python3 -u stage_gwas.py >stage.log 2>&1
python3 -u rescan.py >rescan2.log 2>&1
python3 gw_results.py >gw.log 2>&1
python3 proteins.py >protein.log 2>&1
python3 core.py >core.log 2>&1
python3 link.py >link.log 2>&1
python3 aggregate.py >agg.log 2>&1
python3 audit.py >audit.log 2>&1
cat audit.log
python3 match.py
