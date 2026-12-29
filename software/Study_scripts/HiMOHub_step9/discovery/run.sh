#!/usr/bin/env bash
set -euo pipefail
cd "$(dirname "$0")"
source ../env.sh
run_analysis() { python3 -B -u "$1.py"; }
case "${1:---plot}" in
--all)
  for task in assemble specimen prepare matrices model; do run_analysis "$task"; done
  Rscript model.R
  for task in validate_counts factors score atlas contrasts evidence robustness bridge; do run_analysis "$task"; done
  ;;
--plot) ;;
*) echo "Usage: bash run.sh [--plot|--all]" >&2;exit 2 ;;
esac
for task in front programs tissue quality stability checks; do run_analysis "$task"; done
