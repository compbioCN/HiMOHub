#!/usr/bin/env bash
set -euo pipefail
cd "$(dirname "$0")"
source ../env.sh
mkdir -p logs
case "${1:---plot}" in
  --all)
    for task in xenium spatial chromatin evidence matched transfer sensitivity; do
      python3 -B -u "$task.py" > "logs/$task.log" 2>&1 || {
        tail -20 "logs/$task.log"
        exit 1
      }
    done
    ;;
  --plot) ;;
  *) echo "Use --all or --plot" >&2; exit 1 ;;
esac
python3 -B spatial_plots.py
python3 -B regulatory_plots.py
python3 -B oral_plots.py
python3 -B qa.py
