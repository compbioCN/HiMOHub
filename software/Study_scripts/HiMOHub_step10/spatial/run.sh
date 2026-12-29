#!/usr/bin/env bash
set -euo pipefail
cd "$(dirname "$0")"
source ../env.sh
mkdir -p logs
if [[ "${1:-}" != "--plots" ]]; then
 for stage in anatomy proximity oral oralbulk mapped oral_depth resolution; do
    python3 -B "$stage.py" 2>&1 | tee "logs/$stage.log"
 done
fi
python3 -B spatial_plots.py
python3 -B regulatory_plots.py
python3 -B oral_plots.py
python3 -B verify.py
python3 -B qa.py
python3 -B ../qa_pdf.py F4 F5 S5 S6 S8 --strict
