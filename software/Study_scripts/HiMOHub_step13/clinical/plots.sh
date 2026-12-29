#!/bin/bash
set -euo pipefail
cd "$(dirname "$0")"
source ../env.sh
for fn in gut tx extra cross
do python3 -B "$fn.py"
done
python3 -B panel_stats.py
python3 -B ../qa_pdf.py F6 F7 S9 S10 --strict
