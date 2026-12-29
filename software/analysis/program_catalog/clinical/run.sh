#!/bin/bash
set -euo pipefail
cd "$(dirname "$0")"
source ../env.sh
mkdir -p data
python3 -B analyses.py ibdome verse
for fn in shared skin reverse transfer detail members context gut_external gut_tx coupling tests12 check
do python3 -B "$fn.py"
done
bash plots.sh
python3 -B audit.py
