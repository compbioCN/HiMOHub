#!/bin/bash
set -euo pipefail
cd "$(dirname "$0")/.."
source env.sh
umask 077
for task in niche regions coherence test plot; do
  python -B "space/$task.py" > "space/$task.log" 2>&1
done
cat space/plot.log
