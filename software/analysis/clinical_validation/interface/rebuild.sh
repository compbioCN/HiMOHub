#!/bin/bash
set -euo pipefail
cd "$(dirname "$0")/.."
source env.sh
umask 077
for task in spot18 regions18 tests18 plot; do
  python -B "interface/$task.py" >"interface/$task.log" 2>&1
done
cat interface/plot.log
