#!/usr/bin/env bash
set -euo pipefail
cd "$(dirname "$0")/.."
source env.sh
for name in features seg test grid harmonize report plot; do
  python "neighborhood/$name.py" > "neighborhood/$name.log"
done
tail -n 2 neighborhood/plot.log
