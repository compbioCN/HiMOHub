#!/usr/bin/env bash
set -euo pipefail
cd "$(dirname "$0")/.."
source env.sh
for script in transfer markers lineage resolution gradient recovery plot share
do
    python3 -Bu "discovery/$script.py" > "discovery/$script.log" 2>&1 || { tail -40 "discovery/$script.log"; exit 1; }
done
python3 -B discovery/qa.py S13 S14 --root output --strict
