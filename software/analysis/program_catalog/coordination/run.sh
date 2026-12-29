#!/bin/bash
set -euo pipefail
cd "$(dirname "$0")/.."
source env.sh
for step in prepare compare triad core contrast randomize report plot; do
 python3 -Bu coordination/"$step".py
done
