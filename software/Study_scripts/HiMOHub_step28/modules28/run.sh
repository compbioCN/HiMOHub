#!/bin/bash
set -euo pipefail
umask 077
cd "$(dirname "$0")"/..
source env.sh
mkdir -p modules28/{private,public}
for step in prepare screen specific matched subcounts subtests shuffle specific_pair visits cases verify plots; do
  python -B "modules28/${step}.py"
done
python -B modules28/qa.py --root output S80 S81 --strict
