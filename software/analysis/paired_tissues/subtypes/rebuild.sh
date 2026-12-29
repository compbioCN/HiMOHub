#!/usr/bin/env bash
set -eo pipefail
cd "$(dirname "$0")"
source ../env.sh
mkdir -p public
for job in single arrays derive trial follow transfer regions gut figure anchors same histology concordance figure38 validate replay
do
  python3 -Bu "$job.py" > "$job.log" 2>&1 || { tail -30 "$job.log" >&2; exit 1; }
done
cat validate.log
