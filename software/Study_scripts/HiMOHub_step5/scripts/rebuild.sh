#!/usr/bin/env bash
set -euo pipefail
cd "$(dirname "$0")"/..
for k in units checkmeta review;do python3 scripts/"$k".py;done
bash scripts/main.sh
