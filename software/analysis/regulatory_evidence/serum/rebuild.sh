#!/usr/bin/env bash
set -euo pipefail
cd "$(dirname "$0")"/../..
source regulatory_evidence/env.sh
cd regulatory_evidence/serum
umask 077
for script in analyze parts tissue paired sites outcome holdout plot release
do
    python -B "$script.py"
done
