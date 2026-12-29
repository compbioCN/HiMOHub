#!/usr/bin/env bash
set -euo pipefail
cd "$(dirname "$0")"/../..
source HiMOHub_step16/env.sh
cd HiMOHub_step16/serum
umask 077
for script in analyze parts tissue paired sites outcome holdout plot release
do
    python -B "$script.py"
done
