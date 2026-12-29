#!/usr/bin/env bash
set -euo pipefail
cd "$(dirname "$0")"/../..
source regulatory_evidence/env.sh
cd regulatory_evidence/spatial
umask 077
python -B extract.py 202011 318039 347797 277435 gland skin
for script in grid cosmx neighbors genes transfer skin plot release
do
    python -B "$script.py"
done
