#!/bin/bash
set -euo pipefail
cd "$(dirname "$0")"
source ../env.sh
if [ "${1:-}" = "--compute" ]; then
  for job in identity maps recur dispatch expand match network validation joint ifn_cycle held_network modules coupling_bridge;do
    python3 -B "$job.py"
  done
fi
for job in annotations f2 f3 s2 s3 s4 reports stats;do
 python3 -B "$job.py"
done
python3 -B ../qa_pdf.py F2 F3 S2 S3 S4 --strict
