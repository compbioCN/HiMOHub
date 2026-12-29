#!/bin/bash
set -euo pipefail
cd "$(dirname "$0")"
source ../env.sh
for k in ibd skin immune s9 s10
do
 python3 -B draw_$k.py
done
python3 -B ../qa_pdf.py F6 F7 S7 S9 S10
