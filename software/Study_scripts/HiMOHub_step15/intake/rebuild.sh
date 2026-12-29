#!/bin/bash
set -euo pipefail
cd "$(dirname "$0")"
source ../../HiMOHub_step14/env.sh
umask 077
mkdir -p out record detail
python3 -B inventory.py
Rscript xls.R >xls.log 2>&1
for pipeline in ingest sheets spatial extras extend follow peptide archive static_xdr mspeaks mixed labels calvin
do
    python3 -Bu "$pipeline.py" >"$pipeline.log" 2>&1
done
python3 -B publish.py
python3 -B validate.py
