#!/usr/bin/env bash
set -euo pipefail
cd "$(dirname "$0")"
source ../env.sh
if [ "${1:-}" != "--plots" ]; then
 for script in multi spot context regulation lineage confirmations ibd_genes pairgenes neighbors bulk_edges extra; do python3 -B "$script.py"; done
fi
for script in local kidney genetic detail immune oral11 index_panels panel_stats; do python3 -B "$script.py"; done
cd ..
python3 -B qa_pdf.py F4 F5 S5 S6 S7 S8 --strict
