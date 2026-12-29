#!/usr/bin/env bash
set -euo pipefail
cd "$(dirname "$0")"
source ../env.sh
case "${1:---plot}" in
  --all)
    for name in verse ibdome immune; do
        python3 -B -u "$name.py" >"$name.log" 2>&1
    done
    python3 -B mixing.py >mix.log 2>&1
    python3 -B validate.py >cv.log 2>&1
    python3 -B treatment.py >treatment.log 2>&1
    python3 -B extras.py >extras.log 2>&1
    python3 -B diagnostics.py >diagnostics.log 2>&1
    ;;
  --plot) ;;
  *) echo "Use --all or --plot" >&2; exit 1 ;;
esac
python3 -B draw_ibd.py
python3 -B draw_tx.py
python3 -B draw_immune.py
python3 -B qa_pdf.py F6 F7 S7 S9 S10
