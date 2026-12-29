#!/usr/bin/env bash
set -euo pipefail
cd "$(dirname "$0")"
source ../env.sh
python -B collect.py > collect.log
python -B mucosa.py
python -B analyze.py > analysis.log
python -B validate.py > validation.log
python -B draw.py
python -B -c "import qa_pdf as q; q.D=q.Path.cwd(); raise SystemExit(q.main())" --root ../output F9 --strict
