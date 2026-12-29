set -euo pipefail
python3 -u fit.py --skip-previous
python3 -u summarize.py analysis descriptive
python3 -u export.py
Rscript --vanilla scripts/04_state.R
