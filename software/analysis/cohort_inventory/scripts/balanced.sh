set -eu
python3 scripts/launch.py python3 scripts/joint.py
python3 scripts/launch.py Rscript scripts/joint.R
python3 scripts/launch.py python3 scripts/display.py
