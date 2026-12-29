#!/bin/bash
set -eu
cd "$(dirname "$0")"
source ../../HiMOHub_step30/env.sh
umask 077
export PYTHONDONTWRITEBYTECODE=1
python overlay.py >overlay.log
python -u scores.py >scores.log
python -u interactions.py >interactions.log
python -u corrected.py >corrected.log
python -u regions.py >regions.log
python -u verify.py >verify.log
python -u shared_panel.py >shared.log
cat corrected.log verify.log shared.log
python -u check_release.py
