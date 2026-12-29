#!/bin/bash
set -eu
cd "$(dirname "$0")"
source ../env.sh
python3 -B figures.py
python3 -B programs10.py
python3 -B tissue10.py
python3 -B supplements.py s1 s2 s3 s4
