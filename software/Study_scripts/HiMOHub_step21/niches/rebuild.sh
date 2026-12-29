#!/usr/bin/env bash
set -eo pipefail
cd "$(dirname "$0")/.."
umask 077
source env.sh
mkdir -p niches/{private,public} output/S47
for task in matrix discovery response gradient; do
    python -B "niches/$task.py" > "niches/$task.log"
done
python -B niches/visium.py skin gland 318039 347797 202011 > niches/grid.log
for task in validate alignment plot; do
    python -B "niches/$task.py" > "niches/$task.log"
done
cp niches/Legend.md output/S47/Legend.md
tail -n 2 niches/plot.log
