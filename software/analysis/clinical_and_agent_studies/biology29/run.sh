#!/usr/bin/env bash
set -eo pipefail
umask 077
cd "$(dirname "$0")"/..
source env.sh
cd biology29
mkdir -p private public
sha256sum --check plan.sha256
for s in prep_clin triplet regions localization switch reversal figures paired_figure verify
do
  python -B "$s.py"
done
