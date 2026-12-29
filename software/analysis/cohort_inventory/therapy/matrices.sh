#!/bin/bash
set -euo pipefail
cd "$(dirname "$0")"
umask 077
export OPENBLAS_NUM_THREADS=1 OMP_NUM_THREADS=1 MKL_NUM_THREADS=1 NUMPY_MADVISE_HUGEPAGE=0 PYTHONDONTWRITEBYTECODE=1
unset WORK EXTRA
prior=../../bulk_contrasts/therapy
mkdir -p work
export PYTHONPATH="$PWD/$prior"
lp(){ python3 ../scripts/launch.py "$@"; }
lp python3 "$prior"/stage.py >work/stage.log 2>&1 &
st=$!
lp python3 "$prior"/prep.py >work/prep.log 2>&1
wait "$st"
for v in members.tsv plan.tsv staged.tsv;do cmp "$v" "$prior/$v";done
sed -e 's/hit=which(map\$gene%in%targets)/hit=seq_len(nrow(x))/' -e 's/ranks=apply(x,2,function(v)(rank(v)\[hit\]-.5)\/length(v)\*100)/ranks=apply(x,2,function(v)(rank(v)[hit]-.5)\/length(v)*100)/' "$prior"/rank.R > work/all.R
lp Rscript work/all.R >work/rank.log 2>&1
if grep '^ERROR' work/rank.log;then exit 3;fi
grep -c '^SUCCESS' work/rank.log
