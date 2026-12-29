#!/bin/bash
set -euo pipefail
cd "$(dirname "$0")"
umask 077
export OPENBLAS_NUM_THREADS=1 OMP_NUM_THREADS=1 MKL_NUM_THREADS=1 NUMPY_MADVISE_HUGEPAGE=0 PYTHONDONTWRITEBYTECODE=1
export DK="$PWD/work/more"
mkdir -p "$DK"
python3 ../scripts/launch.py python3 - <<'PY'
from pathlib import Path
import csv,hashlib,shutil,os
path=Path(os.environ["DK"])
src={x['file_id']:x['source']for x in csv.DictReader(open('../../bulk_contrasts/atlas/staged.tsv'),delimiter='\t')}
for a in csv.DictReader(open('../../program_transfer/skin/inputs.tsv'),delimiter='\t'):
 if a['gse']not in ['137218','268958','201827','117239','69967','178228']:continue
 dst=path/(a['gse']+'.gz')
 if not dst.exists():shutil.copyfile(src[a['file_id']],dst)
 with open(dst,'rb')as h:assert hashlib.file_digest(h,'sha256').hexdigest()==a['sha256']
PY
sed '/^info=list()/,$d;s/inputs=readtab(.*/inputs=readtab("..\/..\/program_transfer\/skin\/inputs.tsv")/' ../../program_transfer/skin/expr.R > work/derm.R
cat >> work/derm.R <<'EOF'
s=readtab('../../program_transfer/skin/samples.tsv')
G=readLines('../../program_transfer/skin/background.txt')
for(k in c('137218','268958','201827','117239','69967','178228')){
 a=getexpr(k)
 g=intersect(G,rownames(a))
 sub=s[source==k]
 stopifnot(!anyDuplicated(rownames(a)),all(sub$column%in%colnames(a)))
 x=a[g,sub$column,drop=FALSE];colnames(x)=sub$sample
 ranks=(colRanks(x,ties.method='average',preserveShape=TRUE)-.5)*100/length(g)
 stopifnot(max(abs(colMeans(ranks)-50))<1e-4)
 q=data.table(gene=g,ranks);setnames(q,c('gene',sub$sample))
 fwrite(q,paste0('work/D',k,'.rank.tsv'),sep='\t',quote=FALSE)
 cat(k,length(g),ncol(x),'\n')
}
EOF
python3 ../scripts/launch.py Rscript work/derm.R
