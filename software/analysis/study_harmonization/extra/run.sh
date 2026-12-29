#!/bin/bash
# Recompute in a fresh output directory. Source snapshots stay read only.
set -euo pipefail
umask 077
root="$(cd "$(dirname "$0")" && pwd -P)"
export HIMOHUB_SOURCE_REGISTRY="${HIMOHUB_SOURCE_REGISTRY:-$root/../../source_registry}"
export HIMOHUB_STUDY_ATLAS="${HIMOHUB_STUDY_ATLAS:-$root/../../study_atlas}"
export NUMPY_MADVISE_HUGEPAGE=0 OPENBLAS_NUM_THREADS=1 OMP_NUM_THREADS=1 PYTHONDONTWRITEBYTECODE=1 TZ=UTC
python3 -c 'import h5py'
python3 -c 'import h5py,numpy,scipy;assert __debug__'
mkdir -- "${1:?Pass an unused directory as output path}"
cd "$1"
cp -r "$root"/*.py "$root"/scripts "$root"/object.R "$root"/antibody.R "$root"/archive_failures.tsv "$root"/refresh.sh .
export GEOCACHE="$PWD/work" SC_CACHE="$PWD/work"
mkdir work logs analysis descriptive
python3 -u fetch.py 8322 17153 9dd91b6e 13596 2b81ecc4 f7b46477 5bd01deb E-GEAD-872 E-GEAD-887 14039 >logs/fetch.log
python3 libs.py syn kidney mtxblood ileum lung endo
for assay in skin nmo;do
  python3 unpack.py "$assay"
  Rscript --vanilla object.R "$assay"
  python3 joint.py "$assay"
done
python3 joint.py ssc
python3 uterus.py snRNAseq
python3 uterus.py scRNAseq
bash refresh.sh
Rscript --vanilla antibody.R
python3 registry.py
python3 verify.py
