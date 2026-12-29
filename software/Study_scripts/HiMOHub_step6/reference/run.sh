set -eu
cd "$(dirname "$0")"
umask 077
export OPENBLAS_NUM_THREADS=1 OMP_NUM_THREADS=1 PYTHONDONTWRITEBYTECODE=1
python3 -c 'import h5py'
python3 source_labels.py >source.log
python3 sc.py
python3 cd.py >cd.log
python3 overlap.py
python3 cross.py
python3 bulk.py
python3 audit.py >QA.txt
cat QA.txt
