#!/bin/bash
set -euo pipefail
umask 077
src=$(cd "$(dirname "$0")" && pwd -P)
dest=${1:?pass a new output directory}
export TZ=UTC PYTHONDONTWRITEBYTECODE=1 OMP_NUM_THREADS=1 OPENBLAS_NUM_THREADS=1 MKL_NUM_THREADS=1 NUMPY_MADVISE_HUGEPAGE=0 HDF5_PLUGIN_PRELOAD=::
export HIMOHUB_SOURCE_REGISTRY="${HIMOHUB_SOURCE_REGISTRY:-$src/../../source_registry}" HIMOHUB_DISCOVERY_COHORT="${HIMOHUB_DISCOVERY_COHORT:-$src/../../discovery_cohort}"
python3 -c 'import h5py'
mkdir "$dest"
cd "$dest"
export B2WORK="$PWD/work"
mkdir "$B2WORK"
cp "$src"/*.py "$src"/space.R .
if [[ -n "${REPLAY_CACHE:-}" ]]; then
  python3 - "$src/sources.tsv" <<'PY'
from hlib import *
import shutil
for z in read(sys.argv[1]):
 n=z['filename']
 assert Path(n).name==n
 shutil.copyfile(Path(os.environ['REPLAY_CACHE'])/n,local(n))
PY
fi
python3 stage.py > stage.log
cmp "$src"/sources.tsv sources.tsv
python3 cosmx.py >cosmx.log &
pid=$!
python3 glands.py >glands.log
python3 omics.py >omics.log
python3 protein.py >protein.log
python3 extra.py >extra.log
python3 supplemental.py >supplemental.log
wait "$pid"
Rscript space.R >space.log
cp "$B2WORK"/gland_direction.tsv .
python3 combine.py
python3 inventory.py
python3 audit.py
for z in "$src"/*.tsv "$src"/*.tsv.gz; do
 if [[ "$z" == *.gz ]]; then cmp <(gzip -cd "$z") <(gzip -cd "$(basename "$z")")
 else cmp "$z" "$(basename "$z")"
 fi
done
