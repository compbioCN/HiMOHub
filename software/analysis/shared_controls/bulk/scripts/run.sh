#!/usr/bin/env bash
# Run in a new folder. Use the frozen registry and discovery inputs, study atlas registry and annotations, and original files.
set -eu -o pipefail
umask 077
here=$(cd "$(dirname "$0")/.." && pwd -P)
if [[ $# -ne 1 ]]; then echo "Usage: bash scripts/run.sh NEW_DIR" >&2; exit 2; fi
export HIMOHUB_SOURCE_REGISTRY="${HIMOHUB_SOURCE_REGISTRY:-$here/../../source_registry}"
export HIMOHUB_DISCOVERY_COHORT="${HIMOHUB_DISCOVERY_COHORT:-$here/../../discovery_cohort}"
export HIMOHUB_STUDY_ATLAS="${HIMOHUB_STUDY_ATLAS:-$here/../../study_atlas}"
export HIMOHUB_SOURCE_REGISTRY="$(realpath "$HIMOHUB_SOURCE_REGISTRY")" HIMOHUB_DISCOVERY_COHORT="$(realpath "$HIMOHUB_DISCOVERY_COHORT")" HIMOHUB_STUDY_ATLAS="$(realpath "$HIMOHUB_STUDY_ATLAS")"
export NUMPY_MADVISE_HUGEPAGE=0 OPENBLAS_NUM_THREADS=1 OMP_NUM_THREADS=1 TZ=UTC PYTHONDONTWRITEBYTECODE=1
mkdir -- "$1"
cd -- "$1"
cp -R "$here"/scripts .
export HIMO_WORK="$PWD/work"
mkdir logs work
python3 scripts/map.py >logs/map.log
cmp platforms.tsv "$here/platforms.tsv"
python3 scripts/stage.py >logs/stage.log
cmp staged.tsv "$here/staged.tsv"
python3 scripts/matrix.py >logs/matrix.log
cmp matrix_review.tsv "$here/matrix_review.tsv"
python3 scripts/design.py >logs/design.log
cmp design.tsv "$here/design.tsv"
python3 scripts/overlap.py >logs/overlap.log
cmp array_overlap_review.tsv "$here/array_overlap_review.tsv"
bash scripts/fit.sh
python3 scripts/summarize.py >logs/summary.log
python3 scripts/paired.py >logs/paired.log
python3 scripts/source_review.py
python3 scripts/verify.py >logs/verify.log
for f in contrasts.tsv evidence.tsv.gz membership.tsv registry.tsv paired_shared_genes.tsv paired_directions.tsv PD_SLC2A3.tsv markers.tsv source_decisions.tsv synovium_five.tsv; do
 cmp "$f" "$here/$f"
done
echo "Rebuilt and compared all core outputs. Private intermediates in work/."
