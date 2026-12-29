# Source from Bash in a working copy of analysis.
export HIMOBASE="$(cd "$(dirname "${BASH_SOURCE[0]}")"/.. && pwd)"
step_dir="$(cd "$(dirname "${BASH_SOURCE[0]}")" && pwd)"
export PYTHONPATH="$step_dir:$HIMOBASE/program_discovery${PYTHONPATH:+:$PYTHONPATH}"
unset step_dir
export OPENBLAS_NUM_THREADS=1 OMP_NUM_THREADS=1 MKL_NUM_THREADS=1
export NUMPY_MADVISE_HUGEPAGE=0 MPLBACKEND=Agg
