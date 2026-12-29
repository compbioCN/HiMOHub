# Source this file from Bash before running this stage.
export HIMOBASE="$(cd "$(dirname "${BASH_SOURCE[0]}")"/.. && pwd)"
export PYTHONPATH="$HIMOBASE/HiMOHub_step20:$HIMOBASE/HiMOHub_step19:$HIMOBASE/HiMOHub_step18:$HIMOBASE/HiMOHub_step17:$HIMOBASE/HiMOHub_step16:$HIMOBASE/HiMOHub_step15:$HIMOBASE/HiMOHub_step14:$HIMOBASE/HiMOHub_step9${PYTHONPATH:+:$PYTHONPATH}"
export OPENBLAS_NUM_THREADS=1 OMP_NUM_THREADS=1 MKL_NUM_THREADS=1
export NUMPY_MADVISE_HUGEPAGE=0 MPLBACKEND=Agg
