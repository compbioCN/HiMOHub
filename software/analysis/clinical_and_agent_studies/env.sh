# Source this file from Bash before running this stage.
export HIMOBASE="$(cd "$(dirname "${BASH_SOURCE[0]}")"/.. && pwd)"
export PYTHONPATH="$HIMOBASE/clinical_and_agent_studies:$HIMOBASE/response_endotypes:$HIMOBASE/cellular_landscape:$HIMOBASE/epithelial_states:$HIMOBASE/clinical_history:$HIMOBASE/tissue_context:$HIMOBASE/patient_outcomes:$HIMOBASE/cell_origin:$HIMOBASE/tissue_niches:$HIMOBASE/regional_validation:$HIMOBASE/holdout_studies:$HIMOBASE/clinical_validation:$HIMOBASE/paired_tissues:$HIMOBASE/regulatory_evidence:$HIMOBASE/differential_expression:$HIMOBASE/multiomics:$HIMOBASE/program_discovery${PYTHONPATH:+:$PYTHONPATH}"
export OPENBLAS_NUM_THREADS=1 OMP_NUM_THREADS=1 MKL_NUM_THREADS=1
export NUMPY_MADVISE_HUGEPAGE=0 MPLBACKEND=Agg
