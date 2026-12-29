set -euo pipefail
pids=()
for n in {0..4}; do
 Rscript scripts/models.R "$n" 5 >"logs/fit$n.log" 2>&1 &
 pids+=($!)
done
for pid in "${pids[@]}"; do wait "$pid"; done
if grep -hE 'FIT_ERROR|READ_ERROR' logs/fit?.log; then exit 1; fi
