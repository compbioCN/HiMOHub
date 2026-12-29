set -euo pipefail
pids=()
for n in {0..7}; do
 Rscript scripts/models.R "$n" 8 >"logs/fit$n.log" 2>&1 &
 pids+=($!)
done
for pid in "${pids[@]}"; do wait "$pid"; done
grep -hE "FIT_ERROR|READ_ERROR" logs/fit?.log || true
