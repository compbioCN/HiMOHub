set -eu
mkdir -p logs states classify cells
py(){ python3 scripts/launch.py python3 -u "scripts/$1.py" "${@:2}"; }
py split "$@" >logs/final_split.log 2>&1
test "$(ls cells/index_*tsv|wc -l)" = 30
py assign >logs/calibrate.log 2>&1 & pid=$!
(py states --exclude-programs && py within --exclude-programs)>logs/masked.log 2>&1 & mask=$!
py states >logs/train_states.log 2>&1
python3 scripts/launch.py Rscript scripts/state_map.R >logs/maps.log 2>&1 & maps=$!
py within >logs/compare.log 2>&1 & testpid=$!
py subnmf >logs/sm.log 2>&1 & subpid=$!
py annotate >logs/annotated.log 2>&1
wait "$pid"
py transfer >logs/transfer_final.log 2>&1
bash scripts/balanced.sh >logs/bal.log 2>&1 & bal=$!
wait "$testpid"
wait "$subpid"
wait "$mask"
wait "$maps"
wait "$bal"
