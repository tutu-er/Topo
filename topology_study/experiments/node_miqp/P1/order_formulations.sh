#!/usr/bin/env bash
# The formulation comparison on the server (PLAN_FORMULATION_COMPARISON.md): preflight, the two checks against exact
# results, then diagnostics/order_formulations.py run (seed 81, its checks, seeds 82-86, the repeats, the recheck).
#   nohup bash order_formulations.sh > /dev/null 2>&1 &      with IN (default ~/OFMin) holding order_quality.py,
#   order_formulations.py, SAMPLE.json, QUALITY.jsonl (the 2259 rows of the order quality check) and md5.txt (of these
#   four), DAYS the folders with its rebuilt days, and CODE a clean checkout at fbe496d (read only)
# Writes RUN (default ~/runs/OFM): ofm.log, rows.jsonl, recheck.jsonl. Changes no checkout. Seeds 81-86 only.
IN=${IN:-$HOME/OFMin}; RUN=${RUN:-$HOME/runs/OFM}; CODE=${CODE:?a checkout at fbe496d}; WORKERS=${WORKERS:-60}
DAYS=${DAYS:-$HOME/runs/OQ/days,$HOME/runs/OQb/days}
mkdir -p "$RUN"; cd "$RUN" || exit 1; exec >> ofm.log 2>&1
stop() { echo "STOP $(date -u +%FT%TZ): $*"; echo stopped > "$RUN/END"; exit 1; }
echo "start $(date -u +%FT%TZ), code $CODE, inputs $IN, days $DAYS, run $RUN, $WORKERS workers"
export OMP_NUM_THREADS=1 MKL_NUM_THREADS=1 OPENBLAS_NUM_THREADS=1 PYTHONIOENCODING=utf-8 PTID_PENALTY=p2 PTID_ETA_HOURS=120
export PYTHONPATH=$CODE/topology_study:$CODE/topology_study/experiments/node_miqp/diagnostics:$IN
unset PTID_BUILDER_TOL PTID_P0_PREFLIGHT PTID_P0_STRICT
[ ! -e "$RUN/END" ] || stop "this run has ended before (END is there)"
( cd "$IN" && md5sum -c md5.txt ) || stop "an input differs from its md5"
[ "$(git -C "$CODE" rev-parse --short=7 HEAD)" = fbe496d ] || stop "$CODE is not at fbe496d"
[ -z "$(git -C "$CODE" status --porcelain --untracked-files=no)" ] || stop "$CODE has changed files"
python -c 'import gurobipy; assert gurobipy.gurobi.version() == (13, 0, 0)' || stop "gurobipy is not 13.0.0"
grep -lE '_s9[34]"' "$IN"/*.json* && stop "a seed 93-94 case in the inputs"
[ "$(pgrep -c python)" -eq 0 ] || stop "other python processes on the box"
grep -m1 "model name" /proc/cpuinfo; nproc
D81=$(for d in ${DAYS//,/ }; do ls "$d"/*_s81.pkl.gz 2>/dev/null; done)
k=0; P=(); for d in $D81; do k=$((k+1)); python -B "$IN/order_formulations.py" same "$d" > "same_$k.txt" 2>&1 & P+=($!)
  for s in 4 5; do python -B "$IN/order_formulations.py" check "$d" 80 "$s" > "check_$k.$s.txt" 2>&1 & P+=($!); done
  python -B "$IN/order_formulations.py" check "$d" 80 6 --amplify > "amplified_$k.txt" 2>&1 & done     # reported only
bad=0; for j in "${P[@]}"; do wait "$j" || bad=$((bad+1)); done; wait
cat same_*.txt check_*.txt amplified_*.txt; [ "$k" -eq 16 ] && [ "$bad" -eq 0 ] || stop "$bad of the checks on $k days failed"
[ "$(cat check_*.txt | grep -c '^real size')" -eq 32 ] || stop "a check on reduced menus did not finish"
for f in product square; do n=$(cat check_*.txt | grep -c "^FAILED $f"); echo "real size, 2560 menus: $f fails on $n"
  [ "$n" -le 5 ] || stop "the $f form fails on more than 0.2% of the reduced menus"; done
echo "PREFLIGHT PASSED $(date -u +%FT%TZ)"
python -B "$IN/order_formulations.py" run "$DAYS" "$IN/QUALITY.jsonl" "$IN/SAMPLE.json" "$RUN" --workers "$WORKERS" --extra 1,2
x=$?
echo "exit $x $(date -u +%FT%TZ)"; md5sum rows.jsonl recheck.jsonl > md5_run.txt; echo "exit $x" > END
