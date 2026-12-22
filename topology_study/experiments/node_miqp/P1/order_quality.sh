#!/usr/bin/env bash
# The order quality check on the server (PLAN_ORDER_QUALITY.md): preflight, then diagnostics/order_quality.py run.
#   nohup bash order_quality.sh > /dev/null 2>&1 &      with IN (default ~/OQin) holding order_quality.py, SAMPLE.json,
#   plan81.jsonl, plan8286.jsonl and md5.txt (of these four), and CODE a clean checkout at fbe496d (read only)
# Writes RUN (default ~/runs/OQ): oq.log, days.jsonl, hours.jsonl, days/*.pkl.gz. Changes no checkout. Seeds 81-86 only.
IN=${IN:-$HOME/OQin}; RUN=${RUN:-$HOME/runs/OQ}; CODE=${CODE:?a checkout at fbe496d}; WORKERS=${WORKERS:-60}
mkdir -p "$RUN"; cd "$RUN" || exit 1; exec >> oq.log 2>&1
stop() { echo "STOP $(date -u +%FT%TZ): $*"; echo stopped > "$RUN/END"; exit 1; }
echo "start $(date -u +%FT%TZ), code $CODE, inputs $IN, run $RUN, $WORKERS workers"
export OMP_NUM_THREADS=1 MKL_NUM_THREADS=1 OPENBLAS_NUM_THREADS=1 PYTHONIOENCODING=utf-8 PTID_PENALTY=p2 PTID_ETA_HOURS=120
export PYTHONPATH=$CODE/topology_study:$CODE/topology_study/experiments/node_miqp/diagnostics:$IN
unset PTID_BUILDER_TOL PTID_P0_PREFLIGHT PTID_P0_STRICT
[ ! -e "$RUN/END" ] || stop "this run has ended before (END is there)"
( cd "$IN" && md5sum -c md5.txt ) || stop "an input differs from its md5"
[ "$(git -C "$CODE" rev-parse --short=7 HEAD)" = fbe496d ] || stop "$CODE is not at fbe496d"
[ -z "$(git -C "$CODE" status --porcelain --untracked-files=no)" ] || stop "$CODE has changed files"
python -c 'import gurobipy; assert gurobipy.gurobi.version() == (13, 0, 0)' || stop "gurobipy is not 13.0.0"
grep -lE '_s9[34]"' "$IN"/*.json* && stop "a seed 93-94 case in the inputs"
[ "$(df --output=avail -BG "$RUN" | tail -1 | tr -dc 0-9)" -ge 20 ] || stop "less than 20 GB of disk"
[ "$(pgrep -c python)" -eq 0 ] || stop "other python processes on the box"
echo "PREFLIGHT PASSED $(date -u +%FT%TZ)"
python -B "$IN/order_quality.py" run "$IN/SAMPLE.json" "$RUN" "$IN/plan81.jsonl" "$IN/plan8286.jsonl" --workers "$WORKERS"
x=$?
echo "exit $x $(date -u +%FT%TZ)"; md5sum days.jsonl hours.jsonl days/*.pkl.gz > md5_run.txt; echo "exit $x" > END
