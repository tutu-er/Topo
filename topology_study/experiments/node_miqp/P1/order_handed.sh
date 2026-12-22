#!/usr/bin/env bash
# The square form again with each round's order handed to the next (PLAN_FORMULATION_COMPARISON.md, section 9), after the
# registered run has ended; that run's rows are read, never changed.
#   IN=folder CODE=checkout nohup bash order_handed.sh > /dev/null 2>&1 &      IN as for order_formulations.sh
# Writes RUN (default ~/runs/OFMh): ofm.log, rows.jsonl.
IN=${IN:?the input folder}; FIRST=${FIRST:-$HOME/runs/OFM}; RUN=${RUN:-$HOME/runs/OFMh}; CODE=${CODE:?a checkout at fbe496d}
WORKERS=${WORKERS:-60}; DAYS=${DAYS:-$HOME/runs/OQ/days,$HOME/runs/OQb/days}
mkdir -p "$RUN"; cd "$RUN" || exit 1; exec >> ofm.log 2>&1
stop() { echo "STOP $(date -u +%FT%TZ): $*"; echo stopped > "$RUN/END"; exit 1; }
echo "waiting $(date -u +%FT%TZ) for $FIRST/END"
export OMP_NUM_THREADS=1 MKL_NUM_THREADS=1 OPENBLAS_NUM_THREADS=1 PYTHONIOENCODING=utf-8 PTID_PENALTY=p2 PTID_ETA_HOURS=120
export PYTHONPATH=$CODE/topology_study:$CODE/topology_study/experiments/node_miqp/diagnostics:$IN
unset PTID_BUILDER_TOL PTID_P0_PREFLIGHT PTID_P0_STRICT
[ ! -e "$RUN/END" ] || stop "this run has ended before (END is there)"
( cd "$IN" && md5sum -c md5.txt ) || stop "an input differs from its md5"
[ "$(git -C "$CODE" rev-parse --short=7 HEAD)" = fbe496d ] && [ -z "$(git -C "$CODE" status --porcelain --untracked-files=no)" ] \
  || stop "$CODE is not a clean fbe496d"
until [ -e "$FIRST/END" ]; do sleep 5; done
grep -q "exit 0" "$FIRST/END" || stop "the registered run did not end well: $(cat "$FIRST/END")"
( cd "$FIRST" && md5sum -c md5_run.txt ) || stop "the registered rows differ from their md5"
[ "$(pgrep -c python)" -eq 0 ] || stop "other python processes on the box"
echo "start $(date -u +%FT%TZ)"
python -B "$IN/order_formulations.py" hand "$DAYS" "$IN/QUALITY.jsonl" "$FIRST" "$RUN" --workers "$WORKERS"
x=$?
echo "exit $x $(date -u +%FT%TZ)"; md5sum rows.jsonl > md5_run.txt; echo "exit $x" > END
