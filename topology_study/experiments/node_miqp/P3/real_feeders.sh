#!/usr/bin/env bash
# PROP and SB on the real feeders, 8, 12 and 16 passive days (PLAN_REAL_FEEDERS.md): preflight, every case's data
# rebuilt and compared, then diagnostics/real_feeders.py run.
#   nohup bash real_feeders.sh > /dev/null 2>&1 &      with IN (default ~/RFin) holding real_feeders.py, robustness.py,
#   base.jsonl and md5.txt (of these three), CODE a clean checkout at fbe496d with the data links (read only)
# Writes RUN (default ~/runs/RF): rf.log, rows.jsonl. Changes no checkout. Seed 81 only; the reserved feeders are refused.
IN=${IN:-$HOME/RFin}; RUN=${RUN:-$HOME/runs/RF}; CODE=${CODE:?a checkout at fbe496d}
WORKERS=${WORKERS:-50}                  # 50, not 60: memory (real_feeders.py, order)
D=$CODE/topology_study/experiments/node_miqp/diagnostics
mkdir -p "$RUN"; cd "$RUN" || exit 1; exec >> rf.log 2>&1
stop() { echo "STOP $(date -u +%FT%TZ): $*"; echo stopped > "$RUN/END"; exit 1; }
echo "start $(date -u +%FT%TZ), code $CODE, inputs $IN, run $RUN, $WORKERS workers"
export OMP_NUM_THREADS=1 MKL_NUM_THREADS=1 OPENBLAS_NUM_THREADS=1 PYTHONIOENCODING=utf-8 PTID_PENALTY=p2
export PYTHONPATH=$CODE/topology_study:$D
unset PTID_ETA_HOURS PTID_P_S PTID_BUILDER_TOL PTID_P0_PREFLIGHT PTID_P0_STRICT
[ ! -e "$RUN/END" ] || stop "this run has ended before (END is there)"
( cd "$IN" && md5sum -c md5.txt ) || stop "an input differs from its md5"
[ "$(git -C "$CODE" rev-parse --short=7 HEAD)" = fbe496d ] || stop "$CODE is not at fbe496d"
[ -z "$(git -C "$CODE" status --porcelain --untracked-files=no)" ] || stop "$CODE has changed files"
python -c 'import gurobipy; assert gurobipy.gurobi.version() == (13, 0, 0)' || stop "gurobipy is not 13.0.0"
for x in nonsynthetic_eu_lv_20261123/extracted/Sim_files_190128_OK_V0/RunDss ieee_eu_lv_20261206; do
    [ -d "$CODE/data/$x" ] || stop "$CODE/data/$x is missing"
done
[ "$(df --output=avail -BG "$RUN" | tail -1 | tr -dc 0-9)" -ge 10 ] || stop "less than 10 GB of disk"
[ "$(awk '/MemAvailable/ {print int($2/1048576)}' /proc/meminfo)" -ge 110 ] || stop "less than 110 GB of memory free"
[ "$(pgrep -c python)" -eq 0 ] || stop "other python processes on the box"
python -B "$IN/real_feeders.py" check "$IN/base.jsonl" --workers 16 || stop "a case's data differ from the prepared ones"
echo "PREFLIGHT PASSED $(date -u +%FT%TZ)"
python -B "$IN/real_feeders.py" run "$IN/base.jsonl" "$RUN" --workers "$WORKERS"
x=$?
echo "run: exit $x $(date -u +%FT%TZ)"
md5sum rows.jsonl > md5_run.txt; echo "exit $x" > END
