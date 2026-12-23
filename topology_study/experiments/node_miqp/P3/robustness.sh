#!/usr/bin/env bash
# The robustness test on the server (PLAN_ROBUSTNESS.md): preflight, then diagnostics/robustness.py run, then the false
# cabinet lines of PROP's stored rows at the normal condition, certified in the same way.
#   nohup bash robustness.sh > /dev/null 2>&1 &      with IN (default ~/ROBin) holding robustness.py, base.jsonl and
#   md5.txt (of these two), CODE a clean checkout at fbe496d (read only), and SEEDS as approved
# Writes RUN (default ~/runs/ROB): rob.log, rows.jsonl, normal_wrong_cert.md. Changes no checkout. Seeds 81-86 only.
IN=${IN:-$HOME/ROBin}; RUN=${RUN:-$HOME/runs/ROB}; CODE=${CODE:?a checkout at fbe496d}; SEEDS=${SEEDS:?the approved seeds}
WORKERS=${WORKERS:-60}
NORMAL=${NORMAL:-$(ls "$HOME"/runs/E2P/d8_E2P_s8186.jsonl "$HOME"/runs/E2P/run*/d8_E2P_s8186.jsonl 2> /dev/null | head -1)}
D=$CODE/topology_study/experiments/node_miqp/diagnostics
mkdir -p "$RUN"; cd "$RUN" || exit 1; exec >> rob.log 2>&1
stop() { echo "STOP $(date -u +%FT%TZ): $*"; echo stopped > "$RUN/END"; exit 1; }
echo "start $(date -u +%FT%TZ), code $CODE, inputs $IN, run $RUN, seeds $SEEDS, $WORKERS workers"
export OMP_NUM_THREADS=1 MKL_NUM_THREADS=1 OPENBLAS_NUM_THREADS=1 PYTHONIOENCODING=utf-8 PTID_PENALTY=p2
export PYTHONPATH=$CODE/topology_study:$D
unset PTID_ETA_HOURS PTID_P_S PTID_BUILDER_TOL PTID_P0_PREFLIGHT PTID_P0_STRICT
[ ! -e "$RUN/END" ] || stop "this run has ended before (END is there)"
( cd "$IN" && md5sum -c md5.txt ) || stop "an input differs from its md5"
[ "$(git -C "$CODE" rev-parse --short=7 HEAD)" = fbe496d ] || stop "$CODE is not at fbe496d"
[ -z "$(git -C "$CODE" status --porcelain --untracked-files=no)" ] || stop "$CODE has changed files"
python -c 'import gurobipy; assert gurobipy.gurobi.version() == (13, 0, 0)' || stop "gurobipy is not 13.0.0"
[[ "$SEEDS" =~ ^81(,8[2-6])*$ ]] || stop "seeds $SEEDS: only 81-86, 81 first"
grep -qE '_s9[34]"' "$IN/base.jsonl" && stop "a seed 93-94 case in the inputs"
[ -f "$NORMAL" ] || stop "no d8_E2P_s8186.jsonl"
[ "$(md5sum < "$NORMAL" | cut -d' ' -f1)" = 3bd92a657b209ec68837f2267caa7c24 ] || stop "$NORMAL is not the stored file"
[ "$(df --output=avail -BG "$RUN" | tail -1 | tr -dc 0-9)" -ge 10 ] || stop "less than 10 GB of disk"
[ "$(pgrep -c python)" -eq 0 ] || stop "other python processes on the box"
echo "PREFLIGHT PASSED $(date -u +%FT%TZ)"
python -B "$IN/robustness.py" run "$IN/base.jsonl" "$RUN" --seeds "$SEEDS" --workers "$WORKERS"
x=$?
echo "run: exit $x $(date -u +%FT%TZ)"
python -B "$D/wrong_cert_check.py" "$NORMAL" --arms WGT --workers 16 > normal_wrong_cert.md; y=$?
echo "normal certificates: exit $y $(date -u +%FT%TZ)"
md5sum rows.jsonl normal_wrong_cert.md > md5_run.txt; echo "exit $x $y" > END
