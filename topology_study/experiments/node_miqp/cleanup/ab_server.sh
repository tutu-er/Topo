#!/usr/bin/env bash
# PLAN_AB.md on the server, from ~/ABin: checks, then the six plan files go to the queue ~/runs/PIPE (seed 81 first; seeds 82-86 wait for it).
# Uses the existing checkout ~/Topo_CLn (read only). Writes its input folder and the new groups, nothing else. "launch" needs a running queue;
# "launch-start" starts the queue process if none runs (only after the owner's yes to start the server).
set -u
IN=$HOME/ABin; NEW=$HOME/Topo_CLn; ROOT=$HOME/runs/PIPE; PY=$HOME/miniconda3/envs/Topo311/bin/python; ALL="PSN81 LYN81 TRN81 PSN8286 LYN8286 TRN8286"
stop() { echo "STOP $(date -u +%FT%TZ): $*"; exit 1; }
cd "$IN" || exit 1
md5sum --quiet -c md5.txt || stop "an input differs from its md5"
[ "$(git -C "$NEW" rev-parse HEAD)" = "$(cat commit_new.txt)" ] || stop "$NEW is not at its commit"
[ -z "$(git -C "$NEW" status --porcelain --untracked-files=no)" ] || stop "$NEW has changed files"
[ -e "$HOME/CLin2/PASSED.tests" ] || stop "the tests of this commit have not passed here"
"$PY" -c 'import gurobipy; assert gurobipy.gurobi.version() == (13, 0, 0)' || stop "gurobipy is not 13.0.0"
[ "$(df --output=avail -BG "$HOME" | tail -1 | tr -dc 0-9)" -ge 10 ] || stop "less than 10 GB of disk"
for g in $ALL; do [ ! -e "$ROOT/plan/$g.json" ] && [ ! -e "$ROOT/$g" ] || stop "$g exists already"; done
for g in CLN81 CLN8286 BMK81 BMK8286; do [ -e "$ROOT/$g/PASSED" ] || stop "$g, whose days are read, has not passed"; done
[ ! -e "$ROOT/PAUSE" ] || stop "the queue is paused"
export PYTHONDONTWRITEBYTECODE=1 OMP_NUM_THREADS=1 MKL_NUM_THREADS=1 OPENBLAS_NUM_THREADS=1
T=$NEW/topology_study; mkdir -p "$IN/plans"
PYTHONPATH=$T:$T/experiments/node_miqp/diagnostics:$IN "$PY" -B ab_job.py plan "$IN" "$NEW" "$IN/plans" || stop "plan"
for k in psi proposed; do
    ( cd "$T" && PTID_PENALTY=p2 PTID_ETA_HOURS=120 PTID_P0_STRICT=1 PYTHONPATH=$T "$PY" -B experiments/node_miqp/diagnostics/preflight.py settings --step day --passive-days 5 \
        --kind $k --start-arm WGT --overrides START_CLIMB=0,SWITCH_CLIMB=0 --commit "$(cat "$IN/commit_new.txt")" ) | grep "PREFLIGHT PASSED" || stop "settings of $k"
done
[[ "${1:-}" = launch || "${1:-}" = launch-start ]] || { echo "CHECKS PASSED $(date -u +%FT%TZ); nothing launched"; exit 0; }
START=0; flock -n "$ROOT/lock" true && { [ "$1" = launch-start ] || stop "no queue is running: start it only with the owner's yes"; START=1; }
for g in $ALL; do cp "plans/$g.json" "$ROOT/$g.new" && mv "$ROOT/$g.new" "$ROOT/plan/$g.json" || stop "copy of $g"; done
echo "LAUNCHED $(date -u +%FT%TZ): the queue takes $ALL"
[ $START = 0 ] || { ( cd "$ROOT" && exec nohup "$PY" -B "$IN/jobqueue.py" "$ROOT" ) >> "$ROOT/queue.log" 2>&1 < /dev/null & sleep 3; echo "queue started: $(pgrep -f "[j]obqueue.py $ROOT")"; }
