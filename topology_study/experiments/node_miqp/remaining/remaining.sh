#!/usr/bin/env bash
# The remaining development experiments on the server (PLAN_REMAINING.md): checks the inputs and the code, adds the named
# groups to the queue and starts it if it does not run.
#   bash remaining.sh GROUP ...        groups of plan.py; IN (default ~/PIPEin) holds this folder's files, robustness.py,
#                                      real_feeders.py and md5.txt of all of them
# The code is read only. Outputs: ~/runs/PIPE. Changes nothing else.
set -u
IN=${IN:-$HOME/PIPEin}; ROOT=$HOME/runs/PIPE; CODE=$HOME/Topo_P1M; PY=$HOME/miniconda3/envs/Topo311/bin/python
stop() { echo "STOP $(date -u +%FT%TZ): $*"; exit 1; }
cd "$IN" || exit 1
md5sum --quiet -c md5.txt || stop "an input differs from its md5"
[ "$(git -C "$CODE" rev-parse --short=7 HEAD)" = fbe496d ] || stop "$CODE is not at fbe496d"
[ -z "$(git -C "$CODE" status --porcelain --untracked-files=no)" ] || stop "$CODE has changed files"
"$PY" -c 'import gurobipy; assert gurobipy.gurobi.version() == (13, 0, 0)' || stop "gurobipy is not 13.0.0"
[ "$(df --output=avail -BG "$HOME" | tail -1 | tr -dc 0-9)" -ge 10 ] || stop "less than 10 GB of disk"
( cd "$HOME/P1Min" && md5sum --quiet -c <<'M'
2a7116552030c20d0f58a2c48290f628  starts_WGT_s8186.jsonl
b8eae301130eee4e3edef95dd60aadd0  x5_WGT_A_s8186.jsonl
f4f279888561707351a785c5ce25c317  x5_WGTnoord_s8186.jsonl
M
) || stop "a stored input changed"
echo "b6726b16aa47ccf7007b9e0210819f3c  $HOME/runs/P1M/x5_WGT_M_s8186.jsonl" | md5sum --quiet -c || stop "a stored input changed"
for r in P13S81 P13S82to86; do
    ( cd "$HOME/runs/$r" && sed -nE 's|^([0-9a-f]{64}) +(jobs/[^/]*/day.jsonl)$|\1  \2|p' SHA256SUMS | sha256sum --quiet -c ) || stop "a day of $r changed"
done
echo "CHECKS PASSED $(date -u +%FT%TZ)"
mkdir -p "$ROOT/plan" "$ROOT/new"
PIPE_HOME=$HOME "$PY" plan.py "$ROOT/new" "$@" || stop "plan.py"
for g in "$@"; do
    [ ! -e "$ROOT/plan/$g.json" ] || stop "$g is in the queue already"
    mv "$ROOT/new/$g.json" "$ROOT/plan/$g.json"
done
if flock -n "$ROOT/lock" true; then
    ( cd "$ROOT" && exec nohup "$PY" -B "$IN/jobqueue.py" "$ROOT" ) >> "$ROOT/queue.log" 2>&1 < /dev/null &
    sleep 3; echo "queue started: $(pgrep -f "[j]obqueue.py $ROOT")"
else
    echo "the running queue takes them"
fi
