#!/usr/bin/env bash
# EXPERIMENTS.md, "Probing effectiveness and spending", on the server, from its own folder (~/EFin: P1 to P3; ~/EFin2: P1b; ~/EFin3: P2c): checks, then the plan files go to the queue ~/runs/PIPE.
#   eff_server.sh check                     checks only
#   eff_server.sh launch P1|P1b|P2|P2c|P3 [...]     the groups of these parts; starts the queue if none runs (only after the owner's yes to start the server)
# Uses the existing checkout ~/Topo_CLn and the inputs of ~/ABin (both read only). Writes its own folder's plans and the new groups, nothing else.
set -u
IN=$(cd "$(dirname "$0")" && pwd); OLD=$HOME/ABin; NEW=$HOME/Topo_CLn; ROOT=$HOME/runs/PIPE; PY=$HOME/miniconda3/envs/Topo311/bin/python
stop() { echo "STOP $(date -u +%FT%TZ): $*"; exit 1; }
ALL=""
for p in "${@:2}"; do case $p in
    P1) ALL="$ALL EFV81 EFV8286";; P1b) ALL="$ALL EFVb81 EFVb8286";; P2) ALL="$ALL EFMa81 EFMa8286 EFMb81 EFMb8286";; P2c) ALL="$ALL EFMc81 EFMc8286";; P3) ALL="$ALL EFDa81 EFDa8286 EFDb81 EFDb8286";; *) stop "part $p";; esac; done
cd "$IN" || exit 1
md5sum --quiet -c md5.txt || stop "a file of $IN differs from its md5"
for f in starts_new_s81.jsonl starts_new_s8286.jsonl plan_new_s81.jsonl plan_new_s8286.jsonl commit_new.txt; do
    grep -q " \*\?$f\$" "$OLD/md5.txt" || stop "$f is not in ABin's md5"
    [ -e "$f" ] || cp "$OLD/$f" "$f"; cmp -s "$OLD/$f" "$f" || stop "$f differs from ABin's"
done
( cd "$OLD" && md5sum --quiet -c md5.txt ) || stop "an input of ~/ABin differs from its md5"
[ "$(git -C "$NEW" rev-parse HEAD)" = "$(cat commit_new.txt)" ] || stop "$NEW is not at its commit"
[ -z "$(git -C "$NEW" status --porcelain --untracked-files=no)" ] || stop "$NEW has changed files"
[ -e "$HOME/CLin2/PASSED.tests" ] || stop "the tests of this commit have not passed here"
"$PY" -c 'import gurobipy; assert gurobipy.gurobi.version() == (13, 0, 0)' || stop "gurobipy is not 13.0.0"
[ "$(df --output=avail -BG "$HOME" | tail -1 | tr -dc 0-9)" -ge 10 ] || stop "less than 10 GB of disk"
for g in $ALL; do [ ! -e "$ROOT/plan/$g.json" ] && [ ! -e "$ROOT/$g" ] || stop "$g exists already"; done
for g in CLN81 CLN8286 PSN81 PSN8286; do [ -e "$ROOT/$g/PASSED" ] || stop "$g, whose days are read, has not passed"; done
[ ! -e "$ROOT/PAUSE" ] || stop "the queue is paused"
export PYTHONDONTWRITEBYTECODE=1 OMP_NUM_THREADS=1 MKL_NUM_THREADS=1 OPENBLAS_NUM_THREADS=1 PTID_PENALTY=p2 PTID_P0_STRICT=1
T=$NEW/topology_study; X=$T/experiments/node_miqp/diagnostics; export PYTHONPATH=$T:$X:$IN; C=$(cat commit_new.txt); mkdir -p plans
"$PY" -B eff_job.py plan "$IN" "$NEW" "$IN/plans" || stop "plan"
settings() {   # X V kind
    ( cd "$T" && EFF_X=$1 EFF_VALUE=$2 PTID_ETA_HOURS=$((24*$1)) "$PY" -B "$IN/expect.py" "$X/preflight.py" settings --step day --passive-days "$1" --kind "$3" --budget "none,none,none,$2" --start-arm WGT \
        --overrides START_CLIMB=0,SWITCH_CLIMB=0 --commit "$C" ) | grep "PREFLIGHT PASSED" || stop "settings of $3 at $2 after $1 days"
}
for v in 19.53125 78.125 312.5 625 1250 2500; do settings 5 $v psi; done
for v in 312.5 1250 5000; do settings 5 $v rand-h; settings 5 $v exc; done
for v in 5000 20000; do settings 4 $v rand-h; settings 4 $v exc; done
settings 4 20000 proposed; settings 4 5000 psi
[ "${1:-}" = launch ] && [ -n "$ALL" ] || { echo "CHECKS PASSED $(date -u +%FT%TZ); nothing launched"; exit 0; }
START=0; flock -n "$ROOT/lock" true && START=1
for g in $ALL; do cp "plans/$g.json" "$ROOT/$g.new" && mv "$ROOT/$g.new" "$ROOT/plan/$g.json" || stop "copy of $g"; done
echo "LAUNCHED $(date -u +%FT%TZ): the queue takes$ALL"
[ $START = 0 ] || { ( cd "$ROOT" && exec nohup "$PY" -B "$IN/jobqueue.py" "$ROOT" ) >> "$ROOT/queue.log" 2>&1 < /dev/null & sleep 3; echo "queue started: $(pgrep -f "[j]obqueue.py $ROOT")"; }
