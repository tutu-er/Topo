#!/usr/bin/env bash
# EXPERIMENTS.md, "Gates in the queue", on the server, from its own folder (~/EFin4): node_miqp/ (gate.py with its checks), facts/ (the cases' true lines, for the certificates) and md5.txt.
#   eff_gate.sh check       the files, the code, and a rehearsal of the checks on groups that have passed (nothing in ~/runs is written)
#   eff_gate.sh install     puts the gates into the queue: (1) EFDa8286, EFDb8286 and EFMc8286 get their gate in "after", while my PAUSE files hold them and nothing of them has started; (2) the gate groups' plan files go in, which makes the
#                           queue read all plan files again; (3) checks that the queue knows the gates; (4) only then takes my three PAUSE files away. From then on the gates hold these groups.
set -u
IN=$(cd "$(dirname "$0")" && pwd); NEW=$HOME/Topo_CLn; ROOT=$HOME/runs/PIPE; PY=$HOME/miniconda3/envs/Topo311/bin/python; G=$IN/node_miqp/effectiveness/gate.py
stop() { echo "STOP $(date -u +%FT%TZ): $*"; exit 1; }
HELD="EFDa8286 EFDb8286 EFMc8286"; GATES="EFGa81 EFGb81 EFGc81 EFGa8286 EFGb8286 EFGc8286"
cd "$IN" || exit 1
md5sum --quiet -c md5.txt || stop "a file of $IN differs from its md5"
[ "$(git -C "$NEW" rev-parse HEAD)" = d10a7409cd5679c260c2fcd639d175fdad5a73ac ] && [ -z "$(git -C "$NEW" status --porcelain --untracked-files=no)" ] || stop "$NEW is not the runs' code"
export PYTHONDONTWRITEBYTECODE=1 OMP_NUM_THREADS=1 MKL_NUM_THREADS=1 OPENBLAS_NUM_THREADS=1 PTID_PENALTY=p2 PTID_P0_STRICT=1 PYTHONPATH=$NEW/topology_study:$NEW/topology_study/experiments/node_miqp/diagnostics
mkdir -p runs/EVID plans try; [ -e runs/PIPE ] || ln -s "$ROOT" runs/PIPE; [ -e runs/EVID/facts ] || ln -s "$IN/facts" runs/EVID/facts
"$PY" -B "$G" plan "$IN" "$NEW" "$IN/plans" "$HOME" || stop "plan"
for g in $GATES; do [ ! -e "$ROOT/plan/$g.json" ] && [ ! -e "$ROOT/$g" ] || stop "$g exists already"; done
case ${1:-} in
check)
    "$PY" -B "$IN/node_miqp/effectiveness/test_gate.py" > try/test.log 2>&1 || stop "the gate's own tests: see try/test.log"
    for g in EFMa81 EFMb81; do "$PY" -B "$G" records "$IN/try/$g" "$g" "$IN/runs" || stop "rehearsal on $g"; done
    for g in EFDb81 EFMc81; do [ -e "$ROOT/$g/PASSED" ] || { "$PY" -B "$G" records "$IN/try/$g" "$g" "$IN/runs"; [ $? = 3 ] || stop "$g has not passed and was not refused"; }; done
    echo "CHECKS PASSED $(date -u +%FT%TZ); nothing installed";;
install)
    for g in $HELD; do [ -e "$ROOT/$g/PAUSE" ] && [ ! -e "$ROOT/$g/jobs" ] || stop "$g is not held, or something of it has started"; done
    mkdir -p before
    for g in $HELD; do
        cp -p "$ROOT/plan/$g.json" "before/$g.json"; "$PY" -B "$G" release "$ROOT/plan/$g.json" > "plans/$g.json" || stop "release $g"
        "$PY" - "before/$g.json" "plans/$g.json" <<'P' || stop "$g: more than its gate would change"
import json, sys
a, b = (json.load(open(p)) for p in sys.argv[1:])
new = [x for x in b["after"] if x not in a["after"]]
sys.exit(not (len(new) == 1 and new[0].startswith("EFG") and dict(b, after=a["after"]) == a))
P
    done
    n=$(grep -c "GROUP EFG" "$ROOT/events.log")
    for g in $HELD $GATES; do cp "plans/$g.json" "$ROOT/$g.new" && mv "$ROOT/$g.new" "$ROOT/plan/$g.json" || stop "copy of $g"; done
    for i in $(seq 1 12); do [ $(($(grep -c "GROUP EFG" "$ROOT/events.log")-n)) -ge 6 ] && break; sleep 5; done
    [ $(($(grep -c "GROUP EFG" "$ROOT/events.log")-n)) -eq 6 ] || stop "the queue has not read the gates; the PAUSE files stay"
    tail -12 "$ROOT/events.log" | grep "BAD PLAN" && stop "the queue refuses a plan file; the PAUSE files stay"
    sleep 20                                                                                       # a whole pass of the queue with the new "after"
    for g in $HELD; do [ ! -e "$ROOT/$g/jobs" ] || stop "$g has started"; done
    for g in $HELD; do rm "$ROOT/$g/PAUSE"; done
    sleep 35
    for g in $HELD; do [ ! -e "$ROOT/$g/jobs" ] || stop "$g has started without its gate"; done
    echo "INSTALLED $(date -u +%FT%TZ): the gates hold $HELD";;
*) stop "check or install";;
esac
