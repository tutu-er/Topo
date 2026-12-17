#!/bin/bash
# OPT's remaining steps in parallel (the user, coordinator session, 2026-12-17 14:27 UTC: "put all the effort to run
# opt first"). Replaces phaseOPT.sh's serial chain after its 8 + 0 step started: the same commands, rows and checks
# (EXPERIMENTS.md "OPT, the optimal version tested directly"), run as a graph:
#   critical path: 5 + 0 starts -> the 5 + 1 day -> participants check -> switch check -> {D's day end, the day's
#     wrong-certificate check} side by side;
#   beside it: 6 + 0;
#   then: the wrong-certificate check of 8 + 0 and 6 + 0, once 8 + 0 (phaseOPT.sh's running step, left to finish:
#     its processes are found by their --out file) and 6 + 0 are both done.
# Before launching it, stop ONLY phaseOPT.sh's main bash process (kill <its PID>, given here as OPT1_PID); its running
# 8 + 0 step (a forked bash shell of the same name and main_cases with its workers) goes on and writes d8_OPT_s81.jsonl.
# Every step waits for free slots (busy python processes + its workers <= 62, load <= 64), one start at a time
# (the lock ~/runs/W/.slot.lock, shared with phaseW.sh), so the box is never oversubscribed.
# Step logs ~/runs/W/opt2_<step>.log (each ends with "exit N"); progress ~/runs/W/phaseOPT2.log.
# Usage: W_COMMIT=81908429 OPT1_PID=<phaseOPT.sh's PID> nohup bash phaseOPT2.sh > ~/runs/W/phaseOPT2.log 2>&1 &
#   (DRYRUN=1 prints the graph)
TS=/home/ubuntu/Topo_W/topology_study
[ -n "$W_COMMIT" ] || { echo "give W_COMMIT"; exit 1; }
SEEDS=81; NC=16; G=s81; W=${W:-16}; A=W2; T=OPT
OUT=/home/ubuntu/runs/W
cd $TS || exit 1
[ "$(git rev-parse --short HEAD)" = "$W_COMMIT" ] || { echo "checkout is not at $W_COMMIT"; exit 1; }
[ -z "$(git status --porcelain --untracked-files=no)" ] || { echo "checkout is dirty"; exit 1; }
export OMP_NUM_THREADS=1 MKL_NUM_THREADS=1 OPENBLAS_NUM_THREADS=1 PYTHONPATH=$TS PTID_PENALTY=p2
source ~/miniconda3/etc/profile.d/conda.sh; conda activate Topo311
D=experiments/node_miqp/diagnostics
L8=A1,A2s2,A2p,N0,M1,M2s,M2p,M0
dev="--loads edp --layouts $L8 --per-seed 2 --limits mid --budget 12,2000,30000,20000"
E="PTID_ETA_HOURS=120"
SLOTS=62
say() { echo "$(date -u +%FT%TZ) $*"; }
busy() {                    # python processes of ubuntu that used at least a third of a CPU over 30 s
    declare -A t0=(); local hz n=0 p t
    hz=$(getconf CLK_TCK)
    for p in $(pgrep -u ubuntu python); do t0[$p]=$(awk '{print $14+$15}' /proc/$p/stat 2>/dev/null); done
    sleep 30
    for p in "${!t0[@]}"; do
        t=$(awk '{print $14+$15}' /proc/$p/stat 2>/dev/null)
        [ -n "$t" ] && [ -n "${t0[$p]}" ] && [ $((t - t0[$p])) -ge $((30 * hz / 3)) ] && n=$((n + 1))
    done
    echo $n
}
step() {                    # step NAME WORKERS COMMAND: wait for slots (own lock fd per branch), run, log, exit code
    local name=$1 k=$2 c=$3 log=$OUT/opt2_$1.log b l pid rc
    echo "+ $c" > $log
    [ -n "$DRYRUN" ] && { say "dry $name ($k workers)"; echo "exit 0" >> $log; return 0; }
    exec 9>>$OUT/.slot.lock
    flock 9
    while :; do
        b=$(busy); l=$(cut -d' ' -f1 /proc/loadavg)
        [ $((b + k)) -le $SLOTS ] && awk -v l=$l -v s=$SLOTS 'BEGIN {exit !(l <= s + 2)}' && break
        sleep 60
    done
    say "begin $name ($k workers, $b busy before)"
    echo "  begin $(date -u +%FT%TZ) ($k workers, $b busy before)" >> $log
    ( eval "$c" ) >> $log 2>&1 9>&- & pid=$!
    sleep 120; flock -u 9; exec 9>&-
    wait $pid; rc=$?
    echo "exit $rc" >> $log
    say "end $name: exit $rc"
    return $rc
}
SWITCH_CHECK="python -B - $OUT/x5_${T}_${G}.jsonl <<'PY'
import json, sys
rows = [json.loads(l) for l in open(sys.argv[1]) if l.strip()]
assert len(rows) == $NC, len(rows)
for r in rows:
    S = r['splits']['1']
    o = S.get('overrides') or {}
    assert float(o.get('START_CLIMB', 1)) == 0 and float(o.get('SWITCH_CLIMB', 1)) == 0, (r['feeder'], o)
    assert (S.get('penalty') or {}).get('kind') == 'p2' and (S.get('penalty') or {}).get('eta_hours') == 120, (r['feeder'], S.get('penalty'))
print('switch check passed:', len(rows), 'days ran P2 (eta 120 h) with the intraday Climb off')
PY"
D8="$OUT/d8_${T}_${G}.jsonl"
critical() {
    step starts $W "$E python -B $D/day_replay.py starts cases:dev:$L8:$SEEDS:2:$A $OUT/starts_${T}_${G}.jsonl $W 1 all --days 6" &&
    step x5 $W "$E python -B $D/day_replay.py $OUT/starts_${T}_${G}.jsonl $OUT/x5_${T}_${G}.jsonl $W 1 all START_CLIMB=0,SWITCH_CLIMB=0 --arm VAL0" &&
    step participants 1 "python -B $D/participants_check.py $OUT/x5_${T}_${G}.jsonl --expect $NC" &&
    step switch 1 "$E $SWITCH_CHECK" || return 1
    step end $W "$E python -B $D/leader_fixed.py $OUT/end_${T}_${G}.json $OUT/x5_${T}_${G}.jsonl --dual --arms D --loop-arm $A --certs --workers $W" & p1=$!
    sleep 5
    step wrong_x5 $W "$E python -B $D/wrong_cert_check.py $OUT/x5_${T}_${G}.jsonl --workers $W" & p2=$!
    wait $p1; r1=$?; wait $p2; r2=$?
    [ $r1 = 0 ] && [ $r2 = 0 ]
}
side() {
    step d6 $W "python -B ptid/runs/main_cases.py run $dev --days 6 --seeds $SEEDS --arms $A --out $OUT/d6_${T}_${G}.jsonl --workers $W" || return 1
    if [ -z "$DRYRUN" ]; then
        while pgrep -f -- "--out $D8" > /dev/null; do sleep 60; done       # phaseOPT.sh's 8 + 0 step has ended
        n=$(grep -c . $D8 2>/dev/null); [ "$n" = "$NC" ] || { say "8 + 0 has $n of $NC rows: its wrong-cert check not run"; return 1; }
    fi
    say "8 + 0 done ($NC rows)"
    step wrong_d86 $W "python -B $D/wrong_cert_check.py $D8 $OUT/d6_${T}_${G}.jsonl --workers $W"
}
say "phaseOPT2 from $(git rev-parse --short HEAD): $T = arm $A, PTID_PENALTY=p2, day START_CLIMB=0,SWITCH_CLIMB=0, seeds $SEEDS"
if [ -z "$DRYRUN" ]; then
    [ -n "$OPT1_PID" ] || { say "give OPT1_PID (phaseOPT.sh's main bash process, stopped)"; exit 1; }
    kill -0 $OPT1_PID 2>/dev/null && { say "phaseOPT.sh ($OPT1_PID) still runs: stop it first"; exit 1; }
    PTID_ETA_HOURS=120 python -B -c "
from ptid.method import model
from ptid.runs import main_cases as mc
a = mc.arm_settings(mc.limits('mid'))['W2']
assert model.PENALTY == 'p2' and model.ETA_HOURS == 120 and a.node_price_from == 3 and a.node_gamma == .5 and a.reselect_every
print('settings as stated')" || { say "PREFLIGHT FAILED"; exit 1; }
fi
critical & pc=$!
sleep 10
side & ps=$!
wait $pc; rc1=$?; wait $ps; rc2=$?
say "phaseOPT2: all done (critical exit $rc1, side exit $rc2)"
