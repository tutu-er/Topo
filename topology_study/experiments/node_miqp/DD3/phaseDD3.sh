#!/bin/bash
# D + D3 pilot on the server, seed 81 (DD3/PLAN.md section 1; the user, 2026-12-17: "Please prioritise a quick D + D3
# closed-loop test", then in the coordinator session: "keep testing and running, keep the server busy").
# D + D3 = the W pilot's W1 starts (W1 = D's loop = VLPE, ORIG price, made on this server), VAL0's day with the intraday
# Climb off (START_CLIMB=0,SWITCH_CLIMB=0, S8's D3), D's day end with W1's loop (leader_fixed --dual --arms D
# --loop-arm W1 --certs), the wrong-cert check of the day rows. Control D + D0 = the W1 chain itself (x5_W1_s81,
# end_W1_s81), same starts, same machine, same code; the two differ only in the intraday Climb.
# Checkout: ~/Topo_W as it is (read only, no git action). Writes only ~/runs/W/*_DD3_s81*. Dev seed 81 only.
# Usage: W_COMMIT=81908429 [W=16] bash phaseDD3.sh      (DRYRUN=1 prints the commands)
TS=/home/ubuntu/Topo_W/topology_study; OUT=/home/ubuntu/runs/W; W=${W:-16}; NC=16; G=s81
[ -n "$W_COMMIT" ] || { echo "give W_COMMIT"; exit 1; }
cd $TS || exit 1
[ "$(git rev-parse --short=8 HEAD)" = "$W_COMMIT" ] || { echo "checkout is not at $W_COMMIT"; exit 1; }
[ -z "$(git status --porcelain --untracked-files=no)" ] || { echo "checkout is dirty"; exit 1; }
export OMP_NUM_THREADS=1 MKL_NUM_THREADS=1 OPENBLAS_NUM_THREADS=1 PYTHONPATH=$TS PTID_PENALTY=orig
source ~/miniconda3/etc/profile.d/conda.sh; conda activate Topo311
D=experiments/node_miqp/diagnostics
SLOTS=62
busy() {                    # as phaseW.sh: python processes that used at least a third of a CPU over 30 s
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
if [ -z "$DRYRUN" ]; then
    python -B - <<'PY' || { echo "PREFLIGHT FAILED"; exit 1; }
from ptid.method import model
from ptid.runs import probe_cert as P
from ptid.runs import main_cases as mc
assert model.PENALTY == "orig"
assert P.START_CLIMB is True and P.SWITCH_CLIMB is True and P.CLIMB == 10   # defaults; D3 switches them off per run
a = mc.arm_settings(mc.limits("mid"))
assert a["W1"] == a["VLPE"]
print("settings as registered")
PY
    echo "PREFLIGHT PASSED $(date -u +%FT%TZ) commit $W_COMMIT"
    # wait for W1's 16 starts (its chain has moved on to its own day)
    until [ -f $OUT/starts_W1_$G.jsonl ] && [ "$(grep -c . $OUT/starts_W1_$G.jsonl)" -ge $NC ] \
          && grep -q "x5_W1_$G" $OUT/chain_W1_$G.log 2>/dev/null; do sleep 60; done
    echo "W1 starts ready $(date -u +%FT%TZ) md5 $(md5sum < $OUT/starts_W1_$G.jsonl | cut -c1-8)"
fi
cmds=(
    "python -B $D/day_replay.py $OUT/starts_W1_$G.jsonl $OUT/x5_DD3_$G.jsonl $W 1 all START_CLIMB=0,SWITCH_CLIMB=0 --arm VAL0"
    "python -B $D/participants_check.py $OUT/x5_DD3_$G.jsonl --expect $NC"
    "python -B $D/leader_fixed.py $OUT/end_DD3_$G.json $OUT/x5_DD3_$G.jsonl --dual --arms D --loop-arm W1 --certs --workers $W"
    "python -B $D/wrong_cert_check.py $OUT/x5_DD3_$G.jsonl --workers $W"
)
exec 9>$OUT/.slot.lock
echo "start $(date -u +%FT%TZ) D + D3 seed 81 commit $W_COMMIT"
for c in "${cmds[@]}"; do
    echo "+ $c"
    [ -n "$DRYRUN" ] && continue
    k=$W; case "$c" in *participants_check*) k=1 ;; esac
    flock 9                                     # the W pilot's lock: one step starts at a time, box never oversubscribed
    while :; do
        b=$(busy); l=$(cut -d' ' -f1 /proc/loadavg)
        [ $((b + k)) -le $SLOTS ] && awk -v l=$l -v s=$SLOTS 'BEGIN {exit !(l <= s + 2)}' && break
        sleep 60
    done
    echo "  begin $(date -u +%FT%TZ) ($k workers, $b busy before)"
    eval "$c" 9>&- & pid=$!
    sleep 120; flock -u 9
    wait $pid || { echo "exit 1 $(date -u +%FT%TZ)"; exit 1; }
done
echo "exit 0 $(date -u +%FT%TZ)"
