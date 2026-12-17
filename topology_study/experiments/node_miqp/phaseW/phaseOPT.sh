#!/bin/bash
# OPT, the optimal version on seed 81 (EXPERIMENTS.md, "OPT: the optimal version tested directly"): the user,
# 2026-12-17: "Maybe we can just test the optimal version, rather than step by step check, it is a waste"; "The optimal
# is: No climb(D3) + New penalty(P2) + General/No wide nodes penalty(W)"; default node price "General price" (W2);
# "We need to run more quickly for these experiments, you can use server". Launch only through the coordinator session.
# Development seed 81 only; no seed-93/94 case is built or run; nothing is adopted.
# The study code at $W_COMMIT (~/Topo_W, the W pilot's checkout, read only) runs the optimal version through switches:
#   Algorithm 1 = arm W2 (D's loop VLPE with the node price at every node of 3 or more children);
#   line price P2 (PTID_PENALTY=p2; PTID_ETA_HOURS=120 at the 5 + 0 start, the probing day, its day end and their
#     wrong-certificate check: eta_s from the passive history; at 8 + 0 and 6 + 0 eta_s from all hours), as the P2 study;
#   the day: VAL0's daytime with the intraday Climb off (START_CLIMB=0,SWITCH_CLIMB=0, S8's D3);
#   D's day end through the arm's loop (leader_fixed --dual --arms D --loop-arm W2 --certs).
# The control D (ORIG, W1, VAL0's day with the Climb, D's day end) is the W pilot's W1 chain on this machine.
# One chain, W workers: 8 + 0, 6 + 0, 5 + 0 starts, the 5 + 1 day, participants check, a switch check (every day row
# ran P2 and D3), D's day end, the wrong-certificate checks. Rows in ~/runs/W (names *_OPT_s81*). Each step waits for
# free slots (busy python processes + its workers <= 62, load <= 64), one step at a time across this script and
# phaseW.sh (the same lock ~/runs/W/.slot.lock).
# Usage: W_COMMIT=<the checkout's short commit> [W=16] bash phaseOPT.sh   (DRYRUN=1 prints the commands)
TS=/home/ubuntu/Topo_W/topology_study
[ -n "$W_COMMIT" ] || { echo "give W_COMMIT (the checkout's short commit, recorded at launch)"; exit 1; }
SEEDS=81; NC=16; G=s81; W=${W:-16}; A=W2; T=OPT
OUT=/home/ubuntu/runs/W; mkdir -p $OUT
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
# preflight: the arm and the price as stated, P2's eta on the passive hours, the tests, no confirmation seed
if [ -z "$DRYRUN" ]; then
    PTID_ETA_HOURS=120 python -B - <<'PY' || { echo "PREFLIGHT FAILED: settings"; exit 1; }
from dataclasses import replace
from ptid.method import model
from ptid.runs import main_cases as mc, probe_cert as P
a = mc.arm_settings(mc.limits("mid"))
assert model.PENALTY == "p2" and model.ETA_HOURS == 120
assert replace(a["W2"], node_price_from=0) == a["VLPE"] and a["W2"].node_price_from == 3 and a["W2"].node_gamma == .5
assert a["W2"].K == 9 and a["W2"].reselect_every and a["W2"].loop_polish and not a["W2"].end_polish
assert P.START_CLIMB is True and P.SWITCH_CLIMB is True     # the module defaults; the day turns both off by its switches
print("settings as stated")
PY
    PTID_PENALTY=orig python -B -m pytest -q -p no:cacheprovider ptid/tests/test_w_node_price.py ptid/tests/test_leader_fixed.py > $OUT/pytest_${T}_${G}.log 2>&1 \
        || { echo "PREFLIGHT FAILED: pytest ($OUT/pytest_${T}_${G}.log)"; exit 1; }
    echo "PREFLIGHT PASSED $(date -u +%FT%TZ) commit $W_COMMIT: $(tail -n 1 $OUT/pytest_${T}_${G}.log)"
fi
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
cmds=(
    "python -B ptid/runs/main_cases.py run $dev --days 8 --seeds $SEEDS --arms $A --out $OUT/d8_${T}_${G}.jsonl --workers $W"
    "python -B ptid/runs/main_cases.py run $dev --days 6 --seeds $SEEDS --arms $A --out $OUT/d6_${T}_${G}.jsonl --workers $W"
    "$E python -B $D/day_replay.py starts cases:dev:$L8:$SEEDS:2:$A $OUT/starts_${T}_${G}.jsonl $W 1 all --days 6"
    "$E python -B $D/day_replay.py $OUT/starts_${T}_${G}.jsonl $OUT/x5_${T}_${G}.jsonl $W 1 all START_CLIMB=0,SWITCH_CLIMB=0 --arm VAL0"
    "python -B $D/participants_check.py $OUT/x5_${T}_${G}.jsonl --expect $NC"
    "$E $SWITCH_CHECK"
    "$E python -B $D/leader_fixed.py $OUT/end_${T}_${G}.json $OUT/x5_${T}_${G}.jsonl --dual --arms D --loop-arm $A --certs --workers $W"
    "python -B $D/wrong_cert_check.py $OUT/d8_${T}_${G}.jsonl $OUT/d6_${T}_${G}.jsonl --workers $W"
    "$E python -B $D/wrong_cert_check.py $OUT/x5_${T}_${G}.jsonl --workers $W"
)
exec 9>$OUT/.slot.lock
{
echo "start $(date -u +%FT%TZ) $T = arm $A, PTID_PENALTY=p2, day START_CLIMB=0,SWITCH_CLIMB=0, seeds $SEEDS, commit $W_COMMIT"
for c in "${cmds[@]}"; do
    echo "+ $c"
    [ -n "$DRYRUN" ] && continue
    k=$W; case "$c" in *participants_check*|*switch\ check*) k=1 ;; esac
    flock 9                                     # one step starts at a time (shared with phaseW.sh's chains)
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
} > $OUT/chain_${T}_${G}.log 2>&1
