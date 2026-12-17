#!/bin/bash
# OPT-W0, the optimal version without the node price, on seed 81 (EXPERIMENTS.md, "OPT-W0"). The user, 2026-12-17:
# "General price, but remember to leave a switcher for No node price"; after OPT's 6 + 0 loss on M1_1 s81 (W2's node
# price turned away a true line): "ok, remember to test W0". Launch only through the coordinator session.
# Development seed 81 only; no seed-93/94 case is built or run; nothing is adopted.
# The same as phaseOPT.sh (study code $W_COMMIT in ~/Topo_W, read only) except the arm: W0 = D's loop VLPE with
# node_gamma = 0 (no node price anywhere); P2 line price (PTID_ETA_HOURS=120 at the 5 + 0 start, the day, its end and
# their wrong-certificate check; all hours at 8 + 0 and 6 + 0); VAL0's day with the intraday Climb off (D3); D's day
# end through the W0 loop (leader_fixed --dual --arms D --loop-arm W0 --certs). Rows ~/runs/W/*_OPTW0_s81*.
# Steps one at a time, the 5 + 1 path first: 5 + 0 starts, the 5 + 1 day, participants check, switch check, D's day end,
# the day's wrong-certificate check, then 8 + 0, 6 + 0 and their wrong-certificate check.
# Workers: 14 while OPT (phaseOPT2.sh) or the W pilot (phaseW.sh) still runs (their peak is 32 + 16 = 48 slots, so
# 48 + 14 <= 62 and OPT never waits for this run), else 16. Each step also waits for free slots (busy python processes
# + its workers <= 62, load <= 64) under the shared lock ~/runs/W/.slot.lock.
# Usage: W_COMMIT=<the checkout's short commit> nohup bash phaseOPTW0.sh > ~/runs/W/phaseOPTW0.log 2>&1 &
#   (DRYRUN=1 prints the commands)
TS=/home/ubuntu/Topo_W/topology_study
[ -n "$W_COMMIT" ] || { echo "give W_COMMIT (the checkout's short commit, recorded at launch)"; exit 1; }
SEEDS=81; NC=16; G=s81; A=W0; T=OPTW0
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
others() { pgrep -f "bash .*/runs/W/phaseOPT2.sh|bash .*/runs/W/phaseW.sh" > /dev/null; }   # OPT or the W pilot runs
# preflight: the arm and the price as stated, P2's eta on the passive hours, the tests, no confirmation seed
if [ -z "$DRYRUN" ]; then
    PTID_ETA_HOURS=120 python -B - <<'PY' || { echo "PREFLIGHT FAILED: settings"; exit 1; }
from dataclasses import replace
from ptid.method import model
from ptid.runs import main_cases as mc, probe_cert as P
a = mc.arm_settings(mc.limits("mid"))
assert model.PENALTY == "p2" and model.ETA_HOURS == 120
assert replace(a["W0"], node_gamma=.5) == a["VLPE"] and a["W0"].node_gamma == 0 and a["W0"].node_price_from == 0
assert a["W0"].K == 9 and a["W0"].reselect_every and a["W0"].loop_polish and not a["W0"].end_polish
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
    assert r['refit_arm'] == 'VAL0' and r.get('start_arm') == '$A', (r['feeder'], r.get('refit_arm'), r.get('start_arm'))
print('switch check passed:', len(rows), 'days from $A starts ran P2 (eta 120 h) with the intraday Climb off')
PY"
cmds=(                      # @W@ = the step's workers, set when the step starts
    "$E python -B $D/day_replay.py starts cases:dev:$L8:$SEEDS:2:$A $OUT/starts_${T}_${G}.jsonl @W@ 1 all --days 6"
    "$E python -B $D/day_replay.py $OUT/starts_${T}_${G}.jsonl $OUT/x5_${T}_${G}.jsonl @W@ 1 all START_CLIMB=0,SWITCH_CLIMB=0 --arm VAL0"
    "python -B $D/participants_check.py $OUT/x5_${T}_${G}.jsonl --expect $NC"
    "$E $SWITCH_CHECK"
    "$E python -B $D/leader_fixed.py $OUT/end_${T}_${G}.json $OUT/x5_${T}_${G}.jsonl --dual --arms D --loop-arm $A --certs --workers @W@"
    "$E python -B $D/wrong_cert_check.py $OUT/x5_${T}_${G}.jsonl --workers @W@"
    "python -B ptid/runs/main_cases.py run $dev --days 8 --seeds $SEEDS --arms $A --out $OUT/d8_${T}_${G}.jsonl --workers @W@"
    "python -B ptid/runs/main_cases.py run $dev --days 6 --seeds $SEEDS --arms $A --out $OUT/d6_${T}_${G}.jsonl --workers @W@"
    "python -B $D/wrong_cert_check.py $OUT/d8_${T}_${G}.jsonl $OUT/d6_${T}_${G}.jsonl --workers @W@"
)
exec 9>>$OUT/.slot.lock
{
echo "start $(date -u +%FT%TZ) $T = arm $A, PTID_PENALTY=p2, day START_CLIMB=0,SWITCH_CLIMB=0, seeds $SEEDS, commit $W_COMMIT"
for c in "${cmds[@]}"; do
    if [ -n "$DRYRUN" ]; then echo "+ ${c//@W@/14}"; continue; fi
    flock 9                                     # one step starts at a time (shared with phaseW.sh and phaseOPT2.sh)
    while :; do
        if others; then w=14; else w=16; fi
        k=$w; case "$c" in *participants_check*|*switch\ check*) k=1 ;; esac
        b=$(busy); l=$(cut -d' ' -f1 /proc/loadavg)
        [ $((b + k)) -le $SLOTS ] && awk -v l=$l -v s=$SLOTS 'BEGIN {exit !(l <= s + 2)}' && break
        sleep 60
    done
    c=${c//@W@/$w}
    echo "+ $c"
    echo "  begin $(date -u +%FT%TZ) ($k workers, $b busy before)"
    eval "$c" 9>&- & pid=$!
    sleep 120; flock -u 9
    wait $pid || { echo "exit 1 $(date -u +%FT%TZ)"; exit 1; }
done
echo "exit 0 $(date -u +%FT%TZ)"
} > $OUT/chain_${T}_${G}.log 2>&1
