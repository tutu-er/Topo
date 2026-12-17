#!/bin/bash
# OPT, OPT-W0 and D on the other development seeds 82-86 (80 cases), and the SB baseline under the P2 line price on
# seeds 81-86 (EXPERIMENTS.md, "OPT, OPT-W0 and D on seeds 82-86"). Seeds 82-86 run only on the user's word (OPT's and
# OPT-W0's registrations); launch only through the coordinator session. No seed-93/94 case is built or run; nothing is
# adopted. Study code $W_COMMIT in ~/Topo_W (read only), the same commands as phaseOPT.sh, phaseOPTW0.sh and phaseW.sh:
#   OPT    arm W2 (general node price), PTID_PENALTY=p2 (PTID_ETA_HOURS=120 at the 5 + 0 start, the day, its end and
#          their wrong-certificate check; all hours at 8 + 0 and 6 + 0), VAL0's day with START_CLIMB=0,SWITCH_CLIMB=0,
#          D's day end through the W2 loop.
#   OPTW0  the same with arm W0 (no node price).
#   W1     D, the control (the W pilot's stage 2 W1): arm W1 = VLPE, PTID_PENALTY=orig, VAL0's day with the Climb,
#          D's day end through the W1 loop.
#   SBP2   the SB baseline (main_cases arm SB) under PTID_PENALTY=p2 at 8 + 0 and 6 + 0 on seeds 81-86 (96 cases):
#          the baseline beside OPT and OPT-W0 (the best builder is in every d8/d6 row).
# Each chain, steps one at a time: 8 + 0, 6 + 0 (the passive points first, as W's stage 2), 5 + 0 starts, the 5 + 1
# day, participants check, switch check, D's day end, the day's wrong-certificate check, then the 8 + 0 / 6 + 0
# wrong-certificate check. SBP2: 8 + 0 and 6 + 0 only (SB has no certificate).
# Slots: a step starts when busy python processes + its workers <= 62 and load <= 64; its workers = min(20, 62 - busy),
# at least 8 (checks 1), so the 64 vCPUs are used but never oversubscribed (time-limited solves would differ). Worker
# counts do not change any row (each case is solved alone, one thread). Seed 81 keeps priority: the step takes the
# shared lock ~/runs/W/.slot.lock (as phaseOPT2.sh, phaseOPTW0.sh, phaseW.sh and phaseDD3.sh do) only to check and
# start, never while waiting, and it does not start while one of those seed-81 queues waits for slots or for the lock
# (that queue then takes the freed slots first). Other queues on the box (phase P2's) count as busy processes.
# D: if the P2 study's ORIG chain runs seeds 82-86 on this server, it is D (W's amendment of 13:26), and
# CHAINS="OPT OPTW0 SBP2" leaves W1 out.
# Pause: touch ~/runs/W/.stop_opt86 and each chain stops before its next step (a running step finishes).
# Rows ~/runs/W/{d8,d6,starts,x5,end}_<T>_s8286*, d{8,6}_SBP2_s8186.jsonl; logs chain_<T>_s8286.log, chain_SBP2_s8186.log.
# Usage: W_COMMIT=<the checkout's short commit> nohup bash phaseOPT86.sh > ~/runs/W/phaseOPT86.log 2>&1 &
#   (DRYRUN=1 prints the commands; CHAINS="OPT OPTW0 W1 SBP2" is the default and the start order)
TS=/home/ubuntu/Topo_W/topology_study
[ -n "$W_COMMIT" ] || { echo "give W_COMMIT (the checkout's short commit, recorded at launch)"; exit 1; }
SEEDS=82,83,84,85,86; NC=80; G=s8286
OUT=/home/ubuntu/runs/W; mkdir -p $OUT
cd $TS || exit 1
[ "$(git rev-parse --short HEAD)" = "$W_COMMIT" ] || { echo "checkout is not at $W_COMMIT"; exit 1; }
[ -z "$(git status --porcelain --untracked-files=no)" ] || { echo "checkout is dirty"; exit 1; }
export OMP_NUM_THREADS=1 MKL_NUM_THREADS=1 OPENBLAS_NUM_THREADS=1 PYTHONPATH=$TS
unset PTID_PENALTY PTID_ETA_HOURS
source ~/miniconda3/etc/profile.d/conda.sh; conda activate Topo311
D=experiments/node_miqp/diagnostics
L8=A1,A2s2,A2p,N0,M1,M2s,M2p,M0
dev="--loads edp --layouts $L8 --per-seed 2 --limits mid --budget 12,2000,30000,20000"
SLOTS=62; WMAX=20; WMIN=8
CHAINS=${CHAINS:-OPT OPTW0 W1 SBP2}
for c in $CHAINS; do case $c in OPT|OPTW0|W1|SBP2) ;; *) echo "unknown chain $c"; exit 1 ;; esac; done
case ",$SEEDS," in *,93,*|*,94,*) echo "PREFLIGHT FAILED: a confirmation seed"; exit 1 ;; esac
seed81_waiting() {          # a seed-81 queue (phaseOPT2.sh, phaseOPTW0.sh, phaseW.sh, phaseDD3.sh) waits for the lock or slots
    local p c
    for p in $(pgrep -f "bash .*/runs/W/phase(OPT2|OPTW0|W|DD3)\.sh"); do
        for c in $(pgrep -P $p); do
            case "$(tr '\0' ' ' < /proc/$c/cmdline 2>/dev/null)" in "sleep 60 "*|"sleep 30 "*|"flock "*) return 0 ;; esac
        done
    done
    return 1
}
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
# preflight: the arms and the prices as stated, the tests
if [ -z "$DRYRUN" ]; then
    for pe in "orig " "p2 " "p2 120"; do
        set -- $pe
        PTID_PENALTY=$1 PTID_ETA_HOURS=${2:-0} python -B - $1 $2 <<'PY' || { echo "PREFLIGHT FAILED: settings ($pe)"; exit 1; }
import sys
from dataclasses import replace
from ptid.method import model
from ptid.runs import main_cases as mc, probe_cert as P
kind, eta = sys.argv[1], (int(sys.argv[2]) if len(sys.argv) > 2 else None)
assert model.PENALTY == kind and model.ETA_HOURS == eta, (model.PENALTY, model.ETA_HOURS)
a = mc.arm_settings(mc.limits("mid"))
assert a["W1"] == a["VLPE"] and replace(a["W0"], node_gamma=.5) == a["VLPE"] and replace(a["W2"], node_price_from=0) == a["VLPE"]
assert (a["W0"].node_gamma, a["W1"].node_gamma, a["W2"].node_gamma) == (0., .5, .5)
assert (a["W0"].node_price_from, a["W1"].node_price_from, a["W2"].node_price_from) == (0, 0, 3)
assert all(a[k].K == 9 and a[k].reselect_every and a[k].loop_polish and not a[k].end_polish for k in ("W0", "W1", "W2"))
assert not a["SB"].wide_node_miqp and not a["SB"].labels and a["SB"].rounds == 8 and a["SB"].until_stable
assert P.START_CLIMB is True and P.SWITCH_CLIMB is True     # the module defaults; OPT's days turn both off by switches
print("settings as stated:", kind, eta)
PY
    done
    PTID_PENALTY=orig python -B -m pytest -q -p no:cacheprovider ptid/tests/test_w_node_price.py ptid/tests/test_leader_fixed.py > $OUT/pytest_opt86.log 2>&1 \
        || { echo "PREFLIGHT FAILED: pytest ($OUT/pytest_opt86.log)"; exit 1; }
    echo "PREFLIGHT PASSED $(date -u +%FT%TZ) commit $W_COMMIT: $(tail -n 1 $OUT/pytest_opt86.log)"
fi
switch_check() {            # $1 tag, $2 arm, $3 penalty kind, $4 eta hours (or None), $5 climbs (on|off)
    cat <<EOF
python -B - $OUT/x5_$1_${G}.jsonl <<'PY'
import json, sys
rows = [json.loads(l) for l in open(sys.argv[1]) if l.strip()]
assert len(rows) == $NC, len(rows)
for r in rows:
    S = r['splits']['1']
    o = S.get('overrides') or {}
    off = float(o.get('START_CLIMB', 1)) == 0 and float(o.get('SWITCH_CLIMB', 1)) == 0
    on = 'START_CLIMB' not in o and 'SWITCH_CLIMB' not in o
    assert (off if '$5' == 'off' else on), (r['feeder'], o)
    p = S.get('penalty') or {}
    assert p.get('kind') == '$3' and p.get('eta_hours') == $4, (r['feeder'], p)
    assert r['refit_arm'] == 'VAL0' and r.get('start_arm') == '$2', (r['feeder'], r.get('refit_arm'), r.get('start_arm'))
print('switch check passed:', len(rows), 'days from $2 starts ran $3 (eta $4) with the intraday Climb $5')
PY
EOF
}
chain() {
    local T=$1 A P E OV CL ETA S=$SEEDS LG=$G log
    case $T in
        OPT)   A=W2; P=p2;   E="PTID_ETA_HOURS=120"; OV=" START_CLIMB=0,SWITCH_CLIMB=0"; CL=off; ETA=120 ;;
        OPTW0) A=W0; P=p2;   E="PTID_ETA_HOURS=120"; OV=" START_CLIMB=0,SWITCH_CLIMB=0"; CL=off; ETA=120 ;;
        W1)    A=W1; P=orig; E="";                   OV="";                              CL=on;  ETA=None ;;
        SBP2)  A=SB; P=p2; S=81,$SEEDS; LG=s8186 ;;
    esac
    local -a cmds
    if [ $T = SBP2 ]; then
        cmds=(
            "python -B ptid/runs/main_cases.py run $dev --days 8 --seeds $S --arms SB --out $OUT/d8_SBP2_s8186.jsonl --workers @W@"
            "python -B ptid/runs/main_cases.py run $dev --days 6 --seeds $S --arms SB --out $OUT/d6_SBP2_s8186.jsonl --workers @W@"
        )
    else
        cmds=(
            "python -B ptid/runs/main_cases.py run $dev --days 8 --seeds $SEEDS --arms $A --out $OUT/d8_${T}_${G}.jsonl --workers @W@"
            "python -B ptid/runs/main_cases.py run $dev --days 6 --seeds $SEEDS --arms $A --out $OUT/d6_${T}_${G}.jsonl --workers @W@"
            "$E python -B $D/day_replay.py starts cases:dev:$L8:$SEEDS:2:$A $OUT/starts_${T}_${G}.jsonl @W@ 1 all --days 6"
            "$E python -B $D/day_replay.py $OUT/starts_${T}_${G}.jsonl $OUT/x5_${T}_${G}.jsonl @W@ 1 all$OV --arm VAL0"
            "python -B $D/participants_check.py $OUT/x5_${T}_${G}.jsonl --expect $NC"
            "$E $(switch_check $T $A $P $ETA $CL)"
            "$E python -B $D/leader_fixed.py $OUT/end_${T}_${G}.json $OUT/x5_${T}_${G}.jsonl --dual --arms D --loop-arm $A --certs --workers @W@"
            "$E python -B $D/wrong_cert_check.py $OUT/x5_${T}_${G}.jsonl --workers @W@"
            "python -B $D/wrong_cert_check.py $OUT/d8_${T}_${G}.jsonl $OUT/d6_${T}_${G}.jsonl --workers @W@"
        )
    fi
    export PTID_PENALTY=$P
    log=$OUT/chain_${T}_${LG}.log; [ -n "$DRYRUN" ] && log=/dev/stdout
    exec 9>>$OUT/.slot.lock
    {
    echo "start $(date -u +%FT%TZ) $T = arm $A, PTID_PENALTY=$P${E:+ ($E from the 5 + 0 start on)}${OV:+, day$OV}, seeds $S, commit $W_COMMIT"
    local c b l w chk pid
    for c in "${cmds[@]}"; do
        if [ -n "$DRYRUN" ]; then echo "+ ${c//@W@/$WMAX}"; continue; fi
        case "$c" in *participants_check*|*switch\ check*) chk=1 ;; *) chk= ;; esac
        while :; do
            [ -e $OUT/.stop_opt86 ] && { echo "stopped before the next step $(date -u +%FT%TZ) (.stop_opt86)"; return 2; }
            seed81_waiting && { sleep 60; continue; }
            flock 9                             # one step starts at a time (shared with the other W queues)
            b=$(busy); l=$(cut -d' ' -f1 /proc/loadavg)
            if [ -n "$chk" ]; then w=1; else w=$((SLOTS - b)); [ $w -gt $WMAX ] && w=$WMAX; fi
            if ! seed81_waiting && { [ -n "$chk" ] || [ $w -ge $WMIN ]; } && [ $((b + w)) -le $SLOTS ] \
                && awk -v l=$l -v s=$SLOTS 'BEGIN {exit !(l <= s + 2)}'; then break; fi
            flock -u 9; sleep 60
        done
        c=${c//@W@/$w}
        echo "+ $c"
        echo "  begin $(date -u +%FT%TZ) ($w workers, $b busy before)"
        eval "$c" 9>&- & pid=$!
        sleep 120; flock -u 9
        wait $pid || { echo "exit 1 $(date -u +%FT%TZ)"; return 1; }
    done
    echo "exit 0 $(date -u +%FT%TZ)"
    } > $log 2>&1
}
echo "chains $CHAINS start $(date -u +%FT%TZ)"
for t in $CHAINS; do chain $t & sleep 5; done
wait
[ -n "$DRYRUN" ] && exit 0
echo "all chains ended $(date -u +%FT%TZ): $(for t in $CHAINS; do echo -n "$t "; grep -h '^exit\|^stopped' $OUT/chain_${t}_*.log | tail -n 1 | cut -d' ' -f1-2; done | tr '\n' ' ')"
