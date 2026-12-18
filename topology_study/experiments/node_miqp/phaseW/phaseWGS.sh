#!/bin/bash
# WG and WS (EXPERIMENTS.md, "WG and WS: OPT's node price moved from line generation to Re-selection", registered
# c857b2e before any code or row): OPT's arm W2 with the node price charged in the Re-selection on the lines it newly
# selects (main_cases arms WG: the width at generation; WS: the width in the pass-start tree; Settings.select_price).
# Development seeds only; no seed-93/94 case is built or run; nothing is adopted or frozen. Study code $WGS_COMMIT in
# ~/Topo_WGS (read only); the commands of phaseOPT86.sh (OPT's chain) with the arm WG or WS in place of W2:
#   PART=s81   the registration's step 3, seed 81 (16 cases): WG and WS at 8 + 0 and 6 + 0 under PTID_PENALTY=p2 (all
#              hours, as OPT's 8 + 0 / 6 + 0), then their wrong-certificate check; REPRO: arms W2 (OPT) and W0 (OPT-W0)
#              at 8 + 0 on A1_0 and A1_1 from this commit, to compare with OPT's and OPT-W0's rows from 8190842 (every
#              node MIQP proved there): the controls are reused only if they match.
#   PART=full  step 4, only after the owner reports seed 81's checks: WG and WS at 8 + 0 and 6 + 0 on seeds 82-86
#              (80 cases), the 5 + 0 starts and the 5 + 1 day on seeds 81-86 (96 cases; PTID_ETA_HOURS=120 from the
#              start on; VAL0's day with START_CLIMB=0,SWITCH_CLIMB=0), the participants and switch checks, D's day end
#              through the arm's loop with certificates, the wrong-certificate checks (the day; 8 + 0 and 6 + 0).
# Slots (as phaseOPT86.sh): a step starts when busy python processes + its workers <= 62 and load <= 64; its workers =
# min(WMAX, 62 - busy), at least 8 (the checks 1, REPRO 2), so the 64 vCPUs are used but never oversubscribed (time-
# limited solves would differ). Worker counts do not change any row (each case is solved alone, one thread). The step
# takes the W queues' shared lock ~/runs/W/.slot.lock only to check and start. Other queues count as busy processes.
# Pause: touch ~/runs/WGS/.stop_wgs and each chain stops before its next step (a running step finishes).
# Rows ~/runs/WGS/{d8,d6}_{WG,WS}_s81.jsonl, d8_{W2,W0}repro_s81.jsonl (PART=s81); {d8,d6}_{WG,WS}_s8286.jsonl,
# {starts,x5}_{WG,WS}_s8186.jsonl, end_{WG,WS}_s8186.json (PART=full); logs chain_<T>_<part>.log, pytest_wgs.log.
# Usage: PART=s81 WGS_COMMIT=<the checkout's short commit> nohup bash phaseWGS.sh > ~/runs/WGS/phaseWGS_s81.log 2>&1 &
#   (DRYRUN=1 prints the commands and writes nothing; CHAINS defaults to "WG WS REPRO" for s81, "WG WS" for full)
TS=/home/ubuntu/Topo_WGS/topology_study
[ -n "$WGS_COMMIT" ] || { echo "give WGS_COMMIT (the checkout's short commit, recorded at launch)"; exit 1; }
case "$PART" in s81|full) ;; *) echo "give PART=s81 or PART=full"; exit 1 ;; esac
OUT=/home/ubuntu/runs/WGS; [ -z "$DRYRUN" ] && mkdir -p $OUT
cd $TS || exit 1
[ "$(git rev-parse --short HEAD)" = "$WGS_COMMIT" ] || { echo "checkout is not at $WGS_COMMIT"; exit 1; }
[ -z "$(git status --porcelain --untracked-files=no)" ] || { echo "checkout is dirty"; exit 1; }
export OMP_NUM_THREADS=1 MKL_NUM_THREADS=1 OPENBLAS_NUM_THREADS=1 PYTHONPATH=$TS
unset PTID_PENALTY PTID_ETA_HOURS
source ~/miniconda3/etc/profile.d/conda.sh; conda activate Topo311
D=experiments/node_miqp/diagnostics
L8=A1,A2s2,A2p,N0,M1,M2s,M2p,M0
BUDGET="--limits mid --budget 12,2000,30000,20000"
dev="--loads edp --layouts $L8 --per-seed 2 $BUDGET"
SLOTS=62; WMIN=8
if [ $PART = s81 ]; then WMAX=16; CHAINS=${CHAINS:-WG WS REPRO}; else WMAX=20; CHAINS=${CHAINS:-WG WS}; fi
for c in $CHAINS; do case $c in WG|WS) ;; REPRO) [ $PART = s81 ] || { echo "REPRO is PART=s81's"; exit 1; } ;; *) echo "unknown chain $c"; exit 1 ;; esac; done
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
# preflight: the arms and the prices as stated, the tests (the WG/WS tests, the W tests, the arm registries' tests,
# leader_fixed's tests)
if [ -z "$DRYRUN" ]; then
    for pe in "p2 " "p2 120"; do
        set -- $pe
        PTID_PENALTY=$1 PTID_ETA_HOURS=${2:-0} python -B - $1 $2 <<'PY' || { echo "PREFLIGHT FAILED: settings ($pe)"; exit 1; }
import sys
from dataclasses import fields, replace
from ptid.method import identify, model
from ptid.runs import main_cases as mc, probe_cert as P
kind, eta = sys.argv[1], (int(sys.argv[2]) if len(sys.argv) > 2 else None)
assert model.PENALTY == kind and model.ETA_HOURS == eta, (model.PENALTY, model.ETA_HOURS)
a = mc.arm_settings(mc.limits("mid"))
assert a["W1"] == a["VLPE"] and replace(a["W0"], node_gamma=.5) == a["VLPE"] and replace(a["W2"], node_price_from=0) == a["VLPE"]
assert (a["W0"].node_price_from, a["W2"].node_price_from, a["W0"].node_gamma, a["W2"].node_gamma) == (0, 3, 0., .5)
assert (a["WG"].select_price, a["WS"].select_price) == ("gen", "start")
assert replace(a["WG"], select_price="") == a["W2"] and replace(a["WS"], select_price="") == a["W2"]
assert all(s.select_price == "" for k, s in a.items() if k not in ("WG", "WS"))
assert "select_price" not in identify.END_ONLY
assert all(a[k].K == 9 and a[k].reselect_every and a[k].loop_polish and not a[k].end_polish and a[k].select_loop
           and a[k].select and a[k].node_refinement for k in ("W0", "W2", "WG", "WS"))
assert P.START_CLIMB is True and P.SWITCH_CLIMB is True     # the module defaults; the days turn both off by switches
print("settings as stated:", kind, eta)
PY
    done
    PTID_PENALTY=p2 python -B -m pytest -q -p no:cacheprovider ptid/tests/test_wgs_select_price.py ptid/tests/test_w_node_price.py \
        ptid/tests/test_phase_r.py ptid/tests/test_xd_simplify_arms.py ptid/tests/test_leader_fixed.py > $OUT/pytest_wgs_$PART.log 2>&1 \
        || { echo "PREFLIGHT FAILED: pytest ($OUT/pytest_wgs_$PART.log)"; exit 1; }
    echo "PREFLIGHT PASSED $(date -u +%FT%TZ) commit $WGS_COMMIT PART=$PART: $(tail -n 1 $OUT/pytest_wgs_$PART.log)"
fi
switch_check() {            # $1 tag, $2 arm
    cat <<EOF
python -B - $OUT/x5_$1_s8186.jsonl <<'PY'
import json, sys
rows = [json.loads(l) for l in open(sys.argv[1]) if l.strip()]
assert len(rows) == 96, len(rows)
for r in rows:
    S = r['splits']['1']
    o = S.get('overrides') or {}
    assert float(o.get('START_CLIMB', 1)) == 0 and float(o.get('SWITCH_CLIMB', 1)) == 0, (r['feeder'], o)
    p = S.get('penalty') or {}
    assert p.get('kind') == 'p2' and p.get('eta_hours') == 120, (r['feeder'], p)
    assert r['refit_arm'] == 'VAL0' and r.get('start_arm') == '$2', (r['feeder'], r.get('refit_arm'), r.get('start_arm'))
print('switch check passed:', len(rows), 'days from $2 starts ran p2 (eta 120) with the intraday Climb off')
PY
EOF
}
chain() {
    local T=$1 E="" log
    local -a cmds
    if [ $T = REPRO ]; then             # OPT's and OPT-W0's 8 + 0 on two all-proved seed-81 cases, from this commit
        cmds=(
            "python -B ptid/runs/main_cases.py run --loads edp --layouts A1 --per-seed 2 $BUDGET --days 8 --seeds 81 --arms W2 --out $OUT/d8_W2repro_s81.jsonl --workers 2"
            "python -B ptid/runs/main_cases.py run --loads edp --layouts A1 --per-seed 2 $BUDGET --days 8 --seeds 81 --arms W0 --out $OUT/d8_W0repro_s81.jsonl --workers 2"
        )
    elif [ $PART = s81 ]; then
        cmds=(
            "python -B ptid/runs/main_cases.py run $dev --days 8 --seeds 81 --arms $T --out $OUT/d8_${T}_s81.jsonl --workers @W@"
            "python -B ptid/runs/main_cases.py run $dev --days 6 --seeds 81 --arms $T --out $OUT/d6_${T}_s81.jsonl --workers @W@"
            "python -B $D/wrong_cert_check.py $OUT/d8_${T}_s81.jsonl $OUT/d6_${T}_s81.jsonl --workers @W@"
        )
    else
        E="PTID_ETA_HOURS=120"
        cmds=(
            "python -B ptid/runs/main_cases.py run $dev --days 8 --seeds 82,83,84,85,86 --arms $T --out $OUT/d8_${T}_s8286.jsonl --workers @W@"
            "python -B ptid/runs/main_cases.py run $dev --days 6 --seeds 82,83,84,85,86 --arms $T --out $OUT/d6_${T}_s8286.jsonl --workers @W@"
            "$E python -B $D/day_replay.py starts cases:dev:$L8:81,82,83,84,85,86:2:$T $OUT/starts_${T}_s8186.jsonl @W@ 1 all --days 6"
            "$E python -B $D/day_replay.py $OUT/starts_${T}_s8186.jsonl $OUT/x5_${T}_s8186.jsonl @W@ 1 all START_CLIMB=0,SWITCH_CLIMB=0 --arm VAL0"
            "python -B $D/participants_check.py $OUT/x5_${T}_s8186.jsonl --expect 96"
            "$E $(switch_check $T $T)"
            "$E python -B $D/leader_fixed.py $OUT/end_${T}_s8186.json $OUT/x5_${T}_s8186.jsonl --dual --arms D --loop-arm $T --certs --workers @W@"
            "$E python -B $D/wrong_cert_check.py $OUT/x5_${T}_s8186.jsonl --workers @W@"
            "python -B $D/wrong_cert_check.py $OUT/d8_${T}_s8286.jsonl $OUT/d6_${T}_s8286.jsonl --workers @W@"
        )
    fi
    export PTID_PENALTY=p2
    log=$OUT/chain_${T}_${PART}.log; [ -n "$DRYRUN" ] && log=/dev/stdout
    [ -z "$DRYRUN" ] && exec 9>>/home/ubuntu/runs/W/.slot.lock
    {
    echo "start $(date -u +%FT%TZ) $T PART=$PART, PTID_PENALTY=p2${E:+ ($E from the 5 + 0 start on)}, commit $WGS_COMMIT"
    local c b l w fixed pid
    for c in "${cmds[@]}"; do
        if [ -n "$DRYRUN" ]; then echo "+ ${c//@W@/$WMAX}"; continue; fi
        case "$c" in *participants_check*|*switch\ check*) fixed=1 ;; *--workers\ 2) fixed=2 ;; *) fixed= ;; esac
        while :; do
            [ -e $OUT/.stop_wgs ] && { echo "stopped before the next step $(date -u +%FT%TZ) (.stop_wgs)"; return 2; }
            flock 9                             # one step starts at a time (shared with the W queues)
            b=$(busy); l=$(cut -d' ' -f1 /proc/loadavg)
            if [ -n "$fixed" ]; then w=$fixed; else w=$((SLOTS - b)); [ $w -gt $WMAX ] && w=$WMAX; fi
            if { [ -n "$fixed" ] || [ $w -ge $WMIN ]; } && [ $((b + w)) -le $SLOTS ] \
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
echo "PART=$PART chains $CHAINS start $(date -u +%FT%TZ)"
for t in $CHAINS; do chain $t & sleep 5; done
wait
[ -n "$DRYRUN" ] && exit 0
echo "all chains ended $(date -u +%FT%TZ): $(for t in $CHAINS; do echo -n "$t "; grep -h '^exit\|^stopped' $OUT/chain_${t}_$PART.log | tail -n 1 | cut -d' ' -f1-2; done | tr '\n' ' ')"
