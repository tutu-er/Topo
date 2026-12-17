#!/bin/bash
# W0-W2 (EXPERIMENTS.md, "W0-W2, node-level complexity regularisation on top of D", registered b7e8178): the server
# queue. Launch only through the coordinator session and on the user's own yes there; phase S keeps its priority (W
# starts when the coordinator gives the slots). Development seeds only; no seed-93/94 case is built or run; nothing
# is adopted.
#   PART=pilot   seed 81 (16 cases): stage 1. PART=full: seeds 82-86 (80 cases): stage 2, only after the pilot's
#                report (case matching, the price as registered, convergence, solvers, certificates, W1 = D).
# Checkout: ~/Topo_W, a worktree of branch exp/w_node_price_20261217 at $W_COMMIT, with the three links every new
#   checkout needs (data, outputs, data_external/pvgis_oviedo_2019/{east,south,west}.csv -> ~/Topo's) and the
#   standalone data setup.
# One chain per arm (W0, W1, W2), W workers each, in the registered order: 8 + 0, 6 + 0, 5 + 0 (the arm's own start),
# 5 + 1 (the arm's own day, VAL0's daytime policy), participants check, D's day end with the arm's loop
# (leader_fixed --dual --arms D --loop-arm; its --certs is the full check of the day end's tree), the wrong-certificate
# check of the 8 + 0 and 6 + 0 rows and of the 5 + 1 rows (their start = the 5 + 0 tree, and each day's end). Base
# line price ORIG (PTID_PENALTY=orig).
# Rows in ~/runs/W. Usage: W_COMMIT=<short> PART=pilot|full [W=16] [WAIT_S=0] [ARMS="W0 W2"] bash phaseW.sh
#   (DRYRUN=1 prints the commands). ARMS (default "W0 W1 W2"): the chains to run; W1 = D (the P2 study's ORIG) may be
#   left out where ORIG rows of the same cases exist from this server (the pilot runs it: seed 81's ORIG rows were made
#   on the PC, and the time-limited solves, the hourly order MIQP above all, differ between machines).
# Sharing the box (phase S runs phaseP0.sh's scheduler, SLOTS=62 shared with every busy python process):
#   start gate: by default W waits until phase S has started all its groups (~/runs/S2/phaseS.log), so phase S keeps
#     its priority; WAIT_S=0 skips the wait (then W takes slots as they free, and phase S's next groups wait for them).
#   slot gate: every step starts only when the busy python processes (CPU-time sampled, as phase S counts them) plus
#     its workers fit in SLOTS=62 and the load is at most SLOTS + 2, one step at a time (a lock held 120 s after the
#     start, until its workers show as busy), so the 64 vCPUs are never oversubscribed (time-limited solves would differ).
TS=/home/ubuntu/Topo_W/topology_study
[ -n "$W_COMMIT" ] || { echo "give W_COMMIT (the checkout's short commit, recorded at launch)"; exit 1; }
case "$PART" in
    pilot) SEEDS=81; NC=16; G=s81; W=${W:-16} ;;
    full)  SEEDS=82,83,84,85,86; NC=80; G=s8286; W=${W:-20} ;;
    *) echo "give PART=pilot or PART=full"; exit 1 ;;
esac
OUT=/home/ubuntu/runs/W; mkdir -p $OUT
cd $TS || exit 1
[ "$(git rev-parse --short HEAD)" = "$W_COMMIT" ] || { echo "checkout is not at $W_COMMIT"; exit 1; }
[ -z "$(git status --porcelain --untracked-files=no)" ] || { echo "checkout is dirty"; exit 1; }
export OMP_NUM_THREADS=1 MKL_NUM_THREADS=1 OPENBLAS_NUM_THREADS=1 PYTHONPATH=$TS PTID_PENALTY=orig
source ~/miniconda3/etc/profile.d/conda.sh; conda activate Topo311
D=experiments/node_miqp/diagnostics
L8=A1,A2s2,A2p,N0,M1,M2s,M2p,M0
dev="--loads edp --layouts $L8 --per-seed 2 --limits mid --budget 12,2000,30000,20000"
SLOTS=62; SLOG=/home/ubuntu/runs/S2/phaseS.log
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
s_started() {               # phase S has started every group (or ended)
    [ -f $SLOG ] || return 0
    grep -q "phaseS: all done" $SLOG && return 0
    local n s
    n=$(grep -m 1 -o '[0-9]* groups, ' $SLOG | grep -o '[0-9]*')
    s=$(grep " start, try" $SLOG | awk '{print $3}' | sort -u | wc -l)
    [ -n "$n" ] && [ "$s" -ge "$n" ]
}
# preflight: the arms as registered, the tests, no confirmation seed
if [ -z "$DRYRUN" ]; then
    python -B - <<'PY' || { echo "PREFLIGHT FAILED: arms"; exit 1; }
from dataclasses import replace
from ptid.method import model
from ptid.runs import main_cases as mc
a = mc.arm_settings(mc.limits("mid"))
assert model.PENALTY == "orig"
assert a["W1"] == a["VLPE"] and replace(a["W0"], node_gamma=.5) == a["VLPE"] and replace(a["W2"], node_price_from=0) == a["VLPE"]
assert (a["W0"].node_gamma, a["W1"].node_gamma, a["W2"].node_gamma) == (0., .5, .5)
assert (a["W0"].node_price_from, a["W1"].node_price_from, a["W2"].node_price_from) == (0, 0, 3)
assert all(a[k].K == 9 and a[k].reselect_every and a[k].loop_polish and not a[k].end_polish for k in ("W0", "W1", "W2"))
print("arms as registered")
PY
    python -B -m pytest -q -p no:cacheprovider ptid/tests/test_w_node_price.py ptid/tests/test_leader_fixed.py > $OUT/pytest_${G}.log 2>&1 \
        || { echo "PREFLIGHT FAILED: pytest ($OUT/pytest_${G}.log)"; exit 1; }
    case ",$SEEDS," in *,93,*|*,94,*) echo "PREFLIGHT FAILED: a confirmation seed"; exit 1 ;; esac
    echo "PREFLIGHT PASSED $(date -u +%FT%TZ) commit $W_COMMIT part $PART: $(tail -n 1 $OUT/pytest_${G}.log)"
fi
chain() {
    a=$1
    exec 9>$OUT/.slot.lock
    cmds=(
        "python -B ptid/runs/main_cases.py run $dev --days 8 --seeds $SEEDS --arms $a --out $OUT/d8_${a}_${G}.jsonl --workers $W"
        "python -B ptid/runs/main_cases.py run $dev --days 6 --seeds $SEEDS --arms $a --out $OUT/d6_${a}_${G}.jsonl --workers $W"
        "python -B $D/day_replay.py starts cases:dev:$L8:$SEEDS:2:$a $OUT/starts_${a}_${G}.jsonl $W 1 all --days 6"
        "python -B $D/day_replay.py $OUT/starts_${a}_${G}.jsonl $OUT/x5_${a}_${G}.jsonl $W 1 all --arm VAL0"
        "python -B $D/participants_check.py $OUT/x5_${a}_${G}.jsonl --expect $NC"
        "python -B $D/leader_fixed.py $OUT/end_${a}_${G}.json $OUT/x5_${a}_${G}.jsonl --dual --arms D --loop-arm $a --certs --workers $W"
        "python -B $D/wrong_cert_check.py $OUT/d8_${a}_${G}.jsonl $OUT/d6_${a}_${G}.jsonl $OUT/x5_${a}_${G}.jsonl --workers $W"
    )
    {
    echo "start $(date -u +%FT%TZ) arm $a part $PART seeds $SEEDS commit $W_COMMIT"
    for c in "${cmds[@]}"; do
        echo "+ $c"
        [ -n "$DRYRUN" ] && continue
        k=$W; case "$c" in *participants_check*) k=1 ;; esac
        flock 9                                 # one step starts at a time
        while :; do
            b=$(busy); l=$(cut -d' ' -f1 /proc/loadavg)
            [ $((b + k)) -le $SLOTS ] && awk -v l=$l -v s=$SLOTS 'BEGIN {exit !(l <= s + 2)}' && break
            sleep 60
        done
        echo "  begin $(date -u +%FT%TZ) ($k workers, $b busy before)"
        eval "$c" 9>&- & pid=$!
        sleep 120; flock -u 9
        wait $pid || { echo "exit 1 $(date -u +%FT%TZ)"; return 1; }
    done
    echo "exit 0 $(date -u +%FT%TZ)"
    } > $OUT/chain_${a}_${G}.log 2>&1
}
if [ -z "$DRYRUN" ] && [ "${WAIT_S:-1}" != 0 ]; then
    echo "waiting for phase S to start all its groups $(date -u +%FT%TZ)"
    until s_started; do sleep 300; done
    echo "phase S has started all its groups $(date -u +%FT%TZ)"
fi
ARMS=${ARMS:-W0 W1 W2}
for a in $ARMS; do case $a in W0|W1|W2) ;; *) echo "unknown arm $a"; exit 1 ;; esac; done
for a in $ARMS; do chain $a & done
wait
echo "all chains ended $(date -u +%FT%TZ): $(for a in $ARMS; do grep -h '^exit' $OUT/chain_${a}_${G}.log; done | tr '\n' ' ')"
