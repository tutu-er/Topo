#!/bin/bash
# P0 corrections (EXPERIMENTS.md, "P0 corrections"; P0_REVIEW_2026-12-17.md). The user, 2026-12-17: "Please proceed
# with both P0 fixes ... Run P1 first, followed by P2. Re-evaluate B, B3, R4-C and R4-W on the corrected M days,
# retaining the valid A results ... Keep seeds 93-94 untouched until the revised method is finalised. Report the
# corrected P1 and P2 results before proceeding with the full rerun." Development seeds 81-86 only; no seed-93/94 case
# is built or run; nothing is adopted.
# The checkout:
#   ~/Topo_P0  a worktree at $P0_COMMIT (exp/val0_variants_20261216: phase R's code, VAL0 unchanged, with the two
#              P0 fixes: the M set's participants are its microgrids at their batteries' power; the order counts each
#              shortfall against the day's own closure margin). Every other checkout and runs folder is read only.
# The groups, in order (phaseR.sh's scheduler, SLOTS shared with every busy python process):
#   p1_s81          P1: VAL0's 8 M days on seed 81 (phase R's K100 form: VAL0's day from VAL0's own 5 + 0 starts),
#                   then participants_check.py on them (every order on a microgrid, within its battery's power, no
#                   room cut): its "PARTICIPANTS CHECK PASSED" is the gate of every P2 group;
#   p2_s8283        P2: the same on seeds 82-83 (16 M days), checked the same way;
#   p2_s8486        P2: the same on seeds 84-86 (24 M days), checked the same way;
#   ends_s81, ends_s8283, ends_s8486
#                   P2: B, B3, R4C and R4W's endings (leader_fixed.py --r4, R5a's form) on the corrected M days, each
#                   after its day group.
# The A days are not rerun: their rows stay valid (the A set's participants and orders are unchanged).
# DRYRUN=1 prints the groups and exits.
TP0=/home/ubuntu/Topo_P0
P0_COMMIT=d4dcee6
cd $TP0/topology_study || exit 1
export OMP_NUM_THREADS=1 MKL_NUM_THREADS=1 OPENBLAS_NUM_THREADS=1 PYTHONPATH=$TP0/topology_study
source ~/miniconda3/etc/profile.d/conda.sh; conda activate Topo311
SLOTS=62; GRACE=600
Q=/home/ubuntu/runs/P0; mkdir -p $Q
LOG=$Q/phaseP0.log
O=/home/ubuntu/runs/O; P=/home/ubuntu/runs/P
D=experiments/node_miqp/diagnostics
dr="python -B $D/day_replay.py"
lf="python -B $D/leader_fixed.py"
pc="python -B $D/participants_check.py"
MS=M1,M2s,M2p,M0
declare -A STARTS=([s81]=$O/starts_o_VA_s81.jsonl [s8283]=$O/starts_o_VA_s8283.jsonl [s8486]=$P/starts_p_VAS_s8486.jsonl)
declare -A NCASE=([s81]=16 [s8283]=32 [s8486]=48)
declare -A NM=([s81]=8 [s8283]=16 [s8486]=24)
declare -A WK=([s81]=8 [s8283]=16 [s8486]=24)
PASS="grep -q 'PARTICIPANTS CHECK PASSED' $Q/p1_s81.log"

names=(); workers=(); deps=(); pats=(); cmds=()
add() { names+=("$1"); workers+=("$2"); deps+=("$3"); pats+=("$4"); cmds+=("$5"); }
multi() { multi[$((${#names[@]}-1))]=1; }
days() {    # name seeds deps gate: VAL0's M days from the seeds' starts, then the participants check
    add $1 ${WK[$2]} "$3" "m_VAL0_$2.jsonl" \
        "$4$dr ${STARTS[$2]} $Q/m_VAL0_$2.jsonl ${WK[$2]} 1 $MS --arm VAL0 && $pc $Q/m_VAL0_$2.jsonl --expect ${NM[$2]}"
}
ends() {    # seeds dep: B, B3, R4C and R4W's endings on those corrected M days (only after the day group ended with
            # exit 0: the scheduler counts a failed group as ended for its dependents)
    add ends_$1 8 "$2" "leader_fixed.py $Q/ends_M_$1" \
        "tail -n 1 $Q/$2.log | grep -qx 'exit 0' && $lf $Q/ends_M_$1.json $Q/m_VAL0_$1.jsonl --r4 --arms B,B3,R4C,R4W --certs --workers 8 --rows-out $Q --tag M_$1"
}
days p1_s81 s81 "" ""
days p2_s8283 s8283 "p1_s81" "$PASS && "
days p2_s8486 s8486 "p1_s81" "$PASS && "
ends s81 p1_s81
ends s8283 p2_s8283
ends s8486 p2_s8486

n=${#names[@]}
if [ -n "$DRYRUN" ]; then
    for ((i = 0; i < n; i++)); do echo "${names[i]}|${workers[i]}|${deps[i]}|${pats[i]}|${cmds[i]}"; done
    exit 0
fi
say() { echo "$(date -u '+%F %T') $*" >> $LOG; }
if pgrep -f "python.*($Q/m_VAL0_|leader_fixed.py $Q/)" > /dev/null; then echo "workers of these groups run" >&2; exit 1; fi
say "phaseP0.sh: the preflight starts"
# ---- the preflight
[ "$(git -C $TP0 rev-parse --short=7 HEAD)" = $P0_COMMIT ] && [ -z "$(git -C $TP0 status --porcelain --untracked-files=no)" ] \
    || { say "STOP: ~/Topo_P0 is not at $P0_COMMIT or not clean"; exit 1; }
PYTHONDONTWRITEBYTECODE=1 python -m pytest -q -p no:cacheprovider ptid/tests > $Q/pytest_P0.log 2>&1 \
    || { say "STOP: pytest fails in ~/Topo_P0 (log $Q/pytest_P0.log)"; exit 1; }
say "pytest ~/Topo_P0: $(tail -n 1 $Q/pytest_P0.log)"
used=$(grep -rlE 'main_edp_test_[A-Za-z0-9]+_[0-9]+_n[0-9]+_s9[34]' /home/ubuntu/runs --include='*.jsonl' 2>/dev/null | head -3)
[ -z "$used" ] || { say "STOP: seed-93/94 test rows exist: $used"; exit 1; }
python -c "
from dataclasses import replace
from types import SimpleNamespace
import numpy as np
from ptid.runs import households as hh, main_cases as m, node_probe, node_study, probe_cert as P, probe_order_exact as X
from ptid.runs.node_study import BASE_KW, Simulator
a = m.arm_settings(m.limits('mid'))
assert a['VAL0'] == replace(a['VAL'], prev_margin=False) and P.RANDOM is None
assert not a['VAL0'].loop_polish and a['VAL0'].end_polish
assert P.SWITCH_MARGIN == P.M == P.LEAD_MARGIN == node_study.M == 4.6 and P.END_CLIMB and P.STEADY and P.ATTACH
assert hh.WORLD == 'menus' and X.margin_of(SimpleNamespace(margin=2.302585)) == 2.302585 and X.margin_of(None) == 4.6
for f in m.main_instances([81], ['M1', 'M2s', 'M2p', 'M0'], 2, 'dev'):
    w = hh.world(f, Simulator(f), 120)
    up = w.rating()[0]
    assert isinstance(w, hh.Rooms) and np.array_equal(up, f.mg_room()/BASE_KW) and np.array_equal(up, node_probe.participants(f)[0])
import sys
sys.path.insert(0, 'experiments/node_miqp/diagnostics')
import leader_fixed as lf
assert lf.R4_ARMS == ('B', 'B3', 'R4A', 'R4B', 'R4C') and lf.r4_steps(4.6)['R4C'] == (0., 1e-3, 1e-3)
assert lf.r4_steps(4.6)['R4W'] == (0., 1e-3, 1e-3) and lf.R4_PRICE == {'R4W': .5} and lf.K_WIDE == 9
assert a['VAL0'].node_gamma == .5 and a['VAL0'].K == 9" \
    || { say "STOP: VAL0, the fixes, m's margins or the R4 arms are wrong in ~/Topo_P0"; exit 1; }
for s in s81 s8283 s8486; do
    [ "$(wc -l < ${STARTS[$s]} 2>/dev/null)" = "${NCASE[$s]}" ] || { say "STOP: the input ${STARTS[$s]} is not ${NCASE[$s]} rows"; exit 1; }
done
say "PREFLIGHT PASSED"

HZ=$(getconf CLK_TCK)
declare -a state started tries
declare -A prev now
for ((i = 0; i < n; i++)); do
    f=$Q/${names[i]}.log; tries[i]=0; started[i]=0
    if [ -f "$f" ] && tail -n 1 "$f" | grep -q '^exit 0'; then state[i]=done
    else state[i]=pending; [ -f "$f" ] && mv "$f" "$f.before_$(date +%s)"; fi
done
say "phaseP0.sh from ~/Topo_P0 at $(git -C $TP0 rev-parse --short HEAD); $n groups, $SLOTS slots shared with every other busy python process"
t_prev=$(date +%s); t_prev0=$t_prev
while :; do
    t_now=$(date +%s); dt=$((t_now - t_prev)); [ $dt -lt 1 ] && dt=1; t_prev=$t_now
    now=(); used=0; left=0
    declare -A mine=()
    for ((i = 0; i < n; i++)); do
        [ "${state[i]}" = running ] || continue
        f=$Q/${names[i]}.log
        last=$(tail -n 1 "$f" 2>/dev/null)
        if grep -q '^exit' <<< "$last"; then
            if [ "$last" = "exit 0" ]; then state[i]=done
            elif [ ${tries[i]} -lt 2 ]; then state[i]=pending; mv "$f" "$f.try${tries[i]}"
            else state[i]=failed; fi
            say "${names[i]} end: $last (${state[i]})"
            continue
        fi
        busy=0
        for p in $(pgrep -f -- "${pats[i]}"); do mine[$p]=1; done
        for p in $(pgrep -f -- "${pats[i]}"); do
            t=$(awk '{print $14+$15}' /proc/$p/stat 2>/dev/null)
            [ -z "$t" ] && continue
            now[$p]=$t
            if [ -z "${prev[$p]}" ] || [ $((t - prev[$p])) -ge $((dt * HZ / 3)) ]; then busy=$((busy + 1)); fi
        done
        if [ $((t_now - started[i])) -lt $GRACE ] || [ $busy -gt ${workers[i]} ] || [ -n "${multi[i]}" ]; then busy=${workers[i]}; fi
        used=$((used + busy))
    done
    others=0
    for p in $(pgrep -u ubuntu python); do
        [ -n "${mine[$p]}" ] && continue
        t=$(awk '{print $14+$15}' /proc/$p/stat 2>/dev/null)
        [ -z "$t" ] && continue
        now[$p]=$t
        if [ -n "${prev[$p]}" ] && [ $((t - prev[$p])) -ge $((dt * HZ / 3)) ]; then others=$((others + 1)); fi
    done
    used=$((used + others))
    unset mine
    prev=()
    for p in "${!now[@]}"; do prev[$p]=${now[$p]}; done
    load=$(cut -d' ' -f1 /proc/loadavg)
    calm=$(awk -v l=$load -v s=$SLOTS 'BEGIN {print (l <= s + 2) ? 1 : 0}')
    blocked=0
    for ((i = 0; i < n; i++)); do
        case "${state[i]}" in done|failed) continue ;; esac
        left=1
        [ "${state[i]}" = pending ] && [ $calm = 1 ] && [ $t_now -gt $((t_prev0 + 90)) ] || continue
        ready=1
        for d in ${deps[i]}; do
            for ((j = 0; j < n; j++)); do
                if [ "${names[j]}" = "$d" ] && [ "${state[j]}" != done ] && [ "${state[j]}" != failed ]; then ready=0; fi
            done
        done
        [ $ready = 1 ] || continue
        if [ $((used + workers[i])) -gt $SLOTS ]; then blocked=1; fi     # strict priority: no later group jumps it
        if [ $blocked = 0 ]; then
            f=$Q/${names[i]}.log
            ( eval "${cmds[i]}" > $f 2>&1; echo "exit $?" >> $f ) &
            state[i]=running; started[i]=$(date +%s); tries[i]=$((tries[i] + 1)); used=$((used + workers[i]))
            say "${names[i]} start, try ${tries[i]} (${workers[i]} workers, $used of $SLOTS busy, $others of them others)"
        fi
    done
    [ $left = 0 ] && break
    sleep 60
done
say "phaseP0: all done ($(for ((i = 0; i < n; i++)); do [ "${state[i]}" = failed ] && printf '%s ' ${names[i]}; done)failed)"
