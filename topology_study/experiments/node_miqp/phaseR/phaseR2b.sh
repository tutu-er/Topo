#!/bin/bash
# Phase R, second part, amended 2026-12-16 (EXPERIMENTS.md, "Phase R, second part, amended: R4-W, and R5a's common
# endings", pre-registered before any of their rows). It replaces phaseR2.sh for the groups that had not started:
# phaseR2.sh's scheduler (paused since 11:27 UTC) is stopped by PID before this starts; its running groups r5b_S0_*
# go on and are waited for through their logs. Development seeds 81-86 only; nothing is adopted.
# One new checkout:
#   ~/Topo_R2b  a worktree at $R2B_COMMIT (exp/val0_variants_20261216: d8cae77 plus R4-W's priced end climb and
#               R5a's check (d) in leader_fixed.py). ~/Topo_R2, ~/runs/R and phase R's checkouts are read only.
# The groups, in strict priority (phaseR.sh's scheduler, SLOTS shared with every busy python process):
#    r4w_s8186    R4-W: the arms B, B3, R4C, R4W on VAS's 96 fixed day ends (one run; certificates; arms' rows);
#                 it may start at once;
#    r6_8d        R6 part 2 (unchanged): VAL0's 8 + 0 trees of the 72 hidden-load twins, then place_criteria part2;
#    r5a_*        R5a: B, B3 and R4C's endings on every R3 arm's days (phase R's r3_* rows: each waits for phase R's
#                 group to end with exit 0) and on S0's (r5b_S0_*: their logs end with exit 0);
#    r5b_wrong    the wrong-cert check of S0's days.
# r6_8d, r5a_* and r5b_wrong also wait for phase R to start its last day group (r3_C1000_s8486) or end, so phase R
# goes first as before ("gate"). DRYRUN=1 prints the groups and exits.
TR2=/home/ubuntu/Topo_R2b
R2B_COMMIT=576d7e3
cd $TR2/topology_study || exit 1
export OMP_NUM_THREADS=1 MKL_NUM_THREADS=1 OPENBLAS_NUM_THREADS=1 PYTHONPATH=$TR2/topology_study
source ~/miniconda3/etc/profile.d/conda.sh; conda activate Topo311
SLOTS=62; GRACE=600
R=/home/ubuntu/runs/R; R2=/home/ubuntu/runs/R2; mkdir -p $R2
LOG=$R2/phaseR2b.log
O=/home/ubuntu/runs/O; P=/home/ubuntu/runs/P
D=experiments/node_miqp/diagnostics
mc="python ptid/runs/main_cases.py"
lf="python -B $D/leader_fixed.py"
budget="--limits mid --budget 12,2000,30000,20000"
declare -A STARTS=([s81]=$O/starts_o_VA_s81.jsonl [s8283]=$O/starts_o_VA_s8283.jsonl [s8486]=$P/starts_p_VAS_s8486.jsonl)
declare -A DAYS=([s81]=$O/o_x5_VAS_s81.jsonl [s8283]=$O/o_x5_VAS_s8283.jsonl [s8486]=$P/p_x5_VAS_s8486.jsonl)
declare -A NCASE=([s81]=16 [s8283]=32 [s8486]=48)
ARMS3="K100 S10 S30 S300 S1000 C10 C30 C300 C1000"
GATE="gate"

names=(); workers=(); deps=(); pats=(); cmds=()
add() { names+=("$1"); workers+=("$2"); deps+=("$3"); pats+=("$4"); cmds+=("$5"); }
multi() { multi[$((${#names[@]}-1))]=1; }
# ---- R4-W: B, B3, R4C and R4W in one run on VAS's 96 fixed day ends
add r4w_s8186 16 "" "leader_fixed.py $R2/r4w_" \
    "$lf $R2/r4w_s8186.json ${DAYS[s81]} ${DAYS[s8283]} ${DAYS[s8486]} --r4 --arms B,B3,R4C,R4W --certs --workers 16 --rows-out $R2 --tag w_s8186"
# ---- R6 part 2: VAL0's 8 + 0 trees of the 72 twins, then the place criteria on them (as in phaseR2.sh)
add r6_8d 16 "$GATE" "r6_8d_VAL0.jsonl|place_criteria.py part2" \
    "$mc run --hidden --no-controls --seeds 81,82 --per-seed 2 --layouts A1,M1,A2p --hidden-arms VAL0 --pool dev $budget --out $R2/r6_8d_VAL0.jsonl --workers 16 && python -B $D/place_criteria.py part2 $R2/r6_part2.jsonl $R2/r6_8d_VAL0.jsonl --arm VAL0 --workers 16"
multi
# ---- R5a: B, B3 and R4C's endings on every R3 arm's days (phase R's rows: wait for its group) and on S0's
for a in $ARMS3 S0; do
    for s in s81 s8283 s8486; do
        if [ $a = S0 ]; then dep="ext:$R2/r5b_S0_$s.log"; src=$R2/r5b_S0_$s.jsonl; else dep="ext:$R/r3_${a}_$s.log"; src=$R/r3_${a}_$s.jsonl; fi
        add r5a_${a}_$s 8 "$GATE $dep" "leader_fixed.py $R2/r5a_${a}_$s" \
            "$lf $R2/r5a_${a}_$s.json $src --r4 --arms B,B3,R4C --certs --workers 8 --rows-out $R2 --tag ${a}_$s"
    done
done
# ---- the wrong-cert check of S0's days
add r5b_wrong 8 "$GATE ext:$R2/r5b_S0_s81.log ext:$R2/r5b_S0_s8283.log ext:$R2/r5b_S0_s8486.log" "wrong_cert_check.py $R2/r5b_S0" \
    "python -B $D/wrong_cert_check.py $R2/r5b_S0_s81.jsonl $R2/r5b_S0_s8283.jsonl $R2/r5b_S0_s8486.jsonl --workers 8"
multi

n=${#names[@]}
if [ -n "$DRYRUN" ]; then
    for ((i = 0; i < n; i++)); do echo "${names[i]}|${workers[i]}|${deps[i]}|${pats[i]}|${cmds[i]}"; done
    exit 0
fi
say() { echo "$(date -u '+%F %T') $*" >> $LOG; }
if pgrep -f "bash .*phaseR2.sh" > /dev/null; then echo "phaseR2.sh still runs: stop it first" >&2; exit 1; fi
if pgrep -f "python.*($R2/r4w_|$R2/r5a_|$R2/r6_|$R2/r5b_S0_s81.jsonl $R2/r5b_S0_s8283)" > /dev/null; then echo "workers of these groups run" >&2; exit 1; fi
say "phaseR2b.sh: the preflight starts"
# ---- the preflight
[ "$(git -C $TR2 rev-parse --short=7 HEAD)" = $R2B_COMMIT ] && [ -z "$(git -C $TR2 status --porcelain --untracked-files=no)" ] \
    || { say "STOP: ~/Topo_R2b is not at $R2B_COMMIT or not clean"; exit 1; }
PYTHONDONTWRITEBYTECODE=1 python -m pytest -q -p no:cacheprovider ptid/tests > $R2/pytest_R2b.log 2>&1 \
    || { say "STOP: pytest fails in ~/Topo_R2b (log $R2/pytest_R2b.log)"; exit 1; }
say "pytest ~/Topo_R2b: $(tail -n 1 $R2/pytest_R2b.log)"
used=$(grep -rlE 'main_edp_test_[A-Za-z0-9]+_[0-9]+_n[0-9]+_s9[34]' /home/ubuntu/runs --include='*.jsonl' 2>/dev/null | head -3)
[ -z "$used" ] || { say "STOP: seed-93/94 test rows exist: $used"; exit 1; }
python -c "
from dataclasses import replace
from ptid.runs import main_cases as m, node_study, node_probe2, probe_cert as P
a = m.arm_settings(m.limits('mid'))
assert a['VAL0'] == replace(a['VAL'], prev_margin=False) and P.RANDOM is None
assert not a['VAL0'].loop_polish and a['VAL0'].end_polish
assert P.SWITCH_MARGIN == P.M == P.LEAD_MARGIN == node_study.M == 4.6 and P.END_CLIMB and P.STEADY and P.ATTACH
import importlib.util, sys
sys.path.insert(0, 'experiments/node_miqp/diagnostics')
import leader_fixed as lf
assert lf.R4_ARMS == ('B', 'B3', 'R4A', 'R4B', 'R4C') and lf.r4_steps(4.6)['R4C'] == (0., 1e-3, 1e-3)
assert lf.r4_steps(4.6)['R4W'] == (0., 1e-3, 1e-3) and lf.R4_PRICE == {'R4W': .5} and lf.K_WIDE == 9
assert a['VAL0'].node_gamma == .5 and a['VAL0'].K == 9" \
    || { say "STOP: VAL0, m's margins or the R4 arms are wrong in ~/Topo_R2b"; exit 1; }
for s in s81 s8283 s8486; do
    for f in ${STARTS[$s]} ${DAYS[$s]}; do
        [ "$(wc -l < $f 2>/dev/null)" = "${NCASE[$s]}" ] || { say "STOP: the input $f is not ${NCASE[$s]} rows"; exit 1; }
    done
done
say "PREFLIGHT PASSED"

HZ=$(getconf CLK_TCK)
declare -a state started tries
declare -A prev now
for ((i = 0; i < n; i++)); do
    f=$R2/${names[i]}.log; tries[i]=0; started[i]=0
    if [ -f "$f" ] && tail -n 1 "$f" | grep -q '^exit 0'; then state[i]=done
    else state[i]=pending; [ -f "$f" ] && mv "$f" "$f.before_$(date +%s)"; fi
done
say "phaseR2b.sh from ~/Topo_R2b at $(git -C $TR2 rev-parse --short HEAD); $n groups, $SLOTS slots shared with every other busy python process"
t_prev=$(date +%s); t_prev0=$t_prev
while :; do
    t_now=$(date +%s); dt=$((t_now - t_prev)); [ $dt -lt 1 ] && dt=1; t_prev=$t_now
    now=(); used=0; left=0
    declare -A mine=()
    for ((i = 0; i < n; i++)); do
        [ "${state[i]}" = running ] || continue
        f=$R2/${names[i]}.log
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
            if [ "$d" = gate ]; then              # phase R first: wait until it starts its last day group, or ends
                grep -qE "r3_C1000_s8486 start|phaseR: all done" $R/phaseR.log 2>/dev/null || ready=0
                continue
            fi
            if [ "${d#ext:}" != "$d" ]; then      # another scheduler's group: its log ends with "exit 0"
                last_d=$(tail -n 1 "${d#ext:}" 2>/dev/null)
                if [ "$last_d" != "exit 0" ]; then
                    ready=0
                    if grep -q '^exit' <<< "$last_d"; then                        # it ended otherwise
                        state[i]=failed; say "${names[i]} failed: ${d#ext:} ends with $last_d"
                    else
                        case "${d#ext:}" in
                            $R/*) if grep -q "phaseR: all done" $R/phaseR.log 2>/dev/null; then    # phase R ended
                                      state[i]=failed; say "${names[i]} failed: phase R ended, ${d#ext:} without exit 0"
                                  fi ;;
                        esac
                    fi
                fi
                continue
            fi
            for ((j = 0; j < n; j++)); do
                if [ "${names[j]}" = "$d" ] && [ "${state[j]}" != done ] && [ "${state[j]}" != failed ]; then ready=0; fi
            done
        done
        [ $ready = 1 ] || continue
        if [ $((used + workers[i])) -gt $SLOTS ]; then blocked=1; fi     # strict priority: no later group jumps it
        if [ $blocked = 0 ]; then
            f=$R2/${names[i]}.log
            ( eval "${cmds[i]}" > $f 2>&1; echo "exit $?" >> $f ) &
            state[i]=running; started[i]=$(date +%s); tries[i]=$((tries[i] + 1)); used=$((used + workers[i]))
            say "${names[i]} start, try ${tries[i]} (${workers[i]} workers, $used of $SLOTS busy, $others of them others)"
        fi
    done
    [ $left = 0 ] && break
    sleep 60
done
say "phaseR2b: all done ($(for ((i = 0; i < n; i++)); do [ "${state[i]}" = failed ] && printf '%s ' ${names[i]}; done)failed)"
