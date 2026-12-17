#!/bin/bash
# Phase S (EXPERIMENTS.md, "Phase S", registered 2026-12-17 07:44 UTC in notes f5462e0/2a4f8cf, before any phase S row).
# The user, 2026-12-17: "Please prioritise testing a dual-initialisation approach with a shared Algorithm 1 refinement
# loop ... Use all 96 corrected development cases on seeds 81-86 ... Initially reuse the corrected 5+1 observation
# datasets and procurement trajectories for fixed-data comparisons." Earlier the same day: "Prioritise the fixed-data
# dual-path and End Climb ablations. Continue the registered R1, R3 and R5a experiments with the corrected
# implementation." Development seeds 81-86 only; no seed-93/94 case is built or run; nothing is adopted or frozen.
# The checkout (~/Topo_S is an older worktree of 2026-12-02 at 67eb8db: a record, never moved):
#   ~/Topo_S2  a worktree at $S_COMMIT (exp/val0_variants_20261216: P0's code d4dcee6, VAL0 unchanged, plus phase S's
#              log-only climb counters, Settings.reselect_every (default off), identify.first_tree (identify unchanged)
#              and leader_fixed.py's --dual and phase S arms). Every other checkout and runs folder is read only.
# The groups, in strict priority (phaseP0.sh's scheduler, SLOTS shared with every busy python process):
#   equiv           the standalone's full equivalence check (7 checks; simulated feeders);
#   s0_{A,M}_<g>    S0: the 2 x 2 (A, B, C, D) on the 96 fixed day ends: leader_fixed.py --dual --certs;
#   d{1,3}_<g>      S8: the intraday Climb ablation, closed loop 5 + 1 from VAL0's starts on all 96 cases: D1
#                   (SWITCH_CLIMB=0) and D3 (START_CLIMB=0,SWITCH_CLIMB=0); seed 81 first, 82-86 only after seed 81's
#                   group of the arm ends with exit 0 and its participants check passed (D0 = VAL0's own days);
#   s12_{A,M}_<g>   S1 / S2: B, B3, SIMPLE, R4C, R4W, R4WN on the same day ends with every path's certificates;
#   s3_VLP_<g>      S3: VLP's 48 M days (5 + 1, closed loop from VLP's own 5 + 0 starts), then participants_check;
#   q_M_<g>_r<k>    S6: the random baseline's M days at the corrected budgets (plan: P0's VAL0 days), 5 repetitions;
#   r3_<arm>_<g>    S6: R3 with the corrected code (S arms: their M days, and every day where phase R never ran them;
#                   C arms: every day), from VAL0's 5 + 0 starts, psi fixed;
#   r5a_<arm>_<g>   S6: R5a (B, B3, R4C, R4W) on every R3 arm's corrected days (the A halves kept from ~/runs/R);
#   *_wrong         the full wrong-certificate check of the new day rows.
# DRYRUN=1 prints the groups and exits.
TS=/home/ubuntu/Topo_S2
S_COMMIT=dc8faa7
cd $TS/topology_study || exit 1
export OMP_NUM_THREADS=1 MKL_NUM_THREADS=1 OPENBLAS_NUM_THREADS=1 PYTHONPATH=$TS/topology_study
source ~/miniconda3/etc/profile.d/conda.sh; conda activate Topo311
SLOTS=62; GRACE=600
Q=/home/ubuntu/runs/S2; mkdir -p $Q
LOG=$Q/phaseS.log
O=/home/ubuntu/runs/O; P=/home/ubuntu/runs/P; R=/home/ubuntu/runs/R; P0=/home/ubuntu/runs/P0
D=experiments/node_miqp/diagnostics
dr="python -B $D/day_replay.py"
lf="python -B $D/leader_fixed.py"
pc="python -B $D/participants_check.py"
wc_="python -B $D/wrong_cert_check.py"
MS=M1,M2s,M2p,M0
declare -A STARTS=([s81]=$O/starts_o_VA_s81.jsonl [s8283]=$O/starts_o_VA_s8283.jsonl [s8486]=$P/starts_p_VAS_s8486.jsonl)
declare -A DAYS=([s81]=$O/o_x5_VAS_s81.jsonl [s8283]=$O/o_x5_VAS_s8283.jsonl [s8486]=$P/p_x5_VAS_s8486.jsonl)
declare -A NCASE=([s81]=16 [s8283]=32 [s8486]=48)
declare -A NM=([s81]=8 [s8283]=16 [s8486]=24)
declare -A WK=([s81]=8 [s8283]=16 [s8486]=24)
declare -A M3=([S10]="LEAD_MARGIN=2.302585,SWITCH_MARGIN=2.302585" [S30]="LEAD_MARGIN=3.401197,SWITCH_MARGIN=3.401197"
               [S300]="LEAD_MARGIN=5.703782,SWITCH_MARGIN=5.703782" [S1000]="LEAD_MARGIN=6.907755,SWITCH_MARGIN=6.907755"
               [C10]="M=2.302585,PLACE_MARGIN=6.214608" [C30]="M=3.401197,PLACE_MARGIN=7.313220"
               [C300]="M=5.703782,PLACE_MARGIN=9.615805" [C1000]="M=6.907755,PLACE_MARGIN=10.819778")
G3="s81 s8283 s8486"

names=(); workers=(); deps=(); pats=(); cmds=()
add() { names+=("$1"); workers+=("$2"); deps+=("$3"); pats+=("$4"); cmds+=("$5"); }
add equiv 1 "" "check_equivalence.py" "cd standalone && python -B check_equivalence.py"
# ---- S0: the 2 x 2 on the fixed day ends (A: VAS's day rows, the data of VAL0's day; M: P0's corrected days)
for g in $G3; do add s0_A_$g ${WK[$g]} "" "leader_fixed.py $Q/s0_A_$g" "$lf $Q/s0_A_$g.json ${DAYS[$g]} --dual --certs --sets A --workers ${WK[$g]}"; done
for g in $G3; do add s0_M_$g ${WK[$g]} "" "leader_fixed.py $Q/s0_M_$g" "$lf $Q/s0_M_$g.json $P0/m_VAL0_$g.jsonl --dual --certs --sets M --workers ${WK[$g]}"; done
# ---- S8: the intraday Climb ablation (the user, 2026-12-17: "starting with seed 81")
declare -A DSET=([d1]="SWITCH_CLIMB=0" [d3]="START_CLIMB=0,SWITCH_CLIMB=0")
for d in d1 d3; do
    add ${d}_s81 16 "" "${d}_s81.jsonl" "$dr ${STARTS[s81]} $Q/${d}_s81.jsonl 16 1 all ${DSET[$d]} --arm VAL0 && $pc $Q/${d}_s81.jsonl --expect 16"
done
for d in d1 d3; do
    for g in s8283 s8486; do
        add ${d}_$g 24 "${d}_s81" "${d}_$g.jsonl" \
            "tail -n 1 $Q/${d}_s81.log | grep -qx 'exit 0' && $dr ${STARTS[$g]} $Q/${d}_$g.jsonl 24 1 all ${DSET[$d]} --arm VAL0 && $pc $Q/${d}_$g.jsonl --expect ${NCASE[$g]}"
    done
done
# ---- S1 / S2: the six day-end rules on the same day ends
A6=B,B3,SIMPLE,R4C,R4W,R4WN
for g in $G3; do add s12_A_$g 8 "" "leader_fixed.py $Q/s12_A_$g" "$lf $Q/s12_A_$g.json ${DAYS[$g]} --r4 --arms $A6 --certs --sets A --workers 8"; done
for g in $G3; do add s12_M_$g 8 "" "leader_fixed.py $Q/s12_M_$g" "$lf $Q/s12_M_$g.json $P0/m_VAL0_$g.jsonl --r4 --arms $A6 --certs --sets M --workers 8"; done
# ---- S3: VLP's M days, closed loop from VLP's own 5 + 0 starts
add s3_VLP_s81 8 "" "s3_VLP_s81.jsonl" "$dr $R/starts_r1_VLP_s81.jsonl $Q/s3_VLP_s81.jsonl 8 1 $MS && $pc $Q/s3_VLP_s81.jsonl --expect 8"
add s3_VLP_s8286 24 "" "s3_VLP_s8286.jsonl" "$dr $R/starts_r1_VLP_s8286.jsonl $Q/s3_VLP_s8286.jsonl 24 1 $MS && $pc $Q/s3_VLP_s8286.jsonl --expect 40"
# ---- S6: the random baseline's M days (plan: the hourly CNY of P0's corrected VAL0 days), repetition by repetition
for k in 1 2 3 4 5; do
    for g in $G3; do
        add q_M_${g}_r$k ${WK[$g]} "" "q_rand_M_${g}_r$k.jsonl" \
            "$dr ${STARTS[$g]} $Q/q_rand_M_${g}_r$k.jsonl ${WK[$g]} 1 $MS --arm VAL0 --random $P0/m_VAL0_$g.jsonl:$k && $pc $Q/q_rand_M_${g}_r$k.jsonl --expect ${NM[$g]}"
    done
done
# ---- S6: R3 with the corrected code (S arms: M days, all days at s8486 except S10; C arms: all days)
for a in S10 S30 S300 S1000; do
    for g in $G3; do
        if [ $g = s8486 ] && [ $a != S10 ]; then
            add r3_${a}_$g 24 "" "r3_${a}_$g.jsonl" "$dr ${STARTS[$g]} $Q/r3_${a}_$g.jsonl 24 1 all ${M3[$a]} --arm VAL0"
        else
            add r3_${a}_$g ${WK[$g]} "" "r3_${a}_M_$g.jsonl" "$dr ${STARTS[$g]} $Q/r3_${a}_M_$g.jsonl ${WK[$g]} 1 $MS ${M3[$a]} --arm VAL0"
        fi
    done
done
for a in C10 C30 C300 C1000; do
    for g in $G3; do
        w=24; [ $g = s81 ] && w=16
        add r3_${a}_$g $w "" "r3_${a}_$g.jsonl" "$dr ${STARTS[$g]} $Q/r3_${a}_$g.jsonl $w 1 all ${M3[$a]} --arm VAL0"
    done
done
# ---- S6: R5a on every R3 arm's corrected days (the last row of a feeder wins: the new M rows replace the old ones)
rows3() {   # arm group: the arm's corrected rows
    case $1 in
        K100) echo "$R/r3_K100_$2.jsonl $P0/m_VAL0_$2.jsonl" ;;
        S*) if [ $2 = s8486 ] && [ $1 != S10 ]; then echo "$Q/r3_$1_$2.jsonl"; else echo "$R/r3_$1_$2.jsonl $Q/r3_$1_M_$2.jsonl"; fi ;;
        C*) echo "$Q/r3_$1_$2.jsonl" ;;
    esac
}
for a in K100 S10 S30 S300 S1000 C10 C30 C300 C1000; do
    for g in $G3; do
        dep=""; [ $a != K100 ] && dep="r3_${a}_$g"
        add r5a_${a}_$g 8 "$dep" "leader_fixed.py $Q/r5a_${a}_$g" \
            "{ [ -z '$dep' ] || tail -n 1 $Q/$dep.log | grep -qx 'exit 0'; } && $lf $Q/r5a_${a}_$g.json $(rows3 $a $g) --r4 --arms B,B3,R4C,R4W --certs --workers 8"
    done
done
# ---- the full wrong-certificate check of the new day rows
for d in d1 d3; do
    add ${d}_wrong 8 "${d}_s81 ${d}_s8283 ${d}_s8486" "wrong_cert_check.py $Q/${d}_s81" "$wc_ $Q/${d}_s81.jsonl $Q/${d}_s8283.jsonl $Q/${d}_s8486.jsonl --workers 8"
done
add s3_wrong 8 "s3_VLP_s81 s3_VLP_s8286" "wrong_cert_check.py $Q/s3_VLP" "$wc_ $Q/s3_VLP_s81.jsonl $Q/s3_VLP_s8286.jsonl --workers 8"
for k in 1 2 3 4 5; do
    add q_wrong_r$k 8 "q_M_s81_r$k q_M_s8283_r$k q_M_s8486_r$k" "wrong_cert_check.py $Q/q_rand_M_s81_r$k" \
        "$wc_ $Q/q_rand_M_s81_r$k.jsonl $Q/q_rand_M_s8283_r$k.jsonl $Q/q_rand_M_s8486_r$k.jsonl --workers 8"
done
for a in S10 S30 S300 S1000 C10 C30 C300 C1000; do
    f=""; for g in $G3; do f="$f $(rows3 $a $g | awk '{print $NF}')"; done
    add r3_wrong_$a 8 "r3_${a}_s81 r3_${a}_s8283 r3_${a}_s8486" "wrong_cert_check.py $(echo $f | awk '{print $1}')" "$wc_ $f --workers 8"
done

n=${#names[@]}
if [ -n "$DRYRUN" ]; then
    for ((i = 0; i < n; i++)); do echo "${names[i]}|${workers[i]}|${deps[i]}|${pats[i]}|${cmds[i]}"; done
    exit 0
fi
say() { echo "$(date -u '+%F %T') $*" >> $LOG; }
if pgrep -f "python.*($Q/|leader_fixed.py $Q/)" > /dev/null; then echo "workers of these groups run" >&2; exit 1; fi
say "phaseS.sh: the preflight starts"
# ---- the preflight
[ "$(git -C $TS rev-parse --short=7 HEAD)" = $S_COMMIT ] && [ -z "$(git -C $TS status --porcelain --untracked-files=no)" ] \
    || { say "STOP: ~/Topo_S2 is not at $S_COMMIT or not clean"; exit 1; }
PYTHONDONTWRITEBYTECODE=1 python -m pytest -q -p no:cacheprovider ptid/tests > $Q/pytest_S.log 2>&1 \
    || { say "STOP: pytest fails in ~/Topo_S2 (log $Q/pytest_S.log)"; exit 1; }
say "pytest ~/Topo_S2: $(tail -n 1 $Q/pytest_S.log)"
used=$(grep -rlE 'main_edp_test_[A-Za-z0-9]+_[0-9]+_n[0-9]+_s9[34]' /home/ubuntu/runs --include='*.jsonl' 2>/dev/null | head -3)
[ -z "$used" ] || { say "STOP: seed-93/94 test rows exist: $used"; exit 1; }
python -c "
from dataclasses import replace
from types import SimpleNamespace
from ptid.method.identify import Settings, END_ONLY
from ptid.runs import households as hh, main_cases as m, node_study, probe_cert as P, probe_order_exact as X
a = m.arm_settings(m.limits('mid'))
assert a['VAL0'] == replace(a['VAL'], prev_margin=False) and P.RANDOM is None
assert not a['VAL0'].loop_polish and a['VAL0'].end_polish and not a['VAL0'].reselect_every and not Settings().reselect_every
assert a['VLP'] == replace(a['VAL0'], loop_polish=True, end_polish=False) and 'reselect_every' not in END_ONLY
assert P.SWITCH_MARGIN == P.M == P.LEAD_MARGIN == node_study.M == 4.6 and P.END_CLIMB and P.STEADY and P.ATTACH
assert P.START_CLIMB is True and P.SWITCH_CLIMB is True and P.CLIMB == 10
assert hh.WORLD == 'menus' and X.margin_of(SimpleNamespace(margin=2.302585)) == 2.302585 and X.margin_of(None) == 4.6
import sys
sys.path.insert(0, 'experiments/node_miqp/diagnostics')
import leader_fixed as lf
assert lf.DUAL_ARMS == ('A', 'B', 'C', 'D') and lf.DUAL_FORM['D'] == (True, True) and lf.DUAL_FORM['A'] == (False, False)
s = lf.r4_steps(4.6)
assert s['R4W'] == (0., 1e-3, 1e-3) and s['SIMPLE'] == (4.6, None, 1e-3) and s['R4WN'] == (0., None, 1e-3)
assert lf.R4_PRICE == {'R4W': .5} and lf.K_WIDE == 9 and a['VAL0'].node_gamma == .5 and a['VAL0'].K == 9" \
    || { say "STOP: VAL0, VLP, the phase S settings or arms are wrong in ~/Topo_S2"; exit 1; }
for g in $G3; do
    [ "$(wc -l < ${STARTS[$g]} 2>/dev/null)" = "${NCASE[$g]}" ] || { say "STOP: ${STARTS[$g]} is not ${NCASE[$g]} rows"; exit 1; }
    [ "$(wc -l < ${DAYS[$g]} 2>/dev/null)" = "${NCASE[$g]}" ] || { say "STOP: ${DAYS[$g]} is not ${NCASE[$g]} rows"; exit 1; }
    [ "$(wc -l < $P0/m_VAL0_$g.jsonl 2>/dev/null)" = "${NM[$g]}" ] || { say "STOP: $P0/m_VAL0_$g.jsonl is not ${NM[$g]} rows"; exit 1; }
    [ -s $R/r3_K100_$g.jsonl ] || { say "STOP: $R/r3_K100_$g.jsonl is missing"; exit 1; }
done
[ "$(wc -l < $R/starts_r1_VLP_s81.jsonl)" = 16 ] && [ "$(wc -l < $R/starts_r1_VLP_s8286.jsonl)" = 80 ] \
    || { say "STOP: VLP's starts are not 16 and 80 rows"; exit 1; }
for a in S10 S30 S300 S1000; do for g in s81 s8283; do [ -s $R/r3_${a}_$g.jsonl ] || { say "STOP: $R/r3_${a}_$g.jsonl is missing"; exit 1; }; done; done
[ -s $R/r3_S10_s8486.jsonl ] || { say "STOP: $R/r3_S10_s8486.jsonl is missing"; exit 1; }
say "PREFLIGHT PASSED"

HZ=$(getconf CLK_TCK)
declare -a state started tries
declare -A prev now
for ((i = 0; i < n; i++)); do
    f=$Q/${names[i]}.log; tries[i]=0; started[i]=0
    if [ -f "$f" ] && tail -n 1 "$f" | grep -q '^exit 0'; then state[i]=done
    else state[i]=pending; [ -f "$f" ] && mv "$f" "$f.before_$(date +%s)"; fi
done
say "phaseS.sh from ~/Topo_S2 at $(git -C $TS rev-parse --short HEAD); $n groups, $SLOTS slots shared with every other busy python process"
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
        if [ $((t_now - started[i])) -lt $GRACE ] || [ $busy -gt ${workers[i]} ]; then busy=${workers[i]}; fi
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
say "phaseS: all done ($(for ((i = 0; i < n; i++)); do [ "${state[i]}" = failed ] && printf '%s ' ${names[i]}; done)failed)"
