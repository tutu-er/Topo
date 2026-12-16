#!/bin/bash
# Phase R: three development experiments on VAL0, each apart, VAL0 unchanged, and phase Q's budget-matched random
# probing baseline, all on development seeds 81-86 (EXPERIMENTS.md, "Phase R"). The user, 2026-12-16: "Please run the
# following three experiments independently, with VAL0 as the unchanged reference ... Keep confirmation seeds 93-94
# untouched", and (asked whether phase Q's 93-94 confirmation still runs now) "Hold 93-94". No seed-93/94 case is
# built or run here, and no tag or amendment is waited for.
# Two checkouts:
#   ~/Topo_R   a worktree at $R_COMMIT (branch exp/val0_variants_20261216: the fourth freeze's commit 452c6be, the
#              random switch 8859faa, and phase R's settings, all off by default): R1, R2, R3.
#   ~/Topo_QR  a worktree at $QR_COMMIT (branch exp/val0_random_20261216): the random days, as phase Q registered them.
# 1. The preflight: both checkouts at their commits and clean; the full pytest in both; VAL0 built as the fourth freeze
#    (VAL less the day end's margin) and the same in both; VLP = VAL0 with the polish in the loop and none after it;
#    the random switch off and m's role margins at m in both; every input on disk (the reference rows of VA and VAS,
#    their 5 + 0 starts and VAS's days); no seed-93/94 row under ~/runs. "PREFLIGHT PASSED" in the log.
# 2. The groups, in strict priority (phaseQ.sh's scheduler):
#    R1 seed 81: VLP at 8 + 0, 6 + 0 and the 5 + 0 starts then their days (one chain); R2: the day-end rule study on
#    the 96 fixed day ends with T_L3 and rule B3 (leader_fixed.py --certs, its rule rows written); R3 certification:
#    cert_margin.py on VAL0's 8 + 0 and 6 + 0 trees, then on rule B's 5 + 0 starts and 5 + 1 trees (R2's B rows);
#    R3 days seed 81 (K100 = VAL0's day, then S10-S1000 and C10-C1000); R1 seeds 82-86 (after R1 seed 81); the random
#    baseline's 5 repetitions; R3 days seeds 82-86; then the wrong-cert checks.
# DRYRUN=1 prints the groups and exits.
TR=/home/ubuntu/Topo_R; TQR=/home/ubuntu/Topo_QR
R_COMMIT=dd6d736; QR_COMMIT=8859faa
cd $TR/topology_study || exit 1
export OMP_NUM_THREADS=1 MKL_NUM_THREADS=1 OPENBLAS_NUM_THREADS=1 PYTHONPATH=$TR/topology_study
source ~/miniconda3/etc/profile.d/conda.sh; conda activate Topo311
SLOTS=62; GRACE=600
R=/home/ubuntu/runs/R; mkdir -p $R
LOG=$R/phaseR.log
O=/home/ubuntu/runs/O; P=/home/ubuntu/runs/P
D=experiments/node_miqp/diagnostics
mc="python ptid/runs/main_cases.py"
dr="python -B $D/day_replay.py"
drq="cd $TQR/topology_study && PYTHONPATH=$TQR/topology_study python -B $D/day_replay.py"
L8=A1,A2s2,A2p,N0,M1,M2s,M2p,M0
budget="--limits mid --budget 12,2000,30000,20000"
dev="--loads edp --layouts $L8 --per-seed 2 $budget"
# VAL0's 5 + 0 starts (VA's at 81-83, VAS's at 84-86: the same end steps for a new tree) and VAS's days on them
declare -A STARTS=([s81]=$O/starts_o_VA_s81.jsonl [s8283]=$O/starts_o_VA_s8283.jsonl [s8486]=$P/starts_p_VAS_s8486.jsonl)
declare -A DAYS=([s81]=$O/o_x5_VAS_s81.jsonl [s8283]=$O/o_x5_VAS_s8283.jsonl [s8486]=$P/p_x5_VAS_s8486.jsonl)
declare -A NCASE=([s81]=16 [s8283]=32 [s8486]=48)
# R3's arms: one role's m = ln K, the rest VAL0's (m = 4.6); K100 = VAL0's day itself
declare -A M3=([S10]="LEAD_MARGIN=2.302585,SWITCH_MARGIN=2.302585" [S30]="LEAD_MARGIN=3.401197,SWITCH_MARGIN=3.401197"
               [S300]="LEAD_MARGIN=5.703782,SWITCH_MARGIN=5.703782" [S1000]="LEAD_MARGIN=6.907755,SWITCH_MARGIN=6.907755"
               [C10]="M=2.302585,PLACE_MARGIN=6.214608" [C30]="M=3.401197,PLACE_MARGIN=7.313220"
               [C300]="M=5.703782,PLACE_MARGIN=9.615805" [C1000]="M=6.907755,PLACE_MARGIN=10.819778")
ARMS3="K100 S10 S30 S300 S1000 C10 C30 C300 C1000"

names=(); workers=(); deps=(); pats=(); cmds=()
add() { names+=("$1"); workers+=("$2"); deps+=("$3"); pats+=("$4"); cmds+=("$5"); }
multi() { multi[$((${#names[@]}-1))]=1; }
r1() {      # label seeds deps workers: VLP's 5 + 0 starts then each start's day (one chain), 8 + 0 and 6 + 0
    add r1_x5_$1 $4 "$3" "starts_r1_VLP_$1.jsonl|r1_x5_VLP_$1.jsonl" \
        "$dr starts cases:dev:$L8:$2:2:VLP $R/starts_r1_VLP_$1.jsonl $4 1 all --days 6 && $dr $R/starts_r1_VLP_$1.jsonl $R/r1_x5_VLP_$1.jsonl $4 1 all"
    multi
    for d in 8 6; do
        add r1_${d}d_$1 16 "$3" "$R/r1_${d}d_VLP_$1.jsonl" \
            "$mc run $dev --days $d --seeds $2 --arms VLP --out $R/r1_${d}d_VLP_$1.jsonl --workers 16"
    done
}
r3() {      # label: R3's nine day arms on these starts, under VAL0
    for a in $ARMS3; do
        add r3_${a}_$1 16 "" "r3_${a}_$1.jsonl" "$dr ${STARTS[$1]} $R/r3_${a}_$1.jsonl 16 1 all ${M3[$a]} --arm VAL0"
    done
}
# ---- R1 seed 81 first (the user: "Start with seed 81, then extend to seeds 81-86")
r1 s81 81 "" 16
# ---- R2: the day's end on the 96 fixed day ends (T_L3, rule B3), with the certificates and the rules' rows
add r2_rules 16 "" "leader_fixed.py $R/" \
    "python -B $D/leader_fixed.py $R/rules_r2_s8186.json ${DAYS[s81]} ${DAYS[s8283]} ${DAYS[s8486]} --certs --workers 16 --rows-out $R --tag s8186"
# ---- R3 certification, offline: VAL0's 8 + 0 and 6 + 0 trees, then rule B's 5 + 0 starts and 5 + 1 trees
add r3_cert_x0 8 "" "cert_margin.py $R/cert_x0" \
    "python -B $D/cert_margin.py $R/cert_x0.jsonl $O/o_8d_XD_s81.jsonl $O/o_8d_XD_s8283.jsonl $P/p_8d_dev_s8486.jsonl $O/o_6d_XD_s81.jsonl $O/o_6d_XD_s8283.jsonl $P/p_6d_dev_s8486.jsonl --arms VA,VAS --workers 8"
add r3_cert_B 8 "r2_rules" "cert_margin.py $R/cert_B" \
    "python -B $D/cert_margin.py $R/cert_B.jsonl $R/B_s8186.jsonl --workers 8"
# ---- R3 days seed 81
r3 s81
# ---- R1 seeds 82-86, after seed 81
r1 s8286 82,83,84,85,86 "r1_x5_s81 r1_8d_s81 r1_6d_s81" 24
# ---- the random baseline (phase Q's, from ~/Topo_QR), repetition by repetition
rf=""; rg=""
for k in 1 2 3 4 5; do
    for s in s81 s8283 s8486; do
        w=16; [ $s = s81 ] && w=8
        add q_rand_${s}_r$k $w "" "q_rand_${s}_r$k.jsonl" "$drq ${STARTS[$s]} $R/q_rand_${s}_r$k.jsonl $w 1 all --arm VAL0 --random ${DAYS[$s]}:$k"
        rf="$rf $R/q_rand_${s}_r$k.jsonl"; rg="$rg q_rand_${s}_r$k"
    done
done
# ---- R3 days seeds 82-86
r3 s8283; r3 s8486
# ---- the wrong-cert checks (every false cabinet line): R1, R3 by arm, the random days by repetition
f1=""
for s in s81 s8286; do for x in starts_r1_VLP r1_x5_VLP r1_8d_VLP r1_6d_VLP; do f1="$f1 $R/${x}_$s.jsonl"; done; done
add r1_wrong 8 "r1_x5_s81 r1_8d_s81 r1_6d_s81 r1_x5_s8286 r1_8d_s8286 r1_6d_s8286" "wrong_cert_check.py $R/starts_r1" \
    "python -B $D/wrong_cert_check.py$f1 --workers 8"
multi
for a in $ARMS3; do
    add r3_wrong_$a 8 "r3_${a}_s81 r3_${a}_s8283 r3_${a}_s8486" "wrong_cert_check.py $R/r3_${a}_s81" \
        "python -B $D/wrong_cert_check.py $R/r3_${a}_s81.jsonl $R/r3_${a}_s8283.jsonl $R/r3_${a}_s8486.jsonl --workers 8"
    multi
done
for k in 1 2 3 4 5; do
    add q_wrong_r$k 8 "q_rand_s81_r$k q_rand_s8283_r$k q_rand_s8486_r$k" "wrong_cert_check.py $R/q_rand_s81_r$k" \
        "cd $TQR/topology_study && PYTHONPATH=$TQR/topology_study python -B $D/wrong_cert_check.py $R/q_rand_s81_r$k.jsonl $R/q_rand_s8283_r$k.jsonl $R/q_rand_s8486_r$k.jsonl --workers 8"
    multi
done

n=${#names[@]}
if [ -n "$DRYRUN" ]; then
    for ((i = 0; i < n; i++)); do echo "${names[i]}|${workers[i]}|${deps[i]}|${pats[i]}|${cmds[i]}"; done
    exit 0
fi
say() { echo "$(date -u '+%F %T') $*" >> $LOG; }
if pgrep -f "python.*$R/" > /dev/null; then echo "workers of phase R still run" >&2; exit 1; fi
say "phaseR.sh: the preflight starts"
# ---- the preflight
[ "$(git -C $TR rev-parse --short=7 HEAD)" = $R_COMMIT ] && [ -z "$(git -C $TR status --porcelain --untracked-files=no)" ] \
    || { say "STOP: ~/Topo_R is not at $R_COMMIT or not clean"; exit 1; }
[ "$(git -C $TQR rev-parse --short=7 HEAD)" = $QR_COMMIT ] && [ -z "$(git -C $TQR status --porcelain --untracked-files=no)" ] \
    || { say "STOP: ~/Topo_QR is not at $QR_COMMIT or not clean"; exit 1; }
PYTHONDONTWRITEBYTECODE=1 python -m pytest -q -p no:cacheprovider ptid/tests > $R/pytest_R.log 2>&1 \
    || { say "STOP: pytest fails in ~/Topo_R (log $R/pytest_R.log)"; exit 1; }
(cd $TQR/topology_study && PYTHONPATH=$TQR/topology_study PYTHONDONTWRITEBYTECODE=1 python -m pytest -q -p no:cacheprovider \
    ptid/tests > $R/pytest_QR.log 2>&1) || { say "STOP: pytest fails in ~/Topo_QR (log $R/pytest_QR.log)"; exit 1; }
say "pytest ~/Topo_R: $(tail -n 1 $R/pytest_R.log); ~/Topo_QR: $(tail -n 1 $R/pytest_QR.log)"
used=$(grep -rlE 'main_edp_test_[A-Za-z0-9]+_[0-9]+_n[0-9]+_s9[34]' /home/ubuntu/runs --include='*.jsonl' 2>/dev/null | head -3)
[ -z "$used" ] || { say "STOP: seed-93/94 test rows exist: $used"; exit 1; }
val0='from dataclasses import asdict, replace
from ptid.runs import main_cases as m, probe_cert as P
a = m.arm_settings(m.limits("mid"))
x, v = a["XD"], a["VAL0"]
assert x.root_swap and x.end_prune and x.prev_root_swap and x.prev_prune and x.prev_margin and not x.decided_step
assert a["VAL"] == replace(x, root_swap=False, end_prune=False, prev_root_swap=False, prev_prune=False)
assert v == replace(a["VAL"], prev_margin=False) and P.RANDOM is None
d = asdict(v); d.pop("loop_polish", None); d.pop("end_polish", None)
print(sorted(d.items()))'
python -c "$val0" > $R/val0_settings_R.txt && (cd $TQR/topology_study && PYTHONPATH=$TQR/topology_study python -c "$val0") \
    > $R/val0_settings_QR.txt && cmp -s $R/val0_settings_R.txt $R/val0_settings_QR.txt \
    || { say "STOP: VAL0 is wrong or differs between ~/Topo_R and ~/Topo_QR ($R/val0_settings_*.txt)"; exit 1; }
python -c "
from dataclasses import replace
from ptid.runs import main_cases as m, node_study, probe_cert as P
a = m.arm_settings(m.limits('mid'))
assert a['VLP'] == replace(a['VAL0'], loop_polish=True, end_polish=False)
assert not a['VAL0'].loop_polish and a['VAL0'].end_polish
assert P.SWITCH_MARGIN == P.M == P.LEAD_MARGIN == node_study.M == 4.6" || { say "STOP: phase R's arms or margins are wrong in ~/Topo_R"; exit 1; }
for s in s81 s8283 s8486; do
    for f in ${STARTS[$s]} ${DAYS[$s]}; do
        [ "$(wc -l < $f 2>/dev/null)" = "${NCASE[$s]}" ] || { say "STOP: the input $f is not ${NCASE[$s]} rows"; exit 1; }
    done
done
for f in $O/o_8d_XD_s81.jsonl $O/o_8d_XD_s8283.jsonl $P/p_8d_dev_s8486.jsonl $O/o_6d_XD_s81.jsonl \
         $O/o_6d_XD_s8283.jsonl $P/p_6d_dev_s8486.jsonl; do
    [ -s $f ] || { say "STOP: the reference rows $f are missing"; exit 1; }
done
say "PREFLIGHT PASSED"

HZ=$(getconf CLK_TCK)
declare -a state started tries
declare -A prev now
for ((i = 0; i < n; i++)); do
    f=$R/${names[i]}.log; tries[i]=0; started[i]=0
    if [ -f "$f" ] && tail -n 1 "$f" | grep -q '^exit 0'; then state[i]=done
    else state[i]=pending; [ -f "$f" ] && mv "$f" "$f.before_$(date +%s)"; fi
done
say "phaseR.sh from ~/Topo_R at $(git -C $TR rev-parse --short HEAD) and ~/Topo_QR at $(git -C $TQR rev-parse --short HEAD); $n groups, $SLOTS slots shared with every other busy python process"
t_prev=$(date +%s); t_prev0=$t_prev
while :; do
    t_now=$(date +%s); dt=$((t_now - t_prev)); [ $dt -lt 1 ] && dt=1; t_prev=$t_now
    now=(); used=0; left=0
    declare -A mine=()
    for ((i = 0; i < n; i++)); do
        [ "${state[i]}" = running ] || continue
        f=$R/${names[i]}.log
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
            f=$R/${names[i]}.log
            ( eval "${cmds[i]}" > $f 2>&1; echo "exit $?" >> $f ) &
            state[i]=running; started[i]=$(date +%s); tries[i]=$((tries[i] + 1)); used=$((used + workers[i]))
            say "${names[i]} start, try ${tries[i]} (${workers[i]} workers, $used of $SLOTS busy, $others of them others)"
        fi
    done
    [ $left = 0 ] && break
    sleep 60
done
say "phaseR: all done ($(for ((i = 0; i < n; i++)); do [ "${state[i]}" = failed ] && printf '%s ' ${names[i]}; done)failed)"
