#!/bin/bash
# Phase H: stages 2-4 of phase G's plan at the second freeze (EXPERIMENTS.md section 6; the user, 2026-12-06: "ok go
# ahead this plan, keep running", then "Yes, tag it"). From ~/Topo4 at freeze-20261206 (92f038f, clean; ~/Topo is
# never moved). Every group is one command of an existing tool: main_cases.py run / full, day_replay.py (starts, then
# the probing day from that start: the stage-1 gate's tools), weight_parts.py, probed_baselines.py, battery_replay.py,
# wrong_cert_check.py, the standalone's run_case.py (E5). Order = priority:
#   stage 2  E7 (24 test cases): 8 + 0, 6 + 0, 5 + 1 from starts rebuilt from 120 passive hours; its wrong-cert check
#   stage 3  seeds 81-83: 8 + 0, 7 + 0, 6 + 0, 5 + 0 and 7 + 1, 6 + 1, 5 + 1, 4 + 1 (E4; seed 81's 6 + 0 and 5 + 1 are
#            stage 1's, ~/runs/G2); E5's day; E4b reduced (seed 81, 5 + 1, stage 1's starts); E13; F1 (soc and fixed)
#   stage 4  E10 (4 and 3 days; noise 0.5, 2, 4 times on 81-83, 8 times on 81); E11 (seeds 84-86); E14 (seed 81)
# Slots: at most SLOTS busy workers (the time limits are wall-clock), counted from each group's processes' CPU time
# (phaseB.sh v7's rule: a group counts its declared workers for GRACE seconds, then its busy processes). A group whose
# command ends with a non-zero exit is started once more with the same command (rows resume by case), then left.
# DRYRUN=1 prints the groups and exits.
# phaseH2.sh (2026-12-07 ~05:55 UTC): phaseH.sh restarted with the same groups and commands, two changes. 1. At the
# start, a group whose log has no exit line is running (its subshell outlived the old scheduler and writes the exit
# line when its command ends): adopted, not started again; a log that ends with a non-zero exit is moved aside and its
# group is pending again (E5's day: it failed twice on a missing standalone/data, now set up by setup_data.py).
# 2. Strict priority among the ready groups: when one does not fit, no later group starts (in phaseH.sh an 8-worker
# group, e7_wrong, waited behind 6-worker groups that kept filling every slot freed). STATECHECK=1 prints the
# groups' states at the start and exits.
# phaseH3.sh (2026-12-07 ~07:55 UTC): phaseH2.sh restarted the same way, with one change in the count. A group that
# opens more than one pool of workers (a rung: its starts, then its day; a wrong-certificate check: one pool per
# file; e14_k23) counts its declared workers while it runs: counted by its busy processes, the tail of its first
# pool freed slots that its next pool took back, and the busy workers reached 39 on 32 cores (07:42 UTC). One group
# added: e7_wrong_recheck, E7's wrong-certificate check again within the slots.
# phaseH4.sh (2026-12-07 ~08:20 UTC): phaseH3.sh restarted the same way, scheduler and count unchanged, with seven
# groups added last: E7 once more within the slots (e7r_*, the user: "Yes, rerun E7"), because E7's groups may have
# run while more workers were declared than slots (from 03:08 UTC) and their time limits are wall-clock.
# phaseH5.sh (2026-12-07, the user: "my server can use 64 vcpu now, may change it to run faster"): phaseH4.sh after the
# instance was stopped and resized from c8a.8xlarge (32 vCPUs) to c8a.16xlarge (64 vCPUs, the same processor), three
# changes. 1. SLOTS 62 (2 cores left for the system, as 30 of 32 before). 2. Nothing survives the stop, so nothing is
# adopted: a group whose log has no "exit 0" is pending again (its log moved aside) and its rows resume by case. The
# script refuses to start while a phaseH4.sh scheduler or a ~/Topo4 worker still runs. 3. One group first: the end
# strategies' test on seed 81 (es_s81: diagnostics/end_strategies.py, SW and RS on X240's 8 + 0, 6 + 0 and 5 + 1 end
# trees), run from ~/Topo5 (the branch head, whose method code equals the tag's); it is a development test, not phase H.
cd /home/ubuntu/Topo4/topology_study || exit 1
export OMP_NUM_THREADS=1 MKL_NUM_THREADS=1 OPENBLAS_NUM_THREADS=1 PYTHONPATH=/home/ubuntu/Topo4/topology_study
source ~/miniconda3/etc/profile.d/conda.sh; conda activate Topo311
SLOTS=62; GRACE=600
H=/home/ubuntu/runs/H; G2=/home/ubuntu/runs/G2; mkdir -p $H $H/e5_day
LOG=$H/phaseH.log
D=experiments/node_miqp/diagnostics
mc="python ptid/runs/main_cases.py"
dr="python -B $D/day_replay.py"
L8=A1,A2s2,A2p,N0,M1,M2s,M2p,M0
budget="--limits mid --budget 12,2000,30000,20000"
common="--loads edp --layouts $L8 --per-seed 2 $budget --arms SB,X240"
e7M="--loads edp --pool test --layouts M1,M2s,M2p,M0 --per-seed 2 --seeds 91,92 $budget --arms SB,X240"
e7A="--loads edp --pool test --layouts A1,A2s2,A2p,N0 --per-seed 2 --seeds 91 $budget --arms SB,X240"

names=(); workers=(); deps=(); pats=(); cmds=()
add() { names+=("$1"); workers+=("$2"); deps+=("$3"); pats+=("$4"); cmds+=("$5"); }
multi() { multi[$((${#names[@]}-1))]=1; }  # the group just added opens more than one pool: counted at its workers
# a probing rung x + 1: the starts rebuilt from 24 x passive hours, then the day from each start
rung() {    # name workers spec days
    add $1 $2 "" "$H/starts_$1.jsonl" "$dr starts $3 $H/starts_$1.jsonl $2 1 all --days $4 && $dr $H/starts_$1.jsonl $H/$1.jsonl $2 1 all"
    multi
}

# ---- first: the end strategies' test (development seed 81 only; EXPERIMENTS.md, "End strategies")
T5=/home/ubuntu/Topo5/topology_study
add es_s81 16 "" "end_strategies.py $H/es_s81" "(cd $T5 && PYTHONPATH=$T5 python -B experiments/node_miqp/diagnostics/end_strategies.py $H/es_s81.jsonl 16 SW,RS x+0,end $H/d_8d_s81.jsonl $G2/g1_6d_s81.jsonl $G2/g1_x5_s81.jsonl)"

# ---- stage 2: E7 (the registration amendment of 2026-12-07 01:5x UTC, commit 8ed8f1f, is recorded first)
rung e7_M_x5 12 cases:test:M1,M2s,M2p,M0:91,92:2 6
rung e7_A_x5 6 cases:test:A1,A2s2,A2p,N0:91:2 6
add e7_M_8d 4 "" "$H/e7_M_8d.jsonl" "$mc run $e7M --days 8 --out $H/e7_M_8d.jsonl --workers 4"
add e7_M_6d 4 "" "$H/e7_M_6d.jsonl" "$mc run $e7M --days 6 --out $H/e7_M_6d.jsonl --workers 4"
add e7_A_8d 2 "" "$H/e7_A_8d.jsonl" "$mc run $e7A --days 8 --out $H/e7_A_8d.jsonl --workers 2"
add e7_A_6d 2 "" "$H/e7_A_6d.jsonl" "$mc run $e7A --days 6 --out $H/e7_A_6d.jsonl --workers 2"
add e7_wrong 8 "e7_M_x5 e7_A_x5 e7_M_8d e7_M_6d e7_A_8d e7_A_6d" "wrong_cert_check.py $H/e7_M_x5" \
    "python -B $D/wrong_cert_check.py $H/e7_M_x5.jsonl $H/e7_A_x5.jsonl $H/e7_M_6d.jsonl $H/e7_A_6d.jsonl $H/e7_M_8d.jsonl $H/e7_A_8d.jsonl --workers 8"
multi
# phaseH3: E7's check once more within 30 busy workers (e7_wrong ran 06:04-06:24 UTC while more workers were declared
# than slots; a crowded certify can only certify less, so it could hide a wrong certificate, not make one)
add e7_wrong_recheck 8 "e7_wrong" "wrong_cert_check.py $H/e7_M_x5" \
    "python -B $D/wrong_cert_check.py $H/e7_M_x5.jsonl $H/e7_A_x5.jsonl $H/e7_M_6d.jsonl $H/e7_A_6d.jsonl $H/e7_M_8d.jsonl $H/e7_A_8d.jsonl --workers 8"
multi

# ---- stage 3: the development final run, seeds 81-83 (the passive rows also serve E1, E2 and E10)
for s in 81 82 83; do add d_8d_s$s 6 "" "$H/d_8d_s$s.jsonl" "$mc run $common --seeds $s --days 8 --out $H/d_8d_s$s.jsonl --workers 6"; done
for s in 81 82 83; do rung x7_s$s 8 cases:dev:$L8:$s:2 8; done
for s in 82 83; do add d_6d_s$s 6 "" "$H/d_6d_s$s.jsonl" "$mc run $common --seeds $s --days 6 --out $H/d_6d_s$s.jsonl --workers 6"; done
for s in 82 83; do rung x5_s$s 8 cases:dev:$L8:$s:2 6; done
for s in 81 82 83; do add d_7d_s$s 6 "" "$H/d_7d_s$s.jsonl" "$mc run $common --seeds $s --days 7 --out $H/d_7d_s$s.jsonl --workers 6"; done
for s in 81 82 83; do rung x6_s$s 8 cases:dev:$L8:$s:2 7; done
for s in 81 82 83; do add d_5d_s$s 6 "" "$H/d_5d_s$s.jsonl" "$mc run $common --seeds $s --days 5 --out $H/d_5d_s$s.jsonl --workers 6"; done
for s in 81 82 83; do rung x4_s$s 8 cases:dev:$L8:$s:2 5; done
# E4b, reduced: seed 81's 5 + 1 days from stage 1's starts, one part changed (the default day: ~/runs/G2/g1_x5_s81)
add e4b_w 8 "" "$H/e4b_w.jsonl" "python -B $D/weight_parts.py $G2/starts_x5_s81.jsonl $H/e4b_w.jsonl 8 all none"
add e4b_attach0 8 "" "$H/e4b_attach0.jsonl" "$dr $G2/starts_x5_s81.jsonl $H/e4b_attach0.jsonl 8 1 all ATTACH=0"
add e4b_flat 8 "" "$H/e4b_flat.jsonl" "$dr $G2/starts_x5_s81.jsonl $H/e4b_flat.jsonl 8 1 all +flat_world"
# E5's day: the unmetered load (10%) at the cabinet, a lateral's end or the board, 7 + 1 against 8 + 0 (standalone)
add e5_day 6 "" "runs/H/e5_day/" "cd standalone && printf '%s\n' A1:0:cabinet A1:1:cabinet A2p:0:cabinet A2p:1:cabinet A1:0:end A1:1:end A2p:0:end A2p:1:end A1:0:board A1:1:board A2p:0:board A2p:1:board | xargs -P 6 -I{} bash -c 'IFS=: read L D P <<< {}; o=$H/e5_day/\${L}_\${D}_\${P}; [ -s \$o.json ] || env -u PYTHONPATH python run_case.py --layout \$L --draw \$D --seed 81 --hidden \$P,0.10,homes --probe --out \$o.json > \$o.log 2>&1'"
# E13: SB and the builders on the proposed x + 1 days
pb="python -B $D/probed_baselines.py run"
add e13_x7 8 "x7_s81 x7_s82 x7_s83" "$H/e13_x7.jsonl" "$pb $H/x7_s81.jsonl $H/x7_s82.jsonl $H/x7_s83.jsonl --days 8 --split 1 --out $H/e13_x7.jsonl --workers 8"
add e13_x5 8 "x5_s82 x5_s83" "$H/e13_x5.jsonl" "$pb $G2/g1_x5_s81.jsonl $H/x5_s82.jsonl $H/x5_s83.jsonl --days 6 --split 1 --out $H/e13_x5.jsonl --workers 8"
add e13_x6 8 "x6_s81 x6_s82 x6_s83" "$H/e13_x6.jsonl" "$pb $H/x6_s81.jsonl $H/x6_s82.jsonl $H/x6_s83.jsonl --days 7 --split 1 --out $H/e13_x6.jsonl --workers 8"
add e13_x4 8 "x4_s81 x4_s82 x4_s83" "$H/e13_x4.jsonl" "$pb $H/x4_s81.jsonl $H/x4_s82.jsonl $H/x4_s83.jsonl --days 5 --split 1 --out $H/e13_x4.jsonl --workers 8"
# F1: the M set's 5 + 1 days replayed with the batteries' charge (soc) and in the frozen world (fixed); E7's M days too
br="python -B $D/battery_replay.py run"
for a in soc fixed; do
    add f1_$a 6 "x5_s82 x5_s83" "$H/f1_$a.jsonl" "$br $H/f1_$a.jsonl 6 $a all --rows $G2/g1_x5_s81.jsonl,$H/x5_s82.jsonl,$H/x5_s83.jsonl"
    add f1_e7_$a 6 "e7_M_x5" "$H/f1_e7_$a.jsonl" "$br $H/f1_e7_$a.jsonl 6 $a all --rows $H/e7_M_x5.jsonl"
done
dw=""; dwf=""
for x in x7_s81 x7_s82 x7_s83 x5_s82 x5_s83 x6_s81 x6_s82 x6_s83 x4_s81 x4_s82 x4_s83 d_8d_s81 d_8d_s82 d_8d_s83 d_7d_s81 d_7d_s82 d_7d_s83 d_6d_s82 d_6d_s83 d_5d_s81 d_5d_s82 d_5d_s83; do
    dw="$dw $x"; dwf="$dwf $H/$x.jsonl"
done
add d_wrong 8 "$dw" "wrong_cert_check.py $H/x7_s81" "python -B $D/wrong_cert_check.py$dwf --workers 8"
multi

# ---- stage 4: phase E at the tag
# E10 (a): days 4 and 3 (5-8 above; at 3 days the 74-meter cases cannot be identified: reported as failed)
for d in 4 3; do add e10_days$d 8 "" "$H/e10_days$d.jsonl" "$mc run $common --seeds 81,82,83 --days $d --out $H/e10_days$d.jsonl --workers 8"; done
# E10 (b): the meters' noise at 8 days (1 time: d_8d)
add e10_noise05 8 "" "$H/e10_noise05.jsonl" "$mc run $common --seeds 81,82,83 --v-noise 0.00025 --out $H/e10_noise05.jsonl --workers 8"
add e10_noise2 8 "" "$H/e10_noise2.jsonl" "$mc run $common --seeds 81,82,83 --v-noise 0.001 --out $H/e10_noise2.jsonl --workers 8"
add e10_noise4 8 "" "$H/e10_noise4.jsonl" "$mc run $common --seeds 81,82,83 --v-noise 0.002 --out $H/e10_noise4.jsonl --workers 8"
add e10_noise8 8 "" "$H/e10_noise8.jsonl" "$mc run $common --seeds 81 --v-noise 0.004 --out $H/e10_noise8.jsonl --workers 8"
# E11: development seeds 84-86 (8 + 0, 6 + 0, 5 + 1)
add e11_8d 8 "" "$H/e11_8d.jsonl" "$mc run $common --seeds 84,85,86 --days 8 --out $H/e11_8d.jsonl --workers 8"
add e11_6d 8 "" "$H/e11_6d.jsonl" "$mc run $common --seeds 84,85,86 --days 6 --out $H/e11_6d.jsonl --workers 8"
for s in 84 85 86; do rung e11_x5_s$s 8 cases:dev:$L8:$s:2 6; done
# E14 (seed 81, 5 + 1 from stage 1's starts; labelled sensitivities): the question's value 2 000, 5 000, 80 000 CNY
# (the starts with that value in their budget), 20% and 60% of the homes taking part, every price times 0.5 and 2;
# and 6 + 2 and 5 + 3 in the same 8 days (full --splits 2,3; its 8 + 0 rows copied from d_8d_s81)
for v in 2000 5000 80000; do
    add e14_v$v 8 "" "$H/e14_v$v.jsonl" "$dr $H/starts_e14_v$v.jsonl $H/e14_v$v.jsonl 8 1 all"
done
for w in share20 share60 price05 price2; do
    add e14_$w 8 "" "$H/e14_$w.jsonl" "$dr $G2/starts_x5_s81.jsonl $H/e14_$w.jsonl 8 1 all +$w"
done
add e14_k23 10 "d_8d_s81" "$H/e14_k23.jsonl" "cp -n $H/d_8d_s81.jsonl $H/e14_k23_8d.jsonl && $mc full $common --seeds 81 --splits 2,3 --no-fair --out $H/e14_k23_8d.jsonl --probe-out $H/e14_k23.jsonl --workers 10"
multi
add s4_wrong 8 "e11_8d e11_6d e11_x5_s84 e11_x5_s85 e11_x5_s86 e14_k23" "wrong_cert_check.py $H/e11_x5_s84" \
    "python -B $D/wrong_cert_check.py $H/e11_x5_s84.jsonl $H/e11_x5_s85.jsonl $H/e11_x5_s86.jsonl $H/e11_6d.jsonl $H/e11_8d.jsonl $H/e14_k23.jsonl --workers 8"
multi

# ---- phaseH4: E7 once more, last, within the slots (the user, 2026-12-07: "Yes, rerun E7"). The same six groups and
# commands as stage 2 with the files named e7r_*, then the same wrong-certificate check on them. Compared row by row
# with E7 (same cases, days, noise and seeds): a difference can come only from a solve that stopped at its wall-clock
# limit. A reproducibility check of E7's report; E7's rows and result stand as recorded.
rung e7r_M_x5 12 cases:test:M1,M2s,M2p,M0:91,92:2 6
rung e7r_A_x5 6 cases:test:A1,A2s2,A2p,N0:91:2 6
add e7r_M_8d 4 "" "$H/e7r_M_8d.jsonl" "$mc run $e7M --days 8 --out $H/e7r_M_8d.jsonl --workers 4"
add e7r_M_6d 4 "" "$H/e7r_M_6d.jsonl" "$mc run $e7M --days 6 --out $H/e7r_M_6d.jsonl --workers 4"
add e7r_A_8d 2 "" "$H/e7r_A_8d.jsonl" "$mc run $e7A --days 8 --out $H/e7r_A_8d.jsonl --workers 2"
add e7r_A_6d 2 "" "$H/e7r_A_6d.jsonl" "$mc run $e7A --days 6 --out $H/e7r_A_6d.jsonl --workers 2"
add e7r_wrong 8 "e7r_M_x5 e7r_A_x5 e7r_M_8d e7r_M_6d e7r_A_8d e7r_A_6d" "wrong_cert_check.py $H/e7r_M_x5" \
    "python -B $D/wrong_cert_check.py $H/e7r_M_x5.jsonl $H/e7r_A_x5.jsonl $H/e7r_M_6d.jsonl $H/e7r_A_6d.jsonl $H/e7r_M_8d.jsonl $H/e7r_A_8d.jsonl --workers 8"
multi

n=${#names[@]}
# E14's value points: stage 1's seed-81 starts with the question's value v in their budget (day_replay reads it)
for v in 2000 5000 80000; do
    [ -s $H/starts_e14_v$v.jsonl ] || jq -c --argjson v $v '.budget.value = $v' $G2/starts_x5_s81.jsonl > $H/starts_e14_v$v.jsonl
done
if [ -n "$DRYRUN" ]; then
    for ((i = 0; i < n; i++)); do echo "${names[i]}|${workers[i]}|${deps[i]}|${pats[i]}|${cmds[i]}"; done
    exit 0
fi
if [ -z "$STATECHECK" ] && { pgrep -f "phaseH4.sh" > /dev/null || pgrep -f "^python.*$H/" > /dev/null; }; then
    echo "phaseH4.sh or its workers still run: phaseH5.sh is for after the stop" >&2; exit 1
fi
HZ=$(getconf CLK_TCK)
declare -a state started tries
declare -A prev now
for ((i = 0; i < n; i++)); do
    f=$H/${names[i]}.log; tries[i]=0
    started[i]=0
    if [ -f "$f" ] && tail -n 1 "$f" | grep -q '^exit 0'; then state[i]=done
    else
        state[i]=pending           # nothing survives the stop: an unfinished group starts again, its rows resume by case
        if [ -f "$f" ] && [ -z "$STATECHECK" ]; then mv "$f" "$f.before_phaseH5"; restarted="$restarted ${names[i]}"; fi
    fi
done
if [ -n "$STATECHECK" ]; then
    for ((i = 0; i < n; i++)); do echo "${names[i]} ${state[i]} tries ${tries[i]}"; done
    exit 0
fi
echo "$(date -u '+%F %T') phaseH5.sh (restart after the resize to 64 vCPUs; nothing adopted; started again:${restarted:- none}; strict priority; multi-pool groups counted at their workers; es_s81 first) from ~/Topo4 at $(git rev-parse --short HEAD) ($(git describe --tags --exact-match 2>/dev/null)), dirty: $(git status --porcelain --untracked-files=no | wc -l) files; $n groups, $SLOTS slots" >> $LOG
t_prev=$(date +%s)
while :; do
    t_now=$(date +%s); dt=$((t_now - t_prev)); [ $dt -lt 1 ] && dt=1; t_prev=$t_now
    now=(); used=0; left=0
    for ((i = 0; i < n; i++)); do
        [ "${state[i]}" = running ] || continue
        f=$H/${names[i]}.log
        last=$(tail -n 1 "$f" 2>/dev/null)
        if grep -q '^exit' <<< "$last"; then
            if [ "$last" = "exit 0" ]; then state[i]=done
            elif [ ${tries[i]} -lt 2 ]; then state[i]=pending; mv "$f" "$f.try${tries[i]}"
            else state[i]=failed; fi
            echo "$(date -u '+%F %T') ${names[i]} end: $last (${state[i]})" >> $LOG
            continue
        fi
        busy=0
        for p in $(pgrep -f -- "${pats[i]}"); do
            t=$(awk '{print $14+$15}' /proc/$p/stat 2>/dev/null)
            [ -z "$t" ] && continue
            now[$p]=$t
            if [ -z "${prev[$p]}" ] || [ $((t - prev[$p])) -ge $((dt * HZ / 3)) ]; then busy=$((busy + 1)); fi
        done
        if [ $((t_now - started[i])) -lt $GRACE ] || [ $busy -gt ${workers[i]} ] || [ -n "${multi[i]}" ]; then busy=${workers[i]}; fi
        used=$((used + busy))
    done
    prev=()
    for p in "${!now[@]}"; do prev[$p]=${now[$p]}; done
    load=$(cut -d' ' -f1 /proc/loadavg)
    calm=$(awk -v l=$load -v s=$SLOTS 'BEGIN {print (l <= s + 2) ? 1 : 0}')
    blocked=0
    for ((i = 0; i < n; i++)); do
        case "${state[i]}" in done|failed) continue ;; esac
        left=1
        [ "${state[i]}" = pending ] && [ $calm = 1 ] || continue
        ready=1
        for d in ${deps[i]}; do
            for ((j = 0; j < n; j++)); do
                if [ "${names[j]}" = "$d" ] && [ "${state[j]}" != done ] && [ "${state[j]}" != failed ]; then ready=0; fi
            done
        done
        [ $ready = 1 ] || continue
        if [ $((used + workers[i])) -gt $SLOTS ]; then blocked=1; fi     # strict priority: no later group jumps it
        if [ $blocked = 0 ]; then
            f=$H/${names[i]}.log
            ( eval "${cmds[i]}" > $f 2>&1; echo "exit $?" >> $f ) &
            state[i]=running; started[i]=$(date +%s); tries[i]=$((tries[i] + 1)); used=$((used + workers[i]))
            echo "$(date -u '+%F %T') ${names[i]} start, try ${tries[i]} (${workers[i]} workers, $used of $SLOTS busy)" >> $LOG
        fi
    done
    [ $left = 0 ] && break
    sleep 60
done
echo "$(date -u '+%F %T') phaseH: all done ($(for ((i = 0; i < n; i++)); do [ "${state[i]}" = failed ] && printf '%s ' ${names[i]}; done)failed)" >> $LOG
