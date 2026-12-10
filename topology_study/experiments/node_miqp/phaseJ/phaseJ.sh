#!/bin/bash
# Phase J: the three studies that ran only on the 0.95 data, again on the main data at the second freeze (the user,
# 2026-12-10: "Yes, rerun them"). From ~/Topo4 at freeze-20261206 (clean; ~/Topo is never moved). Each group is phase
# B's command (~/runs/phaseB.sh) with --days 8, as phase H's d_8d rows, its baselines (same cases, days, noise, seeds):
#   E2   the ablations XD, XG, X1, XN, XW, XE, X0 on seeds 81-83 (48 cases each), against d_8d_s81-83's X240
#   E6   cables 0.5 and 2 times, SB and X240, seed 81 (16 cases each), against d_8d_s81
#   E3   XC (3600 s node MIQPs) on the 12 side-by-side cases (A2p, M2p, seeds 81-83), against d_8d's X240
#   then wrong_cert_check.py on every new row (every arm with a certificate)
# Slots: phaseH5.sh's scheduler (strict priority, a group counts its declared workers for GRACE seconds, then its busy
# processes; a failed group is started once more, rows resume by case), with one change: the machine is shared with
# E15 (~/runs/E15, never touched), so every other busy python process of the user counts against the SLOTS too. The
# time limits are wall-clock: the busy processes stay within the 64 vCPUs. DRYRUN=1 prints the groups and exits.
cd /home/ubuntu/Topo4/topology_study || exit 1
export OMP_NUM_THREADS=1 MKL_NUM_THREADS=1 OPENBLAS_NUM_THREADS=1 PYTHONPATH=/home/ubuntu/Topo4/topology_study
source ~/miniconda3/etc/profile.d/conda.sh; conda activate Topo311
SLOTS=62; GRACE=600
J=/home/ubuntu/runs/J; mkdir -p $J
LOG=$J/phaseJ.log
D=experiments/node_miqp/diagnostics
mc="python ptid/runs/main_cases.py"
L8=A1,A2s2,A2p,N0,M1,M2s,M2p,M0
budget="--limits mid --budget 12,2000,30000,20000"
common="--loads edp --layouts $L8 --per-seed 2 $budget --days 8"

names=(); workers=(); deps=(); pats=(); cmds=()
add() { names+=("$1"); workers+=("$2"); deps+=("$3"); pats+=("$4"); cmds+=("$5"); }
multi() { multi[$((${#names[@]}-1))]=1; }

# E2: one part off X240 at a time (phase B's order)
for a in XD XG X1 XN XW XE X0; do
    add e2_$a 8 "" "$J/e2_$a.jsonl" "$mc run $common --seeds 81,82,83 --arms $a --out $J/e2_$a.jsonl --workers 8"
done
# E6: the cabinet cables at 0.5 and 2 times their resistance
add e6_cable05 8 "" "$J/e6_cable05.jsonl" "$mc run $common --seeds 81 --arms SB,X240 --cable-scale 0.5 --out $J/e6_cable05.jsonl --workers 8"
add e6_cable2 8 "" "$J/e6_cable2.jsonl" "$mc run $common --seeds 81 --arms SB,X240 --cable-scale 2 --out $J/e6_cable2.jsonl --workers 8"
# E3's reference: XC on the 12 side-by-side cases
add e3_xc 12 "" "$J/e3_xc.jsonl" "$mc run --loads edp --layouts A2p,M2p --per-seed 2 $budget --days 8 --seeds 81,82,83 --arms XC --out $J/e3_xc.jsonl --workers 12"
# the wrong-certificate check on every new row
all=""; allf=""
for x in e2_XD e2_XG e2_X1 e2_XN e2_XW e2_XE e2_X0 e6_cable05 e6_cable2 e3_xc; do all="$all $x"; allf="$allf $J/$x.jsonl"; done
add j_wrong 8 "$all" "wrong_cert_check.py $J/e2_XD" "python -B $D/wrong_cert_check.py$allf --workers 8"
multi

n=${#names[@]}
if [ -n "$DRYRUN" ]; then
    for ((i = 0; i < n; i++)); do echo "${names[i]}|${workers[i]}|${deps[i]}|${pats[i]}|${cmds[i]}"; done
    exit 0
fi
if pgrep -f "^python.*$J/" > /dev/null; then echo "workers of phase J still run" >&2; exit 1; fi
HZ=$(getconf CLK_TCK)
declare -a state started tries
declare -A prev now
for ((i = 0; i < n; i++)); do
    f=$J/${names[i]}.log; tries[i]=0; started[i]=0
    if [ -f "$f" ] && tail -n 1 "$f" | grep -q '^exit 0'; then state[i]=done
    else state[i]=pending; [ -f "$f" ] && mv "$f" "$f.before_$(date +%s)"; fi
done
echo "$(date -u '+%F %T') phaseJ.sh from ~/Topo4 at $(git rev-parse --short HEAD) ($(git describe --tags --exact-match 2>/dev/null)), dirty: $(git status --porcelain --untracked-files=no | wc -l) files; $n groups, $SLOTS slots shared with every other busy python process" >> $LOG
t_prev=$(date +%s); t_prev0=$t_prev     # no start in the first 90 s: the others' CPU is measured over a full minute first
while :; do
    t_now=$(date +%s); dt=$((t_now - t_prev)); [ $dt -lt 1 ] && dt=1; t_prev=$t_now
    now=(); used=0; left=0
    declare -A mine=()
    for ((i = 0; i < n; i++)); do
        [ "${state[i]}" = running ] || continue
        f=$J/${names[i]}.log
        last=$(tail -n 1 "$f" 2>/dev/null)
        if grep -q '^exit' <<< "$last"; then
            if [ "$last" = "exit 0" ]; then state[i]=done
            elif [ ${tries[i]} -lt 2 ]; then state[i]=pending; mv "$f" "$f.try${tries[i]}"
            else state[i]=failed; fi
            echo "$(date -u '+%F %T') ${names[i]} end: $last (${state[i]})" >> $LOG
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
    # every other busy python process of the user (E15) counts against the same slots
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
            f=$J/${names[i]}.log
            ( eval "${cmds[i]}" > $f 2>&1; echo "exit $?" >> $f ) &
            state[i]=running; started[i]=$(date +%s); tries[i]=$((tries[i] + 1)); used=$((used + workers[i]))
            echo "$(date -u '+%F %T') ${names[i]} start, try ${tries[i]} (${workers[i]} workers, $used of $SLOTS busy, $others of them others)" >> $LOG
        fi
    done
    [ $left = 0 ] && break
    sleep 60
done
echo "$(date -u '+%F %T') phaseJ: all done ($(for ((i = 0; i < n; i++)); do [ "${state[i]}" = failed ] && printf '%s ' ${names[i]}; done)failed)" >> $LOG
