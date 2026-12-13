#!/bin/bash
# Phase N: the third freeze, XD (EXPERIMENTS.md section 6, "Phase N"; the user, 2026-12-13: "Plan XD freeze", then
# "Yes, approve plan"). Starts only after the tag (the user's "Yes, tag it", on 7eed1a4), after the registration
# amendment for test seeds 93-94 is recorded, and on the user's yes in the coordinator's session.
#   stage 1  the confirmation on test seeds 93-94 (E7's 24 cases on the new seeds: M1, M2s, M2p, M0 on 93 and 94,
#            A1, A2s2, A2p, N0 on 93; 2 draws): XD with SB and the builders at 8 + 0 and 6 + 0, and the 5 + 1 rung
#            (starts from 120 passive hours, then the day); X240 on the same cases and points; the wrong-cert check
#   stage 2  the development rows the tables lack for XD (seeds 81-83): 5 + 0 and 7 + 0, the rungs 4 + 1, 6 + 1 and
#            7 + 1; Table IV's arms XDG, XD1, XDN, XDW, XDE at 8 + 0 (from ~/Topo_NA: the tag plus only those arm
#            lines); the cables at 0.5 and 2 times (SB and XD, seed 81); the wrong-cert check
# The tag's groups run from ~/Topo_M (a worktree at 7eed1a4, clean, phase M's checkout: never moved, only read).
# Before any group: both checkouts at their commits and clean; pytest passes in both (the full suite at the tag,
# the arm tests on the branch); no row anywhere under ~/runs holds a seed-93 or
# seed-94 test case (never used); the 24 test cases build: 16 distinct M cases, none equal to an E7 case (the 8 A
# cases are the seed-93 M cases' twins, the same trees and loads).
# Slots: phaseJ.sh's scheduler (strict priority; a group counts its declared workers for GRACE seconds, then its busy
# processes; a failed group is started once more, rows resume by case; every other busy python process counts too).
# DRYRUN=1 prints the groups and exits.
T=/home/ubuntu/Topo_M; TA=/home/ubuntu/Topo_NA
TAG_COMMIT=7eed1a4; ABL_COMMIT=f5e8379
cd $T/topology_study || exit 1
export OMP_NUM_THREADS=1 MKL_NUM_THREADS=1 OPENBLAS_NUM_THREADS=1 PYTHONPATH=$T/topology_study
source ~/miniconda3/etc/profile.d/conda.sh; conda activate Topo311
SLOTS=62; GRACE=600
N=/home/ubuntu/runs/N; mkdir -p $N
LOG=$N/phaseN.log
D=experiments/node_miqp/diagnostics
mc="python ptid/runs/main_cases.py"
mca="cd $TA/topology_study && PYTHONPATH=$TA/topology_study python ptid/runs/main_cases.py"
dr="python -B $D/day_replay.py"
L8=A1,A2s2,A2p,N0,M1,M2s,M2p,M0
budget="--limits mid --budget 12,2000,30000,20000"
tM="--loads edp --pool test --layouts M1,M2s,M2p,M0 --per-seed 2 --seeds 93,94 $budget"
tA="--loads edp --pool test --layouts A1,A2s2,A2p,N0 --per-seed 2 --seeds 93 $budget"
dev="--loads edp --layouts $L8 --per-seed 2 $budget"

names=(); workers=(); deps=(); pats=(); cmds=()
add() { names+=("$1"); workers+=("$2"); deps+=("$3"); pats+=("$4"); cmds+=("$5"); }
multi() { multi[$((${#names[@]}-1))]=1; }
rung() {    # name workers spec days: the starts from 24 x passive hours, then the day from each start
    add $1 $2 "" "$N/starts_$1.jsonl" "$dr starts $3 $N/starts_$1.jsonl $2 1 all --days $4 && $dr $N/starts_$1.jsonl $N/$1.jsonl $2 1 all"
}

# ---- stage 1: the confirmation on test seeds 93-94 (the amendment is recorded first)
rung n_M_x5_XD 16 cases:test:M1,M2s,M2p,M0:93,94:2:XD 6
rung n_M_x5_X240 16 cases:test:M1,M2s,M2p,M0:93,94:2:X240 6
rung n_A_x5_XD 8 cases:test:A1,A2s2,A2p,N0:93:2:XD 6
rung n_A_x5_X240 8 cases:test:A1,A2s2,A2p,N0:93:2:X240 6
for d in 8 6; do
    add n_M_${d}d_XD 8 "" "$N/n_M_${d}d_XD.jsonl" "$mc run $tM --arms SB,XD --days $d --out $N/n_M_${d}d_XD.jsonl --workers 8"
    add n_A_${d}d_XD 4 "" "$N/n_A_${d}d_XD.jsonl" "$mc run $tA --arms SB,XD --days $d --out $N/n_A_${d}d_XD.jsonl --workers 4"
    add n_M_${d}d_X240 8 "" "$N/n_M_${d}d_X240.jsonl" "$mc run $tM --arms X240 --days $d --out $N/n_M_${d}d_X240.jsonl --workers 8"
    add n_A_${d}d_X240 4 "" "$N/n_A_${d}d_X240.jsonl" "$mc run $tA --arms X240 --days $d --out $N/n_A_${d}d_X240.jsonl --workers 4"
done
s1=""; s1f=""
for x in n_M_x5_XD n_M_x5_X240 n_A_x5_XD n_A_x5_X240 n_M_8d_XD n_A_8d_XD n_M_8d_X240 n_A_8d_X240 n_M_6d_XD n_A_6d_XD n_M_6d_X240 n_A_6d_X240; do
    s1="$s1 $x"; s1f="$s1f $N/$x.jsonl"
done
add n_wrong_test 8 "$s1" "wrong_cert_check.py $N/n_M_x5_XD" "python -B $D/wrong_cert_check.py$s1f --workers 8"
multi

# ---- stage 2: development rows for the tables (seeds 81-83)
for s in 81 82 83; do rung xd_x7_s$s 8 cases:dev:$L8:$s:2:XD 8; done
for s in 81 82 83; do rung xd_x6_s$s 8 cases:dev:$L8:$s:2:XD 7; done
for s in 81 82 83; do rung xd_x4_s$s 8 cases:dev:$L8:$s:2:XD 5; done
for s in 81 82 83; do
    add xd_7d_s$s 6 "" "$N/xd_7d_s$s.jsonl" "$mc run $dev --arms XD --seeds $s --days 7 --out $N/xd_7d_s$s.jsonl --workers 6"
    add xd_5d_s$s 6 "" "$N/xd_5d_s$s.jsonl" "$mc run $dev --arms XD --seeds $s --days 5 --out $N/xd_5d_s$s.jsonl --workers 6"
done
for a in XDG XD1 XDN XDW XDE; do
    add e2_$a 8 "" "$N/e2_$a.jsonl" "$mca run $dev --days 8 --seeds 81,82,83 --arms $a --out $N/e2_$a.jsonl --workers 8"
done
add e6_cable05_XD 8 "" "$N/e6_cable05_XD.jsonl" "$mc run $dev --days 8 --seeds 81 --arms SB,XD --cable-scale 0.5 --out $N/e6_cable05_XD.jsonl --workers 8"
add e6_cable2_XD 8 "" "$N/e6_cable2_XD.jsonl" "$mc run $dev --days 8 --seeds 81 --arms SB,XD --cable-scale 2 --out $N/e6_cable2_XD.jsonl --workers 8"
s2=""; s2f=""
for x in xd_x7_s81 xd_x7_s82 xd_x7_s83 xd_x6_s81 xd_x6_s82 xd_x6_s83 xd_x4_s81 xd_x4_s82 xd_x4_s83 \
         xd_7d_s81 xd_7d_s82 xd_7d_s83 xd_5d_s81 xd_5d_s82 xd_5d_s83 e2_XDG e2_XD1 e2_XDN e2_XDW e2_XDE \
         e6_cable05_XD e6_cable2_XD; do
    s2="$s2 $x"; s2f="$s2f $N/$x.jsonl"
done
add n_wrong_dev 8 "$s2" "wrong_cert_check.py $N/xd_x7_s81" "python -B $D/wrong_cert_check.py$s2f --workers 8"
multi

n=${#names[@]}
if [ -n "$DRYRUN" ]; then
    for ((i = 0; i < n; i++)); do echo "${names[i]}|${workers[i]}|${deps[i]}|${pats[i]}|${cmds[i]}"; done
    exit 0
fi
say() { echo "$(date -u '+%F %T') $*" >> $LOG; }
# the checks before any group
[ "$(git -C $T rev-parse --short=7 HEAD)" = $TAG_COMMIT ] && [ -z "$(git -C $T status --porcelain --untracked-files=no)" ] \
    || { say "STOP: ~/Topo_M is not at $TAG_COMMIT or not clean"; exit 1; }
[ "$(git -C $TA rev-parse --short=7 HEAD)" = $ABL_COMMIT ] && [ -z "$(git -C $TA status --porcelain --untracked-files=no)" ] \
    || { say "STOP: ~/Topo_NA is not at $ABL_COMMIT or not clean"; exit 1; }
PYTHONDONTWRITEBYTECODE=1 python -m pytest -q -p no:cacheprovider ptid/tests > $N/pytest_tag.log 2>&1 \
    || { say "STOP: pytest fails in ~/Topo_M (log $N/pytest_tag.log)"; exit 1; }
(cd $TA/topology_study && PYTHONPATH=$TA/topology_study PYTHONDONTWRITEBYTECODE=1 python -m pytest -q -p no:cacheprovider \
    ptid/tests/test_xd_ablation_arms.py ptid/tests/test_ablation_arms.py > $N/pytest_abl.log 2>&1) \
    || { say "STOP: the arm tests fail in ~/Topo_NA (log $N/pytest_abl.log)"; exit 1; }
say "pytest: $(tail -n 1 $N/pytest_tag.log); arm tests: $(tail -n 1 $N/pytest_abl.log)"
used=$(grep -rlE 'main_edp_test_[A-Za-z0-9]+_[0-9]+_n[0-9]+_s9[34]' /home/ubuntu/runs --include='*.jsonl' 2>/dev/null | head -3)
[ -z "$used" ] || { say "STOP: seed-93/94 test rows exist already: $used"; exit 1; }
python -c "
from ptid.runs import main_cases as m
key = lambda c: repr(sorted(map(tuple, c.truth()[0]))) + repr(getattr(c, 'profiles', None))
M = [m.make_main(l, s, d, 'test') for l in ('M1', 'M2s', 'M2p', 'M0') for s in (93, 94) for d in range(2)]
A = [m.make_main(l, 93, d, 'test') for l in ('A1', 'A2s2', 'A2p', 'N0') for d in range(2)]    # E7's twins of M
E7 = [m.make_main(l, s, d, 'test') for l in ('M1', 'M2s', 'M2p', 'M0') for s in (91, 92) for d in range(2)]
names = {c.name for c in M + A}
assert len(names) == 24 and len({key(c) for c in M}) == 16, (len(names), len({key(c) for c in M}))
assert not {key(c) for c in M} & {key(c) for c in E7}, 'a seed-93/94 case equals an E7 case'
print(' '.join(sorted(names)))" >> $LOG 2>&1 || { say "STOP: the 24 test cases do not build as 24 new cases"; exit 1; }
python -c "
from ptid.runs import main_cases as m
a = m.arm_settings(m.limits('mid'))
assert a['XD'].decided_step is False and a['X240'].decided_step is True" || { say "STOP: arm XD or X240 wrong in ~/Topo_M"; exit 1; }
(cd $TA/topology_study && PYTHONPATH=$TA/topology_study python -c "
from ptid.runs import main_cases as m
a = m.arm_settings(m.limits('mid'))
assert all(a[x].decided_step is False for x in ('XDG', 'XD1', 'XDN', 'XDW', 'XDE'))") || { say "STOP: Table IV's arms missing in ~/Topo_NA"; exit 1; }
if pgrep -f "^python.*$N/" > /dev/null; then echo "workers of phase N still run" >&2; exit 1; fi

HZ=$(getconf CLK_TCK)
declare -a state started tries
declare -A prev now
for ((i = 0; i < n; i++)); do
    f=$N/${names[i]}.log; tries[i]=0; started[i]=0
    if [ -f "$f" ] && tail -n 1 "$f" | grep -q '^exit 0'; then state[i]=done
    else state[i]=pending; [ -f "$f" ] && mv "$f" "$f.before_$(date +%s)"; fi
done
say "phaseN.sh from ~/Topo_M at $(git -C $T rev-parse --short HEAD) ($(git -C $T describe --tags --exact-match 2>/dev/null)), ~/Topo_NA at $(git -C $TA rev-parse --short HEAD); $n groups, $SLOTS slots shared with every other busy python process"
t_prev=$(date +%s); t_prev0=$t_prev     # no start in the first 90 s: the others' CPU is measured over a full minute first
while :; do
    t_now=$(date +%s); dt=$((t_now - t_prev)); [ $dt -lt 1 ] && dt=1; t_prev=$t_now
    now=(); used=0; left=0
    declare -A mine=()
    for ((i = 0; i < n; i++)); do
        [ "${state[i]}" = running ] || continue
        f=$N/${names[i]}.log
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
    others=0                    # every other busy python process of the user counts against the same slots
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
            f=$N/${names[i]}.log
            ( eval "${cmds[i]}" > $f 2>&1; echo "exit $?" >> $f ) &
            state[i]=running; started[i]=$(date +%s); tries[i]=$((tries[i] + 1)); used=$((used + workers[i]))
            say "${names[i]} start, try ${tries[i]} (${workers[i]} workers, $used of $SLOTS busy, $others of them others)"
        fi
    done
    [ $left = 0 ] && break
    sleep 60
done
say "phaseN: all done ($(for ((i = 0; i < n; i++)); do [ "${state[i]}" = failed ] && printf '%s ' ${names[i]}; done)failed)"
