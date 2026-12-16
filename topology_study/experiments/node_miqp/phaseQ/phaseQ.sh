#!/bin/bash
# Phase Q: the fourth freeze (VAL0) confirmed on test seeds 93-94, and the budget-matched random probing baseline on
# development seeds 81-86 (EXPERIMENTS.md, "Phase Q"; the user, 2026-12-16: "Proceed with B (VAL-0) as the final
# method ... Freeze the verified version, register the amendment and launch the formal confirmation experiments on
# seeds 93-94 ... The random probing comparison can run alongside confirmation without changing the frozen method or
# delaying the registered experiments"). Started on the user's yes in the coordinator's session.
# Two checkouts:
#   ~/Topo_Q   a worktree at $TAG_COMMIT, the commit tagged freeze-20261216 (VAL0): the confirmation.
#   ~/Topo_QR  a worktree at $R_COMMIT (branch exp/val0_random_20261216: the tag's commit plus probe_cert.RANDOM, off
#              by default, day_replay --random and its tests): the random days, under VAL0's day end.
# 1. The preflight: both checkouts at their commits and clean; the full pytest suite in both; the standalone's full
#    check (check_equivalence.py, 7 checks) at the tag's commit; XD's settings the third freeze's (~/Topo_M at its
#    tag); VAL0 = VAL less the day end's margin, VAL = XD less the end steps, and VAL0 the same in both checkouts; no
#    row under ~/runs holds a seed-93/94 case; the 24 test cases build as registered; the random baseline's inputs on
#    disk (phase O and P's VA/VAS starts and VAS's days, 16 + 32 + 48 cases). "PREFLIGHT PASSED" in the log.
# 2. The gates: the owner tags $TAG_COMMIT as freeze-20261216 and records the 93-94 amendment ($MARK) in EXPERIMENTS.md,
#    both at origin. The script waits at most 4 h (a python sleep keeps stop_when_done.sh from stopping the box).
# 3. The groups, in strict priority (phaseP.sh's scheduler; a group counts its declared workers for GRACE seconds,
#    then its busy processes; a chain counts its declared workers throughout; a failed group is started once more,
#    rows resume by case):
#    the confirmation: each set's 5 + 0 starts from 120 passive hours (XD+VAL0, one search) then the probing day from
#    each arm's own start (VAL0 first), in one chain that keeps its workers; 8 + 0 and 6 + 0 with SB, XD and VAL0 (one
#    search for XD and VAL0; the builders in the same rows); the wrong-cert check of every test file;
#    then the random baseline: 5 repetitions x 3 files of VA's 5 + 0 starts, the day under VAL0 with random orders
#    matched hour by hour to VAS's day's CNY (the proposed day on those starts), repetition by repetition; the
#    wrong-cert check of the random files.
# DRYRUN=1 prints the groups and exits.
TQ=/home/ubuntu/Topo_Q; TR=/home/ubuntu/Topo_QR; TM=/home/ubuntu/Topo_M
TAG=freeze-20261216; TAG_COMMIT=452c6be; R_COMMIT=8859faa; TM_COMMIT=7eed1a4
NOTES=exp/node_miqp_20261128; MARK="Registration amendment for test seeds 93-94, fourth freeze (recorded"
cd $TQ/topology_study || exit 1
export OMP_NUM_THREADS=1 MKL_NUM_THREADS=1 OPENBLAS_NUM_THREADS=1 PYTHONPATH=$TQ/topology_study
source ~/miniconda3/etc/profile.d/conda.sh; conda activate Topo311
SLOTS=62; GRACE=600
Q=/home/ubuntu/runs/Q; mkdir -p $Q
LOG=$Q/phaseQ.log
O=/home/ubuntu/runs/O; P=/home/ubuntu/runs/P
D=experiments/node_miqp/diagnostics
mc="python ptid/runs/main_cases.py"
dr="python -B $D/day_replay.py"
drr="cd $TR/topology_study && PYTHONPATH=$TR/topology_study python -B $D/day_replay.py"
budget="--limits mid --budget 12,2000,30000,20000"
tM="--loads edp --pool test --layouts M1,M2s,M2p,M0 --per-seed 2 --seeds 93,94 $budget"
tA="--loads edp --pool test --layouts A1,A2s2,A2p,N0 --per-seed 2 --seeds 93 $budget"
specM="cases:test:M1,M2s,M2p,M0:93,94:2:XD+VAL0"
specA="cases:test:A1,A2s2,A2p,N0:93:2:XD+VAL0"
# the random baseline's inputs: label, VA's 5 + 0 starts (VAS's own at 84-86: the same end steps for a new tree),
# VAS's 5 + 1 days on them (the plan: each order hour's CNY), the cases, the workers
RAND=("s81 $O/starts_o_VA_s81.jsonl $O/o_x5_VAS_s81.jsonl 16 8"
      "s8283 $O/starts_o_VA_s8283.jsonl $O/o_x5_VAS_s8283.jsonl 32 16"
      "s8486 $P/starts_p_VAS_s8486.jsonl $P/p_x5_VAS_s8486.jsonl 48 16")
REPS="1 2 3 4 5"

names=(); workers=(); deps=(); pats=(); cmds=()
add() { names+=("$1"); workers+=("$2"); deps+=("$3"); pats+=("$4"); cmds+=("$5"); }
multi() { multi[$((${#names[@]}-1))]=1; }
chain() {   # set spec workers: the starts (XD+VAL0) from 120 passive hours, then the day from each arm's start
    add q_$1_chain $3 "" "starts_q_.*_$1.jsonl|q_x5_.*_$1.jsonl" \
        "$dr starts $2 $Q/starts_q_{arm}_$1.jsonl $3 1 all --days 6 && $dr $Q/starts_q_VAL0_$1.jsonl $Q/q_x5_VAL0_$1.jsonl $3 1 all && $dr $Q/starts_q_XD_$1.jsonl $Q/q_x5_XD_$1.jsonl $3 1 all"
    multi
}
# ---- the confirmation (from ~/Topo_Q at the tag): the long chains first
chain M $specM 16
add q_M_8d 16 "" "$Q/q_M_8d.jsonl" "$mc run $tM --arms SB,XD,VAL0 --days 8 --out $Q/q_M_8d.jsonl --workers 16"
add q_M_6d 16 "" "$Q/q_M_6d.jsonl" "$mc run $tM --arms SB,XD,VAL0 --days 6 --out $Q/q_M_6d.jsonl --workers 16"
chain A $specA 8
add q_A_8d 4 "" "$Q/q_A_8d.jsonl" "$mc run $tA --arms SB,XD,VAL0 --days 8 --out $Q/q_A_8d.jsonl --workers 4"
add q_A_6d 4 "" "$Q/q_A_6d.jsonl" "$mc run $tA --arms SB,XD,VAL0 --days 6 --out $Q/q_A_6d.jsonl --workers 4"
tf=""
for s in M A; do for f in starts_q_VAL0_$s starts_q_XD_$s q_x5_VAL0_$s q_x5_XD_$s q_${s}_8d q_${s}_6d; do tf="$tf $Q/$f.jsonl"; done; done
add q_wrong_test 8 "q_M_chain q_M_8d q_M_6d q_A_chain q_A_8d q_A_6d" "wrong_cert_check.py $Q/starts_q_VAL0_M" \
    "python -B $D/wrong_cert_check.py$tf --workers 8"
multi
# ---- the random baseline (from ~/Topo_QR), repetition by repetition
rf=""; rg=""
for k in $REPS; do
    for x in "${RAND[@]}"; do
        set -- $x
        add q_rand_$1_r$k $5 "" "q_rand_$1_r$k.jsonl" "$drr $2 $Q/q_rand_$1_r$k.jsonl $5 1 all --arm VAL0 --random $3:$k"
        rf="$rf $Q/q_rand_$1_r$k.jsonl"; rg="$rg q_rand_$1_r$k"
    done
done
add q_wrong_rand 8 "$rg" "wrong_cert_check.py $Q/q_rand_s81_r1" "cd $TR/topology_study && PYTHONPATH=$TR/topology_study python -B $D/wrong_cert_check.py$rf --workers 8"
multi

n=${#names[@]}
if [ -n "$DRYRUN" ]; then
    for ((i = 0; i < n; i++)); do echo "${names[i]}|${workers[i]}|${deps[i]}|${pats[i]}|${cmds[i]}"; done
    exit 0
fi
say() { echo "$(date -u '+%F %T') $*" >> $LOG; }
if pgrep -f "python.*$Q/" > /dev/null; then echo "workers of phase Q still run" >&2; exit 1; fi
say "phaseQ.sh: the preflight starts"
# ---- the preflight
[ "$(git -C $TQ rev-parse --short=7 HEAD)" = $TAG_COMMIT ] && [ -z "$(git -C $TQ status --porcelain --untracked-files=no)" ] \
    || { say "STOP: ~/Topo_Q is not at $TAG_COMMIT or not clean"; exit 1; }
[ "$(git -C $TR rev-parse --short=7 HEAD)" = $R_COMMIT ] && [ -z "$(git -C $TR status --porcelain --untracked-files=no)" ] \
    || { say "STOP: ~/Topo_QR is not at $R_COMMIT or not clean"; exit 1; }
[ "$(git -C $TM rev-parse --short=7 HEAD)" = $TM_COMMIT ] || { say "STOP: ~/Topo_M is not at $TM_COMMIT"; exit 1; }
PYTHONDONTWRITEBYTECODE=1 python -m pytest -q -p no:cacheprovider ptid/tests > $Q/pytest_Q.log 2>&1 \
    || { say "STOP: pytest fails in ~/Topo_Q (log $Q/pytest_Q.log)"; exit 1; }
(cd $TR/topology_study && PYTHONPATH=$TR/topology_study PYTHONDONTWRITEBYTECODE=1 python -m pytest -q -p no:cacheprovider \
    ptid/tests > $Q/pytest_QR.log 2>&1) || { say "STOP: pytest fails in ~/Topo_QR (log $Q/pytest_QR.log)"; exit 1; }
say "pytest ~/Topo_Q (the tag's commit): $(tail -n 1 $Q/pytest_Q.log); ~/Topo_QR: $(tail -n 1 $Q/pytest_QR.log)"
(cd $TQ/topology_study/standalone && PYTHONPATH= PYTHONDONTWRITEBYTECODE=1 python -B check_equivalence.py \
    > $Q/check_equivalence_Q.log 2>&1) || { say "STOP: the standalone's check fails at the tag's commit ($Q/check_equivalence_Q.log)"; exit 1; }
say "standalone check: $(tail -n 1 $Q/check_equivalence_Q.log)"
used=$(grep -rlE 'main_edp_test_[A-Za-z0-9]+_[0-9]+_n[0-9]+_s9[34]' /home/ubuntu/runs --include='*.jsonl' 2>/dev/null | head -3)
[ -z "$used" ] || { say "STOP: seed-93/94 test rows exist already: $used"; exit 1; }
python -c "
from ptid.runs import main_cases as m
tree = lambda c: tuple(sorted(map(tuple, c.truth()[0])))
key = lambda c: (tree(c), tuple(getattr(c, 'profiles', ())))
M = [m.make_main(l, s, d, 'test') for l in ('M1', 'M2s', 'M2p', 'M0') for s in (93, 94) for d in range(2)]
A = [m.make_main(l, 93, d, 'test') for l in ('A1', 'A2s2', 'A2p', 'N0') for d in range(2)]
E7 = [m.make_main(l, s, d, 'test') for l in ('M1', 'M2s', 'M2p', 'M0') for s in (91, 92) for d in range(2)]
assert len({c.name for c in M + A}) == 24
assert len({tree(c) for c in M + A}) == 4, 'not four topologies'
assert len({key(c) for c in M}) == 16, 'not 16 distinct M cases'
assert {key(c) for c in A} <= {key(c) for c in M}, 'an A case is not an M twin'
assert not {key(c) for c in M} & {key(c) for c in E7}, 'a seed-93/94 case equals an E7 case'
print('the 24 test cases build: 4 topologies, 16 distinct M cases, 8 A twins, none an E7 case')" >> $LOG 2>&1 \
    || { say "STOP: the 24 test cases do not build as registered"; exit 1; }
# XD here = XD at the third freeze's tag, but root_gamma (0.5 = the tag's fixed price) and the phase O/P settings, which
# must be True for XD (the tag's code path)
xd='from dataclasses import asdict; from ptid.runs import main_cases as m
d = asdict(m.arm_settings(m.limits("mid"))["XD"])
for k in ("root_gamma", "root_swap", "end_prune", "prev_root_swap", "prev_prune", "prev_margin"): d.pop(k, None)
print(sorted(d.items()))'
(cd $TM/topology_study && PYTHONPATH=$TM/topology_study python -c "$xd") > $Q/xd_settings_tag.txt && python -c "$xd" \
    > $Q/xd_settings_Q.txt && cmp -s $Q/xd_settings_tag.txt $Q/xd_settings_Q.txt \
    || { say "STOP: XD's settings differ from the third freeze's ($Q/xd_settings_*.txt)"; exit 1; }
val0='from dataclasses import asdict, replace
from ptid.runs import main_cases as m
a = m.arm_settings(m.limits("mid"))
x, v = a["XD"], a["VAL0"]
assert x.root_swap and x.end_prune and x.prev_root_swap and x.prev_prune and x.prev_margin and not x.decided_step
assert a["VAL"] == replace(x, root_swap=False, end_prune=False, prev_root_swap=False, prev_prune=False)
assert v == replace(a["VAL"], prev_margin=False)
print(sorted(asdict(v).items()))'
python -c "$val0" > $Q/val0_settings_Q.txt && (cd $TR/topology_study && PYTHONPATH=$TR/topology_study python -c "$val0") \
    > $Q/val0_settings_QR.txt && cmp -s $Q/val0_settings_Q.txt $Q/val0_settings_QR.txt \
    || { say "STOP: VAL0 is wrong or differs between ~/Topo_Q and ~/Topo_QR ($Q/val0_settings_*.txt)"; exit 1; }
(cd $TR/topology_study && PYTHONPATH=$TR/topology_study python -c "
from ptid.runs import probe_cert as P
assert P.RANDOM is None") || { say "STOP: probe_cert.RANDOM is not off by default in ~/Topo_QR"; exit 1; }
for x in "${RAND[@]}"; do
    set -- $x
    for f in $2 $3; do
        [ "$(wc -l < $f 2>/dev/null)" = "$4" ] || { say "STOP: the random baseline's input $f is not $4 rows"; exit 1; }
    done
done
say "PREFLIGHT PASSED"
# ---- the gates: the tag on $TAG_COMMIT and the amendment, both at origin (fetching into ~/Topo moves no checkout)
gates() {
    git -C ~/Topo fetch -q origin "+refs/tags/$TAG:refs/tags/$TAG" 2>/dev/null
    git -C ~/Topo fetch -q origin "+refs/heads/$NOTES:refs/remotes/origin/$NOTES" 2>/dev/null
    [ "$(git -C ~/Topo rev-parse --short=7 "$TAG^{commit}" 2>/dev/null)" = $TAG_COMMIT ] && \
        git -C ~/Topo show "origin/$NOTES:topology_study/experiments/node_miqp/EXPERIMENTS.md" 2>/dev/null | grep -qF "$MARK"
}
say "waiting for the tag $TAG on $TAG_COMMIT and the 93-94 amendment at origin (at most 4 h)"
t0=$(date +%s)
until gates; do
    [ $(($(date +%s) - t0)) -gt 14400 ] && { say "STOP: no tag or amendment within 4 h"; exit 1; }
    python -c "import time; time.sleep(60)"     # a python process stays alive, so stop_when_done.sh keeps the box
done
say "GATES PASSED: $TAG = $(git -C ~/Topo rev-parse --short=7 "$TAG^{commit}"), the amendment is at origin"

HZ=$(getconf CLK_TCK)
declare -a state started tries
declare -A prev now
for ((i = 0; i < n; i++)); do
    f=$Q/${names[i]}.log; tries[i]=0; started[i]=0
    if [ -f "$f" ] && tail -n 1 "$f" | grep -q '^exit 0'; then state[i]=done
    else state[i]=pending; [ -f "$f" ] && mv "$f" "$f.before_$(date +%s)"; fi
done
say "phaseQ.sh from ~/Topo_Q at $(git -C $TQ rev-parse --short HEAD) and ~/Topo_QR at $(git -C $TR rev-parse --short HEAD); $n groups, $SLOTS slots shared with every other busy python process"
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
say "phaseQ: all done ($(for ((i = 0; i < n; i++)); do [ "${state[i]}" = failed ] && printf '%s ' ${names[i]}; done)failed)"
