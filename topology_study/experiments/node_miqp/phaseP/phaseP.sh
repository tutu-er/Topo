#!/bin/bash
# Phase P: VAS, the fourth freeze's candidate (EXPERIMENTS.md, "Phase P"; the user, 2026-12-15: "Yes, go with VAS").
# Started on the user's yes in the coordinator's session. XD stays frozen (freeze-20261213) until a new tag; no
# seed-93/94 row. PART=dev (run 1; development seeds only, no tag), from ~/Topo_P = a worktree at $P_COMMIT (branch
# exp/xd_simplify_20261214: VAS and its ablation arms VASG, VAS1, VASN, VASP, VASB, each phase N's arm with VAS's end
# steps, so each shares phase N's arm's search and phase N's arm comes free in the same row):
#   P1  seeds 84-86 (48 cases a point): 8 + 0 and 6 + 0 with SB, XD and VAS (XD and VAS share one search per case; SB
#       and the builders in the same rows); 5 + 0 = day_replay's starts from 120 passive hours, XD+VAS (one search);
#       5 + 1 = the probing day from each arm's own start, VAS and XD.
#   P2  seeds 81-83 at 8 + 0: XD,VAS (VAS again: the noise floor against VA's phase O rows), XDG,VASG, XD1,VAS1,
#       XDN,VASN, XDP,VASP, SBD,VASB; VASP also at 6 + 0 and 5 + 0 (XDP+VASP starts), as XDP in phase N.
#   The day-end rules (2026-12-15, the user): leader_fixed.py weighs rules A-D, VAS and VAS-M on VAS's 5 + 1 days
#       (seeds 84-86), the same day data and candidates for every rule, with certificates where they differ.
#   The wrong-cert check of each new file (every false cabinet line), after its group.
# The confirmation on 93-94 is NOT here: it comes after the user's review, the tag and the amendment, as its own part.
# The scheduler is phaseO.sh's (strict priority; a group counts its declared workers for GRACE seconds, then its busy
# processes; a failed group is started once more, rows resume by case; every other busy python process counts too).
# The long chains go first (the starts, then their days). DRYRUN=1 prints the groups and exits.
PART=${PART:-dev}
case $PART in
    dev) T=/home/ubuntu/Topo_P; P_COMMIT=5adcc02; LOGNAME_=phaseP.log ;;
    *) echo "PART must be dev (the confirmation part comes after the tag)" >&2; exit 1 ;;
esac
TM=/home/ubuntu/Topo_M; TAG_COMMIT=7eed1a4
cd $T/topology_study || exit 1
export OMP_NUM_THREADS=1 MKL_NUM_THREADS=1 OPENBLAS_NUM_THREADS=1 PYTHONPATH=$T/topology_study
source ~/miniconda3/etc/profile.d/conda.sh; conda activate Topo311
SLOTS=62; GRACE=600
O=/home/ubuntu/runs/P; mkdir -p $O
LOG=$O/$LOGNAME_
D=experiments/node_miqp/diagnostics
mc="python ptid/runs/main_cases.py"
dr="python -B $D/day_replay.py"
L8=A1,A2s2,A2p,N0,M1,M2s,M2p,M0
budget="--limits mid --budget 12,2000,30000,20000"
dev="--loads edp --layouts $L8 --per-seed 2 $budget"
declare -A SEEDS=([s8183]=81,82,83 [s8486]=84,85,86)

names=(); workers=(); deps=(); pats=(); cmds=()
add() { names+=("$1"); workers+=("$2"); deps+=("$3"); pats+=("$4"); cmds+=("$5"); }
run() {     # label arms seeds-label days: main_cases run of the arms (arms that differ in end steps share a search)
    local out=$O/p_${4}d_$1_$3.jsonl
    add p_${4}d_$1_$3 16 "" "$out" "$mc run $dev --days $4 --seeds ${SEEDS[$3]} --arms $2 --out $out --workers 16"
}
starts() {  # arms(+) seeds-label: day_replay's starts (5 + 0) from 120 passive hours, one search for the arms
    local spec="cases:dev:$L8:${SEEDS[$2]}:2:$1"
    add p_x5_${1//+/_}_$2 16 "" "$D/day_replay.py starts ${spec//+/\\+} " \
        "$dr starts $spec $O/starts_p_{arm}_$2.jsonl 16 1 all --days 6"
}
day() {     # arm seeds-label dep: the probing day from each of the arm's own 5 + 0 starts (5 + 1)
    add p_x5d_$1_$2 16 "$3" "$O/p_x5_$1_$2.jsonl" "$dr $O/starts_p_$1_$2.jsonl $O/p_x5_$1_$2.jsonl 16 1 all"
}
wrong() {   # file dep: the wrong-cert check of one new file (every false cabinet line)
    local b=$(basename $1 .jsonl)
    add wrong_$b 8 "$2" "wrong_cert_check.py $1" "python -B $D/wrong_cert_check.py $1 --workers 8"
}
if [ $PART = dev ]; then
# ---- the long chains first: the 5 + 0 starts (P1, then VASP's), then VAS1 (about twice XD's time)
starts XD+VAS s8486; starts XDP+VASP s8183
run 1 XD1,VAS1 s8183 8
# ---- P1: seeds 84-86 at 8 + 0 and 6 + 0
run dev SB,XD,VAS s8486 8; run dev SB,XD,VAS s8486 6
# ---- P2: the ablation at 8 + 0 on seeds 81-83, then VASP at 6 + 0
for g in "V XD,VAS" "G XDG,VASG" "N XDN,VASN" "P XDP,VASP" "B SBD,VASB"; do set -- $g; run $1 $2 s8183 8; done
run P XDP,VASP s8183 6
# ---- P1: 5 + 1, each arm's probing day from its own start
day VAS s8486 p_x5_XD_VAS_s8486; day XD s8486 p_x5_XD_VAS_s8486
# ---- the day-end rules on VAS's 5 + 1 days (fixed data; certificates of every candidate where the rules differ)
add p_rules_s8486 16 p_x5d_VAS_s8486 "leader_fixed.py $O/rules_s8486.json" \
    "python -B $D/leader_fixed.py $O/rules_s8486.json $O/p_x5_VAS_s8486.jsonl --certs --workers 16 --rows-out $O --tag s8486"
# ---- the wrong-cert checks, each after its group
for a in XD VAS; do wrong $O/starts_p_${a}_s8486.jsonl p_x5_XD_VAS_s8486; wrong $O/p_x5_${a}_s8486.jsonl p_x5d_${a}_s8486; done
for a in XDP VASP; do wrong $O/starts_p_${a}_s8183.jsonl p_x5_XDP_VASP_s8183; done
for g in 8d_dev_s8486 6d_dev_s8486 8d_V_s8183 8d_G_s8183 8d_1_s8183 8d_N_s8183 8d_P_s8183 8d_B_s8183 6d_P_s8183; do
    wrong $O/p_$g.jsonl p_$g
done
fi

n=${#names[@]}
if [ -n "$DRYRUN" ]; then
    for ((i = 0; i < n; i++)); do echo "${names[i]}|${workers[i]}|${deps[i]}|${pats[i]}|${cmds[i]}"; done
    exit 0
fi
say() { echo "$(date -u '+%F %T') $*" >> $LOG; }
if pgrep -f "^python.*$O/" > /dev/null; then echo "workers of phase P still run" >&2; exit 1; fi
say "phaseP.sh (PART=$PART): the preflight starts"
# ---- the preflight
[ "$(git -C $T rev-parse --short=7 HEAD)" = $P_COMMIT ] && [ -z "$(git -C $T status --porcelain --untracked-files=no)" ] \
    || { say "STOP: $T is not at $P_COMMIT or not clean"; exit 1; }
[ "$(git -C $TM rev-parse --short=7 HEAD)" = $TAG_COMMIT ] || { say "STOP: ~/Topo_M is not at $TAG_COMMIT"; exit 1; }
PYTHONDONTWRITEBYTECODE=1 python -m pytest -q -p no:cacheprovider ptid/tests > $O/pytest_P.log 2>&1 \
    || { say "STOP: pytest fails in $T (log $O/pytest_P.log)"; exit 1; }
say "pytest $T: $(tail -n 1 $O/pytest_P.log)"
used=$(grep -rlE 'main_edp_test_[A-Za-z0-9]+_[0-9]+_n[0-9]+_s9[34]' /home/ubuntu/runs --include='*.jsonl' 2>/dev/null | head -3)
[ -z "$used" ] || { say "STOP: seed-93/94 test rows exist: $used"; exit 1; }
# XD here = XD at the tag (freeze-20261213): the same settings but root_gamma (phase N's setting, 0.5 = the tag's fixed
# price) and the four phase O settings, which must be True (the tag's code path)
xd='from dataclasses import asdict; from ptid.runs import main_cases as m
d = asdict(m.arm_settings(m.limits("mid"))["XD"])
for k in ("root_gamma", "root_swap", "end_prune", "prev_root_swap", "prev_prune"): d.pop(k, None)
print(sorted(d.items()))'
(cd $TM/topology_study && PYTHONPATH=$TM/topology_study python -c "$xd") > $O/xd_settings_tag.txt && python -c "$xd" \
    > $O/xd_settings_P.txt && cmp -s $O/xd_settings_tag.txt $O/xd_settings_P.txt \
    || { say "STOP: XD's settings differ from the tag's ($O/xd_settings_*.txt)"; exit 1; }
python -c "
from dataclasses import replace
from ptid.runs import main_cases as m
a = m.arm_settings(m.limits('mid'))
x, v = a['XD'], a['VAS']
assert x.root_swap and x.end_prune and x.prev_root_swap and x.prev_prune and x.root_gamma == .5 and not x.decided_step
assert v == replace(x, root_swap=False, end_prune=False, prev_prune=False) and v == replace(a['VA'], prev_prune=False)
end = dict(root_swap=False, end_prune=False, prev_prune=False)
for n, b in (('VASG', 'XDG'), ('VAS1', 'XD1'), ('VASN', 'XDN'), ('VASP', 'XDP'), ('VASB', 'SBD')):
    assert a[n] == replace(a[b], **end), n
assert a['VASG'].wide_node_greedy and a['VAS1'].first_votes == 1 and not a['VASN'].select
assert a['VASP'].node_gamma == a['VASP'].root_gamma == 0 and not a['VASB'].wide_node_miqp" \
    || { say "STOP: the phase P arms are wrong in $T"; exit 1; }
say "PREFLIGHT PASSED"

HZ=$(getconf CLK_TCK)
declare -a state started tries
declare -A prev now
for ((i = 0; i < n; i++)); do
    f=$O/${names[i]}.log; tries[i]=0; started[i]=0
    if [ -f "$f" ] && tail -n 1 "$f" | grep -q '^exit 0'; then state[i]=done
    else state[i]=pending; [ -f "$f" ] && mv "$f" "$f.before_$(date +%s)"; fi
done
say "phaseP.sh (PART=$PART) from $T at $(git -C $T rev-parse --short HEAD); $n groups, $SLOTS slots shared with every other busy python process"
t_prev=$(date +%s); t_prev0=$t_prev
while :; do
    t_now=$(date +%s); dt=$((t_now - t_prev)); [ $dt -lt 1 ] && dt=1; t_prev=$t_now
    now=(); used=0; left=0
    declare -A mine=()
    for ((i = 0; i < n; i++)); do
        [ "${state[i]}" = running ] || continue
        f=$O/${names[i]}.log
        last=$(tail -n 1 "$f" 2>/dev/null)
        if grep -q '^exit' <<< "$last"; then
            if [ "$last" = "exit 0" ]; then state[i]=done
            elif [ ${tries[i]} -lt 2 ]; then state[i]=pending; mv "$f" "$f.try${tries[i]}"
            else state[i]=failed; fi
            say "${names[i]} end: $last (${state[i]})$(grep -q '^skipped by' $f 2>/dev/null && echo ', skipped')"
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
            f=$O/${names[i]}.log
            ( eval "${cmds[i]}" > $f 2>&1; echo "exit $?" >> $f ) &
            state[i]=running; started[i]=$(date +%s); tries[i]=$((tries[i] + 1)); used=$((used + workers[i]))
            say "${names[i]} start, try ${tries[i]} (${workers[i]} workers, $used of $SLOTS busy, $others of them others)"
        fi
    done
    [ $left = 0 ] && break
    sleep 60
done
say "phaseP: all done (PART=$PART; $(for ((i = 0; i < n; i++)); do [ "${state[i]}" = failed ] && printf '%s ' ${names[i]}; done)failed)"
