#!/bin/bash
# Phase O: can XD be simpler? (EXPERIMENTS.md, "Phase O"; the user, 2026-12-14: "Please hold the confirmation
# experiments for now and investigate whether XD can be simplified further. Keep seeds 93-94 untouched.") Started on
# the user's yes in the coordinator's session. XD stays frozen (freeze-20261213) as the reference; no seed-93/94 row.
# The arms (branch exp/xd_simplify_20261214 at $O_COMMIT): the user's R, P, A, B, C = VR, VP, VA, VB, VC; VWR (pass
# swaps and root swap off: the 2 x 2 x 2's last cell); VNR (re-selection and root swap off); XDW, XDN (phase N's,
# again); XDG (the labelled greedy baseline). V removes its steps where a new tree is finished; VL also where a probing
# day's end refines the previous leader. Arms that differ in end steps alone share one search per case (main_cases.one,
# day_replay's starts with arms joined by "+"): XD's search serves XD, VR, VP, VA; XDW's serves XDW, VB, VC, VWR; XDN's
# serves XDN, VNR.
#   O1  seed 81, 8 + 0 (main_cases run) and 5 + 0 (day_replay's starts from 120 passive hours): the four searches.
#   O2  seeds 82-83, 8 + 0 and 5 + 0: XD's search and XDG in every case; XDW's and XDN's only when pick1 (the screen on
#       seed 81, phaseO_pick.py) finds one of their variants promising.
#   O3  seeds 81-83: 6 + 0 for XD's search and XDG, and XDW's and XDN's when pick2 (the screen on seeds 81-83) finds
#       one of their variants promising; 5 + 1 (a probing day from each 5 + 0 start) for XD, XDG and pick2's variants
#       (at most 5 as V, at most 2 also as VL, replayed from V's starts with --arm VL).
#   Last, the wrong-cert check over every file.
#   (O1-O3 and the check ran 2026-12-14 with PART=all, the default, from ~/Topo_O at 49e9c13; done and copied.)
#   O4  PART=leader (2026-12-15, the user: "Test leader step first"; EXPERIMENTS.md, phase O's follow-up): VAS (VA with
#       the previous leader's prune off) at 5 + 1 on seeds 81-83 from VA's 5 + 0 starts (--arm VAS), and VA again from
#       the same starts at the same time (VA2: the same-load reference), then the wrong-cert check of those 4 files.
#       From a new worktree ~/Topo_O4 at $O_COMMIT, so ~/Topo_O stays as phase O's record; rows in ~/runs/O beside VA's
#       starts; log phaseO_leader.log.
# Conditional groups run their command only when the plan file holds their line; otherwise they print "skipped" and
# end at once. The scheduler is phaseN.sh's (strict priority; a group counts its declared workers for GRACE seconds,
# then its busy processes; a failed group is started once more, rows resume by case; every other busy python process
# counts too). DRYRUN=1 prints the groups and exits.
PART=${PART:-all}
case $PART in
    all) T=/home/ubuntu/Topo_O; O_COMMIT=49e9c13; LOGNAME_=phaseO.log ;;
    leader) T=/home/ubuntu/Topo_O4; O_COMMIT=857dd2f; LOGNAME_=phaseO_leader.log ;;
    *) echo "PART must be all or leader" >&2; exit 1 ;;
esac
TM=/home/ubuntu/Topo_M; TAG_COMMIT=7eed1a4
cd $T/topology_study || exit 1
export OMP_NUM_THREADS=1 MKL_NUM_THREADS=1 OPENBLAS_NUM_THREADS=1 PYTHONPATH=$T/topology_study
source ~/miniconda3/etc/profile.d/conda.sh; conda activate Topo311
SLOTS=62; GRACE=600
O=/home/ubuntu/runs/O; mkdir -p $O
LOG=$O/$LOGNAME_
D=experiments/node_miqp/diagnostics
mc="python ptid/runs/main_cases.py"
dr="python -B $D/day_replay.py"
pick="python -B experiments/node_miqp/phaseO/phaseO_pick.py"
L8=A1,A2s2,A2p,N0,M1,M2s,M2p,M0
budget="--limits mid --budget 12,2000,30000,20000"
dev="--loads edp --layouts $L8 --per-seed 2 $budget"
declare -A GA=([XD]=XD,VR,VP,VA [W]=XDW,VB,VC,VWR [N]=XDN,VNR [G]=XDG)
declare -A GS=([XD]="XD\+VR\+VP\+VA" [W]="XDW\+VB\+VC\+VWR" [N]="XDN\+VNR" [G]=XDG)   # the starts' arms (regex)

names=(); workers=(); deps=(); pats=(); cmds=()
add() { names+=("$1"); workers+=("$2"); deps+=("$3"); pats+=("$4"); cmds+=("$5"); }
multi() { multi[$((${#names[@]}-1))]=1; }
when() { echo "if grep -qx '$1' $2; then $3; else echo 'skipped by $(basename $2)'; fi"; }   # line plan command
seeds_of() { [ $1 = s81 ] && echo 81 || echo 82,83; }
grp8() {    # group label seeds-label days [condition plan]: main_cases run of the group's arms
    local g=$1 s=$2 d=$3 c="$mc run $dev --days $3 --seeds $(seeds_of $2) --arms ${GA[$1]} --out $O/o_${3}d_${1}_$2.jsonl --workers 16"
    [ -n "$4" ] && c=$(when "$4" "$5" "$c")
    add o_${d}d_${g}_$s 16 "$6" "$O/o_${d}d_${g}_$s.jsonl" "$c"
}
grp5() {    # group label seeds-label [condition plan deps]: day_replay's starts of the group's arms (5 + 0)
    local g=$1 s=$2 spec="cases:dev:$L8:$(seeds_of $2):2:${GA[$1]//,/+}" out="$O/starts_o_{arm}_$2.jsonl"
    [ $g = G ] && out="$O/starts_o_XDG_$2.jsonl"
    local c="$dr starts $spec $out 16 1 all --days 6"
    [ -n "$3" ] && c=$(when "$3" "$4" "$c")
    add o_x5_${g}_$s 16 "$5" "$D/day_replay.py starts cases:dev:$L8:$(seeds_of $2):2:${GS[$1]} " "$c"
}
day() {     # arm start-arm seeds-label [condition plan deps]: the probing day from each 5 + 0 start (5 + 1)
    local a=$1 st=$2 s=$3 c="$dr $O/starts_o_$2_$3.jsonl $O/o_x5_$1_$3.jsonl 16 1 all"
    [ $a != $st ] && c="$c --arm $a"
    [ -n "$4" ] && c=$(when "$4" "$5" "$c")
    add o_x5d_${a}_$s 16 "$6" "$O/o_x5_$1_$3.jsonl" "$c"
}
if [ $PART = all ]; then
o1=""; o2=""
# ---- O1: seed 81, 8 + 0 and 5 + 0, the four searches
for g in XD W N G; do grp8 $g s81 8; o1="$o1 o_8d_${g}_s81"; done
for g in XD W N G; do grp5 $g s81; o1="$o1 o_x5_${g}_s81"; done
# ---- O2: seeds 82-83, XD's search and XDG always; XDW's and XDN's on pick1
for g in XD G; do grp8 $g s8283 8; grp5 $g s8283; o2="$o2 o_8d_${g}_s8283 o_x5_${g}_s8283"; done
add o_pick1 1 "$o1" "phaseO_pick.py pick1" "$pick pick1 $O > $O/plan1.txt && cat $O/plan1.txt"
for g in W N; do
    grp8 $g s8283 8 "RUN|$g" $O/plan1.txt o_pick1; grp5 $g s8283 "RUN|$g" $O/plan1.txt o_pick1
    o2="$o2 o_8d_${g}_s8283 o_x5_${g}_s8283"
done
# ---- O3: 6 + 0 (XD's search and XDG always) and 5 + 1
add o_pick2 1 "$o1$o2" "phaseO_pick.py pick2" "$pick pick2 $O > $O/plan2.txt && cat $O/plan2.txt"
o3=""
for s in s81 s8283; do
    for g in XD G; do grp8 $g $s 6; o3="$o3 o_6d_${g}_$s"; done
    for g in W N; do grp8 $g $s 6 "RUN|6d|$g" $O/plan2.txt o_pick2; o3="$o3 o_6d_${g}_$s"; done
done
for s in s81 s8283; do
    day XD XD $s "" "" o_x5_XD_$s; day XDG XDG $s "" "" o_x5_G_$s; o3="$o3 o_x5d_XD_$s o_x5d_XDG_$s"
    for v in VR VP VA VB VC VWR VNR; do
        day $v $v $s "RUN|x5|$v" $O/plan2.txt o_pick2; day ${v}L $v $s "RUN|x5|${v}L" $O/plan2.txt o_pick2
        o3="$o3 o_x5d_${v}_$s o_x5d_${v}L_$s"
    done
done
# ---- the wrong-cert check over every file (the full measure: every false cabinet line)
add o_wrong 16 "$o1$o2$o3" "wrong_cert_check.py $O/" \
    "python -B $D/wrong_cert_check.py \$(ls $O/o_8d_*.jsonl $O/o_6d_*.jsonl $O/starts_o_*.jsonl $O/o_x5_*.jsonl 2>/dev/null | grep -v failed) --workers 16"
multi
fi
if [ $PART = leader ]; then
# ---- O4: the leader's prune. VAS and VA2 (VA again) from VA's starts, the same cases at the same time; 22 + 22
# workers for seeds 82-83 (32 days each), 9 + 9 for seed 81 (16 days each): 62 slots, longest days first in each
lead() {    # label arm seeds-label workers: the probing day from each of VA's 5 + 0 starts (5 + 1), rows o_x5_LABEL
    local c="$dr $O/starts_o_VA_$3.jsonl $O/o_x5_$1_$3.jsonl $4 1 all"
    [ $2 != VA ] && c="$c --arm $2"
    add o_x5d_$1_$3 $4 "" "$O/o_x5_$1_$3.jsonl" "$c"
}
lead VAS VAS s8283 22; lead VA2 VA s8283 22; lead VAS VAS s81 9; lead VA2 VA s81 9
for s in s8283 s81; do      # the wrong-cert check of each new file (every false cabinet line), after its day group
    for a in VAS VA2; do
        add wrong_o_x5_${a}_$s 8 "o_x5d_${a}_$s" "wrong_cert_check.py $O/o_x5_${a}_$s.jsonl" \
            "python -B $D/wrong_cert_check.py $O/o_x5_${a}_$s.jsonl --workers 8"
    done
done
fi

n=${#names[@]}
if [ -n "$DRYRUN" ]; then
    for ((i = 0; i < n; i++)); do echo "${names[i]}|${workers[i]}|${deps[i]}|${pats[i]}|${cmds[i]}"; done
    exit 0
fi
say() { echo "$(date -u '+%F %T') $*" >> $LOG; }
if pgrep -f "^python.*$O/" > /dev/null; then echo "workers of phase O still run" >&2; exit 1; fi
SUF=O; [ $PART = leader ] && SUF=O4      # PART=leader writes its own preflight files (phase O's stay as they are)
say "phaseO.sh (PART=$PART): the preflight starts"
# ---- the preflight
[ "$(git -C $T rev-parse --short=7 HEAD)" = $O_COMMIT ] && [ -z "$(git -C $T status --porcelain --untracked-files=no)" ] \
    || { say "STOP: $T is not at $O_COMMIT or not clean"; exit 1; }
[ "$(git -C $TM rev-parse --short=7 HEAD)" = $TAG_COMMIT ] || { say "STOP: ~/Topo_M is not at $TAG_COMMIT"; exit 1; }
PYTHONDONTWRITEBYTECODE=1 python -m pytest -q -p no:cacheprovider ptid/tests > $O/pytest_$SUF.log 2>&1 \
    || { say "STOP: pytest fails in $T (log $O/pytest_$SUF.log)"; exit 1; }
say "pytest $T: $(tail -n 1 $O/pytest_$SUF.log)"
used=$(grep -rlE 'main_edp_test_[A-Za-z0-9]+_[0-9]+_n[0-9]+_s9[34]' /home/ubuntu/runs --include='*.jsonl' 2>/dev/null | head -3)
[ -z "$used" ] || { say "STOP: seed-93/94 test rows exist: $used"; exit 1; }
# XD here = XD at the tag (freeze-20261213): the same settings but root_gamma (phase N's setting, 0.5 = the tag's fixed
# price) and the four phase O settings, which must be True (the tag's code path)
xd='from dataclasses import asdict; from ptid.runs import main_cases as m
d = asdict(m.arm_settings(m.limits("mid"))["XD"])
for k in ("root_gamma", "root_swap", "end_prune", "prev_root_swap", "prev_prune"): d.pop(k, None)
print(sorted(d.items()))'
tagf=$O/xd_settings_tag.txt; [ $PART = leader ] && tagf=$O/xd_settings_tag_O4.txt
(cd $TM/topology_study && PYTHONPATH=$TM/topology_study python -c "$xd") > $tagf && python -c "$xd" \
    > $O/xd_settings_$SUF.txt && cmp -s $tagf $O/xd_settings_$SUF.txt \
    || { say "STOP: XD's settings differ from the tag's ($O/xd_settings_*.txt)"; exit 1; }
python -c "
from ptid.runs import main_cases as m
a = m.arm_settings(m.limits('mid'))
x = a['XD']
assert x.root_swap and x.end_prune and x.prev_root_swap and x.prev_prune and x.root_gamma == .5 and not x.decided_step
assert not a['VR'].root_swap and a['VR'].prev_root_swap and not a['VRL'].prev_root_swap
assert not a['VC'].node_swap and not a['VC'].root_swap and not a['VC'].end_prune and a['VC'].select
assert not a['VNR'].select and not a['VNR'].root_swap and a['XDG'].wide_node_greedy" \
    || { say "STOP: the phase O arms are wrong in $T"; exit 1; }
if [ $PART = leader ]; then     # VAS = VA less the leader's prune; VA's starts all there (16 and 32 cases)
    python -c "
from dataclasses import replace
from ptid.runs import main_cases as m
a = m.arm_settings(m.limits('mid'))
assert a['VAS'] == replace(a['VA'], prev_prune=False) and a['VAS'].prev_root_swap and not a['VA'].root_swap" \
        || { say "STOP: the arm VAS is wrong in $T"; exit 1; }
    [ "$(wc -l < $O/starts_o_VA_s81.jsonl)" = 16 ] && [ "$(wc -l < $O/starts_o_VA_s8283.jsonl)" = 32 ] \
        || { say "STOP: VA's starts are not all in $O"; exit 1; }
fi
say "PREFLIGHT PASSED"

HZ=$(getconf CLK_TCK)
declare -a state started tries
declare -A prev now
for ((i = 0; i < n; i++)); do
    f=$O/${names[i]}.log; tries[i]=0; started[i]=0
    if [ -f "$f" ] && tail -n 1 "$f" | grep -q '^exit 0'; then state[i]=done
    else state[i]=pending; [ -f "$f" ] && mv "$f" "$f.before_$(date +%s)"; fi
done
say "phaseO.sh (PART=$PART) from $T at $(git -C $T rev-parse --short HEAD); $n groups, $SLOTS slots shared with every other busy python process"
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
say "phaseO: all done (PART=$PART; $(for ((i = 0; i < n; i++)); do [ "${state[i]}" = failed ] && printf '%s ' ${names[i]}; done)failed)"
