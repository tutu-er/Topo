#!/bin/bash
# P1 PASSIVE BTX: the builder tolerance grid extended (EXPERIMENTS.md, "Builder tolerance grid extended", 2026-12-19
# 07:09 UTC, recorded before any row; a disclosed deviation from the registered grid; the user: "Yes, extend it").
# The P1 tune (phaseP1passive.sh PART=tune, ~/runs/P1/passive/tune, commit 9bdb0ab, ended 06:37 UTC every chain exit 0)
# chose by the registered criterion rnj 0.24 / 0.32 / 0.32 and rg 0.32 / 0.24 / 0.24 at 8 / 6 / 5 days: rnj at 6 and 5
# days and rg at 8 took the grid's top value 0.32, rnj's accuracy still rising there. The grid builder_tol.GRID (shared
# by RNJ-t and RG-t) becomes 0, .01, .02, .04, .08, .16, .24, .32, .40, .48, .56, .64, .80, 1.00 (fractions of the
# median root depth) at commit X1 (P1X_COMMIT: exp/p1_20261218, a child of tune's commit that changes only
# builder_tol.py and test_builder_tol.py: GRID, VERSION 3, docstrings, tests). This script reruns the whole grid on the
# same tuning case-points (seeds 81-83, layouts L8, 2 draws: 48 per length) at 8, 6 and 5 days, every tol-0 tree
# reproduced against the stored rows tune's bt steps read (the same files, md5 checked), and chooses by the same
# registered criterion (builder_tol choose: most MAST meters, then mean F1, fewer false lines, smaller tolerance; a
# registration, else the step fails) -> bt_tol_P1.json. That file replaces tune's in the apply commit
# (phaseP1passive.sh PART=apply with P1P_BTX=<this run dir>). Flynn's tuning and every other tune output are unchanged;
# tune's 8-value rows stay as the record (read here, never written). No Algorithm 1, no probing, no seed above 92, no
# EDP feeder; nothing adopted or frozen.
#
# Checkout ~/Topo_P1X at P1X_COMMIT (SETUP=1 makes it with the usual recipe; a checkout in use is never moved):
#   git -C ~/Topo fetch -q origin exp/p1_20261218 && git -C ~/Topo worktree add --detach ~/Topo_P1X $P1X_COMMIT
#   ln -s ~/Topo/data ~/Topo_P1X/data; ln -s ~/Topo/outputs ~/Topo_P1X/outputs
#   mkdir -p ~/Topo_P1X/data_external/pvgis_oviedo_2019; cp ~/Topo/data_external/pvgis_oviedo_2019/*.csv there
#   cd ~/Topo_P1X/topology_study/standalone && python setup_data.py
# Run dir ~/runs/P1/passive/btx (P1X_RD; a second try: ~/runs/P1/passive/btx<N>, N one or two digits, with its own new
# checkout ~/Topo_P1X_<N>, at a new commit if the failure needed a fix); the launch line refuses an existing run dir,
# and the script refuses one that holds anything but its copy and its log. Never writes outside the run dir except
# SETUP=1's git fetch / worktree add in ~/Topo (~/Topo/.git only) and the new checkout.
# Inputs (read only, md5 checked; the check rows copied into ref/, so the rows' check.file names are tune's):
#   ~/runs/P1/passive/tune/ref/d8_SBP2_s8186.jsonl (md5 acc3b02c, 96 rows: SB-P2 at 8 + 0, 8190842; tune's bt8 --check)
#   ~/runs/P1/passive/tune/ref/d6_SBP2_s8186.jsonl (0775e4c0, 96: SB-P2 at 6 + 0, 8190842; tune's bt6 --check)
#   ~/runs/P1/passive/tune/d5_SBP2_s8186.jsonl (b29a1bf5, 96: N3's SB-P2 at 5 + 0, 9bdb0ab; tune's bt5 --check)
#   read in place: tune's commit.txt (md5 44878f14: 9bdb0ab7...), its log phaseP1passive.log (last line "P1 passive tune
#   ended ...: every chain exit 0"), its 8-value rows bt_grid_d8/d6/d5.jsonl (1eab334f, c8b2b197, 95c4dda4; bt_same).
# Before anything is written: the box gate (below), tune's log clean, its commit.txt's md5, the checkout at
# P1X_COMMIT and clean, P1X_COMMIT a descendant of tune's commit that differs from it in exactly builder_tol.py and
# test_builder_tol.py. No P0S-2 gate here: tune passed it (2026-12-19 00:40 UTC) and X1 changes only those two files;
# phaseP1passive.sh PART=apply checks the gate again with them (its GATE_EXTRA under P1P_BTX).
# Steps (logs/<step>.log; a "must" step stops its chain, an "info" step is logged and the chain goes on):
#   preflight (chain_preflight.log): g_env (Topo311, Gurobi 13.0.0, the data), g_inputs (the copies' and tune's rows'
#     md5 and rows), g_grid (the checkout's GRID is the extended grid, VERSION 3), g_tests (PTID_P0_STRICT=1 pytest of
#     test_builder_tol, test_passive_tol, test_flynn: every test passed, none skipped).
#   chains bt8, bt6, bt5 in parallel, 1 slot each: builder_tol.py run --seeds 81,82,83 --days D --grid --check
#     ref/dD_SBP2_s8186.jsonl --require-check --out bt_grid_dD.jsonl ("BUILDER_TOL RUN DONE: 48 case-points, mode grid,
#     passive data; 48 reproduced", 48 rows).
#   final (after the three, which must each end exit 0): bt_choose (must: builder_tol choose of the three rows files ->
#     bt_tol_P1.json and bt_choose_P1.md, the file a registration), bt_table (must: bt_table_P1.md), bt_same (info: on
#     the 144 case-points the data md5, the nine builders' trees and RNJ-t / RG-t at tune's eight values equal tune's
#     8-value rows), md5_all (md5_P1X.txt: every output; phaseP1passive.sh PART=apply checks the rows by it).
# Time: tune's 8-value steps took 48 / 36 / 28 min wall (8 / 6 / 5 days, one process each, the box busy; the rows'
#   own seconds 2085 / 2170 / 1704). The extra values cost little: on the PC the largest case-point (M2p_0 s81, n 74, 8
#   days) took 75 s with the 14 values and 73 s with the 8 (the data, the R-hat QP and the nine builders dominate). So
#   ~50 / 37 / 29 min, the three in parallel ~50 min wall after the strict pytest gate (~5 min): about 1 h; 3 slots.
#
# Slots, as phaseP1passive.sh: each step takes its processes as slots, ours at most P1X_SLOTS (default 3, 1 to 62),
# the box's busy python processes + the step's at most 62, and only while MemAvailable >= N x P1X_MEMGB + P1X_MEMRES GB
# (default 2 and 8), under the W queues' lock ~/runs/W/.slot.lock, opened read only (no lock of our own; missing or
# unreadable: refused before anything is written). Pause: touch <run dir>/.stop_p1x (each chain stops before its next
# step that takes slots; a running step finishes). DRYRUN=1 prints every step and writes nothing (the checks before the
# start line still run). SCHEDTEST=1 bash phaseP1btx.sh: the scheduler for real in a new mktemp directory with a lock
# of its own (three 1-slot steps of 90 s at SLOTS=2, HOLD=5; ~4 min; "SCHEDULER TEST PASSED", exit 0, or "SCHEDULER
# TEST FAILED", exit 1).
#
# Launch, in a clean shell, from the directory holding this script on the server, after X1 is pushed (the line first
# unsets every variable this script or the other P1 scripts read, so no setting of another launch leaks in):
#   unset CHAINS SLOTS SETUP DRYRUN SCHEDTEST PART P1A_COMMIT P0S2_LOG ${!P1P_*} ${!P1C_*} ${!P1X_*}; \
#   RD=~/runs/P1/passive/btx; if [ -e $RD ]; then echo "$RD exists: not launched"; else mkdir -p $RD \
#   && cp phaseP1btx.sh $RD/ && cd ~ && P1X_RD=$RD P1X_COMMIT=<X1, pushed> SETUP=1 \
#   nohup bash $RD/phaseP1btx.sh > $RD/phaseP1btx.log 2>&1 & fi
# Logs: chain_<name>.log (ends "exit 0" / "exit 1" / "stopped"), logs/<step>.log, chain_preflight.log, phaseP1btx.log
# (its last line: "P1 passive btx ended <time>: every chain exit 0" or "NOT CLEAN: <chains>", the info steps with exit
# != 0, the choice, the md5 list); commit.txt (the checkout's commit).
HOMEDIR=${P1X_HOME:-/home/ubuntu}       # (P1X_HOME: a local DRYRUN test only)
PD=$HOMEDIR/runs/P1/passive             # the passive run dir: tune's outputs in PD/tune (read only)
T=$PD/tune
R=${P1X_RD:-$PD/btx}
case "$R" in
    $PD/btx|$PD/btx[0-9]|$PD/btx[0-9][0-9]) ;;
    *) echo "P1X_RD is $R: give $PD/btx or $PD/btx<N> (N one or two digits)"; exit 1 ;;
esac
SUF=${R#$PD/btx}                        # a second try's N: its own checkout ~/Topo_P1X_N (none is moved)
TOPO=$HOMEDIR/Topo_P1X${SUF:+_$SUF}; TS=$TOPO/topology_study
COMMIT=$P1X_COMMIT
SLOTS=${P1X_SLOTS:-3}; BOX=62; HOLD=90
MEMGB=${P1X_MEMGB:-2}; MEMRES=${P1X_MEMRES:-8}   # a step of N slots: MemAvailable >= N x MEMGB + MEMRES GB
{ [ "$SLOTS" -ge 1 ] && [ "$SLOTS" -le $BOX ] && [ "$MEMGB" -ge 0 ] && [ "$MEMRES" -ge 0 ]; } 2>/dev/null || {
    echo "refused: P1X_SLOTS=$SLOTS (give 1 to $BOX), P1X_MEMGB=$MEMGB, P1X_MEMRES=$MEMRES (whole GB, 0 or more)"; exit 1; }
D=experiments/node_miqp/diagnostics
TSEEDS=81,82,83
GRIDX="0.0, 0.01, 0.02, 0.04, 0.08, 0.16, 0.24, 0.32, 0.4, 0.48, 0.56, 0.64, 0.8, 1.0"   # GRID as python prints it
CODE="topology_study/experiments/node_miqp/diagnostics/builder_tol.py topology_study/ptid/tests/test_builder_tol.py"
TUNEC=44878f1452999c39a90c6ac97ea2c181  # md5 of tune's commit.txt (9bdb0ab7fb8eb13fc6e505148b097b0a476c730b)
REFS="$T/ref/d8_SBP2_s8186.jsonl:acc3b02c4bab50cfa372ff24e1dccc4b:96 $T/ref/d6_SBP2_s8186.jsonl:0775e4c08fcb819f826005d31d52af1d:96
 $T/d5_SBP2_s8186.jsonl:b29a1bf55f4a5e8efbe4790823624294:96"
TBT="$T/bt_grid_d8.jsonl:1eab334fae42431ab8e5b2d788c92119:48 $T/bt_grid_d6.jsonl:c8b2b1971decab8a432040b6d362c1a4:48
 $T/bt_grid_d5.jsonl:95c4dda4fa72cd948485fb814710f5b2:48"
TESTS="ptid/tests/test_builder_tol.py ptid/tests/test_passive_tol.py ptid/tests/test_flynn.py"
CHAINS="bt8 bt6 bt5"
STOPF=$R/.stop_p1x
GATE=$HOMEDIR/runs/W/.slot.lock         # the box gate: the W queues' lock (opened read only; no lock of our own)
L=$R/logs; F=$R/ref
utc() { date -u +%FT%TZ; }

# ------------------------------------------------------------------ helpers (as phaseP1passive.sh; checks inside steps)
nrows() { local n; n=$(cat $1 2>/dev/null | grep -c .); [ "$n" = "$2" ] || { echo "CHECK FAILED: $1 has ${n:-no} rows, not $2"; return 1; }; }
has() { grep -qF -- "$2" "$1" || { echo "CHECK FAILED: no '$2' in $1"; return 1; }; }
hasnt() { ! grep -qE -- "$2" "$1" || { echo "CHECK FAILED: '$2' in $1"; return 1; }; }
md5is() { [ "$(md5sum < "$1" | cut -d' ' -f1)" = "$2" ] || { echo "CHECK FAILED: md5 of $1 is not $2"; return 1; }; }
busy() {                    # python processes of ubuntu that used at least a third of a CPU over 30 s (phaseWGS.sh)
    declare -A t0=(); local hz n=0 p t
    hz=$(getconf CLK_TCK)
    for p in $(pgrep -u ubuntu python); do t0[$p]=$(awk '{print $14+$15}' /proc/$p/stat 2>/dev/null); done
    sleep 30
    for p in "${!t0[@]}"; do
        t=$(awk '{print $14+$15}' /proc/$p/stat 2>/dev/null)
        [ -n "$t" ] && [ -n "${t0[$p]}" ] && [ $((t - t0[$p])) -ge $((30 * hz / 3)) ] && n=$((n + 1))
    done
    echo $n
}
take() {                    # N slots: ours + N <= SLOTS, busy + N <= BOX and MemAvailable >= N x MEMGB + MEMRES GB;
    local n=$1 u b l m      # returns holding the gate on fd 9
    while :; do
        [ -e $STOPF ] && return 2
        exec 9<"$GATE"; flock 9
        u=$(cat $R/.used)
        if [ $((u + n)) -le $SLOTS ]; then
            b=$(busy); l=$(cut -d' ' -f1 /proc/loadavg); m=$(awk '/^MemAvailable:/ {print int($2/1048576)}' /proc/meminfo)
            if [ $((b + n)) -le $BOX ] && awk -v l="$l" -v s=$BOX 'BEGIN {exit !(l <= s + 2)}' \
                    && [ "${m:-0}" -ge $((n * MEMGB + MEMRES)) ]; then
                echo $((u + n)) > $R/.used; TOOK="$n slots; $u ours, $b busy and $m GB available before"; return 0
            fi
        fi
        flock -u 9; exec 9<&-; sleep 60
    done
}
give() { exec 8<"$GATE"; flock 8; echo $(( $(cat $R/.used) - $1 )) > $R/.used; flock -u 8; exec 8<&-; }
step() {                    # NAME SLOTS must|info 'COMMAND' ['CHECK'] ['OUTPUTS']: log, run, check, md5
    local name=$1 n=$2 mode=$3 c=$4 chk=${5:-} outs=${6:-} rc pid f out log=$L/$1.log
    echo "+ [$name] ($mode) $c"
    [ -n "$chk" ] && echo "  check: $chk"
    [ -n "$DRYRUN" ] && return 0
    if [ "$n" -gt 0 ]; then take "$n" || { echo "stopped before $name $(utc) (${STOPF##*/})"; return 2; }; fi
    echo "  begin $(utc)${TOOK:+ ($TOOK)}"; TOOK=
    if [ "$n" -gt 0 ]; then
        ( eval "$c" ) > $log 2>&1 9<&- & pid=$!
        sleep $HOLD; flock -u 9; exec 9<&-
        wait $pid; rc=$?; give "$n"
    else
        ( eval "$c" ) > $log 2>&1; rc=$?
    fi
    if [ $rc = 0 ] && [ -n "$chk" ]; then            # (the check runs before its line enters the log it may read)
        out=$( ( eval "$chk" ) 2>&1 ) || rc=3
        { echo "== check: $chk"; [ -n "$out" ] && echo "$out"; echo "== check exit $([ $rc = 0 ] && echo 0 || echo 1)"; } >> $log
    fi
    grep -h "Traceback" $log > /dev/null && echo "  (a Traceback in $log)"
    tail -n 4 $log | sed 's/^/  | /'
    for f in $outs; do [ -f "$f" ] && echo "  md5 $(md5sum < "$f" | cut -d' ' -f1) ${f#$R/}"; done
    echo "  end $(utc) [$name] exit $rc ($mode)"
    [ $rc = 0 ] || [ "$mode" = info ]
}
chain_body() {
    local rc
    echo "start $(utc) chain $1, commit $C"
    chain_$1; rc=$?
    case $rc in 0) echo "exit 0 $(utc)" ;; 2) echo "stopped $(utc) (${STOPF##*/})" ;; *) echo "exit 1 $(utc)" ;; esac
}
run_chain() {               # NAME: chain_NAME with its log chain_NAME.log (DRYRUN: printed)
    if [ -n "$DRYRUN" ]; then chain_body $1; else chain_body $1 > $R/chain_$1.log 2>&1; fi
}
ended0() { [ "$(grep -h '^exit\|^stopped' $R/chain_$1.log 2>/dev/null | tail -n 1 | cut -d' ' -f1-2)" = "exit 0" ]; }
registered() {              # MODULE FILE: the file is a registration (builder_tol `registered` empty)
    echo "python -B -c \"import json, sys; sys.path.insert(0, '$D'); import $1 as M; w = M.registered(json.load(open('$2'))); print(w or 'REGISTERED $2'); sys.exit(bool(w))\""
}
sametrees() {               # bt_same: btx's rows against tune's 8-value rows on the 144 case-points: the data md5, the
    local a="$R/bt_grid_d%d.jsonl" b="$T/bt_grid_d%d.jsonl"     # nine builders' trees, RNJ-t / RG-t at tune's values
    echo "python -B -c \"import json, sys; L = lambda p: {(r['feeder'], r['days']): r for r in map(json.loads, filter(str.strip, open(p)))}; A = {}; B = {}; [A.update(L('$a' % d)) or B.update(L('$b' % d)) for d in (8, 6, 5)]; bad = sorted(k for k in B if k not in A or A[k]['data_md5'] != B[k]['data_md5'] or A[k]['nine'] != B[k]['nine'] or any(A[k]['trees'][x].get(t) != v for x in B[k]['trees'] for t, v in B[k]['trees'][x].items())); keys = sorted({t for r in B.values() for x in r['trees'] for t in r['trees'][x]}, key=float); print('BTX SAME AS TUNE: %d of %d case-points (data md5, the nine builders, RNJ-t / RG-t at %s)' % (len(B) - len(bad), len(B), ', '.join(keys)) if set(A) == set(B) else 'BTX CASE-POINTS DIFFER FROM TUNE: %d here, %d in tune' % (len(A), len(B))); print('DIFFER: %s' % bad[:5]) if bad else None; sys.exit(bool(bad) or set(A) != set(B))\""
}

# ------------------------------------------------------------------ SCHEDTEST=1: the slot scheduler for real
if [ -n "$SCHEDTEST" ]; then
    [ -z "$DRYRUN" ] || { echo "SCHEDTEST runs the scheduler for real: not with DRYRUN"; exit 1; }
    R=$(mktemp -d "${TMPDIR:-/tmp}/p1x_sched.XXXXXX") || exit 1
    L=$R/logs; mkdir -p $L; echo 0 > $R/.used; GATE=$R/.slot.lock; : > $GATE; STOPF=$R/.stop_p1x; SLOTS=2; HOLD=5
    echo "scheduler test $(utc) in $R: 3 steps of 1 slot and 90 s, SLOTS=$SLOTS, HOLD=$HOLD, box $BOX"
    for i in 1 2 3; do
        step sched$i 1 must "date +%s > $R/b$i; sleep 90; date +%s > $R/e$i" > $R/step$i.out 2>&1 & sleep 2
    done
    wait
    cat $R/step1.out $R/step2.out $R/step3.out
    ok=1
    for i in 1 2 3; do
        [ -s $R/b$i ] && [ -s $R/e$i ] && grep -q "\[sched$i\] exit 0 (must)" $R/step$i.out \
            || { echo "CHECK FAILED: step sched$i did not run to its end"; ok=; }
    done
    if [ -n "$ok" ]; then
        most=$(for t in $(cat $R/b1 $R/b2 $R/b3); do n=0; for i in 1 2 3; do
                   [ $(cat $R/b$i) -le $t ] && [ $t -lt $(cat $R/e$i) ] && n=$((n + 1)); done; echo $n; done | sort -n | tail -n 1)
        last=$(sort -n $R/b1 $R/b2 $R/b3 | tail -n 1)                         # the third start
        ended=$(sort -n $R/e1 $R/e2 $R/e3 | head -n 1)                        # the first end
        echo "most at once $most (at most $SLOTS); the third start $((last - ended)) s after the first end; .used $(cat $R/.used)"
        [ "$most" -le $SLOTS ] && [ "$most" -ge 2 ] || { echo "CHECK FAILED: $most steps at once, not 2 (1: the box had no room for a second?)"; ok=; }
        [ $last -ge $ended ] || { echo "CHECK FAILED: the third step started before a slot was free"; ok=; }
        [ "$(cat $R/.used)" = 0 ] || { echo "CHECK FAILED: .used is $(cat $R/.used) after the steps, not 0"; ok=; }
    fi
    if [ -n "$ok" ]; then echo "SCHEDULER TEST PASSED $(utc) ($R)"; exit 0; else echo "SCHEDULER TEST FAILED $(utc) ($R)"; exit 1; fi
fi

# ------------------------------------------------------------------ the checks before anything is written, checkout
[ -n "$COMMIT" ] || { echo "give P1X_COMMIT (X1 on exp/p1_20261218, pushed)"; exit 1; }
[ -f "$GATE" ] && [ -r "$GATE" ] || { echo "REFUSED: no readable $GATE (the W queues' lock: the box gate the P1 scripts share; no lock of our own); nothing runs"; exit 1; }
last=$(tail -n 1 $T/phaseP1passive.log 2>/dev/null)
case "$last" in "P1 passive tune ended "*"every chain exit 0"*) ;; *) echo "REFUSED: tune's log does not end clean: '${last:-none}'"; exit 1 ;; esac
md5is $T/commit.txt $TUNEC || { echo "REFUSED: $T/commit.txt is not tune's (md5 $TUNEC)"; exit 1; }
TC=$(cat $T/commit.txt)
source ~/miniconda3/etc/profile.d/conda.sh; conda activate Topo311
if [ -n "$SETUP" ] && [ -z "$DRYRUN" ] && [ ! -e $TOPO ]; then
    git -C $HOMEDIR/Topo fetch -q origin exp/p1_20261218 \
        && git -C $HOMEDIR/Topo worktree add --detach $TOPO $COMMIT || { echo "SETUP FAILED"; exit 1; }
    ln -s $HOMEDIR/Topo/data $TOPO/data && ln -s $HOMEDIR/Topo/outputs $TOPO/outputs \
        && mkdir -p $TOPO/data_external/pvgis_oviedo_2019 \
        && cp $HOMEDIR/Topo/data_external/pvgis_oviedo_2019/*.csv $TOPO/data_external/pvgis_oviedo_2019/ \
        && (cd $TS/standalone && python setup_data.py) || { echo "SETUP FAILED"; exit 1; }
fi
cd $TS || exit 1
[ ${#COMMIT} -ge 7 ] && case $(git rev-parse HEAD) in $COMMIT*) true ;; *) false ;; esac \
    || { echo "checkout $TS is at $(git rev-parse --short=8 HEAD), not $COMMIT"; exit 1; }
[ -z "$(git status --porcelain --untracked-files=no)" ] || { echo "checkout is dirty"; exit 1; }
C=$(git rev-parse HEAD)
[ ${#TC} = 40 ] && git merge-base --is-ancestor $TC $C || { echo "REFUSED: $C does not descend from tune's commit '$TC'"; exit 1; }
changed=$(git diff --name-only $TC $C | sort | tr '\n' ' ')
want=$(printf '%s\n' $CODE | sort | tr '\n' ' ')
[ "$changed" = "$want" ] || { echo "REFUSED: $C differs from tune's commit $TC in '$changed', not exactly '$want'"; exit 1; }
export OMP_NUM_THREADS=1 MKL_NUM_THREADS=1 OPENBLAS_NUM_THREADS=1 PYTHONIOENCODING=utf-8 PYTHONPATH=$TS PTID_PENALTY=p2
unset PTID_ETA_HOURS PTID_BUILDER_TOL PTID_P0_PREFLIGHT PTID_P0_STRICT
if [ -z "$DRYRUN" ]; then
    case "$(dirname "$(readlink -f "$0")")" in $(readlink -f $R)) ;; *) echo "run the copy in $R (the launch line)"; exit 1 ;; esac
    if [ -d $R ] && [ -n "$(ls -A $R | grep -v '^phaseP1btx\.\(sh\|log\)$')" ]; then
        echo "$R holds files of an earlier try: not run"; exit 1
    fi
fi
echo "start $(utc) P1 passive btx, commit $C (tune's $TC; differs in $changed), run dir $R, slots $SLOTS (box $BOX), chains $CHAINS"
if [ -z "$DRYRUN" ]; then
    mkdir -p $R $L $F; echo 0 > $R/.used; echo $C > $R/commit.txt
    PLOG=$R/chain_preflight.log
    echo "gate lock $GATE"
else
    PLOG=/dev/null
fi
BT="python -B $D/builder_tol.py"
copyrefs() { local x; for x in $REFS; do echo -n "cp ${x%%:*} $F/ && "; done; echo "md5sum $F/*.jsonl"; }
checkrefs() { local x p m n; for x in $REFS; do p=${x%%:*}; n=${x##*:}; m=${x#*:}; m=${m%:*}; echo -n "md5is $F/$(basename $p) $m && nrows $F/$(basename $p) $n && "; done; echo true; }
checktune() { local x p m n; for x in $TBT; do p=${x%%:*}; n=${x##*:}; m=${x#*:}; m=${m%:*}; echo -n "md5is $p $m && nrows $p $n && "; done; echo true; }

# ------------------------------------------------------------------ 0. preflight
{
pre() { step "$@" || { echo "PREFLIGHT FAILED: $1 $(utc)"; echo "exit 1 $(utc)"; exit 1; }; }
pre g_env 0 must "python -c 'import sys, gurobipy; print(sys.prefix, gurobipy.gurobi.version())'; ls -d ../data/nonsynthetic_eu_lv_20261123/extracted/Sim_files_190128_OK_V0/RunDss ../outputs/topology_study/edp_profiles.npz ../data_external/pvgis_oviedo_2019/south.csv standalone/data/edp_profiles.npz" \
    "has $L/g_env.log '(13, 0, 0)' && has $L/g_env.log Topo311 && hasnt $L/g_env.log 'No such file'"
pre g_inputs 0 must "$(copyrefs)" "$(checkrefs) && $(checktune)"
pre g_grid 0 must "python -B -c \"import sys; sys.path.insert(0, '$D'); import builder_tol as M; print('GRID', list(M.GRID), 'VERSION', M.VERSION)\"" \
    "has $L/g_grid.log 'GRID [$GRIDX] VERSION 3'"
pre g_tests 0 must "PTID_P0_STRICT=1 python -B -m pytest -q -p no:cacheprovider -rs $TESTS" \
    "tail -n 1 $L/g_tests.log | grep -Eq '^[0-9]+ passed' && ! tail -n 1 $L/g_tests.log | grep -Eq 'skipped|failed|error|deselected'"
echo "PREFLIGHT PASSED $(utc) commit $C: tests $(tail -n 1 $L/g_tests.log 2>/dev/null)"
} 2>&1 | tee -a $PLOG
[ -n "$DRYRUN" ] || grep -q "^PREFLIGHT PASSED" $PLOG || exit 1

# ------------------------------------------------------------------ the chains: the extended grid at 8, 6, 5 days
btgrid() {                  # DAYS REF: builder_tol's registered grid (extended) on the tuning cases, every tol-0 tree
    step bt$1 1 must "$BT run --seeds $TSEEDS --days $1 --grid --check $2 --require-check --out $R/bt_grid_d$1.jsonl" \
        "has $L/bt$1.log 'BUILDER_TOL RUN DONE: 48 case-points, mode grid, passive data; 48 reproduced' && nrows $R/bt_grid_d$1.jsonl 48" \
        "$R/bt_grid_d$1.jsonl"      # reproduced against the rows tune's bt step read
}
chain_bt8() { btgrid 8 $F/d8_SBP2_s8186.jsonl; }
chain_bt6() { btgrid 6 $F/d6_SBP2_s8186.jsonl; }
chain_bt5() { btgrid 5 $F/d5_SBP2_s8186.jsonl; }
chain_final() {             # the registered choice, the table, the comparison with tune's rows (info), the md5 list
    local rc=0 c g="$R/bt_grid_d8.jsonl $R/bt_grid_d6.jsonl $R/bt_grid_d5.jsonl"
    if [ -z "$DRYRUN" ]; then
        for c in $CHAINS; do ended0 $c || { echo "chain $c did not end exit 0: no choice $(utc)"; rc=1; }; done
    fi
    if [ $rc = 0 ]; then
        step bt_choose 0 must "$BT choose $g --out $R/bt_tol_P1.json > $R/bt_choose_P1.md; rc=\$?; tail -n 3 $R/bt_choose_P1.md; exit \$rc" \
            "$(registered builder_tol $R/bt_tol_P1.json)" "$R/bt_tol_P1.json $R/bt_choose_P1.md" || rc=1
        [ $rc = 0 ] && { step bt_table 0 must "$BT table $g --tol-file $R/bt_tol_P1.json > $R/bt_table_P1.md" \
            "has $R/bt_table_P1.md original" "$R/bt_table_P1.md" || rc=1; }
        step bt_same 0 info "$(sametrees)" "has $L/bt_same.log 'BTX SAME AS TUNE: 144 of 144 case-points'"
    fi
    step md5_all 0 must "cd $R && find . -type f ! -name .used ! -name .stop_p1x ! -name md5_P1X.txt ! -name phaseP1btx.log ! -name chain_final.log ! -name md5_all.log -print0 | sort -z | xargs -0 md5sum > $R/md5_P1X.txt; wc -l < $R/md5_P1X.txt" || rc=1
    return $rc
}

echo "chains $CHAINS start $(utc)"
for c in $CHAINS; do if [ -n "$DRYRUN" ]; then run_chain $c; else run_chain $c & sleep 5; fi; done
wait
echo "all chains ended $(utc): $(for c in $CHAINS; do echo -n "$c "; [ -n "$DRYRUN" ] || grep -h '^exit\|^stopped' $R/chain_$c.log | tail -n 1 | cut -d' ' -f1-2 | tr '\n' ' '; done)"
run_chain final
[ -n "$DRYRUN" ] && exit 0
bad=$(for c in $CHAINS final; do ended0 $c || echo -n "$c "; done)
infobad=$(grep -h '^  end .* exit [1-9][0-9]* (info)$' $R/chain_*.log 2>/dev/null | sed 's/^.*\[\(.*\)\] exit \([0-9]*\).*$/\1 (exit \2)/' | tr '\n' ' ')
chosen=$(grep -h '^chosen ' $R/bt_choose_P1.md 2>/dev/null | sed 's/ -> .*$//')
echo "P1 passive btx ended $(utc): ${bad:+NOT CLEAN: $bad}${bad:-every chain exit 0}; info steps with exit != 0: ${infobad:-none}; ${chosen:-no choice}; md5 of $(wc -l < $R/md5_P1X.txt 2>/dev/null) outputs in $R/md5_P1X.txt"
