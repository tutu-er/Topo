#!/bin/bash
# P0S-2: the server smoke of the merged P0 code (EXPERIMENTS.md, "Decisions on the consolidated plan and phase P0";
# tracks A, B and C merged on branch exp/p0m_20261218, then the main session's A2 / A5 and the merge critic's items,
# merge head $P0S2_COMMIT): before any P1 row, every new tool and switch runs once for real on development seed 81,
# with the preflight (D10) around each step. Nothing is adopted or frozen; no seed above 92 is built; no EDP hold-out
# feeder is built or read. A pipeline check, never a result.
#
# Inputs (read only, never written): P0S-1's record ~/runs/P0S (checkout ~/Topo_P0S at 96071c4e): the 4 WG start rows
# starts_WG_s81sub.jsonl and the 4 proposed WG 5 + 1 days x5_WG_bat_s81.jsonl (corrected world: M2p_1, M2p_0, M2s_0 in
# the battery world, A2p_0 households; D3, --arm VAL0), its DUAL end end_WG_bat_s81.json and its check
# check_WG_bat_s81.json (md5 checked with the others as P0S-1's record, read by no step); ~/runs/WGS/d8_WG_s81.jsonl,
# d8_WG_s8286.jsonl and ~/runs/W/x5_OPT_s81.jsonl (copied into the run dir, md5 checked); ~/runs/WGS/starts_WG_s8186.jsonl
# (the 96 development starts, md5 checked, read in place). Outputs: only new files under ~/runs/P0S/smoke (SMOKE_DIR:
# ~/runs/P0S/smoke<N> for a second try). Never writes in ~/Topo_P0, ~/runs/P0 (another run), ~/Topo_P0S (P0S-1's
# record) or any other ~/runs or ~/Topo* directory, with one exception: SETUP=1 (below) runs git fetch and git worktree
# add in ~/Topo, which writes ~/Topo/.git (the fetched branch, the new worktree's metadata; no file of ~/Topo's own
# checkout). SCHEDTEST=1 writes only in a new mktemp directory.
#
# Checkout (made once; SETUP=1 makes it if ~/Topo_P0S2 does not exist, and never touches it if it does):
#   git -C ~/Topo fetch -q origin exp/p0m_20261218 && git -C ~/Topo worktree add --detach ~/Topo_P0S2 $P0S2_COMMIT
#   ln -s ~/Topo/data ~/Topo_P0S2/data; ln -s ~/Topo/outputs ~/Topo_P0S2/outputs
#   mkdir -p ~/Topo_P0S2/data_external/pvgis_oviedo_2019; cp ~/Topo/data_external/pvgis_oviedo_2019/*.csv there
#   cd ~/Topo_P0S2/topology_study/standalone && python setup_data.py
# Scheduler test, once on the server before the launch (DRYRUN returns before a step takes its slots, so it never runs
# flock, busy() or give()): SCHEDTEST=1 bash phaseP0smoke.sh (about 5 min; a new mktemp directory and a lock of its
# own: three 1-slot steps of 90 s at SLOTS=2, HOLD=5; at most 2 run at once, the third waits for a slot, .used returns
# to 0; it ends "SCHEDULER TEST PASSED", exit 0, or "SCHEDULER TEST FAILED", exit 1).
# Launch (RD = the run dir, ~/runs/P0S/smoke or ~/runs/P0S/smoke<N> for another try; an existing RD is refused before
# anything is written, so an earlier try's log and script copy are never truncated or overwritten):
#   RD=~/runs/P0S/smoke; if [ -e $RD ]; then echo "$RD exists: set RD=~/runs/P0S/smoke<N>"; else mkdir -p $RD \
#   && cp phaseP0smoke.sh $RD/ && cd ~/Topo_P0S2 && SMOKE_DIR=$RD P0S2_COMMIT=<merge head> \
#   nohup bash $RD/phaseP0smoke.sh > $RD/phaseP0smoke.log 2>&1 & fi
#   (DRYRUN=1 prints every step and writes nothing; pause: touch $RD/.stop_p0s2, each chain stops before its next step
#   that takes slots, a running step finishes)
#
# 0. PREFLIGHT (nothing else starts unless it passes): the checkout (commit, clean, the data links, standalone data),
#    Gurobi 13.0.0, the inputs by md5 (P0S-1's four files, the 96 starts), two pytest processes: (1) the strict P0 list
#    (the new tests of tracks A, B, C and the merge, and the regression subset; PTID_PENALTY=p2, PTID_P0_STRICT=1: every
#    test passes, nothing skipped, failed or deselected); (2) the whole ptid/tests suite (PTID_PENALTY=p2) with exactly
#    the three known p2-environment failures deselected (test_node_study::test_node_price,
#    test_p2_penalty::test_default_penalty_is_the_method, test_score_bounds::test_fixed_price_changes_only_penalty):
#    0 failed, 0 errors, skips allowed and listed (-rs); preflight.py settings for x + 0 (eta unset, arms
#    WG,WGB,W0,W0N,SB, the A1_0 / M1_0 worlds), for every day kind at 5 + 1 (eta 120: proposed, noord, rand-h, rand-f,
#    exc, fq, uw), the DUAL end, the starts, and the 4 + 1 start and day (eta 96); preflight.py rows on P0S-1's starts
#    and days.
# Then the chains, side by side; each step takes its processes as slots: ours at most SLOTS = 16 at a time, and the
# box's busy python processes + the step's at most 62 (phaseWGS.sh's gate, checked under the W queues' lock
# ~/runs/W/.slot.lock, opened read only; without it a lock of our own). A step "must" stops its chain on failure, a
# step "info" is logged and the chain goes on (a measured outcome or a labelled comparison, not a P0 failure).
# RAND's fill is the registered "repair" (A2: the largest eligible offer, the spend repair, the fill again); EXC's
# 1 W rule is registered (A5, EXC_TOL_KW = 1e-3). Output names say the fill: x5_RAND-H1 = repair, x5_RAND-H1L = largest.
#   rand   RAND-H rep 1 (fill "repair") on P0S-1's 4 starts with the plan of P0S-1's days, participants, preflight
#          rows (kind rand-h, fill repair), DUAL (--loop-arm WG --certs --whole-tree --audit) and preflight --end.
#   randf  RAND-F rep 1 (fill "repair"), the same steps (kind rand-f), DUAL and --end.
#   exc    EXC (rep 1, 1 W), participants, preflight rows (exc), DUAL, --end.
#   cmp    info only, no DUAL: RAND-H rep 1 and RAND-F rep 1 with the fill "largest" (the labelled spend comparison,
#          x5_RAND-H1L / x5_RAND-F1L; participants, preflight rows --fill largest) and EXC at 10 W (EXC_TOL_KW=0.01, an
#          added setting: no rows preflight; participants).
#   noord  noord_starts.py (cap_day 0), preflight rows of the copies (start, noord), the NOORD day, preflight rows
#          (noord), participants --no-orders, noord_check rebuilt (4 rows) and --live (one process per case), DUAL, --end.
#   fquw   FQ (FREEZE_QUESTIONS=1) and UW (STAKES=0) on the 2 cases with the most question rebuilds in P0S-1's days.
#   dualp  DUAL with --whole-tree --audit on P0S-1's 4 proposed days, --end, and the D trees against P0S-1's end (made
#          without the switches: they log only, so a difference must rest on a stopped MIQP; info).
#   e2_WG, e2_WGB, e2_W0, e2_W0N   E2 at 8 + 0 on A1_0 s81 (one process per arm), preflight rows (x0) after each.
#   edp    the 16 EDP cases through the wrapper (records against E15's), its refusals, F100_0 at 8 + 0 (WG, SB), the
#          rows' preflight through the wrapper, the wrong-certificate check.
#   edpp   one real EDP probing chain on F83_0 s81 (n 51; F83 is one of feeder_case's own layouts F397, F34, F95,
#          F83, FIEEE, the wrapper registers F36, F100, F101; F100_0 n 49 and F101_0 n 50 are smaller) through
#          edp_wg.py, as its P1.4 chain: the WG start (eta 120), the rows' preflight through the wrapper, the D3 day
#          with --arm VAL0, rows, participants, DUAL (--whole-tree --audit), dual-check, preflight --end, and P1.4's
#          certificates step on the x5 row (wrong on probing rows: the wrapper's step end).
#   edpn   (waits for edpp's start) the NOORD copy of that start, rows (start, noord), the NOORD day, rows (noord),
#          participants --no-orders, noord_check rebuilt and --live, DUAL (--whole-tree --audit; the wrapper's end step
#          with --kind noord), dual-check, preflight --end (noord), and the certificates step on the NOORD x5 row, all
#          through the wrapper: P1.4's NOORD block to its end.
#   d4     a 4 + 1 pipeline check (D7; not a result) on A1_0 and M1_0 s81 (noise estimate defined at 96 h, checked
#          first): 4-day WG starts (eta 96, built as day_replay builds starts from cases), rows, the D3 day (--arm VAL0,
#          eta 96), participants, rows (--passive-days 4), DUAL (--whole-tree --audit), --end.
#   bt     builder_tol: the grid on seed 81 at 8 days (tol 0 reproduced), choose (refused / --partial), the table, the
#          refusals, tol 0 on probed data (OPT's two A rows, as track C's PC check; P0S-1's 4 corrected-world days).
# FINAL: the spend readouts (baseline_ratio: a "must" run without --gate, the provenance checks: each baseline file holds
#    its 4 rows, PLAN rows, the plans, repetition 1, rules, fills; "info": D6's gate 0.95 on the registered fill, the
#    "largest" comparison, EXC at 10 W),
#    E2's readout (search seconds), the noise screen at 72 h and 96 h on the 96 development names (formula; info,
#    naming the undefined cases), the 96 reused starts' preflight (must), md5 of every output.
# About 82 job-h: the E2, builder and EDP x + 0 steps about 10; each 5 + 1 day file of 4 cases about 5 (RAND-H, RAND-F,
# EXC, NOORD and cmp's three: about 35); each DUAL of 4 cases 2-3 (rand, randf, exc, noord, dualp: about 12); fquw about
# 5; edpp + edpn 8-10 (two days, two DUALs and two wrong checks of one case; at most 3 GB per worker); d4 4-5. About
# 6-7 h wall at 16 slots when the box has room (the M2p days ~1.5 h; cmp's three days run one after another; the two
# pytest gates about 45 min of it, before any chain).
# Logs: chain_<name>.log (ends "exit 0" / "exit 1" / "stopped"), logs/<step>.log, phaseP0smoke.log (its last line: the
# chains that did not exit 0, every info step with exit != 0, and D6's gate on the registered fill, info); md5 of every
# output in md5_P0S2.txt.
HOMEDIR=${P0S2_HOME:-/home/ubuntu}      # (P0S2_HOME: a local DRYRUN test only)
TS=$HOMEDIR/Topo_P0S2/topology_study
P0S=$HOMEDIR/runs/P0S
R=${SMOKE_DIR:-$P0S/smoke}
SLOTS=16; BOX=62; HOLD=90
D=experiments/node_miqp/diagnostics
D3=START_CLIMB=0,SWITCH_CLIMB=0
ETA5=120; ETA4=96                       # PTID_ETA_HOURS of the 5 + 1 and 4 + 1 steps (24 x the passive days, D10)
CASES="main_edp_dev_M2p_1_n74_s81 main_edp_dev_M2p_0_n74_s81 main_edp_dev_M2s_0_n68_s81 main_edp_dev_A2p_0_n74_s81"
D4CASES=main_edp_dev_A1_0_n52_s81,main_edp_dev_M1_0_n52_s81
ST=$P0S/starts_WG_s81sub.jsonl; PL=$P0S/x5_WG_bat_s81.jsonl; EN=$P0S/end_WG_bat_s81.json
S96=$HOMEDIR/runs/WGS/starts_WG_s8186.jsonl
L=$R/logs
utc() { date -u +%FT%TZ; }

# ------------------------------------------------------------------ helpers (checks inside step commands)
nrows() { local n; n=$(grep -c . "$1" 2>/dev/null); [ "$n" = "$2" ] || { echo "CHECK FAILED: $1 has ${n:-no} rows, not $2"; return 1; }; }
has() { grep -qF -- "$2" "$1" || { echo "CHECK FAILED: no '$2' in $1"; return 1; }; }
hasnt() { ! grep -qE -- "$2" "$1" || { echo "CHECK FAILED: '$2' in $1"; return 1; }; }
md5is() { [ "$(md5sum < "$1" | cut -d' ' -f1)" = "$2" ] || { echo "CHECK FAILED: md5 of $1 is not $2"; return 1; }; }
refused() {                 # PHRASE CMD...: CMD must fail (exit != 0) with PHRASE in its output (no CMD word holds a space)
    local want=$1 out rc; shift
    out=$(eval "$*" 2>&1); rc=$?
    echo "$out" | tail -n 3
    [ $rc != 0 ] && echo "$out" | grep -qF -- "$want" || { echo "CHECK FAILED: no refusal '$want' (exit $rc)"; return 1; }
}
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
take() {                    # N slots: ours + N <= SLOTS and busy + N <= BOX; returns holding the gate on fd 9
    local n=$1 u b l
    while :; do
        [ -e $R/.stop_p0s2 ] && return 2
        exec 9<"$GATE"; flock 9
        u=$(cat $R/.used)
        if [ $((u + n)) -le $SLOTS ]; then
            b=$(busy); l=$(cut -d' ' -f1 /proc/loadavg)
            if [ $((b + n)) -le $BOX ] && awk -v l="$l" -v s=$BOX 'BEGIN {exit !(l <= s + 2)}'; then
                echo $((u + n)) > $R/.used; TOOK="$n slots; $u ours and $b busy before"; return 0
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
    if [ "$n" -gt 0 ]; then take "$n" || { echo "stopped before $name $(utc) (.stop_p0s2)"; return 2; }; fi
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
mark() { [ -n "$DRYRUN" ] || : > "$R/.$1"; }          # a chain's marker for another chain (never in DRYRUN)
waitmark() {                # OK BAD: wait until marker OK or BAD exists (BAD: return 1; .stop_p0s2: return 2)
    [ -n "$DRYRUN" ] && return 0
    until [ -e "$R/.$1" ] || [ -e "$R/.$2" ]; do [ -e $R/.stop_p0s2 ] && return 2; sleep 60; done
    [ -e "$R/.$1" ] || { echo "$(utc) marker .$2: the step this chain needs failed in another chain"; return 1; }
}
chain_body() {
    local rc
    echo "start $(utc) chain $1, commit $C"
    chain_$1; rc=$?
    case $rc in 0) echo "exit 0 $(utc)" ;; 2) echo "stopped $(utc) (.stop_p0s2)" ;; *) echo "exit 1 $(utc)" ;; esac
}
run_chain() {               # NAME: chain_NAME with its log chain_NAME.log (DRYRUN: printed)
    if [ -n "$DRYRUN" ]; then chain_body $1; else chain_body $1 > $R/chain_$1.log 2>&1; fi
}
[ -n "$P0S2_LIB" ] && return 0 2>/dev/null          # (tests of the helpers source the file up to here)

# ------------------------------------------------------------------ SCHEDTEST=1: the slot scheduler for real (header)
if [ -n "$SCHEDTEST" ]; then
    [ -z "$DRYRUN" ] || { echo "SCHEDTEST runs the scheduler for real: not with DRYRUN"; exit 1; }
    R=$(mktemp -d "${TMPDIR:-/tmp}/p0s2_sched.XXXXXX") || exit 1
    L=$R/logs; mkdir -p $L; echo 0 > $R/.used; GATE=$R/.slot.lock; : > $GATE; SLOTS=2; HOLD=5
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

# ------------------------------------------------------------------ checkout and environment
case "$R" in $P0S/smoke|$P0S/smoke[0-9]*) ;; *) echo "SMOKE_DIR must be $P0S/smoke or $P0S/smoke<N>"; exit 1 ;; esac
[ -n "$P0S2_COMMIT" ] || { echo "give P0S2_COMMIT (the merge head of exp/p0m_20261218, pushed)"; exit 1; }
source ~/miniconda3/etc/profile.d/conda.sh; conda activate Topo311
if [ -n "$SETUP" ] && [ -z "$DRYRUN" ] && [ ! -e $HOMEDIR/Topo_P0S2 ]; then
    git -C $HOMEDIR/Topo fetch -q origin exp/p0m_20261218 \
        && git -C $HOMEDIR/Topo worktree add --detach $HOMEDIR/Topo_P0S2 $P0S2_COMMIT || { echo "SETUP FAILED"; exit 1; }
    ln -s $HOMEDIR/Topo/data $HOMEDIR/Topo_P0S2/data && ln -s $HOMEDIR/Topo/outputs $HOMEDIR/Topo_P0S2/outputs \
        && mkdir -p $HOMEDIR/Topo_P0S2/data_external/pvgis_oviedo_2019 \
        && cp $HOMEDIR/Topo/data_external/pvgis_oviedo_2019/*.csv $HOMEDIR/Topo_P0S2/data_external/pvgis_oviedo_2019/ \
        && (cd $HOMEDIR/Topo_P0S2/topology_study/standalone && python setup_data.py) || { echo "SETUP FAILED"; exit 1; }
fi
cd $TS || exit 1
[ ${#P0S2_COMMIT} -ge 7 ] && case $(git rev-parse HEAD) in $P0S2_COMMIT*) true ;; *) false ;; esac \
    || { echo "checkout $TS is at $(git rev-parse --short=8 HEAD), not $P0S2_COMMIT"; exit 1; }
[ -z "$(git status --porcelain --untracked-files=no)" ] || { echo "checkout is dirty"; exit 1; }
C=$(git rev-parse HEAD)
export OMP_NUM_THREADS=1 MKL_NUM_THREADS=1 OPENBLAS_NUM_THREADS=1 PYTHONIOENCODING=utf-8 PYTHONPATH=$TS PTID_PENALTY=p2
unset PTID_ETA_HOURS PTID_BUILDER_TOL PTID_P0_PREFLIGHT PTID_P0_STRICT
if [ -z "$DRYRUN" ]; then
    if [ -d $R ] && [ -n "$(ls -A $R | grep -v '^phaseP0smoke\.\(sh\|log\)$')" ]; then
        echo "$R holds files of an earlier try: give SMOKE_DIR=$P0S/smoke<N>"; exit 1
    fi
    mkdir -p $R $L; echo 0 > $R/.used
    GATE=$HOMEDIR/runs/W/.slot.lock; [ -r $GATE ] || { GATE=$R/.slot.lock; : >> $GATE; }
    PLOG=$R/chain_preflight.log
else
    PLOG=/dev/null
fi
pfs() { echo "PTID_ETA_HOURS=$ETA5 python -B $D/preflight.py settings --step day --passive-days 5 --seeds 81 --input $ST --commit $C $*"; }
pfr() { echo "python -B $D/preflight.py rows $* --step day --passive-days 5 --start-arm WG --day-arm VAL0 --commit $C"; }
day() { echo "PTID_ETA_HOURS=$ETA5 python -B $D/day_replay.py $*"; }
dual() { echo "PTID_ETA_HOURS=$ETA5 python -B $D/leader_fixed.py $R/end_$1_s81.json $R/x5_$1_s81.jsonl --dual --arms D --loop-arm WG --certs --whole-tree --audit --workers 4"; }
dual_pre() { echo "PTID_ETA_HOURS=$ETA5 python -B $D/preflight.py settings --step end --passive-days 5 --seeds 81 --kind $2 --input $R/x5_$1_s81.jsonl --commit $C"; }
dual_end() { echo "$(pfr $R/x5_$1_s81.jsonl --expect 4 --kind $2 --end $R/end_$1_s81.json --loop-arm WG)"; }
partic() { echo "python -B $D/participants_check.py $R/x5_$1_s81.jsonl --expect $2 $3"; }
replayed() { echo "nrows $R/x5_$1_s81.jsonl $2 && has $L/$3.log '$2 days to replay' && hasnt $L/$3.log 'not replayed|Traceback'"; }
TESTS="test_p0_integration test_p0_baselines test_p0_e2_arms test_p0_preflight test_p0_dual_short test_edp_wg test_builder_tol
 test_battery_world test_households test_random_probing test_probe_order test_wgs_select_price test_phase_r test_xd_simplify_arms
 test_leader_fixed test_run_safety test_mg_cases test_w_node_price test_attached_questions"
TESTS=$(for t in $TESTS; do echo -n "ptid/tests/$t.py "; done)
# the 3 known p2-environment failures (they assume PTID_PENALTY unset), by pytest node id: the rootdir is the checkout
# (its pyproject.toml), so ids start with topology_study/ (a wrong id deselects nothing and the gate's "3 deselected"
# fails)
P2ENV="topology_study/ptid/tests/test_node_study.py::NodeStudyTest::test_node_price
 topology_study/ptid/tests/test_p2_penalty.py::test_default_penalty_is_the_method
 topology_study/ptid/tests/test_score_bounds.py::ScoreBoundsTest::test_fixed_price_changes_only_penalty"
DESELECT=$(for t in $P2ENV; do echo -n "--deselect $t "; done)

# ------------------------------------------------------------------ 0. preflight
{
echo "start $(utc) P0S-2 smoke, commit $C, run dir $R, slots $SLOTS (box $BOX), gate ${GATE:-none}"
pre() { step "$@" || { echo "PREFLIGHT FAILED: $1 $(utc)"; echo "exit 1 $(utc)"; exit 1; }; }
pre g_env 0 must "python -c 'import sys, gurobipy; print(sys.prefix, gurobipy.gurobi.version())'; ls -d ../data/nonsynthetic_eu_lv_20261123/extracted/Sim_files_190128_OK_V0/RunDss ../data/ieee_eu_lv_20261206 ../outputs/topology_study/edp_profiles.npz ../data_external/pvgis_oviedo_2019/south.csv standalone/data/edp_profiles.npz" \
    "has $L/g_env.log '(13, 0, 0)' && has $L/g_env.log Topo311 && hasnt $L/g_env.log 'No such file'"
pre g_inputs 0 must "md5sum $ST $PL $EN $P0S/check_WG_bat_s81.json $S96" \
    "md5is $ST ef7130dd4569f53b5625c7f6410a9b80 && md5is $PL e13fed869902b3863370bfa6b305ec37 && md5is $EN 15b842b98ae1342410d835b88dc9cb28 && md5is $P0S/check_WG_bat_s81.json 8e11d9d491631a2f40bd2fae056127c2 && nrows $ST 4 && nrows $PL 4 && md5is $S96 56dc5a42aefbcff3202130ae0b78c7af && nrows $S96 96"
pre g_tests 0 must "PTID_P0_STRICT=1 python -B -m pytest -q -p no:cacheprovider -rs $TESTS" \
    "tail -n 1 $L/g_tests.log | grep -Eq '^[0-9]+ passed' && ! tail -n 1 $L/g_tests.log | grep -Eq 'skipped|failed|error|deselected'"
pre g_suite 0 must "python -B -m pytest -q -p no:cacheprovider -rs ptid/tests $DESELECT" \
    "tail -n 1 $L/g_suite.log | grep -Eq '^[0-9]+ passed.* 3 deselected' && ! tail -n 1 $L/g_suite.log | grep -Eq 'failed|error'"
pre g_set_x0 0 must "python -B $D/preflight.py settings --step x0 --passive-days 8 --seeds 81 --arms WG,WGB,W0,W0N,SB --world-cases --commit $C" \
    "has $L/g_set_x0.log 'PREFLIGHT PASSED settings step=x0 passive_days=8 penalty=p2 eta_hours=None world=battery v1'"
for k in proposed:$D3 noord:$D3 rand-h:$D3 rand-f:$D3 exc:$D3 fq:$D3,FREEZE_QUESTIONS=1 uw:$D3,STAKES=0; do
    pre g_set_${k%%:*} 0 must "$(pfs --overrides ${k#*:} --kind ${k%%:*})" \
        "has $L/g_set_${k%%:*}.log 'PREFLIGHT PASSED settings step=day passive_days=5 penalty=p2 eta_hours=120 world=battery v1 kind=${k%%:*}'"
done
pre g_set_end 0 must "PTID_ETA_HOURS=$ETA5 python -B $D/preflight.py settings --step end --passive-days 5 --seeds 81 --input $PL --commit $C" \
    "has $L/g_set_end.log 'PREFLIGHT PASSED settings step=end'"
pre g_set_start 0 must "PTID_ETA_HOURS=$ETA5 python -B $D/preflight.py settings --step start --passive-days 5 --seeds 81 --commit $C" \
    "has $L/g_set_start.log 'PREFLIGHT PASSED settings step=start'"
pre g_set_d4start 0 must "PTID_ETA_HOURS=$ETA4 python -B $D/preflight.py settings --step start --passive-days 4 --seeds 81 --world-cases --commit $C" \
    "has $L/g_set_d4start.log 'PREFLIGHT PASSED settings step=start passive_days=4 penalty=p2 eta_hours=96 world=battery v1'"
pre g_set_d4day 0 must "PTID_ETA_HOURS=$ETA4 python -B $D/preflight.py settings --step day --passive-days 4 --seeds 81 --overrides $D3 --kind proposed --commit $C" \
    "has $L/g_set_d4day.log 'PREFLIGHT PASSED settings step=day passive_days=4 penalty=p2 eta_hours=96 world=battery v1 kind=proposed'"
pre g_rows_starts 0 must "python -B $D/preflight.py rows $ST --step start --passive-days 5 --expect 4 --start-arm WG" \
    "has $L/g_rows_starts.log 'PREFLIGHT PASSED rows starts_WG_s81sub.jsonl step=start passive_days=5 n=4'"
pre g_rows_days 0 must "python -B $D/preflight.py rows $PL --step day --passive-days 5 --expect 4 --start-arm WG --kind proposed" \
    "has $L/g_rows_days.log 'PREFLIGHT PASSED rows x5_WG_bat_s81.jsonl step=day passive_days=5 n=4 kind=proposed worlds=battery:4'"
step g_rows_oldend 0 info "python -B $D/preflight.py rows $PL --step day --passive-days 5 --expect 4 --start-arm WG --end $EN --allow-meter-reuse"
echo "PREFLIGHT PASSED $(utc) commit $C: strict P0 list $(tail -n 1 $L/g_tests.log 2>/dev/null); whole suite $(tail -n 1 $L/g_suite.log 2>/dev/null)"
} 2>&1 | tee -a $PLOG
[ -n "$DRYRUN" ] || grep -q "^PREFLIGHT PASSED" $PLOG || exit 1
# FQ and UW (track A's step 5): the 2 cases with the most question rebuilds in P0S-1's days (targets.asks; ties by name)
FQC=$(python -B - $PL <<'PY'
import json, sys
rows = [json.loads(x) for x in open(sys.argv[1]) if x.strip()]
asks = sorted((-(r["splits"]["1"]["days"][0]["targets"].get("asks") or 0), r["feeder"]) for r in rows)[:2]
print(",".join(n for _, n in asks))
PY
)
echo "FQ/UW cases (the most question rebuilds in P0S-1's days): $FQC" | tee -a $PLOG
[ "$(echo "$FQC" | tr ',' '\n' | grep -c '^main_edp_dev_.*_s81$')" = 2 ] || { echo "no FQ/UW cases: $FQC"; exit 1; }

# ------------------------------------------------------------------ the chains
rand_day() {                # NAME RULE KIND: a RAND rep-1 day on the registered fill "repair" (A2) and its checks
    step ${1,,} 4 must "$(day $ST $R/x5_$1_s81.jsonl 4 1 all $D3 --arm VAL0 --baseline $2:$PL:1)" \
        "$(replayed $1 4 ${1,,}) && has $L/${1,,}.log 'fill repair'" "$R/x5_$1_s81.jsonl" || return $?
    step ${1,,}_part 0 must "$(partic $1 4)" "has $L/${1,,}_part.log 'PARTICIPANTS CHECK PASSED'" || return $?
    step ${1,,}_rows 0 must "$(pfr $R/x5_$1_s81.jsonl --expect 4 --kind $3)" \
        "has $L/${1,,}_rows.log 'kind=$3 worlds=battery:4 fill=repair'" || return $?
    step ${1,,}_dpre 0 must "$(dual_pre $1 $3)" || return $?
    step ${1,,}_dual 4 must "$(dual $1)" "has $L/${1,,}_dual.log 'written'" "$R/end_$1_s81.json" || return $?
    step ${1,,}_end 0 must "$(dual_end $1 $3)" || return $?
}
chain_rand() { rand_day RAND-H1 RAND-H rand-h; }
chain_randf() { rand_day RAND-F1 RAND-F rand-f; }
chain_exc() {
    step exc1 4 must "$(day $ST $R/x5_EXC1_s81.jsonl 4 1 all $D3 --arm VAL0 --baseline EXC:$PL:1)" \
        "$(replayed EXC1 4 exc1)" "$R/x5_EXC1_s81.jsonl" || return $?
    step exc1_part 0 must "$(partic EXC1 4)" "has $L/exc1_part.log 'PARTICIPANTS CHECK PASSED'" || return $?
    step exc1_rows 0 must "$(pfr $R/x5_EXC1_s81.jsonl --expect 4 --kind exc)" || return $?
    step exc1_dpre 0 must "$(dual_pre EXC1 exc)" || return $?
    step exc1_dual 4 must "$(dual EXC1)" "has $L/exc1_dual.log 'written'" "$R/end_EXC1_s81.json" || return $?
    step exc1_end 0 must "$(dual_end EXC1 exc)" || return $?
}
chain_cmp() {               # info only: the labelled comparisons, never a reported baseline, no DUAL
    local x rule kind
    for x in RAND-H1L:RAND-H:rand-h RAND-F1L:RAND-F:rand-f; do
        IFS=: read -r x rule kind <<< "$x"
        step ${x,,} 4 info "$(day $ST $R/x5_${x}_s81.jsonl 4 1 all $D3 --arm VAL0 --baseline $rule:$PL:1 --fill largest)" \
            "$(replayed $x 4 ${x,,}) && has $L/${x,,}.log 'fill largest'" "$R/x5_${x}_s81.jsonl" || return $?
        step ${x,,}_part 0 info "$(partic $x 4)" "has $L/${x,,}_part.log 'PARTICIPANTS CHECK PASSED'" || return $?
        step ${x,,}_rows 0 info "$(pfr $R/x5_${x}_s81.jsonl --expect 4 --kind $kind --fill largest)" \
            "has $L/${x,,}_rows.log 'fill=largest (the labelled spend comparison)'" || return $?
    done
    step exc1w10 4 info "$(day $ST $R/x5_EXC1w10_s81.jsonl 4 1 all $D3,EXC_TOL_KW=0.01 --arm VAL0 --baseline EXC:$PL:1)" \
        "$(replayed EXC1w10 4 exc1w10)" "$R/x5_EXC1w10_s81.jsonl" || return $?
    step exc1w10_part 0 info "$(partic EXC1w10 4)" "has $L/exc1w10_part.log 'PARTICIPANTS CHECK PASSED'" || return $?
}
chain_noord() {
    step noord_starts 0 must "python -B $D/noord_starts.py $ST $R/starts_noord_s81.jsonl" \
        "has $L/noord_starts.log '4 NOORD starts (cap_day 0)'" "$R/starts_noord_s81.jsonl" || return $?
    step noord_srows 0 must "python -B $D/preflight.py rows $R/starts_noord_s81.jsonl --step start --passive-days 5 --expect 4 --start-arm WG --kind noord" || return $?
    step noord_pre 0 must "$(pfs --overrides $D3 --kind noord)" || return $?
    step noord 4 must "$(day $R/starts_noord_s81.jsonl $R/x5_NOORD_s81.jsonl 4 1 all $D3 --arm VAL0)" \
        "$(replayed NOORD 4 noord)" "$R/x5_NOORD_s81.jsonl" || return $?
    step noord_rows 0 must "$(pfr $R/x5_NOORD_s81.jsonl --expect 4 --kind noord)" || return $?
    step noord_part 0 must "$(partic NOORD 4 --no-orders)" \
        "has $L/noord_part.log '(NOORD: no order expected)' && has $L/noord_part.log 'PARTICIPANTS CHECK PASSED'" || return $?
    step noord_check 1 must "PTID_ETA_HOURS=$ETA5 python -B $D/noord_check.py $R/x5_NOORD_s81.jsonl --expect 4" \
        "has $L/noord_check.log 'NOORD CHECK PASSED'" || return $?
    step noord_live 4 must "for f in $CASES; do PTID_ETA_HOURS=$ETA5 python -B $D/noord_check.py $R/x5_NOORD_s81.jsonl --live --feeders \$f --expect 1 > $L/noord_live_\$f.log 2>&1 & done; wait; for f in $CASES; do tail -n 2 $L/noord_live_\$f.log; done" \
        "for f in $CASES; do has $L/noord_live_\$f.log 'NOORD CHECK PASSED' || exit 1; done" || return $?
    step noord_dpre 0 must "$(dual_pre NOORD noord)" || return $?
    step noord_dual 4 must "$(dual NOORD)" "has $L/noord_dual.log 'written'" "$R/end_NOORD_s81.json" || return $?
    step noord_end 0 must "$(dual_end NOORD noord)" || return $?
}
chain_fquw() {
    step fq_pre 0 must "$(pfs --overrides $D3,FREEZE_QUESTIONS=1 --kind fq)" || return $?
    step uw_pre 0 must "$(pfs --overrides $D3,STAKES=0 --kind uw)" || return $?
    step fquw 4 must "$(day $ST $R/x5_FQ_s81.jsonl 2 1 $FQC $D3,FREEZE_QUESTIONS=1 --arm VAL0) > $L/fq_day.log 2>&1 & $(day $ST $R/x5_UW_s81.jsonl 2 1 $FQC $D3,STAKES=0 --arm VAL0) > $L/uw_day.log 2>&1 & wait; tail -n 3 $L/fq_day.log $L/uw_day.log" \
        "nrows $R/x5_FQ_s81.jsonl 2 && nrows $R/x5_UW_s81.jsonl 2 && has $L/fq_day.log '2 days to replay' && has $L/uw_day.log '2 days to replay' && [ \$(grep -c 'asks 0,' $L/fq_day.log) = 2 ] && hasnt $L/fq_day.log 'not replayed|Traceback' && hasnt $L/uw_day.log 'not replayed|Traceback'" \
        "$R/x5_FQ_s81.jsonl $R/x5_UW_s81.jsonl" || return $?
    step fq_rows 0 must "$(pfr $R/x5_FQ_s81.jsonl --expect 2 --kind fq)" || return $?
    step uw_rows 0 must "$(pfr $R/x5_UW_s81.jsonl --expect 2 --kind uw)" || return $?
    step fquw_part 0 must "python -B $D/participants_check.py $R/x5_FQ_s81.jsonl $R/x5_UW_s81.jsonl --expect 4" \
        "has $L/fquw_part.log 'PARTICIPANTS CHECK PASSED'" || return $?
}
chain_dualp() {
    step dualp 4 must "PTID_ETA_HOURS=$ETA5 python -B $D/leader_fixed.py $R/end_WG_P0S1days_s81.json $PL --dual --arms D --loop-arm WG --certs --whole-tree --audit --workers 4" \
        "has $L/dualp.log 'written'" "$R/end_WG_P0S1days_s81.json" || return $?
    step dualp_end 0 must "python -B $D/preflight.py rows $PL --step day --passive-days 5 --expect 4 --start-arm WG --kind proposed --end $R/end_WG_P0S1days_s81.json --loop-arm WG" || return $?
    step dualp_vs_p0s1 0 info "python -B - $EN $R/end_WG_P0S1days_s81.json <<'PY'
import json, sys
old, new = (json.load(open(p)) for p in sys.argv[1:3])
same = 0
for k in sorted(old):
    o, n = old[k], new[k]
    t = sorted(map(tuple, o['trees']['D'])) == sorted(map(tuple, n['trees']['D']))
    same += t
    print(k[13:], 'D tree equal' if t else 'D TREE DIFFERS', 'path', o['why']['D']['path'], n['why']['D']['path'],
          'H', o['why']['D']['H'], n['why']['D']['H'], 'cert_source', n['cert_source']['D'].get('reason'),
          'full_wrong', (n['cert_source']['D'].get('full') or {}).get('full_wrong'),
          'node_h', {s: (v.get('proved'), v.get('stopped')) for s, v in n['node_h'].items()})
print('DUAL with --whole-tree --audit: D trees equal to P0S-1 in', same, 'of', len(old))
sys.exit(0 if same == len(old) else 1)
PY"
}
e2() {                      # ARM: E2 at 8 + 0 on A1_0 s81, then its rows' preflight
    step e2_$1 1 must "python -B ptid/runs/main_cases.py run --loads edp --layouts A1 --per-seed 1 --limits mid --budget 12,2000,30000,20000 --days 8 --seeds 81 --arms $1 --out $R/e2_d8_$1_A10_s81.jsonl --workers 1" \
        "nrows $R/e2_d8_$1_A10_s81.jsonl 1" "$R/e2_d8_$1_A10_s81.jsonl" || return $?
    step e2_$1_rows 0 must "python -B $D/preflight.py rows $R/e2_d8_$1_A10_s81.jsonl --step x0 --passive-days 8 --expect 1 --arms $1 --commit $C" || return $?
}
chain_e2_WG() { e2 WG; }
chain_e2_WGB() { e2 WGB; }
chain_e2_W0() { e2 W0; }
chain_e2_W0N() { e2 W0N; }
W="python -B $D/edp_wg.py --commit $C"
WR="$W run preflight.py rows"           # track B's rows preflight through the wrapper (its EDP registration)
chain_edp() {
    step edp_cases 1 must "$W cases --data" "has $L/edp_cases.log 'EDP CASES OK: 16 built, 16 checked against E15'" || return $?
    step edp_refusals 0 must "refused 'F35 is a reserved hold-out feeder' $W cases --layouts F35 && refused '--commit 0000000' python -B $D/edp_wg.py --commit 0000000 cases --layouts F83 && refused 'runs main_cases run and summary only' $W mc full --loads edp --layouts F83 --days 6 && refused 'only as two tokens' PTID_ETA_HOURS=$ETA5 $W day starts cases:dev:F83:81:2:WG $R/never_starts.jsonl 1 1 all --days 6 --arm=WG && [ ! -e $R/never_starts.jsonl ]" || return $?
    step edp_d8 1 must "$W mc run --loads edp --layouts F100 --per-seed 1 --limits mid --budget 12,2000,30000,20000 --days 8 --seeds 81 --arms WG,SB --out $R/edp_smoke_d8_F100_s81.jsonl --workers 1" \
        "nrows $R/edp_smoke_d8_F100_s81.jsonl 1 && has $L/edp_d8.log 'PREFLIGHT PASSED settings step=x0 passive_days=8' && has $L/edp_d8.log 'EDP PREFLIGHT PASSED mc step=x0'" \
        "$R/edp_smoke_d8_F100_s81.jsonl" || return $?
    step edp_d8_rows 0 must "$WR $R/edp_smoke_d8_F100_s81.jsonl --step x0 --passive-days 8 --expect 1 --arms WG,SB --commit $C" \
        "has $L/edp_d8_rows.log 'PREFLIGHT PASSED rows edp_smoke_d8_F100_s81.jsonl step=x0 passive_days=8 n=1'" || return $?
    step edp_wrong 1 must "$W wrong $R/edp_smoke_d8_F100_s81.jsonl --workers 1" \
        "has $L/edp_wrong.log 'EDP PREFLIGHT PASSED wrong step=x0' && hasnt $L/edp_wrong.log 'KeyError|differs from the row'" || return $?
}
EPS=$R/edp_starts_WG_F830_s81.jsonl; EPX=$R/edp_x5_WG_F830_s81.jsonl; EPE=$R/edp_end_WG_F830_s81.json
ENS=$R/edp_starts_WGnoord_F830_s81.jsonl; ENX=$R/edp_x5_WGnoord_F830_s81.jsonl; ENE=$R/edp_end_WGnoord_F830_s81.json
F830=main_edp_feeder_F83_0_n51_s81
chain_edpp() {              # edp_wg.py's P1.4 chain (its docstring) on F83_0 s81, the proposed day
    local rc
    step edpp_starts 1 must "PTID_ETA_HOURS=$ETA5 $W day starts cases:dev:F83:81:1:WG $EPS 1 1 all --days 6" \
        "nrows $EPS 1 && has $EPS '\"$F830\"' && has $L/edpp_starts.log 'EDP PREFLIGHT PASSED day step=start X=5 eta_hours=120' && has $L/edpp_starts.log '1 starts to rebuild' && hasnt $L/edpp_starts.log Traceback" \
        "$EPS" \
    && step edpp_srows 0 must "$WR $EPS --step start --passive-days 5 --expect 1 --start-arm WG --commit $C" \
        "has $L/edpp_srows.log 'PREFLIGHT PASSED rows edp_starts_WG_F830_s81.jsonl step=start passive_days=5 n=1'"
    rc=$?
    if [ $rc != 0 ]; then mark edpp_starts_bad; return $rc; fi
    mark edpp_starts_ok                 # chain edpn (the NOORD part) starts from here
    step edpp_day 1 must "PTID_ETA_HOURS=$ETA5 $W day $EPS $EPX 1 1 all $D3 --arm VAL0" \
        "nrows $EPX 1 && has $L/edpp_day.log 'EDP PREFLIGHT PASSED day step=day X=5 eta_hours=120' && has $L/edpp_day.log '1 days to replay' && hasnt $L/edpp_day.log 'not replayed|Traceback'" \
        "$EPX" || return $?
    step edpp_rows 0 must "$WR $EPX --step day --passive-days 5 --expect 1 --kind proposed --start-arm WG --commit $C" \
        "has $L/edpp_rows.log 'PREFLIGHT PASSED rows edp_x5_WG_F830_s81.jsonl step=day passive_days=5 n=1 kind=proposed'" || return $?
    step edpp_part 0 must "$W participants $EPX --expect 1" "has $L/edpp_part.log 'PARTICIPANTS CHECK PASSED'" || return $?
    step edpp_dual 1 must "PTID_ETA_HOURS=$ETA5 $W dual $EPE $EPX --dual --arms D --loop-arm WG --certs --whole-tree --audit --workers 1" \
        "has $L/edpp_dual.log 'EDP PREFLIGHT PASSED dual step=end X=5 eta_hours=120' && has $L/edpp_dual.log 'written'" "$EPE" || return $?
    step edpp_dcheck 0 must "$W dual-check $EPE --expect 1" "has $L/edpp_dcheck.log 'DUAL CHECK PASSED'" || return $?
    step edpp_end 0 must "$WR $EPX --step day --passive-days 5 --expect 1 --kind proposed --start-arm WG --end $EPE --loop-arm WG --commit $C" \
        "has $L/edpp_end.log 'PREFLIGHT PASSED rows edp_x5_WG_F830_s81.jsonl' && has $L/edpp_end.log 'loop=WG'" || return $?
    step edpp_wrong 1 must "PTID_ETA_HOURS=$ETA5 $W wrong $EPX --workers 1" \
        "has $L/edpp_wrong.log 'PREFLIGHT PASSED settings step=end passive_days=5 penalty=p2 eta_hours=120' && has $L/edpp_wrong.log ' kind=proposed arms=' && has $L/edpp_wrong.log 'EDP PREFLIGHT PASSED wrong step=end X=5 eta_hours=120' && hasnt $L/edpp_wrong.log 'KeyError|differs from the row|Traceback'" || return $?
}
chain_edpn() {              # the NOORD part of edp_wg.py's P1.4 chain on edpp's start (decision 4: rebuilt and live;
                            # needs chain edpp in CHAINS: it waits for edpp's marker)
    waitmark edpp_starts_ok edpp_starts_bad || return $?
    step edpn_copy 0 must "$W run noord_starts.py $EPS $ENS" "has $L/edpn_copy.log '1 NOORD starts (cap_day 0)'" "$ENS" || return $?
    step edpn_srows 0 must "$WR $ENS --step start --passive-days 5 --expect 1 --start-arm WG --kind noord --commit $C" \
        "has $L/edpn_srows.log 'PREFLIGHT PASSED rows edp_starts_WGnoord_F830_s81.jsonl step=start passive_days=5 n=1 kind=noord'" || return $?
    step edpn_day 1 must "PTID_ETA_HOURS=$ETA5 $W day $ENS $ENX 1 1 all $D3 --arm VAL0" \
        "nrows $ENX 1 && has $L/edpn_day.log 'EDP PREFLIGHT PASSED day step=day X=5 eta_hours=120' && has $L/edpn_day.log '1 days to replay' && hasnt $L/edpn_day.log 'not replayed|Traceback'" \
        "$ENX" || return $?
    step edpn_rows 0 must "$WR $ENX --step day --passive-days 5 --expect 1 --kind noord --start-arm WG --commit $C" \
        "has $L/edpn_rows.log 'PREFLIGHT PASSED rows edp_x5_WGnoord_F830_s81.jsonl step=day passive_days=5 n=1 kind=noord'" || return $?
    step edpn_part 0 must "$W participants $ENX --expect 1 --no-orders" \
        "has $L/edpn_part.log '(NOORD: no order expected)' && has $L/edpn_part.log 'PARTICIPANTS CHECK PASSED'" || return $?
    step edpn_check 1 must "PTID_ETA_HOURS=$ETA5 $W run noord_check.py $ENX --expect 1" "has $L/edpn_check.log 'NOORD CHECK PASSED'" || return $?
    step edpn_live 1 must "PTID_ETA_HOURS=$ETA5 $W run noord_check.py $ENX --live --expect 1" "has $L/edpn_live.log 'NOORD CHECK PASSED'" || return $?
    step edpn_dual 1 must "PTID_ETA_HOURS=$ETA5 $W dual $ENE $ENX --dual --arms D --loop-arm WG --certs --whole-tree --audit --workers 1" \
        "has $L/edpn_dual.log 'PREFLIGHT PASSED settings step=end passive_days=5 penalty=p2 eta_hours=120' && has $L/edpn_dual.log ' kind=noord arms=' && has $L/edpn_dual.log 'EDP PREFLIGHT PASSED dual step=end X=5 eta_hours=120' && has $L/edpn_dual.log 'written'" "$ENE" || return $?
    step edpn_dcheck 0 must "$W dual-check $ENE --expect 1" "has $L/edpn_dcheck.log 'DUAL CHECK PASSED'" || return $?
    step edpn_end 0 must "$WR $ENX --step day --passive-days 5 --expect 1 --kind noord --start-arm WG --end $ENE --loop-arm WG --commit $C" \
        "has $L/edpn_end.log 'PREFLIGHT PASSED rows edp_x5_WGnoord_F830_s81.jsonl step=day passive_days=5 n=1 kind=noord' && has $L/edpn_end.log 'end=edp_end_WGnoord_F830_s81.json loop=WG'" || return $?
    step edpn_wrong 1 must "PTID_ETA_HOURS=$ETA5 $W wrong $ENX --workers 1" \
        "has $L/edpn_wrong.log 'PREFLIGHT PASSED settings step=end passive_days=5 penalty=p2 eta_hours=120' && has $L/edpn_wrong.log ' kind=noord arms=' && has $L/edpn_wrong.log 'EDP PREFLIGHT PASSED wrong step=end X=5 eta_hours=120' && hasnt $L/edpn_wrong.log 'KeyError|differs from the row|Traceback'" || return $?
}
D4S=$R/starts_d4_WG_s81.jsonl; D4X=$R/x4_WG_s81.jsonl; D4E=$R/end_d4_WG_s81.json
chain_d4() {                # D7's 4 + 1 path on two cases: a pipeline check, not a result
    step d4_noise 0 must "python -B $D/preflight.py noise --hours $ETA4 --names $D4CASES" \
        "has $L/d4_noise.log 'undefined at 96 h without the load: 0 of 2 cases'" || return $?
    step d4_spre 0 must "PTID_ETA_HOURS=$ETA4 python -B $D/preflight.py settings --step start --passive-days 4 --seeds 81 --commit $C" \
        "has $L/d4_spre.log 'PREFLIGHT PASSED settings step=start passive_days=4 penalty=p2 eta_hours=96'" || return $?
    step d4_starts 2 must "PTID_ETA_HOURS=$ETA4 python -B $D/day_replay.py starts cases:dev:A1,M1:81:1:WG $D4S 2 1 all --days 5" \
        "nrows $D4S 2 && has $D4S '\"main_edp_dev_A1_0_n52_s81\"' && has $D4S '\"main_edp_dev_M1_0_n52_s81\"' && has $L/d4_starts.log '2 starts to rebuild' && hasnt $L/d4_starts.log Traceback" \
        "$D4S" || return $?
    step d4_srows 0 must "python -B $D/preflight.py rows $D4S --step start --passive-days 4 --expect 2 --start-arm WG --commit $C" \
        "has $L/d4_srows.log 'PREFLIGHT PASSED rows starts_d4_WG_s81.jsonl step=start passive_days=4 n=2'" || return $?
    step d4_pre 0 must "PTID_ETA_HOURS=$ETA4 python -B $D/preflight.py settings --step day --passive-days 4 --seeds 81 --input $D4S --overrides $D3 --kind proposed --commit $C" || return $?
    step d4_day 2 must "PTID_ETA_HOURS=$ETA4 python -B $D/day_replay.py $D4S $D4X 2 1 all $D3 --arm VAL0" \
        "nrows $D4X 2 && has $L/d4_day.log '2 days to replay' && hasnt $L/d4_day.log 'not replayed|Traceback'" "$D4X" || return $?
    step d4_part 0 must "python -B $D/participants_check.py $D4X --expect 2" "has $L/d4_part.log 'PARTICIPANTS CHECK PASSED'" || return $?
    step d4_rows 0 must "python -B $D/preflight.py rows $D4X --step day --passive-days 4 --expect 2 --start-arm WG --day-arm VAL0 --kind proposed --commit $C" \
        "has $L/d4_rows.log 'PREFLIGHT PASSED rows x4_WG_s81.jsonl step=day passive_days=4 n=2 kind=proposed worlds=battery:2'" || return $?
    step d4_dpre 0 must "PTID_ETA_HOURS=$ETA4 python -B $D/preflight.py settings --step end --passive-days 4 --seeds 81 --input $D4X --commit $C" || return $?
    step d4_dual 2 must "PTID_ETA_HOURS=$ETA4 python -B $D/leader_fixed.py $D4E $D4X --dual --arms D --loop-arm WG --certs --whole-tree --audit --workers 2" \
        "has $L/d4_dual.log 'written'" "$D4E" || return $?
    step d4_end 0 must "python -B $D/preflight.py rows $D4X --step day --passive-days 4 --expect 2 --start-arm WG --day-arm VAL0 --kind proposed --end $D4E --loop-arm WG --commit $C" || return $?
}
BT="python -B $D/builder_tol.py"
BT_SEEDS=${BT_SEEDS:-81}                # the grid's seeds: 81 (the smoke's seed); BT_SEEDS=81,82,83 = track C's (c) as written
BTN=$(( 16 * $(echo $BT_SEEDS | tr ',' '\n' | grep -c .) ))
BTREF="$R/ref_d8_WG_s81.jsonl"; [ "$BT_SEEDS" = 81 ] || BTREF="$BTREF $R/ref_d8_WG_s8286.jsonl"
chain_bt() {
    step bt_refs 0 must "cp $HOMEDIR/runs/WGS/d8_WG_s81.jsonl $R/ref_d8_WG_s81.jsonl && cp $HOMEDIR/runs/WGS/d8_WG_s8286.jsonl $R/ref_d8_WG_s8286.jsonl && cp $HOMEDIR/runs/W/x5_OPT_s81.jsonl $R/ref_x5_OPT_s81.jsonl && md5sum $R/ref_*.jsonl" \
        "md5is $R/ref_d8_WG_s81.jsonl 4160c74a8a9c8b909f94abb0ba20e235 && md5is $R/ref_d8_WG_s8286.jsonl 6f8f6110d6b63c66dc1bd5a0a2ed586b && md5is $R/ref_x5_OPT_s81.jsonl 606e8286b3353cd24daee6db6150e632" || return $?
    step bt_grid 1 must "$BT run --seeds $BT_SEEDS --days 8 --grid --check $BTREF --require-check --out $R/bt_grid_d8.jsonl" \
        "has $L/bt_grid.log 'BUILDER_TOL RUN DONE: $BTN case-points, mode grid, passive data; $BTN reproduced'" "$R/bt_grid_d8.jsonl" || return $?
    step bt_choose_refused 0 must "refused 'BUILDER_TOL REFUSED: not a registration' $BT choose $R/bt_grid_d8.jsonl --out $R/bt_never_tol.json && [ ! -e $R/bt_never_tol.json ]" || return $?
    step bt_choose 0 must "$BT choose $R/bt_grid_d8.jsonl --out $R/bt_smoke_tol_d8.json --partial > $R/bt_smoke_choose_d8.md; rc=\$?; tail -n 3 $R/bt_smoke_choose_d8.md; exit \$rc" \
        "has $R/bt_smoke_choose_d8.md PARTIAL" "$R/bt_smoke_tol_d8.json $R/bt_smoke_choose_d8.md" || return $?
    step bt_table 0 must "$BT table $R/bt_grid_d8.jsonl > $R/bt_smoke_table_d8.md" "has $R/bt_smoke_table_d8.md original" "$R/bt_smoke_table_d8.md" || return $?
    step bt_refusals 0 must "refused 'BUILDER_TOL REFUSED' $BT run --seeds 84 --days 8 --tol-file $R/bt_smoke_tol_d8.json --out $R/bt_never.jsonl && [ ! -e $R/bt_never.jsonl ] && refused 'BUILDER_TOL REFUSED: --probed with --grid' $BT run --probed $R/ref_x5_OPT_s81.jsonl --names main_edp_dev_A1_0_n52_s81 --grid --out $R/bt_never2.jsonl && refused 'BUILDER_TOL REFUSED: probed data take the fixed tolerances only' PTID_BUILDER_TOL=rnj=0.04,rg=0.16 $BT run --probed $R/ref_x5_OPT_s81.jsonl --names main_edp_dev_A1_0_n52_s81 --out $R/bt_never3.jsonl && [ ! -e $R/bt_never2.jsonl ] && [ ! -e $R/bt_never3.jsonl ] && refused 'exists (choose never overwrites' $BT choose $R/bt_grid_d8.jsonl --out $R/bt_smoke_tol_d8.json --partial" || return $?
    step bt_probed_opt 1 must "$BT run --probed $R/ref_x5_OPT_s81.jsonl --names main_edp_dev_A1_0_n52_s81,main_edp_dev_A2p_0_n74_s81 --out $R/bt_probed_OPT_s81.jsonl" \
        "has $L/bt_probed_opt.log 'BUILDER_TOL RUN DONE: 2 case-points, mode original, probed data'" "$R/bt_probed_OPT_s81.jsonl" || return $?
    step bt_probed_p0s1 1 must "$BT run --probed $PL --out $R/bt_probed_WGbat_s81.jsonl" \
        "has $L/bt_probed_p0s1.log 'BUILDER_TOL RUN DONE: 4 case-points, mode original, probed data'" "$R/bt_probed_WGbat_s81.jsonl" || return $?
}
CHAINS=${CHAINS:-edpp edpn d4 edp bt e2_WG e2_WGB e2_W0 e2_W0N rand randf exc noord dualp fquw cmp}
echo "chains $CHAINS start $(utc)"
for c in $CHAINS; do if [ -n "$DRYRUN" ]; then run_chain $c; else run_chain $c & sleep 5; fi; done
wait
echo "all chains ended $(utc): $(for c in $CHAINS; do echo -n "$c "; [ -n "$DRYRUN" ] || grep -h '^exit\|^stopped' $R/chain_$c.log | tail -n 1 | cut -d' ' -f1-2 | tr '\n' ' '; done)"

# ------------------------------------------------------------------ final readouts (0 slots; every step runs, a failed
# "must" step makes the chain exit 1 at its end)
chain_final() {
    local rc=0
    step ratio_prov 0 must "python -B $D/baseline_ratio.py $PL $R/x5_RAND-H1_s81.jsonl $R/x5_RAND-F1_s81.jsonl $R/x5_EXC1_s81.jsonl --reps 1" \
        "nrows $R/x5_RAND-H1_s81.jsonl 4 && nrows $R/x5_RAND-F1_s81.jsonl 4 && nrows $R/x5_EXC1_s81.jsonl 4 && has $L/ratio_prov.log 'BASELINE CHECK PASSED' && hasnt $L/ratio_prov.log 'PROBLEM|Traceback|\(largest\)|\(no fill\)'" || rc=1
    step ratio_gate 0 info "python -B $D/baseline_ratio.py $PL $R/x5_RAND-H1_s81.jsonl $R/x5_RAND-F1_s81.jsonl $R/x5_EXC1_s81.jsonl --gate 0.95 --reps 1" \
        "nrows $R/x5_RAND-H1_s81.jsonl 4 && nrows $R/x5_RAND-F1_s81.jsonl 4 && has $L/ratio_gate.log 'BASELINE CHECK PASSED'"
    step ratio_largest 0 info "python -B $D/baseline_ratio.py $PL $R/x5_RAND-H1L_s81.jsonl $R/x5_RAND-F1L_s81.jsonl --reps 1" \
        "nrows $R/x5_RAND-H1L_s81.jsonl 4 && nrows $R/x5_RAND-F1L_s81.jsonl 4 && has $L/ratio_largest.log 'RAND-H (largest)' && hasnt $L/ratio_largest.log 'PROBLEM|Traceback'"
    step ratio_exc10 0 info "python -B $D/baseline_ratio.py $PL $R/x5_EXC1w10_s81.jsonl --reps 1" \
        "nrows $R/x5_EXC1w10_s81.jsonl 4 && hasnt $L/ratio_exc10.log 'PROBLEM|Traceback'"
    step e2_readout 0 info "python -B - $R <<'PY'
import json, sys
R = sys.argv[1]
for A in ('WG', 'WGB', 'W0', 'W0N'):
    r = json.loads(open(f'{R}/e2_d8_{A}_A10_s81.jsonl').readline()); x = r['arms'][A]; t = x['trace']; tm = x['timing']
    logs = [p['log'] for p in x['passes']]
    print(A, 'first', t['first']['status'], 'priced', [(l.get('priced') or {}).get('rule') for l in logs], 'reselect', [l['reselect'] for l in logs],
          'wide', x['wide_searches'], 'end', sorted(set(t) & {'root_swap', 'polish', 'after_end', 'prune', 'after_prune'}), 'root_swap', t.get('root_swap'),
          'polish', t.get('polish'), 'certified', x.get('certified'), 'f1', round(x['f1'], 3), 'extra', len(x['extra']),
          'tree=before_end', sorted(map(tuple, x['tree'])) == sorted(map(tuple, t['before_end'])),
          's', round(x['seconds']), 'search_s', round(x['seconds']-tm['end_steps']-tm['prune_decided']), 'end_steps_s', tm['end_steps'])
PY"
    step noise72 0 info "python -B $D/preflight.py noise --hours 72 --rows $S96" "has $L/noise72.log 'PREFLIGHT PASSED noise hours=72 cases=96'"
    step noise96 0 info "python -B $D/preflight.py noise --hours 96 --rows $S96" "has $L/noise96.log 'PREFLIGHT PASSED noise hours=96 cases=96'"
    step reuse_starts 0 must "python -B $D/preflight.py rows $S96 --step start --passive-days 5 --expect 96 --start-arm WG" \
        "md5is $S96 56dc5a42aefbcff3202130ae0b78c7af && has $L/reuse_starts.log 'PREFLIGHT PASSED rows starts_WG_s8186.jsonl step=start passive_days=5 n=96'" || rc=1
    step md5_all 0 must "cd $R && find . -type f ! -name .used ! -name .slot.lock ! -name .stop_p0s2 ! -name '.edpp_starts_*' ! -name md5_P0S2.txt -print0 | sort -z | xargs -0 md5sum > $R/md5_P0S2.txt; wc -l < $R/md5_P0S2.txt" || rc=1
    return $rc
}
run_chain final
[ -n "$DRYRUN" ] && exit 0
bad=$(for c in $CHAINS final; do [ "$(grep -h '^exit\|^stopped' $R/chain_$c.log 2>/dev/null | tail -n 1 | cut -d' ' -f1-2)" = "exit 0" ] || echo -n "$c "; done)
infobad=$(grep -h '^  end .* exit [1-9][0-9]* (info)$' $R/chain_*.log 2>/dev/null | sed 's/^.*\[\(.*\)\] exit \([0-9]*\).*$/\1 (exit \2)/' | tr '\n' ' ')
gate=$(grep -h '^BASELINE CHECK' $L/ratio_gate.log 2>/dev/null | tail -n 1)
echo "P0S-2 smoke ended $(utc): ${bad:+NOT CLEAN: $bad}${bad:-every chain exit 0}; info steps with exit != 0: ${infobad:-none}; D6 gate 0.95 on the registered fill (info): ${gate:-not run}; md5 of $(wc -l < $R/md5_P0S2.txt) outputs in $R/md5_P0S2.txt"
