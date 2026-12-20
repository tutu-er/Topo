#!/bin/bash
# OFC, the seed-81 comparison of the resource models (EXPERIMENTS.md, "Seed-81 comparison of the resource models,
# PLANNED 2026-12-19 16:03 UTC"; the user approved running it, 2026-12-20: "Yes, start it"). Original = battery world v1
# with the leaked power cap: P1.2R's own seed-81 PROP M rows (code a6f837c, PROP's starts, DUAL ends; already run, read
# here). Final = battery 2, cap 2 at the combined head (OF + CAP, exp/prop_ofcap_20261219): PROP's 5 + 1 day and DUAL
# on the same 8 seed-81 M cases (M2p, M2s, M0, M1, draws 0 and 1), from the same starts with P1.2R's prop item commands
# (phaseP1R.sh, prop()), then RAND-H 1, RAND-F 1 and EXC on M2p_1 and M1_0 (days only, plan = the final PROP day of the
# same case) as a mechanism check, as phaseP0smoke.sh's rand_day / exc day steps (fill "repair"). A days and NOORD days
# are not run. PROP = code arm WGT (rows keep the label WGT). Nothing is adopted, frozen or tagged; seeds 81 only.
#
# Code OFC_COMMIT = 90e65e090c3f11abc7c3a21330c907a7d347cff9 (exp/prop_ofcap_20261219, pushed) in the checkout ~/Topo_OFc
# (OFC_TOPO; ~/Topo_OFc<N> for a code-fix retry), made by SETUP=1 when it does not exist:
#   git -C ~/Topo fetch -q origin exp/prop_ofcap_20261219 && git -C ~/Topo worktree add --detach ~/Topo_OFc $OFC_COMMIT
#   ln -s ~/Topo/data ~/Topo_OFc/data; ln -s ~/Topo/outputs ~/Topo_OFc/outputs
#   mkdir -p ~/Topo_OFc/data_external/pvgis_oviedo_2019; cp ~/Topo/data_external/pvgis_oviedo_2019/*.csv there
#   cd ~/Topo_OFc/topology_study/standalone && python setup_data.py
# Inputs: the directory ~/OFCin (OFC_IN), which SETUP=1 makes when it does not exist by copying, read only, PROP's 96
# starts ~/runs/WGT/full/starts_WGT_s8186.jsonl and P1.2R's rows ~/runs/P1/closedR/x5_WGT_<L>_s8182.jsonl and
# end_WGT_<L>_s8182.json for L = M2p M2s M0 M1; every file is checked against its md5 (IMD5 below; P1.2R's md5_P1R.txt)
# before anything runs (SETUP also writes their md5 list md5_OFCin.txt there), and only the s81 rows of P1.2R's files
# are used (g_orig writes them to the run dir). SETUP never touches an existing checkout or input directory.
# Outputs: only new files under the run dir ~/runs/OFC (OFC_DIR; ~/runs/OFC<N> for another try). Never writes in another
# ~/runs or ~/Topo* directory, but SETUP=1 writes ~/Topo/.git (git fetch, worktree add). The box gate: the W queues' lock
# ~/runs/W/.slot.lock, opened read only (without it, a lock of our own in the run dir), as phaseP1R.sh's scheduler.
#
# 0. PREFLIGHT (the gate; nothing else starts unless it passes): the checkout (commit, clean, the data links, the
#    standalone's data), Gurobi 13.0.0 in Topo311, the inputs by md5, the original s81 rows (8 days, 8 DUAL records,
#    copied line for line into the run dir), the strict affected tests in the checkout (PTID_PENALTY=p2,
#    PTID_P0_STRICT=1: every test passes, nothing skipped, failed or deselected; the 32 files of the combined head's
#    run), preflight.py settings for every step kind (PROP's day with --world-cases, RAND-H's, RAND-F's and EXC's day,
#    PROP's DUAL end with arms WG,WGT; each "world=battery v2 cap v2"), preflight.py rows on the starts copy (96 rows
#    of code a6f837c, versions=b1/c1:96: the days replay them in battery 2, cap 2). Each item step has its own preflight before it, and every final M day's rows preflight
#    must say versions=b2/c2 (battery 2, cap 2) on every row.
# Then the lanes (OFC_LANES, default 10) pull ITEMS from one queue (mkdir claims an item once); each step takes its
# processes as slots under the box gate: ours at most OFC_SLOTS (default 16) and the box's busy python processes + the
# step's at most 62.
# ITEMS (queue order = priority, M2p first):
#   prop_<L>   (4; L = M2p M2s M0 M1) PROP's 5 + 1 day on the layout's 2 seed-81 cases (draws 0, 1), P1.2R's prop
#              steps: settings (day), the day (day_replay STARTS X 2 1 <the 2 names> START_CLIMB=0,SWITCH_CLIMB=0
#              --arm VAL0, PTID_ETA_HOURS=120), participants_check, rows (proposed, battery 2, cap 2), then the marker
#              .day_<L> (its days are the baselines' plan), settings (end), DUAL (leader_fixed --dual --arms D
#              --loop-arm WG --dual-limits WGT --certs --whole-tree --audit), rows --end (--dual-limits WGT), settings,
#              wrong_cert_check (no row skipped).
#   rh_<c>, rf_<c>, exc_<c>   (6; c = M2p_1 M1_0) a day only, as phaseP0smoke.sh's rand_day / exc day step: settings
#              (day, kind rand-h / rand-f / exc), the day (day_replay STARTS X 1 1 <the name> D3 --arm VAL0 --baseline
#              RULE:PLAN:1; RAND: the registered fill "repair", the default), participants_check, rows (kind, battery 2,
#              cap 2; RAND: fill=repair). PLAN = prop_<L>'s day file x5_WGT_<L>_s81.jsonl; an item waits for .day_<L>
#              and is skipped if prop_<L> ended without it.
# FINAL (0 slots; every step runs; a failed "must" makes chain final exit 1; a family not wholly in CHAINS is skipped):
#   the merged PROP files x5_WGT_M_s81.jsonl and end_WGT_M_s81.json (8 each) with their rows preflight (--end,
#   --dual-limits WGT, versions=b2/c2:8); of_check (info steps: a violation is a finding, read by the readout) on the
#   final PROP days (ofc_prop.json), on the baseline days with --plan the final PROP days (ofc_base.json: r_S) and on
#   the original s81 days (ofc_orig.json: own-range and resized blocks); the readout READ_OFC.md (+ .json): case by case
#   original (battery 1, cap 1) against final (battery 2, cap 2): MAST first, cabinet lines, false lines, the trees,
#   committed and settled CNY, delivered kWh, orders, the solver check (DUAL's node MIQPs proved / stopped, the stopped
#   gaps in H against m = 4.6, the differences resting on a stopped solve), of_check's counts and the cap-binding hours;
#   the baselines (feasibility, r_S against the plan, delivered and settled); then the plan's four "material" criteria,
#   each met or not met. md5_OFC.txt (every output) and COPY_OFC.txt (the copies-ready list with md5).
# TIME (job-h; from P1.2R's own s81 rows, made on a loaded box): PROP days 5.6 (M2p 2.6, M2s 1.4, M0 0.9, M1 0.7), DUAL
# 2.2, wrong about 0.4; the baseline days about 6 (3 x M2p_1's 1.5 h, 3 x M1_0's 0.4 h); the tests 0.12 (739 passed in
# 7 min on the idle box, 2026-12-20), of_check (20 s for the 8 original days) and the readout under 0.1: about 14 job-h
# (12-20; the v2 menus may change the order solves' times). At 16 slots every item runs at once (at most 14 processes):
# about 3.5-4.5 h wall, the critical path the preflight (8 min), prop_M2p's day (M2p_1, about 1.5 h), then M2p_1's
# baseline days (about 1.5 h, beside prop_M2p's DUAL), then FINAL.
#
# Launch, in a clean shell, from the directory holding this script (e.g. ~/OFCrun; the line unsets every variable this
# script reads, so no setting from another launch leaks in; an option goes on the line itself, after the unset; an
# existing run dir is refused):
#   unset CHAINS SETUP DRYRUN SCHEDTEST PREONLY ${!OFC_*}; RD=~/runs/OFC; if [ -e $RD ]; then echo "$RD exists: not \
#   launched"; else mkdir -p $RD && cp phaseOFC.sh $RD/ && cd ~ && OFC_DIR=$RD \
#   OFC_COMMIT=90e65e090c3f11abc7c3a21330c907a7d347cff9 SETUP=1 nohup bash $RD/phaseOFC.sh > $RD/phaseOFC.log 2>&1 & fi
#   (DRYRUN=1 prints every step and the queue and writes nothing (no SETUP); PREONLY=1 runs the preflight for real and
#   stops (OFC_DIR and OFC_IN may then also be ~/readouts/OF/ofc_pre<...> and ~/readouts/OF/OFCin<...>);
#   OFC_SLOTS=N: our processes at most, default 16, at least 2; OFC_LANES=N, 1 to 16, default 10; CHAINS="...": a
#   subset of the items, in queue order (a baseline item needs its prop item).)
# Scheduler test, once on the server before the launch: SCHEDTEST=1 bash phaseOFC.sh (about 5 min; a new mktemp
# directory and a lock of its own: 3 lanes pull three 1-slot items of 90 s at SLOTS=2, HOLD=5, the third waiting for
# the first's marker; it ends "SCHEDULER TEST PASSED", exit 0, or "SCHEDULER TEST FAILED", exit 1).
# PAUSE / ABORT (no resume): touch $RD/.stop_ofc: each lane stops before its next step that takes slots (a running step
# finishes), the final chain still runs. A stopped or failed item is rerun only in a new run dir OFC<N> with CHAINS
# naming it.
# Logs: chain_preflight.log, chain_lane<i>.log (claims, item exits), chain_<item>.log (ends "exit 0" / "exit 1" /
# "stopped"), chain_final.log, logs/<step>.log, .claimed and .ended, phaseOFC.log (its last line: "OFC ended <UTC>:
# every chain exit 0; ..." or "OFC ended <UTC>: NOT CLEAN: <chains>; ...", with the rows, of_check's verdicts, the
# material verdict and the md5 and copy lists).
HOMEDIR=${OFC_HOME:-/home/ubuntu}       # (OFC_HOME: a local DRYRUN test only)
TOPO=${OFC_TOPO:-$HOMEDIR/Topo_OFc}
TS=$TOPO/topology_study
IN=${OFC_IN:-$HOMEDIR/OFCin}
R=${OFC_DIR:-$HOMEDIR/runs/OFC}
SLOTS=${OFC_SLOTS:-16}; LANES=${OFC_LANES:-10}; BOX=62; HOLD=90
STOPF=$R/.stop_ofc
D=experiments/node_miqp/diagnostics
D3=START_CLIMB=0,SWITCH_CLIMB=0
ETA=120                                 # PTID_ETA_HOURS of every step on 5 + 1 data (24 x 5 passive days, D10)
LAYM="M2p M2s M0 M1"                    # the M layouts, the longest days first
BASES="M2p_1 M1_0"                      # the baselines' cases
declare -A NMET=([M1]=52 [M2s]=68 [M2p]=74 [M0]=55)
declare -A KIND=([rh]=rand-h [rf]=rand-f [exc]=exc)
declare -A RULE=([rh]=RAND-H [rf]=RAND-F [exc]=EXC)
SRC_ST=$HOMEDIR/runs/WGT/full/starts_WGT_s8186.jsonl                    # PROP's 96 starts (phaseWGT96.sh, a6f837c)
ST_COMMIT=a6f837cc0ec5335808efc87e2ed652c96e728444                      # the starts' (and P1.2R's) code
SRC_P1R=$HOMEDIR/runs/P1/closedR                                        # P1.2R's run dir (phaseP1R.sh, a6f837c)
declare -A IMD5=([starts_WGT_s8186.jsonl]=2a7116552030c20d0f58a2c48290f628
    [x5_WGT_M2p_s8182.jsonl]=dc8d219776f29ad7b4b458719ff11fb6 [end_WGT_M2p_s8182.json]=ab2957b74b1f2f7747139b8c317471ae
    [x5_WGT_M2s_s8182.jsonl]=44b3092949887090e634db893fc4f2f3 [end_WGT_M2s_s8182.json]=0a78edf0ad82c6a2eb78ce63d82187d7
    [x5_WGT_M0_s8182.jsonl]=50e70b94beb9012914d26db97fad4bfd [end_WGT_M0_s8182.json]=10fe297807b61aa0eff93a4dc4da4398
    [x5_WGT_M1_s8182.jsonl]=f1efb5a75451fa9fb2e221209e342ca5 [end_WGT_M1_s8182.json]=d4086f6e5d7a6fa4a26462608338dae9)
ST=$IN/starts_WGT_s8186.jsonl
OX=$R/orig_x5_WGT_M_s81.jsonl; OE=$R/orig_end_WGT_M_s81.json           # the original s81 rows (g_orig)
FX=$R/x5_WGT_M_s81.jsonl; FE=$R/end_WGT_M_s81.json                     # the final PROP rows, merged (FINAL)
L=$R/logs
utc() { date -u +%FT%TZ; }
cname() { local x=${1%_*}; echo "main_edp_dev_${x}_${1#*_}_n${NMET[$x]}_s81"; }   # M2p_1 -> main_edp_dev_M2p_1_n74_s81
pnames() { echo "$(cname ${1}_0),$(cname ${1}_1)"; }                    # LAYOUT: its 2 seed-81 cases

# ------------------------------------------------------------------ helpers (phaseP1R.sh's; checks inside steps)
nrows() { local n; n=$(grep -c . "$1" 2>/dev/null); [ "$n" = "$2" ] || { echo "CHECK FAILED: $1 has ${n:-no} rows, not $2"; return 1; }; }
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
take() {                    # N slots: ours + N <= SLOTS and busy + N <= BOX; returns holding the gate on fd 9
    local n=$1 u b l
    while :; do
        [ -e $STOPF ] && return 2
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
    local name=$1 n=$2 mode=$3 c=$4 chk=${5:-} outs=${6:-} rc pid f out tb= log=$L/$1.log
    echo "+ [$name] ($mode, $n slots) $c"
    [ -n "$chk" ] && echo "  check: $chk"
    [ -n "$DRYRUN" ] && return 0
    if [ "$n" -gt 0 ]; then take "$n" || { echo "stopped before $name $(utc) (.stop_ofc)"; return 2; }; fi
    echo "  begin $(utc)${TOOK:+ ($TOOK)}"; TOOK=
    if [ "$n" -gt 0 ]; then
        ( eval "$c" ) > $log 2>&1 9<&- & pid=$!
        sleep $HOLD; flock -u 9; exec 9<&-
        wait $pid; rc=$?; give "$n"
    else
        ( eval "$c" ) > $log 2>&1; rc=$?
    fi
    grep -q "Traceback" $log && tb=1            # the command's own output only: read before any check line is added
    if [ $rc = 0 ] && [ -n "$chk" ]; then
        out=$( ( eval "$chk" ) 2>&1 ) || rc=3
        { echo "== check: $chk"; [ -n "$out" ] && echo "$out"; echo "== check exit $([ $rc = 0 ] && echo 0 || echo 1)"; } >> $log
    fi
    [ -n "$tb" ] && echo "  (a Traceback in $log)"
    tail -n 4 $log | sed 's/^/  | /'
    for f in $outs; do [ -f "$f" ] && echo "  md5 $(md5sum < "$f" | cut -d' ' -f1) ${f#$R/}"; done
    echo "  end $(utc) [$name] exit $rc ($mode)"
    [ $rc = 0 ] || [ "$mode" = info ]
}
mark() { [ -n "$DRYRUN" ] || echo "${2:-$(utc)}" > "$R/.$1"; }       # a marker for the lanes (never in DRYRUN)
chain_body() {
    local rc
    echo "start $(utc) chain $1, commit $C"
    chain_go $1; rc=$?
    case $rc in 0) echo "exit 0 $(utc)" ;; 2) echo "stopped $(utc) (.stop_ofc)" ;; *) echo "exit 1 $(utc)" ;; esac
}
run_chain() {               # NAME: the chain with its log chain_NAME.log (DRYRUN: printed)
    if [ -n "$DRYRUN" ]; then chain_body $1; else chain_body $1 > $R/chain_$1.log 2>&1; fi
}
chain_exit() { grep -h '^exit\|^stopped' $R/chain_$1.log 2>/dev/null | tail -n 1 | cut -d' ' -f1-2; }

# ------------------------------------------------------------------ the queue and the lanes
dep_of() {                  # ITEM: the marker it waits for and the item that makes it (none: no line)
    case $1 in
        rh_*|rf_*|exc_*) local c=${1#*_}; echo "day_${c%_*} prop_${c%_*}" ;;
        sched_3) echo "sched_1 sched_1" ;;                              # (SCHEDTEST)
    esac
}
claim_next() {              # LANE: claim the queue's first unclaimed item whose marker is there (mkdir: once) and print it
    local it d w=           # (0); 1: nothing left; 3: items wait for a marker. An item whose maker ended without the
    for it in $QUEUE; do    # marker is skipped.
        [ -d $R/.claim/$it ] && continue
        d=$(dep_of $it)
        if [ -n "$d" ] && [ ! -e "$R/.${d% *}" ]; then
            if [ -n "$(chain_exit ${d#* })" ]; then
                mkdir $R/.claim/$it 2>/dev/null && { echo "$it skipped $(utc) (${d#* } ended '$(chain_exit ${d#* })' without .${d% *})" >> $R/.ended
                    echo "skipped $it $(utc): ${d#* } ended without its marker" >&2; }
                continue
            fi
            w=1; continue
        fi
        mkdir $R/.claim/$it 2>/dev/null || continue
        echo "$it lane$1 $(utc)" >> $R/.claimed; echo $it; return 0
    done
    [ -n "$w" ] && return 3
    return 1
}
lane() {                    # I: claim the next item, run it as a chain, until the queue is empty (or .stop_ofc)
    local i=$1 it r x rc=0 said=
    echo "lane $i; queue $QUEUE"
    while :; do
        [ -e $STOPF ] && { echo "stopped before its next item $(utc) (.stop_ofc)"; [ $rc = 0 ] && return 2; return 1; }
        it=$(claim_next $i); r=$?
        case $r in
            0) echo "claimed $it $(utc)"; said=
               run_chain $it; x=$(chain_exit $it)
               echo "$it ${x:-no exit line} $(utc)" >> $R/.ended
               echo "item $it: ${x:-no exit line} $(utc)"
               case "$x" in "exit 0") ;; stopped) [ $rc = 0 ] && return 2; return 1 ;; *) rc=1 ;; esac ;;
            3) [ -n "$said" ] || echo "waiting for a PROP day (a baseline item's plan) $(utc)"; said=1; sleep 60 ;;
            *) break ;;
        esac
    done
    return $rc
}
[ -n "$OFC_LIB" ] && return 0 2>/dev/null           # (tests of the helpers source the file up to here)

# ------------------------------------------------------------------ SCHEDTEST=1: the lanes and the scheduler for real
if [ -n "$SCHEDTEST" ]; then
    [ -z "$DRYRUN" ] || { echo "SCHEDTEST runs the scheduler for real: not with DRYRUN"; exit 1; }
    R=$(mktemp -d "${TMPDIR:-/tmp}/ofc_sched.XXXXXX") || exit 1
    L=$R/logs; mkdir -p $L $R/.claim; echo 0 > $R/.used; : > $R/.claimed; : > $R/.ended; GATE=$R/.slot.lock; : > $GATE
    STOPF=$R/.stop_ofc; SLOTS=2; HOLD=5; C=schedtest; QUEUE="sched_3 sched_1 sched_2"
    chain_go() { step $1 1 must "date +%s > $R/b${1#sched_}; sleep 90; date +%s > $R/e${1#sched_}" && { [ $1 != sched_1 ] || mark sched_1; }; }
    echo "scheduler test $(utc) in $R: 3 lanes, queue $QUEUE (one 1-slot step of 90 s each; sched_3 waits for sched_1's marker), SLOTS=$SLOTS, HOLD=$HOLD, box $BOX"
    for i in 1 2 3; do lane $i > $R/lane$i.out 2>&1 & eval p$i=\$!; sleep 2; done
    wait $p1; r1=$?; wait $p2; r2=$?; wait $p3; r3=$?
    cat $R/lane1.out $R/lane2.out $R/lane3.out; echo "claimed:"; cat $R/.claimed; echo "ended:"; cat $R/.ended
    ok=1
    [ "$r1$r2$r3" = 000 ] || { echo "CHECK FAILED: lane exits $r1 $r2 $r3, not 0 0 0"; ok=; }
    for i in 1 2 3; do
        [ "$(cut -d' ' -f1 $R/.claimed | grep -cx sched_$i)" = 1 ] || { echo "CHECK FAILED: sched_$i not claimed exactly once"; ok=; }
        [ -s $R/b$i ] && [ -s $R/e$i ] && grep -q "\[sched_$i\] exit 0 (must)" $R/chain_sched_$i.log && [ "$(chain_exit sched_$i)" = "exit 0" ] \
            || { echo "CHECK FAILED: item sched_$i did not run to its end"; ok=; }
    done
    if [ -n "$ok" ]; then
        most=$(for t in $(cat $R/b1 $R/b2 $R/b3); do n=0; for i in 1 2 3; do
                   [ $(cat $R/b$i) -le $t ] && [ $t -lt $(cat $R/e$i) ] && n=$((n + 1)); done; echo $n; done | sort -n | tail -n 1)
        echo "most at once $most (at most $SLOTS); sched_3 began $(( $(cat $R/b3) - $(cat $R/e1) )) s after sched_1 ended; .used $(cat $R/.used)"
        [ "$most" -le $SLOTS ] && [ "$most" -ge 2 ] || { echo "CHECK FAILED: $most steps at once, not 2 (1: the box had no room for a second?)"; ok=; }
        [ $(cat $R/b3) -ge $(cat $R/e1) ] || { echo "CHECK FAILED: sched_3 began before sched_1's marker"; ok=; }
        [ "$(cut -d' ' -f1 $R/.claimed | head -n 1)" != sched_3 ] || { echo "CHECK FAILED: sched_3 claimed first, before its marker"; ok=; }
        [ "$(cat $R/.used)" = 0 ] || { echo "CHECK FAILED: .used is $(cat $R/.used) after the steps, not 0"; ok=; }
    fi
    if [ -n "$ok" ]; then echo "SCHEDULER TEST PASSED $(utc) ($R)"; exit 0; else echo "SCHEDULER TEST FAILED $(utc) ($R)"; exit 1; fi
fi

# ------------------------------------------------------------------ arguments, checkout, inputs (refusals first)
if [ -n "$PREONLY" ]; then
    case "$R" in $HOMEDIR/runs/OFC|$HOMEDIR/runs/OFC[0-9]*|$HOMEDIR/readouts/OF/ofc_pre*) ;; *) echo "OFC_DIR must be $HOMEDIR/runs/OFC, $HOMEDIR/runs/OFC<N> or (PREONLY) $HOMEDIR/readouts/OF/ofc_pre<...>"; exit 1 ;; esac
    case "$IN" in $HOMEDIR/OFCin|$HOMEDIR/OFCin[0-9]*|$HOMEDIR/readouts/OF/OFCin*) ;; *) echo "OFC_IN must be $HOMEDIR/OFCin, $HOMEDIR/OFCin<N> or (PREONLY) $HOMEDIR/readouts/OF/OFCin<...>"; exit 1 ;; esac
else
    case "$R" in $HOMEDIR/runs/OFC|$HOMEDIR/runs/OFC[0-9]*) ;; *) echo "OFC_DIR must be $HOMEDIR/runs/OFC or $HOMEDIR/runs/OFC<N>"; exit 1 ;; esac
    case "$IN" in $HOMEDIR/OFCin|$HOMEDIR/OFCin[0-9]*) ;; *) echo "OFC_IN must be $HOMEDIR/OFCin or $HOMEDIR/OFCin<N>"; exit 1 ;; esac
fi
case "$TOPO" in $HOMEDIR/Topo_OFc|$HOMEDIR/Topo_OFc[0-9]|$HOMEDIR/Topo_OFc[0-9][0-9]) ;; *) echo "OFC_TOPO must be $HOMEDIR/Topo_OFc or $HOMEDIR/Topo_OFc<N>"; exit 1 ;; esac
[ ${#OFC_COMMIT} = 40 ] || { echo "give OFC_COMMIT, the full sha (90e65e090c3f11abc7c3a21330c907a7d347cff9, exp/prop_ofcap_20261219, pushed)"; exit 1; }
[ "$SLOTS" -ge 2 ] 2>/dev/null || { echo "OFC_SLOTS=$SLOTS: give at least 2 (a PROP step's processes)"; exit 1; }
[ "$LANES" -ge 1 ] 2>/dev/null && [ "$LANES" -le 16 ] || { echo "OFC_LANES=$LANES: give 1 to 16"; exit 1; }
ALL="prop_M2p rh_M2p_1 rf_M2p_1 exc_M2p_1 prop_M2s prop_M0 prop_M1 rh_M1_0 rf_M1_0 exc_M1_0"     # the priority order
CHAINS=$(echo ${CHAINS:-$ALL})
for c in $CHAINS; do case " $ALL " in *" $c "*) ;; *) echo "unknown item $c (the items: $ALL)"; exit 1 ;; esac; done
[ -z "$(echo $CHAINS | tr ' ' '\n' | sort | uniq -d)" ] || { echo "an item named twice in CHAINS"; exit 1; }
QUEUE=$(echo $(for c in $ALL; do case " $CHAINS " in *" $c "*) echo $c ;; esac; done))
for c in $QUEUE; do d=$(dep_of $c); [ -z "$d" ] || case " $QUEUE " in *" ${d#* } "*) ;; *) echo "$c needs ${d#* } (its plan) in CHAINS"; exit 1 ;; esac; done
if [ -d $R ] && [ -n "$(ls -A $R | grep -v '^phaseOFC\.\(sh\|log\)$')" ]; then        # (DRYRUN too: nothing is written)
    echo "REFUSED: $R holds files of an earlier try: give OFC_DIR=$HOMEDIR/runs/OFC<N>; nothing runs"; exit 1
fi
{ source ~/miniconda3/etc/profile.d/conda.sh && conda activate Topo311; } 2>/dev/null || [ -n "$DRYRUN" ] \
    || { echo "no conda env Topo311"; exit 1; }
if [ -n "$SETUP" ] && [ -z "$DRYRUN" ]; then
    if [ ! -e $TOPO ]; then
        git -C $HOMEDIR/Topo fetch -q origin exp/prop_ofcap_20261219 \
            && git -C $HOMEDIR/Topo worktree add --detach $TOPO $OFC_COMMIT || { echo "SETUP FAILED (checkout)"; exit 1; }
        ln -s $HOMEDIR/Topo/data $TOPO/data && ln -s $HOMEDIR/Topo/outputs $TOPO/outputs \
            && mkdir -p $TOPO/data_external/pvgis_oviedo_2019 \
            && cp $HOMEDIR/Topo/data_external/pvgis_oviedo_2019/*.csv $TOPO/data_external/pvgis_oviedo_2019/ \
            && (cd $TS/standalone && python setup_data.py) || { echo "SETUP FAILED (checkout links or data)"; exit 1; }
    fi
    if [ ! -e $IN ]; then                   # the inputs, copied once (read only from their run dirs; md5 checked below)
        mkdir -p $IN && cp -p $SRC_ST $IN/ && for x in $LAYM; do cp -p $SRC_P1R/x5_WGT_${x}_s8182.jsonl $SRC_P1R/end_WGT_${x}_s8182.json $IN/ || exit 1; done \
            && (cd $IN && md5sum * > md5_OFCin.txt) && chmod a-w $IN/* || { echo "SETUP FAILED (inputs)"; exit 1; }
    fi
fi
cd $TS || { echo "no checkout $TS (SETUP=1 makes it)"; exit 1; }
[ "$(git rev-parse HEAD)" = "$OFC_COMMIT" ] || { echo "checkout $TS is at $(git rev-parse --short=8 HEAD), not $OFC_COMMIT"; exit 1; }
[ -z "$(git status --porcelain --untracked-files=no)" ] || { echo "checkout is dirty"; exit 1; }
C=$(git rev-parse HEAD)
[ -d $IN ] || [ -n "$DRYRUN" ] || { echo "no inputs $IN (SETUP=1 makes it)"; exit 1; }
export OMP_NUM_THREADS=1 MKL_NUM_THREADS=1 OPENBLAS_NUM_THREADS=1 PYTHONIOENCODING=utf-8 PYTHONPATH=$TS PTID_PENALTY=p2
unset PTID_ETA_HOURS PTID_BUILDER_TOL PTID_P0_PREFLIGHT PTID_P0_STRICT
GATE=$HOMEDIR/runs/W/.slot.lock         # the box gate: the W queues' lock (opened read only), else a lock of our own
if [ -z "$DRYRUN" ]; then
    mkdir -p $R $L $R/.claim; echo 0 > $R/.used; : > $R/.claimed; : > $R/.ended
    [ -r $GATE ] || { GATE=$R/.slot.lock; : >> $GATE; }
    PLOG=$R/chain_preflight.log
else
    PLOG=/dev/null
fi

# ------------------------------------------------------------------ command builders
pset() {                    # STEP KIND [--arms A,B] INPUT...: preflight.py settings before a step (start arm WGT)
    local st=$1 k=$2 ar=; shift 2
    [ "$1" = --arms ] && { ar=" --arms $2"; shift 2; }
    echo "PTID_ETA_HOURS=$ETA python -B $D/preflight.py settings --step $st --passive-days 5 --seeds 81 --kind $k --start-arm WGT$ar$([ $st = day ] && echo " --overrides $D3") --input $* --commit $C"
}
psetok() { echo "has $L/$1.log 'PREFLIGHT PASSED settings step=$2 passive_days=5 penalty=p2 eta_hours=$ETA world=battery v2 cap v2 kind=$3 arms=${4:--} commit=$C'"; }
prows() {                   # ROWS N KIND [--end END --loop-arm A --dual-limits WGT]: rows after a day step
    local f=$1 n=$2 k=$3; shift 3
    echo "python -B $D/preflight.py rows $f --step day --passive-days 5 --expect $n --kind $k --start-arm WGT --day-arm VAL0 --commit $C${*:+ $*}"
}
prowsok() {                 # STEPNAME ROWS N KIND [END]: its PASSED line (every row battery 2, cap 2; RAND fill repair)
    local fill=; case $4 in rand-*) fill=" fill=repair" ;; esac
    echo "has $L/$1.log 'PREFLIGHT PASSED rows ${2##*/} step=day passive_days=5 n=$3 kind=$4 worlds=battery:$3 versions=b2/c2:$3$fill${5:+ end=${5##*/} loop=WG dual_limits=WGT}'"
}
dayc() { echo "PTID_ETA_HOURS=$ETA python -B $D/day_replay.py $*"; }
md5c() { echo "echo \"${2:-starts} ${1##*/} md5 \$(md5sum < $1 | cut -d' ' -f1)\""; }   # (the day's log names its inputs)
partc() { echo "python -B $D/participants_check.py $1 --expect $2"; }
dualc() { echo "PTID_ETA_HOURS=$ETA python -B $D/leader_fixed.py $1 $2 --dual --arms D --loop-arm WG --dual-limits WGT --certs --whole-tree --audit --workers $3"; }
wrongc() { echo "PTID_ETA_HOURS=$ETA python -B $D/wrong_cert_check.py $1 --workers $2"; }
ofcc() { echo "PTID_ETA_HOURS=$ETA python -B $D/of_check.py $*"; }
BAD_DAY='not replayed|abandoned|missing data|no plan|Traceback'
TESTS="test_ablation_arms test_attached_questions test_battery_world test_builder_tol test_case_length test_edp_wg
 test_half_gap_weights test_households test_leader_fixed test_mg_cases test_no_crossing_trees test_of_check test_of_cleanup
 test_of_offers test_order_cap test_p0_baselines test_p0_dual_short test_p0_e2_arms test_p0_integration test_p0_preflight
 test_passive_tol test_phase_r test_power_factor test_probe_order test_question_weights test_random_probing test_run_safety
 test_w_node_price test_wgs_select_price test_wgt test_xd_simplify_arms test_xsf_arm"
TESTS=$(for t in $TESTS; do echo -n "ptid/tests/$t.py "; done)
IFS= read -r -d '' ORIG_PY <<'PY'
import hashlib, json, os, sys
ox, oe, inp, lays = sys.argv[1], sys.argv[2], sys.argv[3], sys.argv[4].split(",")   # the original s81 rows and ends
for p in (ox, oe):
    if os.path.exists(p):
        sys.exit(f"ORIGINALS REFUSED: {p} exists (never overwritten)")
rows, ends = {}, {}
for x in lays:
    src = os.path.join(inp, f"x5_WGT_{x}_s8182.jsonl")
    for line in open(src, encoding="utf-8", newline=""):
        if line.strip():
            n = json.loads(line)["feeder"]
            if n.endswith("_s81"):
                if n in rows:
                    sys.exit(f"ORIGINALS REFUSED: {n} twice")
                rows[n] = line if line.endswith("\n") else line + "\n"
    e = json.load(open(os.path.join(inp, f"end_WGT_{x}_s8182.json"), encoding="utf-8"))
    ends.update({k: v for k, v in e.items() if k.endswith("_s81")})
NMET = {"M1": 52, "M2s": 68, "M2p": 74, "M0": 55}
want = sorted(f"main_edp_dev_{x}_{d}_n{NMET[x]}_s81" for x in lays for d in (0, 1))
if sorted(rows) != want or sorted(ends) != want:
    sys.exit(f"ORIGINALS REFUSED: rows {sorted(rows)}, ends {sorted(ends)}, not {want}")
with open(ox, "x", encoding="utf-8", newline="") as g:
    g.write("".join(rows[k] for k in want))
with open(oe, "x", encoding="utf-8") as g:
    g.write(json.dumps({k: ends[k] for k in want}, indent=0))
md5 = lambda p: hashlib.md5(open(p, "rb").read()).hexdigest()
print(f"the original s81 rows: {len(rows)} days -> {os.path.basename(ox)} md5 {md5(ox)}, {len(ends)} DUAL records -> "
      f"{os.path.basename(oe)} md5 {md5(oe)} (line for line from {inp}'s x5_WGT_<L>_s8182.jsonl, end_WGT_<L>_s8182.json)")
PY

# ------------------------------------------------------------------ 0. preflight (the gate)
{
echo "start $(utc) OFC seed-81 comparison (original battery 1, cap 1 vs final battery 2, cap 2), commit $C, run dir $R, inputs $IN, slots $SLOTS (box $BOX, gate lock $GATE), lanes $LANES"
echo "queue ($(echo $QUEUE | wc -w) items) $QUEUE"
pre() { step "$@" || { echo "PREFLIGHT FAILED: $1 $(utc)"; echo "exit 1 $(utc)"; exit 1; }; }
pre g_env 0 must "python -c 'import sys, gurobipy; print(sys.prefix, gurobipy.gurobi.version())'; ls -d ../data/nonsynthetic_eu_lv_20261123/extracted/Sim_files_190128_OK_V0/RunDss ../outputs/topology_study/edp_profiles.npz ../data_external/pvgis_oviedo_2019/south.csv standalone/data/edp_profiles.npz" \
    "has $L/g_env.log '(13, 0, 0)' && has $L/g_env.log Topo311 && hasnt $L/g_env.log 'No such file'"
pre g_inputs 0 must "cd $IN && md5sum $(echo ${!IMD5[@]} | tr ' ' '\n' | sort | tr '\n' ' ')" \
    "$(for f in ${!IMD5[@]}; do echo -n "md5is $IN/$f ${IMD5[$f]} && "; done)nrows $ST 96 && $(for x in $LAYM; do echo -n "nrows $IN/x5_WGT_${x}_s8182.jsonl 4 && "; done)true"
pre g_orig 0 must "python -B -c \"\$ORIG_PY\" $OX $OE $IN $(echo $LAYM | tr ' ' ,)" "nrows $OX 8 && has $L/g_orig.log 'the original s81 rows: 8 days'" "$OX $OE"
pre g_tests 0 must "PTID_P0_STRICT=1 python -B -m pytest -q -p no:cacheprovider -rs $TESTS" \
    "tail -n 1 $L/g_tests.log | grep -Eq '(^|= )[0-9]+ passed' && ! tail -n 1 $L/g_tests.log | grep -Eq 'skipped|failed|error|deselected|xfail|xpass'"
pre g_set_day_prop 0 must "$(pset day proposed $ST) --world-cases" "$(psetok g_set_day_prop day proposed)"
for k in rh rf exc; do pre g_set_day_$k 0 must "$(pset day ${KIND[$k]} $ST)" "$(psetok g_set_day_$k day ${KIND[$k]})"; done
pre g_set_end 0 must "$(pset end proposed --arms WG,WGT $ST)" "$(psetok g_set_end end proposed WG,WGT)"
pre g_rows_starts 0 must "python -B $D/preflight.py rows $ST --step start --passive-days 5 --expect 96 --start-arm WGT --commit $ST_COMMIT" \
    "has $L/g_rows_starts.log 'PREFLIGHT PASSED rows starts_WGT_s8186.jsonl step=start passive_days=5 n=96 kind=proposed worlds=battery:96 versions=b1/c1:96'"
echo "PREFLIGHT PASSED $(utc) commit $C: strict test list $(grep -E '[0-9]+ passed' $L/g_tests.log 2>/dev/null | tail -n 1)"
} 2>&1 | tee -a $PLOG
[ -n "$DRYRUN" ] || grep -q "^PREFLIGHT PASSED" $PLOG || exit 1
if [ -n "$PREONLY" ]; then echo "PREONLY: the preflight ran (above); no item runs $(utc)"; exit 0; fi

# ------------------------------------------------------------------ the items
prop() {                    # LAYOUT: PROP's 5 + 1 day on its 2 seed-81 cases, DUAL with WGT's limits (P1.2R's prop item)
    local x=$1 n=2 it=prop_$1 X E
    X=$R/x5_WGT_${x}_s81.jsonl; E=$R/end_WGT_${x}_s81.json
    step ${it}_pre 0 must "$(pset day proposed $ST)" "$(psetok ${it}_pre day proposed)" || return $?
    step ${it}_day $n must "$(md5c $ST); $(dayc $ST $X $n 1 $(pnames $x) $D3 --arm VAL0)" \
        "nrows $X $n && has $L/${it}_day.log '$n days to replay' && hasnt $L/${it}_day.log '^world: |$BAD_DAY'" "$X" || return $?
    step ${it}_part 0 must "$(partc $X $n)" "has $L/${it}_part.log 'PARTICIPANTS CHECK PASSED'" || return $?
    step ${it}_rows 0 must "$(prows $X $n proposed)" "$(prowsok ${it}_rows $X $n proposed)" || return $?
    mark day_$x                             # the baselines' plan is ready
    step ${it}_dpre 0 must "$(pset end proposed --arms WG,WGT $X)" "$(psetok ${it}_dpre end proposed WG,WGT)" || return $?
    step ${it}_dual $n must "$(dualc $E $X $n)" "has $L/${it}_dual.log 'written $E $n' && hasnt $L/${it}_dual.log Traceback" "$E" || return $?
    step ${it}_end 0 must "$(prows $X $n proposed --end $E --loop-arm WG --dual-limits WGT)" "$(prowsok ${it}_end $X $n proposed $E)" || return $?
    step ${it}_wpre 0 must "$(pset end proposed --arms WG,WGT $X)" "$(psetok ${it}_wpre end proposed WG,WGT)" || return $?
    step ${it}_wrong $n must "$(wrongc $X $n)" \
        "has $L/${it}_wrong.log '0 Algorithm 1 rows, $n probing rows' && hasnt $L/${it}_wrong.log 'Traceback|^ +skipped: '" || return $?
}
base() {                    # rh|rf|exc CASE: the baseline's day only (repetition 1), plan = the final PROP day of the case
    local k=$1 c=$2 it=$1_$2 P X fl=
    P=$R/x5_WGT_${c%_*}_s81.jsonl; X=$R/x5_${RULE[$k]}1_${c}_s81.jsonl
    [ $k = exc ] || fl=" && has $L/${it}_day.log 'fill repair'"
    step ${it}_pre 0 must "$(pset day ${KIND[$k]} $ST)" "$(psetok ${it}_pre day ${KIND[$k]})" || return $?
    step ${it}_day 1 must "$(md5c $ST); $(md5c $P plan); $(dayc $ST $X 1 1 $(cname $c) $D3 --arm VAL0 --baseline ${RULE[$k]}:$P:1)" \
        "nrows $X 1 && has $L/${it}_day.log '1 days to replay' && hasnt $L/${it}_day.log '^world: |$BAD_DAY'$fl" "$X" || return $?
    step ${it}_part 0 must "$(partc $X 1)" "has $L/${it}_part.log 'PARTICIPANTS CHECK PASSED'" || return $?
    step ${it}_rows 0 must "$(prows $X 1 ${KIND[$k]})" "$(prowsok ${it}_rows $X 1 ${KIND[$k]})" || return $?
}

# ------------------------------------------------------------------ final: merge, rows, of_check, readout, md5, copies
IFS= read -r -d '' MERGE_PY <<'PY'
import json, os, sys
out, ins = sys.argv[1], sys.argv[2:]
if os.path.exists(out):
    sys.exit(f"MERGE REFUSED: {out} exists (never overwritten)")
missing = [p for p in ins if not os.path.isfile(p)]
if missing:
    sys.exit(f"MERGE REFUSED: missing {missing}")
def name(r):
    f = r["feeder"]
    return f["name"] if isinstance(f, dict) else f
if out.endswith(".jsonl"):                      # rows: each case once, the lines as written, sorted by name
    rows = {}
    for p in ins:
        with open(p, encoding="utf-8") as fh:
            for line in fh:
                if line.strip():
                    k = name(json.loads(line))
                    if k in rows:
                        sys.exit(f"MERGE REFUSED: {k} twice ({p})")
                    rows[k] = line if line.endswith("\n") else line + "\n"
    text, n = "".join(rows[k] for k in sorted(rows)), len(rows)
else:                                           # DUAL ends: one record per case, sorted, as leader_fixed writes them
    rec = {}
    for p in ins:
        with open(p, encoding="utf-8") as fh:
            d = json.load(fh)
        twice = sorted(set(d) & set(rec))
        if twice:
            sys.exit(f"MERGE REFUSED: {twice[:3]} twice ({p})")
        rec.update(d)
    text, n = json.dumps({k: rec[k] for k in sorted(rec)}, indent=0), len(rec)
with open(out, "x", encoding="utf-8") as g:
    g.write(text)
print(f"merged {n} from {len(ins)} files -> {out}")
PY
IFS= read -r -d '' READ_PY <<'PY'
import json, os, re, sys
from collections import defaultdict
sys.path.insert(0, "experiments/node_miqp/diagnostics")
import wgt_readout as ro                        # KEY=PATH ...: ox oe (the original rows and DUAL ends), fx fe (final),
from of_check import CAP_TOL                    # oj ol, pj pl, bj bl (of_check's JSON and log: the original, the final
from ptid.runs.node_study import BASE_KW        # PROP days, the baselines), json (out); readout on stdout
a = dict(x.split("=", 1) for x in sys.argv[1:])
M, LAY = ro.M, ["M2p", "M2s", "M0", "M1"]


def rows(p):
    return {r["feeder"]: r for r in (json.loads(x) for x in open(p, encoding="utf-8") if x.strip())}


def verdicts(log):                              # of_check's log: {file: its line's violations}, the verdict
    per, final = {}, "no verdict (of_check did not run or did not end)"
    if os.path.isfile(log):
        for line in open(log, encoding="utf-8", errors="replace"):
            m = re.match(r"^(\S+): (\d+) rows, (\d+) days; (.*)$", line.rstrip("\n"))
            if m:
                per[os.path.basename(m.group(1))] = m.group(4)
            if line.startswith(("OF CHECK PASSED", "OF CHECK FAILED")):
                final = line.strip()
    return per, final


def records(p):
    return {(x["feeder"], x["rule"]): x for x in json.load(open(p, encoding="utf-8"))} if os.path.isfile(p) else {}


def node(rec):                                  # DUAL's node MIQPs (leader_fixed --audit, rec["node_h"]): [proved,
    t, c = [0, 0, None], [0, 0, None]           # stopped, largest stopped gap in H], the topology steps (the first tree
    for k, v in (rec.get("node_h") or {}).items():  # and the loops) and the certificates apart
        x = c if k == "certificate" else t
        x[0] += v.get("proved", 0)
        x[1] += v.get("stopped", 0)
        g = [y for y in v.get("stopped_gaps_h") or [] if y is not None]
        if g:
            x[2] = max(g + ([x[2]] if x[2] is not None else []))
    return t, c


def at_cap(row, cap_kw):                        # order hours whose sum |accepted kW| is at the power cap (of_check's
    n, top = 0, 0.                              # CAP_TOL) and the largest sum / cap
    for e in row["splits"]["1"]["days"][0]["hourly"]:
        if not e.get("order"):
            continue
        acc = (e.get("delivery") or {}).get("accepted") or e["order"]
        s = sum(abs(float(v)) for v in acc.values())
        n += s >= cap_kw-CAP_TOL*BASE_KW
        top = max(top, s/cap_kw if cap_kw > 0 else 0.)
    return n, top


def cabinet(c, meters):                         # the cabinet lines (root lines) the tree has
    got = set(meters)
    return sorted(tuple(rl) for rl in ro.case(c).root_lines() if tuple(rl) in got)


def pct(k, n):
    return 100.*k/max(n, 1)


ox, fx = rows(a["ox"]), rows(a["fx"])
oe, fe = ro.entries("end", [a["oe"]]), ro.entries("end", [a["fe"]])
oraw, fraw = json.load(open(a["oe"], encoding="utf-8")), json.load(open(a["fe"], encoding="utf-8"))
oj, pj, bj = records(a["oj"]), records(a["pj"]), records(a["bj"])
ov, pv, bv = verdicts(a["ol"]), verdicts(a["pl"]), verdicts(a["bl"])
names = sorted(fe, key=lambda c: (LAY.index(c.split("_")[3]), c))
miss = sorted(set(oe) ^ set(fe))
out, tot = [], defaultdict(float)
print("# OFC readout: the seed-81 M cases, original (battery 1, cap 1: P1.2R's rows, code a6f837c) against final "
      "(battery 2, cap 2: OF + CAP, the combined head), case by case\n")
print("PROP 5 + 1 from PROP's 5-day starts; the tree is DUAL's (leader_fixed --dual --arms D --loop-arm WG --dual-limits "
      "WGT). MAST accuracy first (meters the root-preserving MAST keeps / meters), cabinet lines the tree has (of the "
      "case's), false lines, whether the tree is the same (whole: with the unmetered load / on the meters); committed and "
      "settled CNY, delivered kWh, orders (meter orders, in order hours) as of_check recomputes them; DUAL's node MIQPs "
      f"proved/stopped in the topology steps (largest stopped gap in H; m = {M}); of_check's own-range / resized blocks "
      "(the original's version-1 M orders); order hours at the power cap (sum |accepted kW| within of_check's tolerance "
      "of the cap as each row's code computed it).\n")
if miss:
    print(f"CASES NOT ON BOTH SIDES: {miss}\n")
print("| case | MAST orig | MAST final | cabinet lines orig / final (of) | false lines orig / final | same tree (whole / "
      "meters) | committed CNY orig / final | settled CNY orig / final | delivered kWh orig / final | orders (hours) orig / "
      "final | node MIQPs proved/stopped orig | final | own / resized (orig) | hours at the cap orig / final |")
print("| --- | ---: | ---: | --- | --- | --- | --- | --- | --- | --- | --- | --- | --- | --- |")
g = lambda x: "-" if x is None else f"{x:.2f}"
stop = lambda t: f"{t[0]}/{t[1]}" + (f" (max {g(t[2])} H)" if t[1] else "")
for c in names:
    if c not in oe:
        continue
    m0, m1 = ro.measures(c, oe[c]["tree"]), ro.measures(c, fe[c]["tree"])
    k0s, k1s = cabinet(c, m0["meters"]), cabinet(c, m1["meters"])
    whole = json.dumps(oe[c]["whole"], default=list) == json.dumps(fe[c]["whole"], default=list)
    same = m0["meters"] == m1["meters"]
    r0, r1 = oj.get((c, "PROP"), {}), pj.get((c, "PROP"), {})
    (t0, c0), (t1, c1) = node(oraw[c]), node(fraw[c])
    k0, top0 = at_cap(ox[c], r0["cap_kw"]) if r0 and c in ox else (None, None)
    k1, top1 = at_cap(fx[c], r1["cap_kw"]) if r1 and c in fx else (None, None)
    print(f"| {ro.short(c)} | {m0['kept']}/{m0['n']} | {m1['kept']}/{m1['n']} | {m0['cab']} / {m1['cab']} ({m1['cabs']}) | "
          f"{m0['false']} / {m1['false']} | {'yes' if whole else 'no'} / {'yes' if same else 'no'} | "
          f"{r0.get('committed', 0):.1f} / {r1.get('committed', 0):.1f} | {r0.get('settled', 0):.1f} / {r1.get('settled', 0):.1f} | "
          f"{r0.get('kwh_delivered', 0):.2f} / {r1.get('kwh_delivered', 0):.2f} | {r0.get('orders', 0)} ({r0.get('order hours', 0)}) / "
          f"{r1.get('orders', 0)} ({r1.get('order hours', 0)}) | {stop(t0)} | {stop(t1)} | {r0.get('own', 0)} / "
          f"{r0.get('resized', 0)} | {k0} / {k1} |")
    for k in ("kept", "n", "cab", "cabs", "false"):
        tot[k+"0"] += m0[k]
        tot[k+"1"] += m1[k]
    for k in ("committed", "settled", "kwh_delivered", "orders", "order hours", "own", "resized"):
        tot[k+"0"] += r0.get(k, 0)
        tot[k+"1"] += r1.get(k, 0)
    tot["better"] += m1["kept"] > m0["kept"]
    tot["worse"] += m1["kept"] < m0["kept"]
    tot["whole"] += whole
    tot["same"] += same
    tot["cap0"] += k0 or 0
    tot["cap1"] += k1 or 0
    proved = t0[1] == 0 and t1[1] == 0
    differ = m0["kept"] != m1["kept"] or k0s != k1s or not same
    out.append(dict(case=c, tree_same=whole, meters_same=same, proved_both=proved, differ=differ,
                    on_stopped=differ and not proved, cab_found=[x for x in k1s if x not in k0s],
                    cab_lost=[x for x in k0s if x not in k1s],
                    orig=dict({k: v for k, v in m0.items() if k != "meters"}, cabinet=k0s, node=t0, certificate=c0,
                              of_check=r0, at_cap=k0, cap_top=top0),
                    final=dict({k: v for k, v in m1.items() if k != "meters"}, cabinet=k1s, node=t1, certificate=c1,
                               of_check=r1, at_cap=k1, cap_top=top1)))
mast0, mast1 = pct(tot["kept0"], tot["n0"]), pct(tot["kept1"], tot["n1"])
print(f"\nPooled, {len(out)} cases: MAST original {int(tot['kept0'])}/{int(tot['n0'])} ({mast0:.1f}%), final "
      f"{int(tot['kept1'])}/{int(tot['n1'])} ({mast1:.1f}%), {mast1-mast0:+.1f} points; final better on "
      f"{int(tot['better'])}, worse on {int(tot['worse'])}; cabinet lines {int(tot['cab0'])} / {int(tot['cab1'])} of "
      f"{int(tot['cabs1'])}; false lines {int(tot['false0'])} / {int(tot['false1'])}; trees the same {int(tot['whole'])} "
      f"(on the meters {int(tot['same'])}); committed {tot['committed0']:.1f} / {tot['committed1']:.1f} CNY; settled "
      f"{tot['settled0']:.1f} / {tot['settled1']:.1f} CNY; delivered {tot['kwh_delivered0']:.2f} / "
      f"{tot['kwh_delivered1']:.2f} kWh; orders {int(tot['orders0'])} / {int(tot['orders1'])} in "
      f"{int(tot['order hours0'])} / {int(tot['order hours1'])} order hours; the original's own-range blocks "
      f"{int(tot['own0'])}, resized {int(tot['resized0'])}; order hours at the power cap {int(tot['cap0'])} / "
      f"{int(tot['cap1'])}.")
mx = lambda s, i: max([x[s][i][2] for x in out if x[s][i][2] is not None] or [0.])
rest = [ro.short(x["case"]) for x in out if x["on_stopped"]]
print(f"\nSolver: DUAL's node MIQPs in the topology steps, original {sum(x['orig']['node'][0] for x in out)} proved, "
      f"{sum(x['orig']['node'][1] for x in out)} stopped (largest gap {mx('orig', 'node'):.2f} H); final "
      f"{sum(x['final']['node'][0] for x in out)} proved, {sum(x['final']['node'][1] for x in out)} stopped (largest "
      f"{mx('final', 'node'):.2f} H); m = {M}. Certificates' node MIQPs stopped: "
      f"{sum(x['orig']['certificate'][1] for x in out)} / {sum(x['final']['certificate'][1] for x in out)}. Cases whose "
      f"node MIQPs all proved in both: {sum(x['proved_both'] for x in out)} of {len(out)}. Differences (MAST, cabinet "
      f"lines or meter groupings) resting on a stopped solve: {', '.join(rest) or 'none'}.")
print(f"\nof_check: original: {ov[1]}; final PROP: {pv[1]}; baselines: {bv[1]}.")
for lab, v in (("original", ov), ("final PROP", pv), ("baselines", bv)):
    for f, t in sorted(v[0].items()):
        print(f"- {lab}: {f}: {t}")
bas = sorted(bj.values(), key=lambda x: (LAY.index(x["feeder"].split("_")[3]), x["feeder"], x["rule"]))
if bas:
    print("\n## The baselines (days only; plan = the final PROP day of the same case)\n")
    print("| case | rule | rep | of_check (its file) | r_S (settled / plan) | plan CNY | committed CNY | settled CNY | "
          "delivered kWh | orders (hours) | final PROP day: settled CNY, delivered kWh |")
    print("| --- | --- | ---: | --- | ---: | ---: | ---: | ---: | ---: | --- | --- |")
    for x in bas:
        f = f"x5_{x['rule']}{x['rep']}_{ro.short(x['feeder'])}_s81.jsonl"
        pr = pj.get((x["feeder"], "PROP"), {})
        rs = "-" if x.get("r_S") is None else f"{x['r_S']:.4f}"
        print(f"| {ro.short(x['feeder'])} | {x['rule']} | {x['rep']} | {bv[0].get(f, 'not checked')} | {rs} | "
              f"{x.get('plan_cny', 0):.1f} | {x['committed']:.1f} | {x['settled']:.1f} | {x['kwh_delivered']:.2f} | "
              f"{x['orders']} ({x['order hours']}) | {pr.get('settled', 0):.1f}, {pr.get('kwh_delivered', 0):.2f} |")
sides = (("original", ov), ("final PROP", pv), ("baselines", bv))
viol = [f"{lab} {f}: {t}" for lab, v in sides for f, t in sorted(v[0].items()) if t != "no violation"]
viol += [f"{lab}: {v[1]}" for lab, v in sides if v[1].startswith("OF CHECK FAILED")]
unchecked = [lab for lab, v in sides if not v[1].startswith(("OF CHECK PASSED", "OF CHECK FAILED"))]
cab = [f"{ro.short(x['case'])} (found {len(x['cab_found'])}, lost {len(x['cab_lost'])})" for x in out
       if (x["cab_found"] or x["cab_lost"]) and x["proved_both"]]
cab_any = [ro.short(x["case"]) for x in out if x["cab_found"] or x["cab_lost"]]
ch = lambda k: (tot[k+"1"]-tot[k+"0"])/tot[k+"0"] if tot[k+"0"] else float("inf")
crit = [("1. any of_check violation", True if viol else None if unchecked else False,
         "; ".join(viol + ([f"NOT CHECKED: {', '.join(unchecked)} (of_check did not run or did not end)"] if unchecked
                           else [])) or "none: the original, the final PROP days and the baseline days all OF CHECK PASSED"),
        ("2. a MAST change of 1 point pooled", abs(mast1-mast0) >= 1.,
         f"{mast0:.2f}% -> {mast1:.2f}%, {mast1-mast0:+.2f} points"),
        ("3. a cabinet line found or lost on a case whose node MIQPs all proved in both", bool(cab),
         f"on such cases: {', '.join(cab) or 'none'}; on any case: {', '.join(cab_any) or 'none'}"),
        ("4. settled CNY or delivered kWh pooled changed by 10% or more",
         abs(ch("settled")) >= .1 or abs(ch("kwh_delivered")) >= .1,
         f"settled {tot['settled0']:.1f} -> {tot['settled1']:.1f} CNY ({100*ch('settled'):+.1f}%), delivered "
         f"{tot['kwh_delivered0']:.2f} -> {tot['kwh_delivered1']:.2f} kWh ({100*ch('kwh_delivered'):+.1f}%)")]
print("\n## The plan's four material criteria (EXPERIMENTS.md, PLANNED 2026-12-19 16:03 UTC)\n")
for t, met, why in crit:
    print(f"- {t}: {'MET' if met else 'NOT EVALUATED' if met is None else 'not met'} ({why})")
mat = [t.split(".")[0] for t, met, _ in crit if met]
open_ = [t.split(".")[0] for t, met, _ in crit if met is None]
line = (f"MATERIAL: yes, criteria {', '.join(mat)} met (the plan: then OF and CAP apart)" if mat else
        f"MATERIAL: not evaluated, criterion {', '.join(open_)} not checked; none of the others met" if open_ else
        "MATERIAL: no, none of the four criteria met")
print(f"\n{line}")
json.dump(dict(cases=out, pooled=dict(tot, mast0=mast0, mast1=mast1), baselines=bas, missing=miss,
               of_check=dict(original=ov, final=pv, baselines=bv),
               criteria=[dict(criterion=t, met=m, why=w) for t, m, w in crit], material=line),
          open(a["json"], "w", encoding="utf-8"), indent=1, default=str)
PY
mergec() { echo "python -B -c \"\$MERGE_PY\" $*"; }
allin() { local c; for c in "$@"; do case " $QUEUE " in *" $c "*) ;; *) return 1 ;; esac; done; }
COPY="INPUTS_OFC.txt orig_x5_WGT_M_s81.jsonl orig_end_WGT_M_s81.json x5_WGT_M_s81.jsonl end_WGT_M_s81.json
 x5_WGT_M2p_s81.jsonl end_WGT_M2p_s81.json x5_WGT_M2s_s81.jsonl end_WGT_M2s_s81.json x5_WGT_M0_s81.jsonl end_WGT_M0_s81.json
 x5_WGT_M1_s81.jsonl end_WGT_M1_s81.json x5_RAND-H1_M2p_1_s81.jsonl x5_RAND-F1_M2p_1_s81.jsonl x5_EXC1_M2p_1_s81.jsonl
 x5_RAND-H1_M1_0_s81.jsonl x5_RAND-F1_M1_0_s81.jsonl x5_EXC1_M1_0_s81.jsonl ofc_orig.json ofc_prop.json ofc_base.json
 READ_OFC.md READ_OFC.json md5_OFC.txt phaseOFC.sh chain_preflight.log"
chain_final() {             # 0 slots; every step runs, a failed "must" makes the chain exit 1 at its end
    local rc=0 hp= px bx= x c k
    px=$(for x in $LAYM; do [ -s $R/x5_WGT_${x}_s81.jsonl ] && echo -n "$R/x5_WGT_${x}_s81.jsonl "; done)
    for c in $BASES; do for k in rh rf exc; do [ -s $R/x5_${RULE[$k]}1_${c}_s81.jsonl ] && bx="$bx$R/x5_${RULE[$k]}1_${c}_s81.jsonl "; done; done
    [ -n "$DRYRUN" ] && { px=$(for x in $LAYM; do echo -n "$R/x5_WGT_${x}_s81.jsonl "; done); bx=$(for c in $BASES; do for k in rh rf exc; do echo -n "$R/x5_${RULE[$k]}1_${c}_s81.jsonl "; done; done); }
    step fin_inputs 0 info "cd $IN && md5sum * > $R/INPUTS_OFC.txt; cat $R/INPUTS_OFC.txt" "" "$R/INPUTS_OFC.txt"
    if allin prop_M2p prop_M2s prop_M0 prop_M1; then hp=1
        step fin_merge 0 must "$(mergec $FX $(for x in $LAYM; do echo -n "$R/x5_WGT_${x}_s81.jsonl "; done)) && $(mergec $FE $(for x in $LAYM; do echo -n "$R/end_WGT_${x}_s81.json "; done))" \
            "nrows $FX 8 && has $L/fin_merge.log 'merged 8 from 4 files -> $FE'" "$FX $FE" || rc=1
        step fin_rows 0 must "$(prows $FX 8 proposed --end $FE --loop-arm WG --dual-limits WGT)" "$(prowsok fin_rows $FX 8 proposed $FE)" || rc=1
    else echo "- [fin_merge] skipped $(utc): not every prop item in CHAINS (a subset run)"; fi
    step fin_ofc_orig 0 info "$(ofcc $OX --expect 8 --json $R/ofc_orig.json)" "has $L/fin_ofc_orig.log 'OF CHECK PASSED'" "$R/ofc_orig.json"
    if [ -n "$px" ]; then
        step fin_ofc_prop 0 info "$(ofcc $px --expect $(( $(echo $px | wc -w) * 2 )) --json $R/ofc_prop.json)" "has $L/fin_ofc_prop.log 'OF CHECK PASSED'" "$R/ofc_prop.json"
    fi
    if [ -n "$bx" ] && [ -n "$hp" ]; then
        step fin_ofc_base 0 info "$(ofcc $bx --expect $(echo $bx | wc -w) --plan $FX --json $R/ofc_base.json)" "has $L/fin_ofc_base.log 'OF CHECK PASSED'" "$R/ofc_base.json"
    fi
    if [ -n "$hp" ]; then
        step fin_read 0 must "python -B -c \"\$READ_PY\" ox=$OX oe=$OE fx=$FX fe=$FE oj=$R/ofc_orig.json ol=$L/fin_ofc_orig.log pj=$R/ofc_prop.json pl=$L/fin_ofc_prop.log bj=$R/ofc_base.json bl=$L/fin_ofc_base.log json=$R/READ_OFC.json > $R/READ_OFC.md" \
            "grep -q '^MATERIAL: ' $R/READ_OFC.md && grep -q '^Pooled, 8 cases: MAST original' $R/READ_OFC.md" "$R/READ_OFC.md $R/READ_OFC.json" || rc=1
    fi
    step fin_md5 0 must "cd $R && find . -type f ! -name '.*' ! -name phaseOFC.log ! -name chain_final.log ! -name md5_OFC.txt ! -name COPY_OFC.txt ! -path ./logs/fin_md5.log ! -path ./logs/fin_copy.log -print0 | sort -z | xargs -0 md5sum > $R/md5_OFC.txt; wc -l < $R/md5_OFC.txt" || rc=1
    step fin_copy 0 must "cd $R && ls -d $(echo $COPY) chain_*.log logs/*.log 2>/dev/null | grep -v '^chain_final\.log\$\|^logs/fin_copy\.log\$' | sort -u > $R/.copy_list; xargs md5sum < $R/.copy_list > $R/COPY_OFC.txt; wc -l < $R/COPY_OFC.txt" \
        "nrows $R/COPY_OFC.txt \$(grep -c . $R/.copy_list)" || rc=1
    return $rc
}
chain_go() {                # NAME: run chain or item NAME
    case $1 in
        lane[1-9]|lane1[0-6]) lane ${1#lane} ;;
        prop_*) prop ${1#prop_} ;;
        rh_*|rf_*|exc_*) base ${1%%_*} ${1#*_} ;;
        final) chain_final ;;
        *) echo "unknown chain $1"; return 1 ;;
    esac
}
LN=$(echo $(for i in $(seq 1 $LANES); do echo lane$i; done))
echo "chains $LN start $(utc); queue ($(echo $QUEUE | wc -w) items) $QUEUE"
if [ -n "$DRYRUN" ]; then
    echo "DRYRUN: the queue in priority order (each item is claimed by the first free lane; a baseline item once its PROP day passed)"
    for it in $QUEUE; do run_chain $it; done
else
    for c in $LN; do run_chain $c & sleep 5; done
    wait
fi
echo "all chains ended $(utc): $(for c in $LN; do echo -n "$c "; [ -n "$DRYRUN" ] || echo -n "$(chain_exit $c) "; done)"
run_chain final
[ -n "$DRYRUN" ] && exit 0
cnt() { local n; n=$(grep -c . "$1" 2>/dev/null); echo ${n:-0}; }
ends() { python -B -c 'import json, sys; print(len(json.load(open(sys.argv[1]))))' "$1" 2>/dev/null || echo 0; }
verdict() { local v; v=$(grep -h '^OF CHECK PASSED\|^OF CHECK FAILED' $L/$1.log 2>/dev/null | tail -n 1 | cut -c1-120); echo "${v:-not run}"; }
bad=$(for c in $LN $(cut -d' ' -f1 $R/.claimed) final; do [ "$(chain_exit $c)" = "exit 0" ] || echo -n "$c "; done)
skip=$(grep ' skipped ' $R/.ended | cut -d' ' -f1 | tr '\n' ' ')
left=$(for it in $QUEUE; do [ -d $R/.claim/$it ] || echo -n "$it "; done)
infobad=$(grep -h '^  end .* exit [1-9][0-9]* (info)$' $R/chain_*.log 2>/dev/null | sed 's/^.*\[\(.*\)\] exit \([0-9]*\).*$/\1 (exit \2)/' | tr '\n' ' ')
if [ -n "$bad" ]; then bad="NOT CLEAN: $bad"; else bad="every chain exit 0"; fi
echo "OFC ended $(utc): $bad${skip:+; skipped: $skip}${left:+; never claimed: $left}; info steps with exit != 0: ${infobad:-none}; final PROP rows $(cnt $FX)/8 (ends $(ends $FE)), baseline days $(cat $R/x5_RAND-H1_*_s81.jsonl $R/x5_RAND-F1_*_s81.jsonl $R/x5_EXC1_*_s81.jsonl 2>/dev/null | grep -c .)/6, original rows $(cnt $OX)/8; of_check: original '$(verdict fin_ofc_orig)', final '$(verdict fin_ofc_prop)', baselines '$(verdict fin_ofc_base)'; $(grep -h '^MATERIAL: ' $R/READ_OFC.md 2>/dev/null || echo 'MATERIAL: no readout'); md5 of $(cnt $R/md5_OFC.txt) outputs in $R/md5_OFC.txt; copies-ready list $R/COPY_OFC.txt ($(cnt $R/COPY_OFC.txt) files)"
