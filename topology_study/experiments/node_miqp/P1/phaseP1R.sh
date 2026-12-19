#!/bin/bash
# P1.2R, the closed-loop probing days rerun from PROP's 5 + 0 starts (2026-12-19). PROP, the proposed method, is code
# arm WGT = WG with node_seconds = first_seconds = 3600 (the user, 2026-12-19: "Just use WG, but give solver more time";
# "the basic method is set to be WGT"); rows keep the label WGT. The P1 closed-loop batch (phaseP1closed.sh, md5
# 4313430c, code 9bdb0ab, ~/runs/P1/closed) ran from WG's starts and was stopped (the user: "Yes, stop it" to "Stop the
# P1 closed-loop part now and rerun it from WGT starts?"); this script reruns its P1.2 part and N4 from PROP's starts.
# Design (the main session's, recorded in the notes before any row):
#   1. PROP's 5 + 1 proposed day on all 96 development cases (seeds 81-86, layouts L8, 2 draws) from PROP's 5 + 0
#      starts, as phaseP1closed.sh runs WG's day: the battery world (D20), D3 (START_CLIMB=0,SWITCH_CLIMB=0), P2,
#      eta from the passive hours (PTID_ETA_HOURS=120, D10), day_replay with --arm VAL0 (the hourly loop: VAL0's
#      settings, as in WG's day). Only the start file and the day end change. The A halves are rerun too (not reused:
#      D20's reuse was for WG's days). PROP's starts were made in the battery world, so no M row changes world here
#      (each day's log is checked for no "world: " line; OPT's days still print theirs).
#   2. The DUAL day end on all 96: leader_fixed --dual --arms D --loop-arm WG --dual-limits WGT --certs --whole-tree
#      --audit (the hourly probing loop keeps WG's 240 s solves; the day end's searches get PROP's 3600 s limits,
#      recorded as rec["dual_limits"] and checked by preflight.py rows --end --dual-limits WGT).
#   3. NOORD 5 + 1 (N4, E3's C3b) on copies of PROP's starts (noord_starts.py, cap_day 0), all 96, with the same DUAL
#      end (--loop-arm WG --dual-limits WGT); otherwise as phaseP1closed.sh's n_ chains.
#   4. OPT's 48 M days exactly as phaseP1closed.sh runs them: OPT's own starts (W2, menus world, concatenated as
#      there), the day with --arm VAL0 (the M rows move to the battery world, checked in the log), the DUAL with its own
#      loop W2 and no --dual-limits; disclosed as such. Here per seed group (4 cases per chain, the case list by name)
#      instead of per layout (12): the same commands and rows (each case is solved alone, one thread per solve), and
#      the code a6f837c, whose closed-loop tools differ from 9bdb0ab only by WGT and --dual-limits (off here: the
#      record is 9bdb0ab's, test_wgt.py).
# Not here: P1.4 / N7 (EDP: edp_wg.py hard-codes WG; a follow-up), the A halves' re-ends of WG's old days, anything
# RAND / EXC (P1.3), seeds above 92, the EDP hold-out feeders; nothing is adopted, frozen or tagged.
#
# Code P1R_COMMIT = a6f837cc0ec5335808efc87e2ed652c96e728444 (branch exp/wgt_20261219, pushed; 9bdb0ab + the WGT arm,
# leader_fixed --dual-limits, preflight's WGT checks, wgt_readout.py, tests) in the NEW checkout ~/Topo_P1R (P1R_TOPO;
# ~/Topo_P1R<N> for a code-fix retry), made by SETUP=1:
#   git -C ~/Topo fetch -q origin exp/wgt_20261219 && git -C ~/Topo worktree add --detach ~/Topo_P1R $P1R_COMMIT
#   ln -s ~/Topo/data ~/Topo_P1R/data; ln -s ~/Topo/outputs ~/Topo_P1R/outputs
#   mkdir -p ~/Topo_P1R/data_external/pvgis_oviedo_2019; cp ~/Topo/data_external/pvgis_oviedo_2019/*.csv there
#   cd ~/Topo_P1R/topology_study/standalone && python setup_data.py
# (SETUP never touches an existing checkout.) Never ~/Topo_P1 or ~/runs/P1/closed (the stopped batch's records), never
# ~/Topo_WGT (the starts run's checkout).
#
# Inputs (read only, never written):
#   PROP's starts: ~/runs/WGT/full (P1R_STARTS_DIR; phaseWGT96.sh md5 0f5776d9, CHAINS=s5, code a6f837c, in the battery
#     world), per seed group (8182 = seeds 81, 82; 8384; 8586; 32 starts each). Their md5 is not known before they land:
#     each group's rows are checked and their md5 recorded at run time (starts_sources.txt). A group is ELIGIBLE when
#     either (a) the merged ~/runs/WGT/full/starts_WGT_s8186.jsonl exists and ~/runs/WGT/full/logs/rows96_s5.log holds
#     "PREFLIGHT PASSED rows starts_WGT_s8186.jsonl step=start passive_days=5 n=96 kind=proposed worlds=battery:96" (the
#     lane's merge check), or (b) its part ~/runs/WGT/full/parts/starts_WGT_s<g>.jsonl exists and logs/s5_<g>_rows.log
#     holds "PREFLIGHT PASSED rows starts_WGT_s<g>.jsonl step=start passive_days=5 n=32 kind=proposed worlds=battery:32"
#     (the step ended and its check passed). The starts run's final status is NOT read: its final chain re-merges a
#     point the lane merged ("MERGE REFUSED ... exists", "NOT CLEAN: final"; a known bug, fixed in phaseE2P.sh). A step
#     of it that ended with exit != 0 (its .ended file: "s5_<g> 1") refuses the group at once.
#     The group's 32 rows are then copied line for line into the run dir as starts_WGT_s<g>.jsonl (the cases checked
#     against WG's 96 starts' names for the group's seeds), and preflight.py rows checks the copy (--step start
#     --passive-days 5 --expect 32 --start-arm WGT --commit P1R_COMMIT, worlds=battery:32). Every PROP and NOORD chain of
#     the group reads that copy; every day step's log names it with its md5, and STARTS_P1R.txt lists each row and end
#     file with the md5 of the starts it came from. FINAL checks that every group copy's row lines equal the merged
#     file's for the same cases (md5 per line; the merged file and its rows96_s5.log line required), so the rows are
#     those a run from the merged file would read.
#   ~/runs/WGS/starts_WG_s8186.jsonl (WG's 96 starts, md5 56dc5a42; read only for the 96 case names and the preflight's
#     --input), ~/runs/W/starts_OPT_s81.jsonl (16, md5 326cba0f) and ~/runs/W/starts_OPT_s8286.jsonl (80, md5 1e3c46cb),
#     OPT's starts, concatenated into the run dir as starts_OPT_s8186.jsonl (96, md5 ad589aff), as phaseP1closed.sh.
#   The gate's log (below) and the smoke's chain logs.
# Outputs: only new files under the run dir ~/runs/P1/closedR (P1R_DIR: ~/runs/P1/closedR<N> for another try). Never
# writes in another ~/runs or ~/Topo* directory, but SETUP=1 writes ~/Topo/.git (git fetch, worktree add). The W
# queues' lock ~/runs/W/.slot.lock is opened read only (the shared box gate); without it the script refuses to start.
#
# GATE (P0S-2), copied from phaseP1closed.sh's "GATE CODE" block. The copy differs from it ONLY in smoke_check's
# allowed list: one more line allows exactly a6f837c's additions over 9bdb0ab (git diff --name-only 9bdb0ab a6f837c):
#   topology_study/ptid/runs/main_cases.py, topology_study/experiments/node_miqp/diagnostics/leader_fixed.py,
#   .../diagnostics/preflight.py, .../diagnostics/wgt_readout.py, topology_study/ptid/tests/test_wgt.py,
#   test_p0_e2_arms.py, test_phase_r.py, test_wgs_select_price.py, test_xd_simplify_arms.py (no *.md in that diff).
# The block's own comments and messages are phaseP1closed.sh's, unchanged. P1_D6_ACK=2026-12-19T00:06:01Z on the launch
# line acknowledges D6's failed spend gate as there (EXPERIMENTS.md, "P1 first batch", D6 amendment: it binds P1.3's
# RAND and EXC rows; this script runs none). P1R_GATE_LOG: only ~/runs/P0S/smoke<N>/phaseP0smoke.log.
#
# 0. PREFLIGHT (nothing else starts unless it passes; then the gate): the checkout (commit, clean, the data links,
#    standalone data), Gurobi 13.0.0 in Topo311, the inputs by md5, OPT's starts concatenated (md5), the strict test list
#    (PTID_PENALTY=p2, PTID_P0_STRICT=1: every test passes, nothing skipped, failed or deselected): phaseP1closed.sh's
#    19 files plus test_wgt.py; preflight.py settings for every step kind the chains run: PROP's day (start arm WGT,
#    --world-cases), OPT's day (W2), the NOORD day (WGT), and the end for each (PROP and NOORD with --arms WG,WGT: the
#    loop arm and the DUAL limits' arm registered; settings has no --dual-limits: the limits are checked in each DUAL
#    record by rows --end --dual-limits WGT, and leader_fixed refuses an unknown arm before any work); preflight.py
#    rows on OPT's 96 starts (start arm W2, worlds menus:96). (phaseP1closed.sh's whole-suite info step is left out.)
# Then three kinds of chains:
#   starts  (0 slots) the watcher: every P1R_POLL s (600) it looks at each group not yet eligible, for at most
#           P1R_MAXWAIT s (43200 = 12 h; then the group is REFUSED and its chains are skipped); an eligible group gets
#           st_<g>_copy and st_<g>_rows, then its marker .ready_<g> (a failure: .bad_<g>, chains skipped).
#   lane1 .. laneK (P1R_LANES, default 8) pull ITEMS from one queue: each lane claims the first unclaimed item whose
#           group is ready (OPT's items need no group), runs it as a chain (chain_<item>.log), and claims the next. Each
#           step takes its processes as slots (one process per case) under the box gate, as phaseP1closed.sh's
#           scheduler: ours at most P1R_SLOTS (default 28) and the box's busy python processes + the step's at most 62.
#   final   (0 slots) after every chain: the starts check, the merges, the rows preflights, the readouts, md5 lists.
# ITEMS (4 cases each: one layout, one seed group, draws 0 and 1; queue order = priority: the hard layouts first,
# M2p M2s A2p A2s2 M0 M1 N0 A1, and in each layout PROP's, then NOORD's, then OPT's items, groups 8182 8384 8586; an
# item of a group not ready is passed over, so 8182 and 8586 run at once and 8384's items when it lands):
#   prop_<L>_<g>   (24) settings (day, start arm WGT), the day (day_replay STARTS X 4 1 dev_<L>_ D3 --arm VAL0, eta 120),
#                  participants_check, rows (proposed, worlds battery:4), settings (end), DUAL (--loop-arm WG
#                  --dual-limits WGT --certs --whole-tree --audit), rows --end (--dual-limits WGT), settings,
#                  wrong_cert_check (no row skipped).
#   noord_<L>_<g>  (24) noord_starts.py (cap_day 0) on the group's copy with --feeders dev_<L>_, rows (start, noord, worlds
#                  battery:4, --commit), settings (day, noord), the NOORD day, rows (noord), participants --no-orders,
#                  noord_check --live per case (P1R_NOORD_LIVE=none: the rebuilt check alone), settings (end), DUAL
#                  (--loop-arm WG --dual-limits WGT ...), rows --end (noord, --dual-limits WGT), settings, wrong.
#   opt_<L>_<g>    (12; L = M1 M2s M2p M0) phaseP1closed.sh's pm OPT chain on the group's 4 cases of OPT's 96 starts:
#                  settings (day, W2), the day ("world: 4 M rows ran in 'menus' and replay in 'battery'"), participants,
#                  rows, settings, DUAL (--loop-arm W2, no --dual-limits), rows --end (loop W2), settings, wrong.
# FINAL (0 slots; every step runs; a failed "must" makes chain final exit 1; a family whose items are not all in CHAINS
#    is skipped): fin_starts (the group copies against the merged file), the merged files (each case once, sorted;
#    never overwritten) with their rows preflights: x5_WGT_M_s8186.jsonl + end_WGT_M_s8186.json (48),
#    x5_WGT_A_s8186.jsonl + end_WGT_A_s8186.json (48), x5_WGT_s8186.jsonl + end_WGT_s8186.json (96, worlds battery:96,
#    loop WG, dual_limits WGT), starts_WGTnoord_s8186.jsonl + x5_WGTnoord_s8186.jsonl + end_WGTnoord_s8186.json (96),
#    x5_OPT_M_s8186.jsonl + end_OPT_M_s8186.json (48, loop W2); the readouts (wgt_readout.py at a6f837c: MAST first,
#    then right paths, behind cabinets, cabinet lines, false lines, trees identical, topology solves stopped with the
#    largest gap in H, wall): READ_P1R_prop.md (PROP's and NOORD's 5 + 0 start -> 5 + 1 DUAL end, case by case: the
#    tool's "WG" columns = the start, "WGT" columns = the DUAL end; its per-solve pairing is off, a start's and a
#    DUAL's solve logs are not the same search), READ_P1R_noord_vs_prop.md (5 + 1: "WG" = NOORD, "WGT" = PROP, 96),
#    READ_P1R_opt_vs_prop.md (5 + 1 on the 48 M cases: "WG" = OPT, "WGT" = PROP). arm_compare.py (its Solver table)
#    reads main_cases run rows only (x + 0 arms), not starts or DUAL ends, so it is not run here; the DUAL records'
#    node MIQPs proved / stopped are in SUMMARY_P1R.md and the readouts' stopped columns. STARTS_P1R.txt (each row and
#    end file with its starts' md5), SUMMARY_P1R.md (counts and exits), md5_P1R.txt (md5 of every output),
#    COPY_P1R.txt (the copies-ready list with md5). phaseP1closed.sh planned no P1.2 readout (a separate task).
# TIME (job-h; from WG's stored rows ~/runs/WGS/x5_WG_s8186.jsonl and end_WG_s8186.json, phaseP1closed.sh's estimates,
# and the WGT pilot's DUAL, 1.24 x WG's on its 4 hard days; UNVERIFIED for PROP's starts): PROP days 79 (A 36: A2p 16,
# A2s2 11, A1 4, N0 5; M 43: M2p 19, M2s 12, M0 6, M1 5; the longest day 2.2 h, M2p), PROP DUAL about 40 (WG's P1 DUAL
# about 32 with --whole-tree --audit; up to 50), wrong 3: about 122; NOORD 172-202 (days 64-79, --live 64-79, DUAL
# about 41, the rest 3; P1R_NOORD_LIVE=none: about 64-79 less); OPT M about 61 (days 43, DUAL 16, wrong 1.5). About 355-
# 385 job-h in all. At 28 slots about 13-14 h if the slots stay full, 15-18 h with the tails (a 4-case step holds its
# slots until its slowest case ends) and the gate; group 8384 adds its own wait: its critical item noord_M2p_8384 (day
# 2.2 h, --live 2.2 h, DUAL about 1 h) ends about 6 h after it lands.
#
# Launch, in a clean shell, from the directory holding this script (e.g. ~/P1Rin; the line unsets every variable this
# script and the other P1 scripts read, so no setting from another launch leaks in; an option goes on the line itself,
# after the unset; an existing run dir is refused):
#   unset CHAINS SLOTS LANES SETUP DRYRUN SCHEDTEST PART P1A_COMMIT P1_COMMIT P1_D6_ACK P0S2_LOG ${!P1P_*} ${!P1C_*} \
#   ${!P1X_*} ${!P1R_*}; RD=~/runs/P1/closedR; if [ -e $RD ]; then echo "$RD exists: not launched"; else mkdir -p $RD \
#   && cp phaseP1R.sh $RD/ && cd ~ && P1R_DIR=$RD P1R_COMMIT=a6f837cc0ec5335808efc87e2ed652c96e728444 \
#   P1_D6_ACK=2026-12-19T00:06:01Z SETUP=1 nohup bash $RD/phaseP1R.sh > $RD/phaseP1R.log 2>&1 & fi
#   (DRYRUN=1 prints every step and the queue, and writes nothing (no SETUP); P1R_SLOTS=N: our processes at most,
#   default 28, at least 4; P1R_LANES=N, default 8; CHAINS="...": a subset of the items, in queue order;
#   P1R_NOORD_LIVE=none: the NOORD days get the rebuilt check alone (about 64-79 job-h less; default all: --live).)
# Scheduler test, once on the server before the launch: SCHEDTEST=1 bash phaseP1R.sh (about 5 min; a new mktemp
# directory and a lock of its own: 3 lanes pull three 1-slot items of 90 s at SLOTS=2, HOLD=5; it ends "SCHEDULER TEST
# PASSED", exit 0, or "SCHEDULER TEST FAILED", exit 1).
# PAUSE / ABORT (no resume): touch $RD/.stop_p1r: each lane stops before its next step that takes slots (a running step
# finishes), the watcher stops waiting, the final chain still runs. A stopped or failed item is rerun only in a new run
# dir closedR<N> with CHAINS naming it (its final skips each family not wholly in CHAINS: such a merged file is made by
# hand from the md5-listed files of both run dirs). After a CODE fix: a new commit, a new checkout P1R_TOPO=~/Topo_P1R<N>
# with SETUP=1, a new script version; the gate checks the new commit's code as above.
# Logs: chain_preflight.log (preflight and gate), chain_starts.log, chain_lane<i>.log (claims, item exits),
# chain_<item>.log (ends "exit 0" / "exit 1" / "stopped"), chain_final.log, logs/<step>.log, .claimed and .ended (item,
# lane or exit, UTC), phaseP1R.log (its last line: "P1R ended <UTC>: every chain exit 0" or "NOT CLEAN: <chains>",
# skipped items, the merged row and end counts, the md5 and copy lists).
HOMEDIR=${P1R_HOME:-/home/ubuntu}       # (P1R_HOME: a local DRYRUN test only)
TOPO=${P1R_TOPO:-$HOMEDIR/Topo_P1R}
TS=$TOPO/topology_study
P1D=$HOMEDIR/runs/P1
R=${P1R_DIR:-$P1D/closedR}
WD=${P1R_STARTS_DIR:-$HOMEDIR/runs/WGT/full}     # PROP's starts run (phaseWGT96.sh's run dir; read only)
SLOTS=${P1R_SLOTS:-28}; LANES=${P1R_LANES:-8}; BOX=62; HOLD=90; N=4   # N: the cases (and processes) of an item's step
POLL=${P1R_POLL:-600}; MAXWAIT=${P1R_MAXWAIT:-43200}                  # the starts watcher: every 10 min, at most 12 h
GATE_POLL=${P1R_GATE_POLL:-600}; GATE_MAX=${P1R_GATE_MAX:-28800}      # the P0S-2 gate: every 10 min, at most 8 h
P0S2_LOG=${P1R_GATE_LOG:-$HOMEDIR/runs/P0S/smoke2/phaseP0smoke.log}
STOPF=$R/.stop_p1r; GATE_EXTRA=         # (the gate code: the stop file; this commit adds no tuning file)
GATE=$HOMEDIR/runs/W/.slot.lock         # the box gate: the W queues' lock (opened read only; no lock of our own)
D=experiments/node_miqp/diagnostics
D3=START_CLIMB=0,SWITCH_CLIMB=0
ETA=120                                 # PTID_ETA_HOURS of every step on 5 + 1 data (24 x 5 passive days, D10)
SEEDS=81,82,83,84,85,86
GRP="8182 8384 8586"                    # the seed groups of PROP's starts (32 cases each)
S96=$HOMEDIR/runs/WGS/starts_WG_s8186.jsonl                             # WG's 96 starts: the case names only
O81=$HOMEDIR/runs/W/starts_OPT_s81.jsonl; O86=$HOMEDIR/runs/W/starts_OPT_s8286.jsonl
OST=$R/starts_OPT_s8186.jsonl           # OPT's 96 starts (O81 + O86), the copy the OPT items read
WM=$WD/starts_WGT_s8186.jsonl; WMLOG=$WD/logs/rows96_s5.log; WENDED=$WD/.ended
PASS96="PREFLIGHT PASSED rows starts_WGT_s8186.jsonl step=start passive_days=5 n=96 kind=proposed worlds=battery:96"
NOORD_LIVE=${P1R_NOORD_LIVE:-all}       # all: noord_check --live in every NOORD item; none: the rebuilt check alone
LAYORD="M2p M2s A2p A2s2 M0 M1 N0 A1"   # the queue's priority (WG's day hours per layout, the longest first)
LAYM="M2p M2s M0 M1"; LAYA="A2p A2s2 N0 A1"
declare -A NMET=([A1]=52 [M1]=52 [A2s2]=68 [M2s]=68 [A2p]=74 [M2p]=74 [N0]=55 [M0]=55)
L=$R/logs
utc() { date -u +%FT%TZ; }
gseeds() { echo "${1:0:2},${1:2:2}"; }                                  # 8182 -> 81,82
names() { local s d; for s in $(gseeds $2 | tr , ' '); do for d in 0 1; do echo -n "main_edp_dev_${1}_${d}_n${NMET[$1]}_s$s "; done; done; }
names_csv() { local x; x=$(names $1 $2); x=${x% }; echo "${x// /,}"; }  # LAYOUT GROUP: the item's 4 case names
pass32() { echo "PREFLIGHT PASSED rows starts_WGT_s$1.jsonl step=start passive_days=5 n=32 kind=proposed worlds=battery:32"; }

# ------------------------------------------------------------------ helpers (phaseP1closed.sh's; checks inside steps)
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
    if [ "$n" -gt 0 ]; then take "$n" || { echo "stopped before $name $(utc) (.stop_p1r)"; return 2; }; fi
    echo "  begin $(utc)${TOOK:+ ($TOOK)}"; TOOK=
    if [ "$n" -gt 0 ]; then
        ( eval "$c" ) > $log 2>&1 9<&- & pid=$!
        sleep $HOLD; flock -u 9; exec 9<&-
        wait $pid; rc=$?; give "$n"
    else
        ( eval "$c" ) > $log 2>&1; rc=$?
    fi
    grep -q "Traceback" $log && tb=1            # the command's own output only: read before any check line is added
    if [ $rc = 0 ] && [ -n "$chk" ]; then            # (the check runs before its line enters the log it may read)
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
    case $rc in 0) echo "exit 0 $(utc)" ;; 2) echo "stopped $(utc) (.stop_p1r)" ;; *) echo "exit 1 $(utc)" ;; esac
}
run_chain() {               # NAME: the chain with its log chain_NAME.log (DRYRUN: printed)
    if [ -n "$DRYRUN" ]; then chain_body $1; else chain_body $1 > $R/chain_$1.log 2>&1; fi
}
chain_exit() { grep -h '^exit\|^stopped' $R/chain_$1.log 2>/dev/null | tail -n 1 | cut -d' ' -f1-2; }
# ------------------------------------------------------------------ GATE CODE (P0S-2): from this line to the line
# "end of the gate code" the text is identical in phaseP1closed.sh and phaseP1passive.sh (one gate, the same messages).
# Set before it: P0S2_LOG (the smoke's log), GATE_POLL and GATE_MAX (s), STOPF (the script's stop file); before
# smoke_check runs: TS (the checkout's topology_study), C (its commit) and GATE_EXTRA (the files C may differ in beyond
# the P1 branch's additions, each exactly: passive apply's two P1tune files; empty otherwise).
SMOKE_CHAINS="edpp edpn d4 edp bt e2_WG e2_WGB e2_W0 e2_W0N rand randf exc noord dualp fquw cmp"   # P0S-2's default
gate_state() {              # P0S-2's end: clean, bad (ended NOT CLEAN), hold (every chain exit 0, but D6's gate or the
    local last              # DUAL switch check failed, or no D6 result: a person decides) or wait (still running)
    last=$(tail -n 1 "$P0S2_LOG" 2>/dev/null)
    case "$last" in
        "P0S-2 smoke ended "*"NOT CLEAN"*) echo bad; return ;;
        "P0S-2 smoke ended "*"every chain exit 0"*) ;;
        "P0S-2 smoke ended "*) echo bad; return ;;
        *) echo wait; return ;;
    esac
    case "$last" in *"dualp_vs_p0s1 (exit "*) echo hold; return ;; esac
    if d6_acked; then echo clean; return; fi
    case "$last" in
        *"ratio_gate (exit "*) echo hold ;;
        *"; D6 gate 0.95 on the registered fill (info): BASELINE CHECK PASSED; "*) echo clean ;;
        *) echo hold ;;
    esac
}
d6_acked() {                # 0: P1_D6_ACK names this smoke's end time ("P0S-2 smoke ended <P1_D6_ACK>: ...") and the
    local last              # smoke ended every chain exit 0 without a dualp failure: D6's spend gate failed (or gave no
    last=$(tail -n 1 "$P0S2_LOG" 2>/dev/null)       # result) and is acknowledged: it binds P1.3's RAND and EXC rows,
    [ -n "$P1_D6_ACK" ] || return 1                 # which wait for a revised, registered procedure; no P1 script runs
    case "$last" in "P0S-2 smoke ended $P1_D6_ACK: every chain exit 0"*) ;; *) return 1 ;; esac   # a RAND or EXC row
    case "$last" in *"dualp_vs_p0s1 (exit "*) return 1 ;; esac
    case "$last" in *"ratio_gate (exit "*) return 0 ;; *"; D6 gate 0.95 on the registered fill (info): BASELINE CHECK PASSED; "*) return 1 ;; esac
    return 0
}
d6_note() {                 # the acknowledgement, printed with the gate's verdict (empty if none applies)
    d6_acked && echo " [D6 spend gate failed, acknowledged by P1_D6_ACK=$P1_D6_ACK (EXPERIMENTS.md, \"P1 first batch\", D6 amendment): it binds P1.3's RAND and EXC rows, which wait for a revised registered procedure; this script runs no RAND or EXC row]"
    return 0
}
gate_why() {                # why the gate holds (the smoke's last line)
    local last w=
    last=$(tail -n 1 "$P0S2_LOG" 2>/dev/null)
    case "$last" in *"ratio_gate (exit "*) w="${w}ratio_gate (D6's spend gate) failed; " ;; esac
    case "$last" in *"dualp_vs_p0s1 (exit "*) w="${w}dualp_vs_p0s1 (the D trees under --whole-tree --audit) failed; " ;; esac
    case "$last" in *"; D6 gate 0.95 on the registered fill (info): BASELINE CHECK PASSED; "*) ;;
        *) w="${w}the D6 field is not 'BASELINE CHECK PASSED'; " ;; esac
    [ -n "$P1_D6_ACK" ] && ! d6_acked && w="${w}P1_D6_ACK=$P1_D6_ACK does not acknowledge it (another end time, or a dualp failure); "
    echo "${w%; }"
}
smoke_check() {             # the smoke ran what P1 runs: its 16 default chains and final "exit 0"; its commit's code
    local sd=${P0S2_LOG%/*} sc c bad= f other=      # = C's but for the P1 branch's additions and GATE_EXTRA (0: yes)
    for c in $SMOKE_CHAINS final; do
        [ "$(grep -h '^exit\|^stopped' $sd/chain_$c.log 2>/dev/null | tail -n 1 | cut -d' ' -f1-2)" = "exit 0" ] || bad="$bad$c "
    done
    [ -z "$bad" ] || { echo "the smoke's chains not ended 'exit 0' (or not run): $bad"; return 1; }
    sc=$(sed -n 's/^start .* P0S-2 smoke, commit \([0-9a-f]\{40\}\), run dir .*$/\1/p' $sd/chain_preflight.log 2>/dev/null | tail -n 1)
    [ -n "$sc" ] || { echo "no 'start ... P0S-2 smoke, commit C, run dir' line in $sd/chain_preflight.log"; return 1; }
    f=$(git -C $TS/.. diff --name-only $sc $C -- topology_study/ptid topology_study/experiments/node_miqp/diagnostics \
        topology_study/standalone topology_study/experiments/node_miqp/P1tune) || { echo "git diff $sc $C failed"; return 1; }
    for c in $f; do
        case " $GATE_EXTRA " in *" $c "*) continue ;; esac
        case $c in
            topology_study/experiments/node_miqp/P1tune/*) ;;      # (the tuning files: only GATE_EXTRA's, each exactly)
            *flynn*|*passive_tol*|topology_study/ptid/runs/passive_baselines.py|topology_study/ptid/tests/golden/passive_baselines_*) continue ;;
            topology_study/experiments/node_miqp/diagnostics/arm_compare.py|*.md) continue ;;   # (arm_compare: a readout)
            topology_study/ptid/runs/main_cases.py|topology_study/experiments/node_miqp/diagnostics/leader_fixed.py|topology_study/experiments/node_miqp/diagnostics/preflight.py|topology_study/experiments/node_miqp/diagnostics/wgt_readout.py|topology_study/ptid/tests/test_wgt.py|topology_study/ptid/tests/test_p0_e2_arms.py|topology_study/ptid/tests/test_phase_r.py|topology_study/ptid/tests/test_wgs_select_price.py|topology_study/ptid/tests/test_xd_simplify_arms.py) continue ;;   # (P1R: a6f837c's WGT additions over 9bdb0ab, each exactly)
        esac
        other="$other$c "
    done
    [ -z "$other" ] || { echo "the code differs from the smoke's ($sc) beyond the P1 additions: $other"; return 1; }
    echo "the smoke's 16 chains and final exit 0; its commit $sc; differs from $C only in: ${f//$'\n'/ }"
}
gate_start() {              # at the start, before anything is written (0: go on): no P0S-2 log, or a smoke that ended
    local s                 # NOT CLEAN or held, is refused at once (1)
    [ -f "$P0S2_LOG" ] || { echo "GATE REFUSED $(utc): no P0S-2 log $P0S2_LOG; nothing runs"; return 1; }
    s=$(gate_state)
    echo "gate at the start $(utc): P0S-2 $s$(d6_note) (its last line: $(tail -n 1 "$P0S2_LOG" | cut -c1-300))"
    case $s in
        bad) echo "GATE REFUSED $(utc): P0S-2 ended NOT CLEAN; nothing runs"; return 1 ;;
        hold) echo "GATE HELD (refused) $(utc): P0S-2 ended every chain exit 0, but $(gate_why); a person decides; nothing runs"; return 1 ;;
    esac
    return 0
}
gate_wait() {               # poll the gate every GATE_POLL s, at most GATE_MAX s (0: passed; 1: refused; 2: stopped)
    local t0 s m
    t0=$(date +%s)
    while :; do
        s=$(gate_state)
        case $s in
            clean) if m=$(smoke_check); then echo "GATE PASSED $(utc)$(d6_note): $(tail -n 1 "$P0S2_LOG" | cut -c1-400); $m"; return 0
                   else echo "GATE REFUSED $(utc): P0S-2 ended clean, but $m"; return 1; fi ;;
            bad) echo "GATE REFUSED $(utc): P0S-2 ended NOT CLEAN: $(tail -n 1 "$P0S2_LOG" | cut -c1-400)"; return 1 ;;
            hold) echo "GATE HELD (refused) $(utc): P0S-2 ended every chain exit 0, but $(gate_why); the P0 registration needs a person before any P1 row: $(tail -n 1 "$P0S2_LOG" | cut -c1-400)"; return 1 ;;
        esac
        [ -e "$STOPF" ] && { echo "stopped while waiting for the gate $(utc) (${STOPF##*/})"; return 2; }
        if [ $(( $(date +%s) - t0 )) -ge $GATE_MAX ]; then
            echo "GATE REFUSED $(utc): P0S-2 has not ended after $((GATE_MAX / 60)) min (last line: $(tail -n 1 "$P0S2_LOG" 2>/dev/null | cut -c1-200))"
            return 1
        fi
        echo "gate $(utc): P0S-2 still running; next look in $((GATE_POLL / 60)) min"
        sleep $GATE_POLL
    done
}
gate_look() {               # DRYRUN: the gate looked at, not waited for (the smoke check too if P0S-2 ended clean)
    local s m
    s=$(gate_state)
    echo "gate (DRYRUN: looked at, not waited for): P0S-2 $s$([ $s = hold ] && echo ": $(gate_why)")$(d6_note)"
    if [ $s = clean ]; then
        if m=$(smoke_check); then echo "smoke check (DRYRUN): passed: $m"; else echo "smoke check (DRYRUN): REFUSED: $m"; fi
    fi
    return 0
}
# ------------------------------------------------------------------ end of the gate code

# ------------------------------------------------------------------ the queue, the lanes and the starts watcher
group_of() { echo ${1##*_}; }           # an item's seed group (prop_M2p_8182 -> 8182)
needs_group() { case $1 in prop_*|noord_*) return 0 ;; *) return 1 ;; esac; }   # OPT's items read OPT's own starts
claim_next() {              # LANE: claim the queue's first unclaimed item whose group is ready (mkdir: once) and print
    local it g w=           # it (0); 1: nothing left; 3: items wait for a group. A refused group's items are skipped.
    for it in $QUEUE; do
        [ -d $R/.claim/$it ] && continue
        if needs_group $it; then
            g=$(group_of $it)
            if [ -e $R/.bad_$g ]; then
                mkdir $R/.claim/$it 2>/dev/null && { echo "$it skipped $(utc) (group $g: $(head -c 200 $R/.bad_$g))" >> $R/.ended
                    echo "skipped $it $(utc): group $g refused" >&2; }
                continue
            fi
            [ -e $R/.ready_$g ] || { w=1; continue; }
        fi
        mkdir $R/.claim/$it 2>/dev/null || continue
        echo "$it lane$1 $(utc)" >> $R/.claimed; echo $it; return 0
    done
    [ -n "$w" ] && return 3
    return 1
}
lane() {                    # I: claim the next ready item, run it as a chain, until the queue is empty (or .stop_p1r)
    local i=$1 it r x rc=0 said=
    echo "lane $i; queue $QUEUE"
    while :; do
        [ -e $STOPF ] && { echo "stopped before its next item $(utc) (.stop_p1r)"; [ $rc = 0 ] && return 2; return 1; }
        it=$(claim_next $i); r=$?
        case $r in
            0) echo "claimed $it $(utc)"; said=
               run_chain $it; x=$(chain_exit $it)
               echo "$it ${x:-no exit line} $(utc)" >> $R/.ended
               echo "item $it: ${x:-no exit line} $(utc)"
               case "$x" in "exit 0") ;; stopped) [ $rc = 0 ] && return 2; return 1 ;; *) rc=1 ;; esac ;;
            3) [ -n "$said" ] || echo "waiting for a starts group $(utc) (items of a group not ready yet)"; said=1; sleep 60 ;;
            *) break ;;
        esac
    done
    return $rc
}
gstate() {                  # GROUP: merged | part | wait | bad:<why> (PROP's starts of the group, read only)
    if [ -s "$WM" ] && grep -qF -- "$PASS96" "$WMLOG" 2>/dev/null; then echo merged
    elif [ -s "$WD/parts/starts_WGT_s$1.jsonl" ] && grep -qF -- "$(pass32 $1)" "$WD/logs/s5_$1_rows.log" 2>/dev/null; then echo part
    elif grep -q "^s5_$1 [1-9]" "$WENDED" 2>/dev/null; then echo "bad:the starts run's step s5_$1 ended exit != 0 ($WENDED: $(grep "^s5_$1 " "$WENDED" | tail -n 1))"
    else echo wait; fi
}
gsrc() { [ "$2" = merged ] && echo "$WM" || echo "$WD/parts/starts_WGT_s$1.jsonl"; }   # GROUP STATE: the source file
groups_used() { local g it; for g in $GRP; do for it in $QUEUE; do needs_group $it && [ $(group_of $it) = $g ] && { echo -n "$g "; break; }; done; done; }
ready_group() {             # GROUP STATE: copy the group's rows, check them; the marker .ready_<g> or .bad_<g>
    local g=$1 src S=$R/starts_WGT_s$1.jsonl
    src=$(gsrc $g $2)
    if step st_${g}_copy 0 must "set -o pipefail; python -B -c \"\$GPICK_PY\" $S $src $S96 $(gseeds $g) | tee -a $R/starts_sources.txt" \
            "nrows $S 32 && has $L/st_${g}_copy.log 'the reference cases (32)'" "$S" \
        && step st_${g}_rows 0 must "python -B $D/preflight.py rows $S --step start --passive-days 5 --expect 32 --start-arm WGT --commit $C" \
            "has $L/st_${g}_rows.log '$(pass32 $g)'"; then
        [ -n "$DRYRUN" ] && return 0
        mark ready_$g "$(utc) from $src"; echo "STARTS READY $(utc): group $g ($2: $src)"; return 0
    fi
    mark bad_$g "$(utc): its copy or rows check failed ($src)"; echo "STARTS REFUSED $(utc): group $g, its copy or rows check failed"; return 1
}
watch() {                   # the groups the queue needs: ready as soon as they land, at most MAXWAIT s (then refused)
    local t0 g s pend rc=0
    pend=$(groups_used); t0=$(date +%s)
    echo "starts watcher $(utc): groups $pend(every $((POLL / 60)) min, at most $((MAXWAIT / 60)) min; source $WD)"
    while [ -n "$pend" ]; do
        for g in $pend; do
            s=$(gstate $g)
            case $s in
                merged|part) ready_group $g $s || rc=1; pend=$(echo " $pend " | sed "s/ $g / /") ;;
                bad:*) mark bad_$g "$(utc): ${s#bad:}"; echo "STARTS REFUSED $(utc): group $g: ${s#bad:}"; rc=1
                       pend=$(echo " $pend " | sed "s/ $g / /") ;;
            esac
        done
        pend=$(echo $pend)
        [ -z "$pend" ] && break
        [ -e $STOPF ] && { echo "stopped while waiting for groups $pend $(utc) (.stop_p1r)"; return 2; }
        if [ $(( $(date +%s) - t0 )) -ge $MAXWAIT ]; then
            for g in $pend; do mark bad_$g "$(utc): no starts after $((MAXWAIT / 60)) min"; echo "STARTS REFUSED $(utc): group $g: no starts after $((MAXWAIT / 60)) min"; done
            return 1
        fi
        echo "starts $(utc): waiting for groups $pend; next look in $((POLL / 60)) min"
        sleep $POLL
    done
    return $rc
}
watch_look() {              # DRYRUN: each group's state now (not waited for), and the steps an eligible group runs
    local g s
    for g in $(groups_used); do
        s=$(gstate $g)
        case $s in
            merged|part) echo "group $g: eligible now ($s: $(gsrc $g $s))"; ready_group $g $s ;;
            wait) echo "group $g: not landed yet (would be polled every $((POLL / 60)) min, at most $((MAXWAIT / 60)) min, then refused)" ;;
            *) echo "group $g: REFUSED: ${s#bad:}" ;;
        esac
    done
}
IFS= read -r -d '' GPICK_PY <<'PY'
import hashlib, json, os, sys
out, src, ref, seeds = sys.argv[1], sys.argv[2], sys.argv[3], {int(s) for s in sys.argv[4].split(",")}
if os.path.exists(out):                         # OUT SRC REF SEEDS: SRC's rows of SEEDS, line for line, exactly REF's cases
    sys.exit(f"STARTS COPY REFUSED: {out} exists (never overwritten)")
name = lambda f: f if isinstance(f, str) else f["name"]
seed = lambda n: int(n.rsplit("_s", 1)[1])
md5 = lambda p: hashlib.md5(open(p, "rb").read()).hexdigest()
want = sorted(n for n in (name(json.loads(x)["feeder"]) for x in open(ref, encoding="utf-8") if x.strip()) if seed(n) in seeds)
lines, seen = [], set()
for x in open(src, encoding="utf-8", newline=""):
    if not x.strip():
        continue
    n = name(json.loads(x)["feeder"])
    if seed(n) > 92:
        sys.exit(f"STARTS COPY REFUSED: {n}: a seed above 92")
    if seed(n) not in seeds:
        continue
    if n in seen:
        sys.exit(f"STARTS COPY REFUSED: {n} twice in {src}")
    seen.add(n)
    lines.append(x if x.endswith("\n") else x+"\n")
if sorted(seen) != want:
    sys.exit(f"STARTS COPY REFUSED: {len(seen)} cases of seeds {sorted(seeds)} in {src}, not the reference's {len(want)} "
             f"(missing {sorted(set(want)-seen)[:3]}, extra {sorted(seen-set(want))[:3]})")
with open(out, "x", encoding="utf-8", newline="") as g:
    g.write("".join(lines))
print(f"{os.path.basename(out)} md5 {md5(out)}: {len(lines)} starts of seeds {','.join(map(str, sorted(seeds)))} copied "
      f"line for line from {src} (md5 {md5(src)} when copied); the reference cases ({len(want)}) of {os.path.basename(ref)}")
PY
IFS= read -r -d '' SAME_PY <<'PY'
import hashlib, json, sys
merged, copies = sys.argv[1], sys.argv[2:]      # MERGED COPY...: every copy's row line equals the merged file's
def rows(p):
    d = {}
    for x in open(p, encoding="utf-8", newline=""):
        if x.strip():
            f = json.loads(x)["feeder"]
            n = f if isinstance(f, str) else f["name"]
            if n in d:
                sys.exit(f"STARTS CHECK FAILED: {n} twice in {p}")
            d[n] = hashlib.md5(x.rstrip("\r\n").encode("utf-8")).hexdigest()
    return d
M, bad, n = rows(merged), [], 0
for p in copies:
    for k, h in rows(p).items():
        n += 1
        if M.get(k) != h:
            bad.append(f"{k} ({p}: {'not in the merged file' if k not in M else 'another line'})")
if bad or not n:
    sys.exit(f"STARTS CHECK FAILED: {len(bad)} of {n} rows differ from the merged file's: {bad[:3]}")
print(f"STARTS SAME AS MERGED: {n} of {n} rows of {len(copies)} group copies equal the merged file's rows line for line "
      f"(md5 per line); merged {merged}: {len(M)} rows, md5 {hashlib.md5(open(merged, 'rb').read()).hexdigest()}")
PY
[ -n "$P1R_LIB" ] && return 0 2>/dev/null          # (tests of the helpers source the file up to here)

# ------------------------------------------------------------------ SCHEDTEST=1: the lanes and the scheduler for real
if [ -n "$SCHEDTEST" ]; then
    [ -z "$DRYRUN" ] || { echo "SCHEDTEST runs the scheduler for real: not with DRYRUN"; exit 1; }
    R=$(mktemp -d "${TMPDIR:-/tmp}/p1r_sched.XXXXXX") || exit 1
    L=$R/logs; mkdir -p $L $R/.claim; echo 0 > $R/.used; : > $R/.claimed; : > $R/.ended; GATE=$R/.slot.lock; : > $GATE
    STOPF=$R/.stop_p1r; SLOTS=2; HOLD=5; C=schedtest; QUEUE="sched_1 sched_2 sched_3"
    chain_go() { step $1 1 must "date +%s > $R/b${1#sched_}; sleep 90; date +%s > $R/e${1#sched_}"; }
    echo "scheduler test $(utc) in $R: 3 lanes, queue $QUEUE (one 1-slot step of 90 s each), SLOTS=$SLOTS, HOLD=$HOLD, box $BOX"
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
        last=$(sort -n $R/b1 $R/b2 $R/b3 | tail -n 1)                         # the third start
        ended=$(sort -n $R/e1 $R/e2 $R/e3 | head -n 1)                        # the first end
        echo "most at once $most (at most $SLOTS); the third start $((last - ended)) s after the first end; .used $(cat $R/.used)"
        [ "$most" -le $SLOTS ] && [ "$most" -ge 2 ] || { echo "CHECK FAILED: $most steps at once, not 2 (1: the box had no room for a second?)"; ok=; }
        [ $last -ge $ended ] || { echo "CHECK FAILED: the third step started before a slot was free"; ok=; }
        [ "$(cat $R/.used)" = 0 ] || { echo "CHECK FAILED: .used is $(cat $R/.used) after the steps, not 0"; ok=; }
    fi
    if [ -n "$ok" ]; then echo "SCHEDULER TEST PASSED $(utc) ($R)"; exit 0; else echo "SCHEDULER TEST FAILED $(utc) ($R)"; exit 1; fi
fi

# ------------------------------------------------------------------ arguments, checkout and environment (refusals first)
case "$R" in $P1D/closedR|$P1D/closedR[0-9]*) ;; *) echo "P1R_DIR must be $P1D/closedR or $P1D/closedR<N>"; exit 1 ;; esac
[ -n "$P1R_COMMIT" ] || { echo "give P1R_COMMIT (a6f837cc0ec5335808efc87e2ed652c96e728444, exp/wgt_20261219, pushed)"; exit 1; }
case "$P0S2_LOG" in $HOMEDIR/runs/P0S/smoke[0-9]*/phaseP0smoke.log) ;; *) echo "P1R_GATE_LOG must be $HOMEDIR/runs/P0S/smoke<N>/phaseP0smoke.log"; exit 1 ;; esac
case "$TOPO" in $HOMEDIR/Topo_P1R|$HOMEDIR/Topo_P1R[0-9]|$HOMEDIR/Topo_P1R[0-9][0-9]) ;; *) echo "P1R_TOPO must be $HOMEDIR/Topo_P1R or $HOMEDIR/Topo_P1R<N> (N one or two digits: a code-fix retry's new checkout)"; exit 1 ;; esac
case "$WD" in $HOMEDIR/runs/WGT/full|$HOMEDIR/runs/WGT/full[0-9]*) ;; *) echo "P1R_STARTS_DIR must be $HOMEDIR/runs/WGT/full or $HOMEDIR/runs/WGT/full<N>"; exit 1 ;; esac
case "$NOORD_LIVE" in all|none) ;; *) echo "P1R_NOORD_LIVE=$NOORD_LIVE: give all or none"; exit 1 ;; esac
[ "$SLOTS" -ge $N ] 2>/dev/null || { echo "P1R_SLOTS=$SLOTS: give at least $N (an item step's processes)"; exit 1; }
[ "$LANES" -ge 1 ] 2>/dev/null && [ "$LANES" -le 16 ] || { echo "P1R_LANES=$LANES: give 1 to 16"; exit 1; }
ALL=$(for x in $LAYORD; do for g in $GRP; do echo -n "prop_${x}_$g "; done; for g in $GRP; do echo -n "noord_${x}_$g "; done
      case $x in M*) for g in $GRP; do echo -n "opt_${x}_$g "; done ;; esac; done)
CHAINS=$(echo ${CHAINS:-$ALL})
for c in $CHAINS; do case " $ALL " in *" $c "*) ;; *) echo "unknown item $c (the items: $ALL)"; exit 1 ;; esac; done
[ -z "$(echo $CHAINS | tr ' ' '\n' | sort | uniq -d)" ] || { echo "an item named twice in CHAINS"; exit 1; }
QUEUE=$(echo $(for c in $ALL; do case " $CHAINS " in *" $c "*) echo $c ;; esac; done))    # always in the priority order
[ -f "$GATE" ] && [ -r "$GATE" ] || { echo "REFUSED: no readable $GATE (the W queues' lock: the box gate the P1 scripts share; no lock of our own); nothing runs"; exit 1; }
if [ -n "$(groups_used)" ] && { [ ! -d "$WD" ] || [ ! -f "$WD/phaseWGT96.log" ]; }; then
    echo "REFUSED: no starts run $WD (phaseWGT96.sh's run dir, with phaseWGT96.log): PROP's starts cannot land; nothing runs"; exit 1
fi
if [ -d $R ] && [ -n "$(ls -A $R | grep -v '^phaseP1R\.\(sh\|log\)$')" ]; then        # (DRYRUN too: nothing is written)
    echo "REFUSED: $R holds files of an earlier try: give P1R_DIR=$P1D/closedR<N>; nothing runs"; exit 1
fi
GSTART=$(gate_start); rc=$?; echo "$GSTART"     # the gate at once (no log, NOT CLEAN or held: refused before anything
[ $rc = 0 ] || exit 1                           # is written, SETUP included); its lines go to chain_preflight.log too
{ source ~/miniconda3/etc/profile.d/conda.sh && conda activate Topo311; } 2>/dev/null || [ -n "$DRYRUN" ] \
    || { echo "no conda env Topo311"; exit 1; }
if [ -n "$SETUP" ] && [ -z "$DRYRUN" ] && [ ! -e $TOPO ]; then
    git -C $HOMEDIR/Topo fetch -q origin exp/wgt_20261219 \
        && git -C $HOMEDIR/Topo worktree add --detach $TOPO $P1R_COMMIT || { echo "SETUP FAILED"; exit 1; }
    ln -s $HOMEDIR/Topo/data $TOPO/data && ln -s $HOMEDIR/Topo/outputs $TOPO/outputs \
        && mkdir -p $TOPO/data_external/pvgis_oviedo_2019 \
        && cp $HOMEDIR/Topo/data_external/pvgis_oviedo_2019/*.csv $TOPO/data_external/pvgis_oviedo_2019/ \
        && (cd $TS/standalone && python setup_data.py) || { echo "SETUP FAILED"; exit 1; }
fi
cd $TS || { echo "no checkout $TS (SETUP=1 makes it)"; exit 1; }
[ ${#P1R_COMMIT} -ge 7 ] && case $(git rev-parse HEAD) in $P1R_COMMIT*) true ;; *) false ;; esac \
    || { echo "checkout $TS is at $(git rev-parse --short=8 HEAD), not $P1R_COMMIT"; exit 1; }
[ -z "$(git status --porcelain --untracked-files=no)" ] || { echo "checkout is dirty"; exit 1; }
C=$(git rev-parse HEAD)
export OMP_NUM_THREADS=1 MKL_NUM_THREADS=1 OPENBLAS_NUM_THREADS=1 PYTHONIOENCODING=utf-8 PYTHONPATH=$TS PTID_PENALTY=p2
unset PTID_ETA_HOURS PTID_BUILDER_TOL PTID_P0_PREFLIGHT PTID_P0_STRICT
if [ -z "$DRYRUN" ]; then
    mkdir -p $R $L $R/.claim; echo 0 > $R/.used; : > $R/.claimed; : > $R/.ended
    PLOG=$R/chain_preflight.log
    echo "$GSTART" >> $PLOG
else
    PLOG=/dev/null
fi

# ------------------------------------------------------------------ command builders
pset() {                    # STEP KIND START_ARM [--arms A,B] INPUT...: preflight.py settings before a probing-day step
    local st=$1 k=$2 a=$3 ar=; shift 3
    [ "$1" = --arms ] && { ar=" --arms $2"; shift 2; }
    echo "PTID_ETA_HOURS=$ETA python -B $D/preflight.py settings --step $st --passive-days 5 --seeds $SEEDS --kind $k --start-arm $a$ar$([ $st = day ] && echo " --overrides $D3") --input $* --commit $C"
}
psetok() { echo "has $L/$1.log 'PREFLIGHT PASSED settings step=$2 passive_days=5 penalty=p2 eta_hours=$ETA world=battery v1 kind=$3 arms=${4:--} commit=$C'"; }
prows() {                   # ROWS N KIND START_ARM [--end END --loop-arm A [--dual-limits WGT]]: rows after a day step
    local f=$1 n=$2 k=$3 a=$4; shift 4
    echo "python -B $D/preflight.py rows $f --step day --passive-days 5 --expect $n --kind $k --start-arm $a --day-arm VAL0 --commit $C${*:+ $*}"
}
prowsok() {                 # STEPNAME ROWS N KIND [END LOOP [DUAL_LIMITS]]: its PASSED line (every world "battery")
    echo "has $L/$1.log 'PREFLIGHT PASSED rows ${2##*/} step=day passive_days=5 n=$3 kind=$4 worlds=battery:$3${5:+ end=${5##*/} loop=$6}${7:+ dual_limits=$7}'"
}
dayc() { echo "PTID_ETA_HOURS=$ETA python -B $D/day_replay.py $*"; }
startsmd5() { echo "echo \"starts ${1##*/} md5 \$(md5sum < $1 | cut -d' ' -f1)\""; }   # (the day's log names its starts)
partc() { echo "python -B $D/participants_check.py $1 --expect $2${3:+ $3}"; }
dualc() { echo "PTID_ETA_HOURS=$ETA python -B $D/leader_fixed.py $1 $2 --dual --arms D --loop-arm $3${5:+ --dual-limits $5} --certs --whole-tree --audit --workers $4"; }
wrongc() { echo "PTID_ETA_HOURS=$ETA python -B $D/wrong_cert_check.py $1 --workers $2"; }
BAD_DAY='not replayed|abandoned|missing data|Traceback'
TESTS="test_p0_integration test_p0_baselines test_p0_e2_arms test_p0_preflight test_p0_dual_short test_edp_wg test_builder_tol
 test_battery_world test_households test_random_probing test_probe_order test_wgs_select_price test_phase_r test_xd_simplify_arms
 test_leader_fixed test_run_safety test_mg_cases test_w_node_price test_attached_questions test_wgt"
TESTS=$(for t in $TESTS; do echo -n "ptid/tests/$t.py "; done)

# ------------------------------------------------------------------ 0. preflight
{
echo "start $(utc) P1R closed-loop rerun from PROP's starts, commit $C, run dir $R, slots $SLOTS (box $BOX), lanes $LANES, gate lock $GATE, PROP's starts from $WD"
echo "queue ($(echo $QUEUE | wc -w) items) $QUEUE"
pre() { step "$@" || { echo "PREFLIGHT FAILED: $1 $(utc)"; echo "exit 1 $(utc)"; exit 1; }; }
pre g_env 0 must "python -c 'import sys, gurobipy; print(sys.prefix, gurobipy.gurobi.version())'; ls -d ../data/nonsynthetic_eu_lv_20261123/extracted/Sim_files_190128_OK_V0/RunDss ../outputs/topology_study/edp_profiles.npz ../data_external/pvgis_oviedo_2019/south.csv standalone/data/edp_profiles.npz" \
    "has $L/g_env.log '(13, 0, 0)' && has $L/g_env.log Topo311 && hasnt $L/g_env.log 'No such file'"
pre g_inputs 0 must "md5sum $S96 $O81 $O86" \
    "md5is $S96 56dc5a42aefbcff3202130ae0b78c7af && nrows $S96 96 && md5is $O81 326cba0fbc966057960ee9b688e3095c && nrows $O81 16 && md5is $O86 1e3c46cb7d1c658bc7b778b3cf7384ae && nrows $O86 80"
pre g_opt_starts 0 must "cat $O81 $O86 > $OST" "md5is $OST ad589affe7ac371bd3f791be129f6a41 && nrows $OST 96" "$OST"
pre g_tests 0 must "PTID_P0_STRICT=1 python -B -m pytest -q -p no:cacheprovider -rs $TESTS" \
    "tail -n 1 $L/g_tests.log | grep -Eq '^[0-9]+ passed' && ! tail -n 1 $L/g_tests.log | grep -Eq 'skipped|failed|error|deselected'"
pre g_set_day_prop 0 must "$(pset day proposed WGT $S96) --world-cases" "$(psetok g_set_day_prop day proposed)"
pre g_set_day_opt 0 must "$(pset day proposed W2 $OST)" "$(psetok g_set_day_opt day proposed)"
pre g_set_day_noord 0 must "$(pset day noord WGT $S96)" "$(psetok g_set_day_noord day noord)"
pre g_set_end_prop 0 must "$(pset end proposed WGT --arms WG,WGT $S96)" "$(psetok g_set_end_prop end proposed WG,WGT)"
pre g_set_end_opt 0 must "$(pset end proposed W2 $OST)" "$(psetok g_set_end_opt end proposed)"
pre g_set_end_noord 0 must "$(pset end noord WGT --arms WG,WGT $S96)" "$(psetok g_set_end_noord end noord WG,WGT)"
pre g_rows_starts_OPT 0 must "python -B $D/preflight.py rows $OST --step start --passive-days 5 --expect 96 --start-arm W2" \
    "has $L/g_rows_starts_OPT.log 'PREFLIGHT PASSED rows starts_OPT_s8186.jsonl step=start passive_days=5 n=96 kind=proposed worlds=menus:96'"
echo "PREFLIGHT PASSED $(utc) commit $C: strict test list $(tail -n 1 $L/g_tests.log 2>/dev/null)"
} 2>&1 | tee -a $PLOG
[ -n "$DRYRUN" ] || grep -q "^PREFLIGHT PASSED" $PLOG || exit 1
if [ -n "$DRYRUN" ]; then
    gate_look
else
    gate_wait 2>&1 | tee -a $PLOG
    grep -q "^GATE PASSED" $PLOG || exit 1
fi

# ------------------------------------------------------------------ the items
prop() {                    # LAYOUT GROUP (1, 2): PROP's 5 + 1 proposed day on the item's 4 cases, DUAL with WGT's limits
    local x=$1 g=$2 n=$N it=prop_$1_$2 S X E
    S=$R/starts_WGT_s$g.jsonl; X=$R/x5_WGT_${x}_s$g.jsonl; E=$R/end_WGT_${x}_s$g.json
    step ${it}_pre 0 must "$(pset day proposed WGT $S)" "$(psetok ${it}_pre day proposed)" || return $?
    step ${it}_day $n must "$(startsmd5 $S); $(dayc $S $X $n 1 dev_${x}_ $D3 --arm VAL0)" \
        "nrows $X $n && has $L/${it}_day.log '$n days to replay' && hasnt $L/${it}_day.log '^world: |$BAD_DAY'" "$X" || return $?
    step ${it}_part 0 must "$(partc $X $n)" "has $L/${it}_part.log 'PARTICIPANTS CHECK PASSED'" || return $?
    step ${it}_rows 0 must "$(prows $X $n proposed WGT)" "$(prowsok ${it}_rows $X $n proposed)" || return $?
    step ${it}_dpre 0 must "$(pset end proposed WGT --arms WG,WGT $X)" "$(psetok ${it}_dpre end proposed WG,WGT)" || return $?
    step ${it}_dual $n must "$(dualc $E $X WG $n WGT)" "has $L/${it}_dual.log 'written $E $n' && hasnt $L/${it}_dual.log Traceback" "$E" || return $?
    step ${it}_end 0 must "$(prows $X $n proposed WGT --end $E --loop-arm WG --dual-limits WGT)" "$(prowsok ${it}_end $X $n proposed $E WG WGT)" || return $?
    step ${it}_wpre 0 must "$(pset end proposed WGT --arms WG,WGT $X)" "$(psetok ${it}_wpre end proposed WG,WGT)" || return $?
    step ${it}_wrong $n must "$(wrongc $X $n)" \
        "has $L/${it}_wrong.log '0 Algorithm 1 rows, $n probing rows' && hasnt $L/${it}_wrong.log 'Traceback|^ +skipped: '" || return $?
}
noord() {                   # LAYOUT GROUP (3, N4): NOORD 5 + 1 on copies of PROP's starts (cap_day 0), DUAL as PROP's
    local x=$1 g=$2 n=$N it=noord_$1_$2 S NS X E lv=live lf=--live
    [ "$NOORD_LIVE" = none ] && { lv=check; lf=; }          # P1R_NOORD_LIVE=none: the rebuilt check alone, per case
    S=$R/starts_WGT_s$g.jsonl; NS=$R/starts_WGTnoord_${x}_s$g.jsonl
    X=$R/x5_WGTnoord_${x}_s$g.jsonl; E=$R/end_WGTnoord_${x}_s$g.json
    step ${it}_copy 0 must "$(startsmd5 $S); python -B $D/noord_starts.py $S $NS --feeders dev_${x}_" \
        "has $L/${it}_copy.log '$n NOORD starts (cap_day 0)' && nrows $NS $n" "$NS" || return $?
    step ${it}_srows 0 must "python -B $D/preflight.py rows $NS --step start --passive-days 5 --expect $n --start-arm WGT --kind noord --commit $C" \
        "has $L/${it}_srows.log 'PREFLIGHT PASSED rows ${NS##*/} step=start passive_days=5 n=$n kind=noord worlds=battery:$n'" || return $?
    step ${it}_pre 0 must "$(pset day noord WGT $NS)" "$(psetok ${it}_pre day noord)" || return $?
    step ${it}_day $n must "$(startsmd5 $NS); $(dayc $NS $X $n 1 all $D3 --arm VAL0)" \
        "nrows $X $n && has $L/${it}_day.log '$n days to replay' && hasnt $L/${it}_day.log '^world: |$BAD_DAY'" "$X" || return $?
    step ${it}_rows 0 must "$(prows $X $n noord WGT)" "$(prowsok ${it}_rows $X $n noord)" || return $?
    step ${it}_part 0 must "$(partc $X $n --no-orders)" \
        "has $L/${it}_part.log '(NOORD: no order expected)' && has $L/${it}_part.log 'PARTICIPANTS CHECK PASSED'" || return $?
    step ${it}_$lv $n must "for f in $(names $x $g); do PTID_ETA_HOURS=$ETA python -B $D/noord_check.py $X${lf:+ $lf} --feeders \$f --expect 1 > $L/${it}_${lv}_\$f.log 2>&1 & done; wait; for f in $(names $x $g); do tail -n 1 $L/${it}_${lv}_\$f.log; done" \
        "for f in $(names $x $g); do has $L/${it}_${lv}_\$f.log 'NOORD CHECK PASSED' && has $L/${it}_${lv}_\$f.log 'rebuilt_hourly=0.0 ' || exit 1; done" || return $?
    step ${it}_dpre 0 must "$(pset end noord WGT --arms WG,WGT $X)" "$(psetok ${it}_dpre end noord WG,WGT)" || return $?
    step ${it}_dual $n must "$(dualc $E $X WG $n WGT)" "has $L/${it}_dual.log 'written $E $n' && hasnt $L/${it}_dual.log Traceback" "$E" || return $?
    step ${it}_end 0 must "$(prows $X $n noord WGT --end $E --loop-arm WG --dual-limits WGT)" "$(prowsok ${it}_end $X $n noord $E WG WGT)" || return $?
    step ${it}_wpre 0 must "$(pset end noord WGT --arms WG,WGT $X)" "$(psetok ${it}_wpre end noord WG,WGT)" || return $?
    step ${it}_wrong $n must "$(wrongc $X $n)" \
        "has $L/${it}_wrong.log '0 Algorithm 1 rows, $n probing rows' && hasnt $L/${it}_wrong.log 'Traceback|^ +skipped: '" || return $?
}
opt() {                     # LAYOUT GROUP (4): OPT's M day as phaseP1closed.sh's pm OPT chain, on the item's 4 cases
    local x=$1 g=$2 n=$N it=opt_$1_$2 X E
    X=$R/x5_OPT_${x}_s$g.jsonl; E=$R/end_OPT_${x}_s$g.json
    step ${it}_pre 0 must "$(pset day proposed W2 $OST)" "$(psetok ${it}_pre day proposed)" || return $?
    step ${it}_day $n must "$(startsmd5 $OST); $(dayc $OST $X $n 1 $(names_csv $x $g) $D3 --arm VAL0)" \
        "nrows $X $n && has $L/${it}_day.log '$n days to replay' && has $L/${it}_day.log \"world: $n M rows ran in 'menus' and replay in 'battery'\" && hasnt $L/${it}_day.log '$BAD_DAY'" \
        "$X" || return $?
    step ${it}_part 0 must "$(partc $X $n)" "has $L/${it}_part.log 'PARTICIPANTS CHECK PASSED'" || return $?
    step ${it}_rows 0 must "$(prows $X $n proposed W2)" "$(prowsok ${it}_rows $X $n proposed)" || return $?
    step ${it}_dpre 0 must "$(pset end proposed W2 $X)" "$(psetok ${it}_dpre end proposed)" || return $?
    step ${it}_dual $n must "$(dualc $E $X W2 $n)" "has $L/${it}_dual.log 'written $E $n' && hasnt $L/${it}_dual.log Traceback" "$E" || return $?
    step ${it}_end 0 must "$(prows $X $n proposed W2 --end $E --loop-arm W2)" "$(prowsok ${it}_end $X $n proposed $E W2)" || return $?
    step ${it}_wpre 0 must "$(pset end proposed W2 $X)" "$(psetok ${it}_wpre end proposed)" || return $?
    step ${it}_wrong $n must "$(wrongc $X $n)" \
        "has $L/${it}_wrong.log '0 Algorithm 1 rows, $n probing rows' && hasnt $L/${it}_wrong.log 'Traceback|^ +skipped: '" || return $?
}

# ------------------------------------------------------------------ final readouts: merge, rows, readouts, md5, copies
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
import json, sys
sys.path.insert(0, "experiments/node_miqp/diagnostics")
import wgt_readout as ro                        # LABEL STARTS END JSON: wgt_readout's table, the start (its "WG" side)
label, starts, end, js = sys.argv[1], sys.argv[2].split(","), sys.argv[3].split(","), sys.argv[4]  # against the end
ro.matched = lambda old, new: []                # no per-solve pairing: a start's and a DUAL's solve logs differ in kind
ref, new = ro.entries("starts", starts), ro.entries("end", end)
for name in list(ref) + list(new):
    if ro.seed(name) > ro.MAX_SEED:
        sys.exit(f"refused: {name} is a confirmation seed (> {ro.MAX_SEED})")
print(f"\n{label}: the 5 + 0 start (the table's WG columns: {', '.join(starts)}) against the 5 + 1 DUAL end (its WGT "
      f"columns: {', '.join(end)}); DUAL search limits "
      f"{sorted({json.dumps(e.get('limits'), sort_keys=True) for e in new.values()})}, audit logs "
      f"{sum(e['audit'] for e in new.values())}/{len(new)}; wall: the start's split seconds / DUAL's record seconds")
out = []
ro.point_table(label, ref, new, out)
json.dump(out, open(js, "w", encoding="utf-8"), indent=1, default=str)
PY
IFS= read -r -d '' SUMMARY_PY <<'PY'
import glob, json, os, re, sys
R = sys.argv[1]
out = ["# P1R (the closed-loop days from PROP's 5 + 0 starts): what ran (counts and exits)", "",
       f"Run dir {R}. Per chain: its exit, the steps ended and those with exit != 0, the rows of each output file, the "
       "DUAL records with check (a) and the node MIQPs proved / stopped in them (node_h), the wrong-certificate logs' "
       "headers, their certified false lines and skipped rows. Counts and exits only: MAST accuracy and the other "
       "measures are in READ_P1R_*.md.", ""]
for log in sorted(glob.glob(os.path.join(R, "chain_*.log"))):
    chain = os.path.basename(log)[len("chain_"):-len(".log")]
    if chain == "final":                        # (the chain running this summary)
        continue
    with open(log, encoding="utf-8", errors="replace") as fh:
        text = fh.read().splitlines()
    last = next((l for l in reversed(text) if l.startswith(("exit ", "stopped "))), "no exit line (running or killed)")
    ends = [m.groups() for m in (re.match(r"  end \S+ \[(.+)\] exit (\d+) \((must|info)\)$", l) for l in text) if m]
    bad = ["%s (exit %s, %s)" % e for e in ends if e[1] != "0"]
    out.append(f"## {chain}: {last}")
    out.append(f"- steps ended {len(ends)}; exit != 0: {'; '.join(bad) or 'none'}")
    for l in text:
        if not l.startswith("  md5 "):
            continue
        md5, rel = l.split(None, 2)[1:]
        p = os.path.join(R, rel)
        if not os.path.isfile(p):
            continue
        if rel.endswith(".jsonl"):
            with open(p, encoding="utf-8") as fh:
                n = sum(1 for x in fh if x.strip())
            out.append(f"- {rel}: {n} rows (md5 {md5[:8]})")
        elif rel.endswith(".json"):
            with open(p, encoding="utf-8") as fh:
                d = json.load(fh)
            if not isinstance(d, dict) or not all(isinstance(r, dict) for r in d.values()):
                continue                        # (DUAL ends only)
            ok = sum(bool(r.get("ok_a")) for r in d.values())
            nh = [v for r in d.values() for v in (r.get("node_h") or {}).values()]
            pr, st = sum(v.get("proved", 0) for v in nh), sum(v.get("stopped", 0) for v in nh)
            lim = sorted({json.dumps(r.get("dual_limits"), sort_keys=True) for r in d.values()})
            out.append(f"- {rel}: {len(d)} DUAL records, check (a) {ok} of {len(d)}; node MIQPs proved {pr}, "
                       f"stopped {st}; search limits {', '.join(lim)} (md5 {md5[:8]})")
    for name, rc, mode in ends:
        p = os.path.join(R, "logs", name + ".log")
        if name.endswith("_wrong") and os.path.isfile(p):
            with open(p, encoding="utf-8", errors="replace") as fh:
                t = fh.read()
            heads = re.findall(r"^== .*?: (\d+) Algorithm 1 rows, (\d+) probing rows", t, re.M)
            wrong = len(re.findall(r"^\s+WRONG: ", t, re.M))
            skip = len(re.findall(r"^\s+skipped: ", t, re.M))
            h = ", ".join(f"{a} Algorithm 1 rows / {b} probing rows" for a, b in heads) or "no header"
            out.append(f"- {name}: {h}; certified false lines (WRONG) {wrong}; rows skipped (not checked) {skip}")
    out.append("")
print("\n".join(out))
PY
mergec() { echo "python -B -c \"\$MERGE_PY\" $*"; }
fl() { local p=$1 s=$2 x g; shift 2; for x in "$@"; do for g in $GRP; do echo -n "$R/$p${x}_s$g$s "; done; done; }   # PREFIX SUFFIX LAYOUTS...
items() { local k=$1 x g; shift; for x in "$@"; do for g in $GRP; do echo -n "${k}_${x}_$g "; done; done; }        # KIND LAYOUTS...
allin() { local c; for c in "$@"; do case " $QUEUE " in *" $c "*) ;; *) return 1 ;; esac; done; }
skipped() { echo "- [$1] skipped $(utc): not every item of it in CHAINS (a subset run)"; }
starts_of() { case $1 in opt_*) echo $OST ;; *) echo $R/starts_WGT_s$(group_of $1).jsonl ;; esac; }
outs_of() { local k=${1%%_*} r=${1#*_}; local x=${r%_*} g=${r##*_}
    case $k in prop) echo "x5_WGT_${x}_s$g.jsonl end_WGT_${x}_s$g.json" ;; opt) echo "x5_OPT_${x}_s$g.jsonl end_OPT_${x}_s$g.json" ;;
        noord) echo "starts_WGTnoord_${x}_s$g.jsonl x5_WGTnoord_${x}_s$g.jsonl end_WGTnoord_${x}_s$g.json" ;; esac; }
RP=$R/x5_WGT_s8186.jsonl; EP=$R/end_WGT_s8186.json; RN=$R/x5_WGTnoord_s8186.jsonl; EN=$R/end_WGTnoord_s8186.json
COPY="x5_WGT_M_s8186.jsonl end_WGT_M_s8186.json x5_WGT_A_s8186.jsonl end_WGT_A_s8186.json x5_WGT_s8186.jsonl
 end_WGT_s8186.json starts_WGTnoord_s8186.jsonl x5_WGTnoord_s8186.jsonl end_WGTnoord_s8186.json x5_OPT_M_s8186.jsonl
 end_OPT_M_s8186.json starts_WGT_s8182.jsonl starts_WGT_s8384.jsonl starts_WGT_s8586.jsonl starts_sources.txt
 READ_P1R_prop.md READ_P1R_prop.json READ_P1R_noord.json READ_P1R_noord_vs_prop.md READ_P1R_noord_vs_prop.json
 READ_P1R_opt_vs_prop.md READ_P1R_opt_vs_prop.json STARTS_P1R.txt SUMMARY_P1R.md md5_P1R.txt phaseP1R.sh chain_preflight.log"
chain_final() {             # 0 slots; every step runs, a failed "must" makes the chain exit 1 at its end; a family whose
    local rc=0 hm= ha= hn= ho= g cp= rd rk      # items are not all in CHAINS (a subset run) is skipped
    for g in $(groups_used); do [ -s $R/starts_WGT_s$g.jsonl ] || [ -n "$DRYRUN" ] && cp="$cp $R/starts_WGT_s$g.jsonl"; done
    if [ -n "$(groups_used)" ]; then            # the rows read = the merged file's (every copy line for line)
        step fin_starts 0 must "has $WMLOG '$PASS96' && python -B -c \"\$SAME_PY\" $WM$cp" "has $L/fin_starts.log 'STARTS SAME AS MERGED'" || rc=1
    fi
    if allin $(items prop $LAYM); then hm=1     # PROP: the 48 M days and ends, the 48 A, the 96
        step fin_merge_prop_M 0 must "$(mergec $R/x5_WGT_M_s8186.jsonl $(fl x5_WGT_ .jsonl $LAYM)) && $(mergec $R/end_WGT_M_s8186.json $(fl end_WGT_ .json $LAYM))" \
            "nrows $R/x5_WGT_M_s8186.jsonl 48" "$R/x5_WGT_M_s8186.jsonl $R/end_WGT_M_s8186.json" || rc=1
        step fin_rows_prop_M 0 must "$(prows $R/x5_WGT_M_s8186.jsonl 48 proposed WGT --end $R/end_WGT_M_s8186.json --loop-arm WG --dual-limits WGT)" \
            "$(prowsok fin_rows_prop_M $R/x5_WGT_M_s8186.jsonl 48 proposed $R/end_WGT_M_s8186.json WG WGT)" || rc=1
    else skipped fin_prop_M; fi
    if allin $(items prop $LAYA); then ha=1
        step fin_merge_prop_A 0 must "$(mergec $R/x5_WGT_A_s8186.jsonl $(fl x5_WGT_ .jsonl $LAYA)) && $(mergec $R/end_WGT_A_s8186.json $(fl end_WGT_ .json $LAYA))" \
            "nrows $R/x5_WGT_A_s8186.jsonl 48" "$R/x5_WGT_A_s8186.jsonl $R/end_WGT_A_s8186.json" || rc=1
        step fin_rows_prop_A 0 must "$(prows $R/x5_WGT_A_s8186.jsonl 48 proposed WGT --end $R/end_WGT_A_s8186.json --loop-arm WG --dual-limits WGT)" \
            "$(prowsok fin_rows_prop_A $R/x5_WGT_A_s8186.jsonl 48 proposed $R/end_WGT_A_s8186.json WG WGT)" || rc=1
    else skipped fin_prop_A; fi
    if [ "$hm$ha" = 11 ]; then
        step fin_merge_prop 0 must "$(mergec $EP $R/end_WGT_A_s8186.json $R/end_WGT_M_s8186.json) && $(mergec $RP $R/x5_WGT_A_s8186.jsonl $R/x5_WGT_M_s8186.jsonl)" \
            "has $L/fin_merge_prop.log 'merged 96 from 2 files -> $EP' && has $L/fin_merge_prop.log 'merged 96 from 2 files -> $RP' && nrows $RP 96" "$EP $RP" || rc=1
        step fin_rows_prop 0 must "$(prows $RP 96 proposed WGT --end $EP --loop-arm WG --dual-limits WGT)" \
            "$(prowsok fin_rows_prop $RP 96 proposed $EP WG WGT)" || rc=1
    else skipped fin_prop; fi
    if allin $(items noord $LAYORD); then hn=1  # NOORD: the 96 starts, days and ends
        step fin_merge_noord 0 must "$(mergec $R/starts_WGTnoord_s8186.jsonl $(fl starts_WGTnoord_ .jsonl $LAYORD)) && $(mergec $RN $(fl x5_WGTnoord_ .jsonl $LAYORD)) && $(mergec $EN $(fl end_WGTnoord_ .json $LAYORD))" \
            "nrows $R/starts_WGTnoord_s8186.jsonl 96 && nrows $RN 96" "$R/starts_WGTnoord_s8186.jsonl $RN $EN" || rc=1
        step fin_srows_noord 0 must "python -B $D/preflight.py rows $R/starts_WGTnoord_s8186.jsonl --step start --passive-days 5 --expect 96 --start-arm WGT --kind noord --commit $C" \
            "has $L/fin_srows_noord.log 'PREFLIGHT PASSED rows starts_WGTnoord_s8186.jsonl step=start passive_days=5 n=96 kind=noord worlds=battery:96'" || rc=1
        step fin_rows_noord 0 must "$(prows $RN 96 noord WGT --end $EN --loop-arm WG --dual-limits WGT)" \
            "$(prowsok fin_rows_noord $RN 96 noord $EN WG WGT)" || rc=1
    else skipped fin_noord; fi
    if allin $(items opt $LAYM); then ho=1      # OPT: the 48 M days and ends
        step fin_merge_opt 0 must "$(mergec $R/x5_OPT_M_s8186.jsonl $(fl x5_OPT_ .jsonl $LAYM)) && $(mergec $R/end_OPT_M_s8186.json $(fl end_OPT_ .json $LAYM))" \
            "nrows $R/x5_OPT_M_s8186.jsonl 48" "$R/x5_OPT_M_s8186.jsonl $R/end_OPT_M_s8186.json" || rc=1
        step fin_rows_opt 0 must "$(prows $R/x5_OPT_M_s8186.jsonl 48 proposed W2 --end $R/end_OPT_M_s8186.json --loop-arm W2)" \
            "$(prowsok fin_rows_opt $R/x5_OPT_M_s8186.jsonl 48 proposed $R/end_OPT_M_s8186.json W2)" || rc=1
    else skipped fin_opt; fi
    cp=$(echo $cp | tr ' ' ',')                 # the readouts (wgt_readout.py at P1R_COMMIT; MAST first)
    if [ "$hm$ha" = 11 ]; then
        rd="python -B -c \"\$READ_PY\" 'PROP 5 + 0 start -> 5 + 1 DUAL end' $cp $EP $R/READ_P1R_prop.json"
        rk="grep -q '^PROP 5 + 0 start -> 5 + 1 DUAL end, 96 paired cases:' $R/READ_P1R_prop.md"
        if [ -n "$hn" ]; then
            rd="$rd && python -B -c \"\$READ_PY\" 'NOORD 5 + 0 start -> 5 + 1 DUAL end' $R/starts_WGTnoord_s8186.jsonl $EN $R/READ_P1R_noord.json"
            rk="$rk && grep -q '^NOORD 5 + 0 start -> 5 + 1 DUAL end, 96 paired cases:' $R/READ_P1R_prop.md"
        fi
        step fin_read_prop 0 must "{ echo '# P1R readout: the 5 + 0 start against the 5 + 1 DUAL end, case by case (wgt_readout.py tables)'; $rd; } > $R/READ_P1R_prop.md" \
            "$rk" "$R/READ_P1R_prop.md $R/READ_P1R_prop.json $R/READ_P1R_noord.json" || rc=1
    fi
    if [ "$hm$ha$hn" = 111 ]; then
        step fin_read_noord 0 must "{ echo '5 + 1 DUAL ends on the 96 cases: the columns WG = NOORD (no order, cap_day 0), WGT = PROP (the proposed day); both DUAL with --loop-arm WG --dual-limits WGT.'; python -B $D/wgt_readout.py --ref end=$EN --new end=$EP --json $R/READ_P1R_noord_vs_prop.json; } > $R/READ_P1R_noord_vs_prop.md" \
            "grep -q '^5 + 1, 96 paired cases:' $R/READ_P1R_noord_vs_prop.md" "$R/READ_P1R_noord_vs_prop.md $R/READ_P1R_noord_vs_prop.json" || rc=1
    fi
    if [ "$hm$ho" = 11 ]; then
        step fin_read_opt 0 must "{ echo '5 + 1 DUAL ends on the 48 M cases: the columns WG = OPT (W2 starts, menus world, its own DUAL: loop W2, no --dual-limits), WGT = PROP (loop WG, --dual-limits WGT).'; python -B $D/wgt_readout.py --ref end=$R/end_OPT_M_s8186.json --new end=$R/end_WGT_M_s8186.json --json $R/READ_P1R_opt_vs_prop.json; } > $R/READ_P1R_opt_vs_prop.md" \
            "grep -q '^5 + 1, 48 paired cases:' $R/READ_P1R_opt_vs_prop.md" "$R/READ_P1R_opt_vs_prop.md $R/READ_P1R_opt_vs_prop.json" || rc=1
    fi
    step fin_startslist 0 info "{ echo '# per item: the starts it read with their md5, then its row and end files with theirs (then starts_sources.txt: each group copy and its source)'; for it in $QUEUE; do s=\$(starts_of \$it); echo -n \"\$it: starts \${s##*/} md5 \$(md5sum < \$s 2>/dev/null | cut -d' ' -f1) ->\"; for f in \$(outs_of \$it); do echo -n \" \$f md5 \$(md5sum < $R/\$f 2>/dev/null | cut -d' ' -f1)\"; done; echo; done; cat $R/starts_sources.txt 2>/dev/null; } > $R/STARTS_P1R.txt" "" "$R/STARTS_P1R.txt"
    step fin_summary 0 info "python -B -c \"\$SUMMARY_PY\" $R > $R/SUMMARY_P1R.md; rc=\$?; cat $R/SUMMARY_P1R.md; exit \$rc" "" "$R/SUMMARY_P1R.md"
    step fin_md5 0 must "cd $R && find . -type f ! -name '.*' ! -name phaseP1R.log ! -name chain_final.log ! -name md5_P1R.txt ! -name COPY_P1R.txt ! -path ./logs/fin_md5.log ! -path ./logs/fin_copy.log -print0 | sort -z | xargs -0 md5sum > $R/md5_P1R.txt; wc -l < $R/md5_P1R.txt" || rc=1
    step fin_copy 0 must "cd $R && ls -d $(echo $COPY) chain_*.log logs/*.log 2>/dev/null | grep -v '^chain_final\.log\$\|^logs/fin_copy\.log\$' | sort -u > $R/.copy_list; xargs md5sum < $R/.copy_list > $R/COPY_P1R.txt; wc -l < $R/COPY_P1R.txt" \
        "nrows $R/COPY_P1R.txt \$(grep -c . $R/.copy_list)" || rc=1
    return $rc
}
chain_go() {                # NAME: run chain or item NAME
    case $1 in
        starts) if [ -n "$DRYRUN" ]; then watch_look; else watch; fi ;;
        lane[1-9]|lane1[0-6]) lane ${1#lane} ;;
        prop_*) local r=${1#prop_}; prop ${r%_*} ${r##*_} ;;
        noord_*) local r=${1#noord_}; noord ${r%_*} ${r##*_} ;;
        opt_*) local r=${1#opt_}; opt ${r%_*} ${r##*_} ;;
        final) chain_final ;;
        *) echo "unknown chain $1"; return 1 ;;
    esac
}
LN=$(echo $(for i in $(seq 1 $LANES); do echo lane$i; done))
echo "chains starts $LN start $(utc); queue ($(echo $QUEUE | wc -w) items) $QUEUE"
if [ -n "$DRYRUN" ]; then
    run_chain starts
    echo "DRYRUN: the queue in priority order (each item is claimed by the first free lane once its group is ready; OPT's items need no group)"
    for it in $QUEUE; do run_chain $it; done
else
    run_chain starts & sleep 5
    for c in $LN; do run_chain $c & sleep 5; done
    wait
fi
echo "all chains ended $(utc): $(for c in starts $LN; do echo -n "$c "; [ -n "$DRYRUN" ] || echo -n "$(chain_exit $c) "; done)"
run_chain final
[ -n "$DRYRUN" ] && exit 0
cnt() { local n; n=$(grep -c . "$1" 2>/dev/null); echo ${n:-0}; }
ends() { python -B -c 'import json, sys; print(len(json.load(open(sys.argv[1]))))' "$1" 2>/dev/null || echo 0; }
bad=$(for c in starts $LN $(cut -d' ' -f1 $R/.claimed) final; do [ "$(chain_exit $c)" = "exit 0" ] || echo -n "$c "; done)
skip=$(grep ' skipped ' $R/.ended | cut -d' ' -f1 | tr '\n' ' ')
left=$(for it in $QUEUE; do [ -d $R/.claim/$it ] || echo -n "$it "; done)
infobad=$(grep -h '^  end .* exit [1-9][0-9]* (info)$' $R/chain_*.log 2>/dev/null | sed 's/^.*\[\(.*\)\] exit \([0-9]*\).*$/\1 (exit \2)/' | tr '\n' ' ')
echo "P1R ended $(utc): ${bad:+NOT CLEAN: $bad}${bad:-every chain exit 0}${skip:+; skipped (group refused): $skip}${left:+; never claimed: $left}; info steps with exit != 0: ${infobad:-none}; starts check: $(grep -h 'STARTS SAME AS MERGED\|STARTS CHECK FAILED' $L/fin_starts.log 2>/dev/null | head -n 1 | cut -c1-120); merged rows: PROP M $(cnt $R/x5_WGT_M_s8186.jsonl)/48, A $(cnt $R/x5_WGT_A_s8186.jsonl)/48, all $(cnt $RP)/96 (ends $(ends $EP)), NOORD $(cnt $RN)/96 (ends $(ends $EN)), OPT M $(cnt $R/x5_OPT_M_s8186.jsonl)/48 (ends $(ends $R/end_OPT_M_s8186.json)); md5 of $(cnt $R/md5_P1R.txt) outputs in $R/md5_P1R.txt; copies-ready list $R/COPY_P1R.txt ($(cnt $R/COPY_P1R.txt) files)"
