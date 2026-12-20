#!/bin/bash
# P1.2M, the M-set probing rows at the corrected resource model (EXPERIMENTS.md, "P1.2M, the M-set probing rows at the
# corrected resource model: PLANNED 2026-12-20", notes a3d4389; the user: "Yes, plan them"). Under battery 2, cap 2 (OF +
# CAP) P1.2R's M probing rows (battery 1, the leaked cap; code a6f837c) are historical only; this script makes them
# again at the combined head. PROP = code arm WGT (rows keep the label WGT). Nothing is adopted, frozen or tagged; seeds
# 81-86 only (never 93-94, never an EDP hold-out feeder). No P1.3 row, no confirmation.
# What stays (read, not rerun): PROP's 96 starts (phaseWGT96.sh, a6f837c), OPT's starts (W2, the 'menus' world,
# 8190842), every A-set probing row (P1.2R's A PROP and NOORD days and ends) and OFC's 8 seed-81 M PROP rows and ends
# (90e65e0, the same starts and commands; merged in, not rerun).
#
# Code P1M_COMMIT (full sha, given on the launch line) = the branch exp/p1m_noord_reuse_20261220 (pushed): 90e65e0 (OF +
# CAP, exp/prop_ofcap_20261219) plus P1.2M's named preflight exception alone (preflight.py rows --v1-noord-reuse and
# its test; no other file), in the NEW checkout ~/Topo_P1M (P1M_TOPO; ~/Topo_P1M<N> for a code-fix retry), made by
# SETUP=1 when it does not exist:
#   git -C ~/Topo fetch -q origin exp/p1m_noord_reuse_20261220 && git -C ~/Topo worktree add --detach ~/Topo_P1M SHA
#   ln -s ~/Topo/data ~/Topo_P1M/data; ln -s ~/Topo/outputs ~/Topo_P1M/outputs
#   mkdir -p ~/Topo_P1M/data_external/pvgis_oviedo_2019; cp ~/Topo/data_external/pvgis_oviedo_2019/*.csv there
#   cd ~/Topo_P1M/topology_study/standalone && python setup_data.py
# Inputs: the NEW directory ~/P1Min (P1M_IN), which SETUP=1 makes when it does not exist by copying, read only (cp -p,
# then chmod a-w), every file checked against its md5 (IMD5 below) before anything runs:
#   ~/runs/WGT/full: PROP's 96 starts starts_WGT_s8186.jsonl (2a711655);
#   ~/runs/W: OPT's starts starts_OPT_s81.jsonl (16) and starts_OPT_s8286.jsonl (80), concatenated as P1.2R did into
#     starts_OPT_s8186.jsonl (ad589aff);
#   ~/runs/OFC (md5_OFC.txt): the 8 final seed-81 M PROP rows x5_WGT_M_s81.jsonl and ends end_WGT_M_s81.json, and
#     OFC's 3 M2p_1 baseline days x5_{RAND-H1,RAND-F1,EXC1}_M2p_1_s81.jsonl (the spend gate's other 3 days);
#   ~/runs/P1/closedR (md5_P1R.txt): P1.2R's 12 NOORD M items' days and ends x5_WGTnoord_<L>_s<g>.jsonl,
#     end_WGTnoord_<L>_s<g>.json (L = M2p M2s M0 M1, g = 8182 8384 8586; the files preflight's exception lists), its A2p
#     item x5_WGT_A2p_s8182.jsonl (the A2p_0 s81 PROP day: the A baselines' plan), its A rows x5_WGT_A_s8186.jsonl,
#     end_WGT_A_s8186.json and NOORD's 96 x5_WGTnoord_s8186.jsonl, end_WGTnoord_s8186.json (their A half: the pooled
#     table), and its M rows x5_WGT_M_s8186.jsonl, end_WGT_M_s8186.json, x5_OPT_M_s8186.jsonl, end_OPT_M_s8186.json
#     (historical, beside the new rows).
# Outputs: only new files under the run dir ~/runs/P1M (P1M_DIR; ~/runs/P1M<N> for another try). Never writes in another
# ~/runs or ~/Topo* directory, but SETUP=1 writes ~/Topo/.git (git fetch, worktree add). The box gate: the W queues'
# lock ~/runs/W/.slot.lock, opened read only (without it, a lock of our own in the run dir).
# NOORD_MODE (required, no default; the launch line says which):
#   reuse  (the plan's (A); after the gate checks on the PC found NOORD's day the same at a6f837c and 90e65e0 on the 6
#          seed-81 M cases D1 did not cover): P1.2R's 48 NOORD M days and ends are reused, labelled "v1, equivalence
#          verified at v2": the preflight runs preflight.py rows --v1-noord-reuse on each of the 12 items (the named
#          exception: only those 24 files, by md5 and name; battery 1, cap 1, code a6f837c; every other check stays)
#          and FINAL copies them line for line into the run dir. No NOORD day runs.
#   rerun  (the plan's (B)): NOORD's 48 M days + DUAL at P1M_COMMIT, P1.2R's noord steps (noord_check --live per case).
#
# 0. PREFLIGHT (the gate; nothing else starts unless it passes): the checkout (commit, clean, the data links, the
#    standalone's data), Gurobi 13.0.0 in Topo311, the inputs by md5 (and their row counts), the strict affected tests
#    (PTID_PENALTY=p2, PTID_P0_STRICT=1: every test passes, nothing skipped, failed or deselected; the 32 files of OFC's
#    run), preflight.py settings for every step kind ("world=battery v2 cap v2"), rows on PROP's starts (96, code
#    a6f837c, versions=b1/c1:96), on OPT's starts (96, code 8190842, worlds=menus:96), on OFC's 8 rows and ends (code
#    90e65e0, versions=b2/c2:8), the baselines' plan file plan_base.jsonl (OFC's M2p_0, M2s_0 and M2p_1 days, P1.2R's
#    A2p_0 s81 day; 4 rows, written by g_plan), and (reuse) the 12 exception preflights. Each item step has its own
#    preflight before it, and every new M day's rows preflight must say versions=b2/c2 (battery 2, cap 2) on every row.
# Then the lanes (P1M_LANES, default 16) pull ITEMS from one queue (mkdir claims an item once); each step takes its
# processes as slots under the box gate: ours at most P1M_SLOTS (default 48) and the box's busy python processes + the
# step's at most 62.
# ITEMS (queue order = priority: M2p first, then the longest by P1.2R's item hours; no item waits for another):
#   M1 prop_<L>_<g>   (12; g = 82, 8384, 8586: the 40 M cases of seeds 82-86; seed 81 is OFC's, never rerun, so 82's
#              item holds the 2 s82 cases and the others 4) PROP's 5 + 1 day, P1.2R's prop steps exactly: settings
#              (day), the day (day_replay STARTS X N 1 <the item's names> START_CLIMB=0,SWITCH_CLIMB=0 --arm VAL0,
#              PTID_ETA_HOURS=120), participants_check, rows (proposed, battery 2, cap 2), settings (end), DUAL
#              (leader_fixed --dual --arms D --loop-arm WG --dual-limits WGT --certs --whole-tree --audit), rows --end,
#              settings, wrong_cert_check (no row skipped).
#   M2 opt_<L>_<g>    (12; g = 8182, 8384, 8586: the 48 M cases) OPT's day as P1.2R's opt items: OPT's own starts, the
#              day with --arm VAL0 (the log must say "world: 4 M rows ran in 'menus' and replay in 'battery'"), its own
#              DUAL (--loop-arm W2, no --dual-limits), the rows preflights (start arm W2), wrong_cert_check.
#   M3 noord_<L>_<g>  (rerun only; 12, the 48 M cases) P1.2R's noord steps: noord_starts.py (cap_day 0) on the item's
#              cases of PROP's starts, rows (start: code a6f837c, versions=b1/c1), settings, the day (all), rows (kind
#              noord, battery 2, cap 2), participants_check --no-orders, noord_check --live per case (rebuilt_hourly
#              0.0), settings (end), DUAL as PROP's, rows --end, settings, wrong_cert_check.
#   M4 rh_<c>, rf_<c>, exc_<c>  (9; c = M2p_0 M2s_0 A2p_0, seed 81) a day only, as phaseOFC.sh's: settings (day, kind
#              rand-h / rand-f / exc), the day (day_replay STARTS X 1 1 <the name> D3 --arm VAL0 --baseline
#              RULE:plan_base.jsonl:1; RAND: the registered fill "repair", the default), participants_check, rows
#              (kind; M: battery 2, cap 2; RAND: fill=repair). The plan: OFC's final PROP day of the case (M), P1.2R's
#              PROP A2p_0 s81 day (A).
# FINAL (0 slots; every step runs; a failed "must" makes chain final exit 1; a family not wholly in CHAINS is skipped):
#   PROP: the 12 items merged (40), rows --end at P1M_COMMIT (versions=b2/c2:40), then with OFC's 8 (48:
#   x5_WGT_M_s8186.jsonl, end_WGT_M_s8186.json; rows --end without --commit: two codes, each checked above). OPT: the 12
#   merged (48), rows --end (loop W2). NOORD: reuse: the 12 v1 items copied line for line (48, the exception's rows
#   preflights in the gate); rerun: the 12 merged (starts, days, ends; rows --end, versions=b2/c2:48). of_check (info
#   steps: a violation is a finding) on every new PROP, OPT and baseline day (and NOORD's, rerun; the baselines with
#   --plan plan_base.jsonl). The D6 spend gate (info, reported, not "must"): baseline_ratio.py plan_base.jsonl, the 9
#   new baseline days and OFC's 3 M2p_1 days, --gate 0.95 --reps 1 (fill "repair"). The readout READ_P1M.md (+ .json):
#   P1.2's M table (start / NOORD / PROP / OPT: MAST first, right path, behind cabinets, F1, extra lines, cabinet lines;
#   certificates second, wrong ones named), the pooled A + M table with P1.2R's A rows, spend (committed, settled,
#   delivered, orders), the new M rows case by case against P1.2R's v1 rows (historical), the solver check (DUAL's node
#   MIQPs proved / stopped, stopped gaps in H against m = 4.6, the differences resting on a stopped solve), of_check and
#   the spend gate. md5_P1M.txt (every output) and COPY_P1M.txt (the copies-ready list with md5).
# TIME (job-h = slots x step hours, from P1.2R's own items on a loaded box; OFC's seed-81 PROP items at v2 took 8.3 job-h
# for 8 cases against P1.2R's 1.32 per case): M1 PROP 42-53 (40 cases), M2 OPT 50-62, M3 (rerun) 106 (days 35, --live
# 13, DUAL 56, wrong 3), M4 about 6 (M2p 3 x 0.9, M2s 3 x 0.5, A2p 3 x 0.6), the preflight (tests 7 min) and FINAL under
# 1. reuse: about 100-122 job-h, about 4-5 h wall at 48 slots (the longest items: prop_M2s_8586 and opt_M2p_8384, 3-4 h
# each in P1.2R); rerun: about 205-228 job-h, about 7-8 h wall (noord_M2p_* 4.7-5.8 h each in P1.2R, started first).
#
# Launch, in a clean shell, from the directory holding this script (e.g. ~/P1Mrun; the line unsets every variable this
# script reads, so no setting from another launch leaks in; an option goes on the line itself, after the unset; an
# existing run dir is refused). SHA = the full sha of exp/p1m_noord_reuse_20261220 named before the launch.
#   reuse:
#   unset CHAINS SETUP DRYRUN SCHEDTEST PREONLY NOORD_MODE ${!P1M_*}; RD=~/runs/P1M; if [ -e $RD ]; then echo "$RD \
#   exists: not launched"; else mkdir -p $RD && cp phaseP1M.sh $RD/ && cd ~ && P1M_DIR=$RD P1M_COMMIT=SHA \
#   NOORD_MODE=reuse SETUP=1 nohup bash $RD/phaseP1M.sh > $RD/phaseP1M.log 2>&1 & fi
#   rerun: the same line with NOORD_MODE=rerun.
#   (DRYRUN=1 prints every step and the queue and writes nothing (no SETUP); PREONLY=1 runs the preflight for real and
#   stops (P1M_DIR and P1M_IN may then also be ~/readouts/P1M/p1m_pre<...> and ~/readouts/P1M/P1Min<...>);
#   P1M_SLOTS=N: our processes at most, default 48, at least 4; P1M_LANES=N, 1 to 24, default 16; CHAINS="...": a
#   subset of the items, in queue order.)
# Scheduler test, once on the server before the launch: SCHEDTEST=1 bash phaseP1M.sh (about 5 min; a new mktemp
# directory and a lock of its own: 3 lanes pull three 1-slot items of 90 s at SLOTS=2, HOLD=5, the third waiting for
# the first's marker; it ends "SCHEDULER TEST PASSED", exit 0, or "SCHEDULER TEST FAILED", exit 1).
# PAUSE / ABORT (no resume): touch $RD/.stop_p1m: each lane stops before its next step that takes slots (a running step
# finishes), the final chain still runs. A stopped or failed item is rerun only in a new run dir P1M<N> with CHAINS
# naming it.
# Logs: chain_preflight.log, chain_lane<i>.log (claims, item exits), chain_<item>.log (ends "exit 0" / "exit 1" /
# "stopped"), chain_final.log, logs/<step>.log, .claimed and .ended, phaseP1M.log (its last line: "P1M ended <UTC>:
# every chain exit 0; ..." or "P1M ended <UTC>: NOT CLEAN: <chains>; ...", with the rows, of_check's verdicts, the
# spend gate's medians and the md5 and copy lists).
HOMEDIR=${P1M_HOME:-/home/ubuntu}       # (P1M_HOME: a local DRYRUN test only)
TOPO=${P1M_TOPO:-$HOMEDIR/Topo_P1M}
TS=$TOPO/topology_study
IN=${P1M_IN:-$HOMEDIR/P1Min}
R=${P1M_DIR:-$HOMEDIR/runs/P1M}
MODE=$NOORD_MODE
SLOTS=${P1M_SLOTS:-48}; LANES=${P1M_LANES:-16}; BOX=62; HOLD=90
STOPF=$R/.stop_p1m
BRANCH=exp/p1m_noord_reuse_20261220
D=experiments/node_miqp/diagnostics
D3=START_CLIMB=0,SWITCH_CLIMB=0
ETA=120                                 # PTID_ETA_HOURS of every step on 5 + 1 data (24 x 5 passive days, D10)
SEEDS=81,82,83,84,85,86
LAYM="M2p M2s M0 M1"                    # the M layouts, the longest days first
PGRP="82 8384 8586"                     # PROP's seed groups (seed 81: OFC's rows)
GRP="8182 8384 8586"                    # OPT's and NOORD's (the 48 M cases)
BASES="M2p_0 M2s_0 A2p_0"               # the baselines' cases (seed 81)
declare -A NMET=([M1]=52 [M2s]=68 [M2p]=74 [M0]=55 [A2p]=74)
declare -A KIND=([rh]=rand-h [rf]=rand-f [exc]=exc)
declare -A RULE=([rh]=RAND-H [rf]=RAND-F [exc]=EXC)
ST_COMMIT=a6f837cc0ec5335808efc87e2ed652c96e728444      # PROP's starts' and P1.2R's code
OPT_COMMIT=8190842932a8d3c9cc7a2e1bfc47cfc54b1db636     # OPT's starts' code ('menus' world)
OFC_COMMIT=90e65e090c3f11abc7c3a21330c907a7d347cff9     # OFC's code (its 8 seed-81 M PROP rows)
declare -A IMD5 ISRC
inp() { IMD5[$1]=$2; ISRC[$1]=$3; }     # NAME MD5 SOURCE_DIR (SOURCE "-": made from other inputs)
inp starts_WGT_s8186.jsonl 2a7116552030c20d0f58a2c48290f628 $HOMEDIR/runs/WGT/full
inp starts_OPT_s81.jsonl 326cba0fbc966057960ee9b688e3095c $HOMEDIR/runs/W
inp starts_OPT_s8286.jsonl 1e3c46cb7d1c658bc7b778b3cf7384ae $HOMEDIR/runs/W
inp starts_OPT_s8186.jsonl ad589affe7ac371bd3f791be129f6a41 -
inp x5_WGT_M_s81.jsonl 8931789edc2383a2ba9ef7a1c9206d86 $HOMEDIR/runs/OFC
inp end_WGT_M_s81.json 9e99e1a9884eb2f8419fd7f82ab7dc58 $HOMEDIR/runs/OFC
inp x5_RAND-H1_M2p_1_s81.jsonl 2e13f1ad470f5dbab3ebcdebe04f5a1d $HOMEDIR/runs/OFC
inp x5_RAND-F1_M2p_1_s81.jsonl a2dac2bdb6917e012f8ea3aa67aab51d $HOMEDIR/runs/OFC
inp x5_EXC1_M2p_1_s81.jsonl 67e084afdc4e09b765b836b187557648 $HOMEDIR/runs/OFC
P=$HOMEDIR/runs/P1/closedR
inp x5_WGT_A2p_s8182.jsonl 1f363253c625f1aa3558428cf9dbffa4 $P
inp x5_WGT_A_s8186.jsonl b8eae301130eee4e3edef95dd60aadd0 $P
inp end_WGT_A_s8186.json 5a6c6eeee16b469f57565d2868d924cd $P
inp x5_WGTnoord_s8186.jsonl f4f279888561707351a785c5ce25c317 $P
inp end_WGTnoord_s8186.json f26cda66b4331263d04605b5d6504d61 $P
inp x5_WGT_M_s8186.jsonl 0d7393cc369f7d7ec440b79dfef654c1 $P
inp end_WGT_M_s8186.json 38a06e66f653ff9d356b906abf7b5ccc $P
inp x5_OPT_M_s8186.jsonl 6fbed20d5a23ddcea1c76d587c22786a $P
inp end_OPT_M_s8186.json 8354d9ae8775eda7ed631882228d8264 $P
inp x5_WGTnoord_M2p_s8182.jsonl cec3c1aae12c136a4b5beb870e9a7f87 $P; inp end_WGTnoord_M2p_s8182.json 8a1c6db227c9c63e0af6b5df8413dc31 $P
inp x5_WGTnoord_M2p_s8384.jsonl ba60501f2697babf2bcffcddffe11eb8 $P; inp end_WGTnoord_M2p_s8384.json 9ccdafb7d9d2daebfc8022e51d8a283a $P
inp x5_WGTnoord_M2p_s8586.jsonl 5e440c51a28c79cc8bf7aa7a80b7638a $P; inp end_WGTnoord_M2p_s8586.json f0b51a4e549970f54d0c25d4ced92022 $P
inp x5_WGTnoord_M2s_s8182.jsonl 1bbdcb3d57643abd7192864757fde66a $P; inp end_WGTnoord_M2s_s8182.json 383eec4a1276b6fe4ebea67e2621c4a9 $P
inp x5_WGTnoord_M2s_s8384.jsonl 71eee54bbe0850ac698062d4d6099ede $P; inp end_WGTnoord_M2s_s8384.json 10e75e78bfdc738ba202332c5524f012 $P
inp x5_WGTnoord_M2s_s8586.jsonl 89f16bcca6564196e50a600f95b1509c $P; inp end_WGTnoord_M2s_s8586.json 0a3588db4c43a813c645c7fab0009e38 $P
inp x5_WGTnoord_M0_s8182.jsonl b1490bc226c79c75ba5e3aa577217729 $P; inp end_WGTnoord_M0_s8182.json 8e0d049177d9b86279013cc83c0e16b2 $P
inp x5_WGTnoord_M0_s8384.jsonl a94f781bfc985df310c04d0a5c8f8673 $P; inp end_WGTnoord_M0_s8384.json f3621e61c9335a94bac6ddd92ef47105 $P
inp x5_WGTnoord_M0_s8586.jsonl 2a451adf457e0270e2dfdf377f8f865f $P; inp end_WGTnoord_M0_s8586.json d38f1393bc83daec56f4d106d8fe0ab5 $P
inp x5_WGTnoord_M1_s8182.jsonl a0b32ac5e8fd2d4b2e38cb57fab10816 $P; inp end_WGTnoord_M1_s8182.json 32bf5d44599db0f48897fffbf8214747 $P
inp x5_WGTnoord_M1_s8384.jsonl 9082a1642927015bde797cc454aeefe2 $P; inp end_WGTnoord_M1_s8384.json 0067a908dfadd038d37181757b42eb60 $P
inp x5_WGTnoord_M1_s8586.jsonl f90cff0c5515507bc339864e8b54d776 $P; inp end_WGTnoord_M1_s8586.json ff15b3adbc5a114b864789ad5f6d6fb3 $P
declare -A INROWS=([starts_WGT_s8186.jsonl]=96 [starts_OPT_s81.jsonl]=16 [starts_OPT_s8286.jsonl]=80
    [starts_OPT_s8186.jsonl]=96 [x5_WGT_M_s81.jsonl]=8 [x5_RAND-H1_M2p_1_s81.jsonl]=1 [x5_RAND-F1_M2p_1_s81.jsonl]=1
    [x5_EXC1_M2p_1_s81.jsonl]=1 [x5_WGT_A2p_s8182.jsonl]=4 [x5_WGT_A_s8186.jsonl]=48 [x5_WGTnoord_s8186.jsonl]=96
    [x5_WGT_M_s8186.jsonl]=48 [x5_OPT_M_s8186.jsonl]=48)
ST=$IN/starts_WGT_s8186.jsonl; OST=$IN/starts_OPT_s8186.jsonl
OFX=$IN/x5_WGT_M_s81.jsonl; OFE=$IN/end_WGT_M_s81.json              # OFC's final seed-81 PROP rows (merged in)
PLAN=$R/plan_base.jsonl                                             # the baselines' plan days (g_plan)
L=$R/logs
utc() { date -u +%FT%TZ; }
gseeds() { case $1 in 82) echo 82 ;; *) echo "${1:0:2},${1:2:2}" ;; esac; }        # 8384 -> 83,84; 82 -> 82
names() { local s d; for s in $(gseeds $2 | tr , ' '); do for d in 0 1; do echo -n "main_edp_dev_${1}_${d}_n${NMET[$1]}_s$s "; done; done; }
names_csv() { local x; x=$(names $1 $2); x=${x% }; echo "${x// /,}"; }          # LAYOUT GROUP: the item's case names
ncase() { echo $(names $1 $2 | wc -w); }
cname() { local x=${1%_*}; echo "main_edp_dev_${x}_${1#*_}_n${NMET[$x]}_s81"; }   # M2p_0 -> main_edp_dev_M2p_0_n74_s81

# ------------------------------------------------------------------ helpers (phaseOFC.sh's; checks inside steps)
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
    if [ "$n" -gt 0 ]; then take "$n" || { echo "stopped before $name $(utc) (.stop_p1m)"; return 2; }; fi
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
    case $rc in 0) echo "exit 0 $(utc)" ;; 2) echo "stopped $(utc) (.stop_p1m)" ;; *) echo "exit 1 $(utc)" ;; esac
}
run_chain() {               # NAME: the chain with its log chain_NAME.log (DRYRUN: printed)
    if [ -n "$DRYRUN" ]; then chain_body $1; else chain_body $1 > $R/chain_$1.log 2>&1; fi
}
chain_exit() { grep -h '^exit\|^stopped' $R/chain_$1.log 2>/dev/null | tail -n 1 | cut -d' ' -f1-2; }

# ------------------------------------------------------------------ the queue and the lanes
dep_of() {                  # ITEM: the marker it waits for and the item that makes it (none: no line; P1M's items
    case $1 in              # wait for nothing: the baselines' plans are inputs)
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
lane() {                    # I: claim the next item, run it as a chain, until the queue is empty (or .stop_p1m)
    local i=$1 it r x rc=0 said=
    echo "lane $i; queue $QUEUE"
    while :; do
        [ -e $STOPF ] && { echo "stopped before its next item $(utc) (.stop_p1m)"; [ $rc = 0 ] && return 2; return 1; }
        it=$(claim_next $i); r=$?
        case $r in
            0) echo "claimed $it $(utc)"; said=
               run_chain $it; x=$(chain_exit $it)
               echo "$it ${x:-no exit line} $(utc)" >> $R/.ended
               echo "item $it: ${x:-no exit line} $(utc)"
               case "$x" in "exit 0") ;; stopped) [ $rc = 0 ] && return 2; return 1 ;; *) rc=1 ;; esac ;;
            3) [ -n "$said" ] || echo "waiting for an item's marker $(utc)"; said=1; sleep 60 ;;
            *) break ;;
        esac
    done
    return $rc
}
[ -n "$P1M_LIB" ] && return 0 2>/dev/null           # (tests of the helpers source the file up to here)

# ------------------------------------------------------------------ SCHEDTEST=1: the lanes and the scheduler for real
if [ -n "$SCHEDTEST" ]; then
    [ -z "$DRYRUN" ] || { echo "SCHEDTEST runs the scheduler for real: not with DRYRUN"; exit 1; }
    R=$(mktemp -d "${TMPDIR:-/tmp}/p1m_sched.XXXXXX") || exit 1
    L=$R/logs; mkdir -p $L $R/.claim; echo 0 > $R/.used; : > $R/.claimed; : > $R/.ended; GATE=$R/.slot.lock; : > $GATE
    STOPF=$R/.stop_p1m; SLOTS=2; HOLD=5; C=schedtest; QUEUE="sched_3 sched_1 sched_2"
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
case "$MODE" in reuse|rerun) ;; *) echo "give NOORD_MODE=reuse or NOORD_MODE=rerun (no default; the launch line says which)"; exit 1 ;; esac
if [ -n "$PREONLY" ]; then
    case "$R" in $HOMEDIR/runs/P1M|$HOMEDIR/runs/P1M[0-9]*|$HOMEDIR/readouts/P1M/p1m_pre*) ;; *) echo "P1M_DIR must be $HOMEDIR/runs/P1M, $HOMEDIR/runs/P1M<N> or (PREONLY) $HOMEDIR/readouts/P1M/p1m_pre<...>"; exit 1 ;; esac
    case "$IN" in $HOMEDIR/P1Min|$HOMEDIR/P1Min[0-9]*|$HOMEDIR/readouts/P1M/P1Min*) ;; *) echo "P1M_IN must be $HOMEDIR/P1Min, $HOMEDIR/P1Min<N> or (PREONLY) $HOMEDIR/readouts/P1M/P1Min<...>"; exit 1 ;; esac
else
    case "$R" in $HOMEDIR/runs/P1M|$HOMEDIR/runs/P1M[0-9]*) ;; *) echo "P1M_DIR must be $HOMEDIR/runs/P1M or $HOMEDIR/runs/P1M<N>"; exit 1 ;; esac
    case "$IN" in $HOMEDIR/P1Min|$HOMEDIR/P1Min[0-9]*) ;; *) echo "P1M_IN must be $HOMEDIR/P1Min or $HOMEDIR/P1Min<N>"; exit 1 ;; esac
fi
case "$TOPO" in $HOMEDIR/Topo_P1M|$HOMEDIR/Topo_P1M[0-9]|$HOMEDIR/Topo_P1M[0-9][0-9]) ;; *) echo "P1M_TOPO must be $HOMEDIR/Topo_P1M or $HOMEDIR/Topo_P1M<N>"; exit 1 ;; esac
[ ${#P1M_COMMIT} = 40 ] || { echo "give P1M_COMMIT, the full sha of $BRANCH (pushed; 90e65e0 + the named exception)"; exit 1; }
[ "$SLOTS" -ge 4 ] 2>/dev/null || { echo "P1M_SLOTS=$SLOTS: give at least 4 (a 4-case step's processes)"; exit 1; }
[ "$LANES" -ge 1 ] 2>/dev/null && [ "$LANES" -le 24 ] || { echo "P1M_LANES=$LANES: give 1 to 24"; exit 1; }
lay_items() {               # LAYOUT: its items in priority order (NOORD first in rerun: the longest; then PROP, OPT)
    local x=$1
    [ $MODE = rerun ] && echo -n "noord_${x}_8384 noord_${x}_8182 noord_${x}_8586 "
    echo -n "prop_${x}_8384 opt_${x}_8384 prop_${x}_8586 opt_${x}_8182 opt_${x}_8586 prop_${x}_82 "
    case $x in M2p|M2s) echo -n "rh_${x}_0 rf_${x}_0 exc_${x}_0 " ;; esac
    [ $x = M2s ] && echo -n "rh_A2p_0 rf_A2p_0 exc_A2p_0 "
}
ALL=$(echo $(for x in $LAYM; do lay_items $x; done))                    # the priority order
CHAINS=$(echo ${CHAINS:-$ALL})
for c in $CHAINS; do case " $ALL " in *" $c "*) ;; *) echo "unknown item $c (the items of NOORD_MODE=$MODE: $ALL)"; exit 1 ;; esac; done
[ -z "$(echo $CHAINS | tr ' ' '\n' | sort | uniq -d)" ] || { echo "an item named twice in CHAINS"; exit 1; }
QUEUE=$(echo $(for c in $ALL; do case " $CHAINS " in *" $c "*) echo $c ;; esac; done))
if [ -d $R ] && [ -n "$(ls -A $R | grep -v '^phaseP1M\.\(sh\|log\)$')" ]; then        # (DRYRUN too: nothing is written)
    echo "REFUSED: $R holds files of an earlier try: give P1M_DIR=$HOMEDIR/runs/P1M<N>; nothing runs"; exit 1
fi
{ source ~/miniconda3/etc/profile.d/conda.sh && conda activate Topo311; } 2>/dev/null || [ -n "$DRYRUN" ] \
    || { echo "no conda env Topo311"; exit 1; }
copy_inputs() {             # SETUP: every input copied once, read only from its run dir (md5 checked in the preflight)
    local f
    mkdir -p $IN || return 1
    for f in ${!ISRC[@]}; do
        [ "${ISRC[$f]}" = - ] && continue
        cp -p ${ISRC[$f]}/$f $IN/ || return 1
    done
    cat $IN/starts_OPT_s81.jsonl $IN/starts_OPT_s8286.jsonl > $IN/starts_OPT_s8186.jsonl || return 1    # (as P1.2R)
    (cd $IN && md5sum * > md5_P1Min.txt) && chmod a-w $IN/*
}
if [ -n "$SETUP" ] && [ -z "$DRYRUN" ]; then
    if [ ! -e $TOPO ]; then
        git -C $HOMEDIR/Topo fetch -q origin $BRANCH \
            && git -C $HOMEDIR/Topo worktree add --detach $TOPO $P1M_COMMIT || { echo "SETUP FAILED (checkout)"; exit 1; }
        ln -s $HOMEDIR/Topo/data $TOPO/data && ln -s $HOMEDIR/Topo/outputs $TOPO/outputs \
            && mkdir -p $TOPO/data_external/pvgis_oviedo_2019 \
            && cp $HOMEDIR/Topo/data_external/pvgis_oviedo_2019/*.csv $TOPO/data_external/pvgis_oviedo_2019/ \
            && (cd $TS/standalone && python setup_data.py) || { echo "SETUP FAILED (checkout links or data)"; exit 1; }
    fi
    if [ ! -e $IN ]; then
        copy_inputs || { echo "SETUP FAILED (inputs)"; exit 1; }
    fi
fi
cd $TS || { echo "no checkout $TS (SETUP=1 makes it)"; exit 1; }
[ "$(git rev-parse HEAD)" = "$P1M_COMMIT" ] || { echo "checkout $TS is at $(git rev-parse --short=8 HEAD), not $P1M_COMMIT"; exit 1; }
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
pset() {                    # STEP KIND START_ARM [--arms A,B] INPUT...: preflight.py settings before a step
    local st=$1 k=$2 a=$3 ar=; shift 3
    [ "$1" = --arms ] && { ar=" --arms $2"; shift 2; }
    echo "PTID_ETA_HOURS=$ETA python -B $D/preflight.py settings --step $st --passive-days 5 --seeds $SEEDS --kind $k --start-arm $a$ar$([ $st = day ] && echo " --overrides $D3") --input $* --commit $C"
}
psetok() { echo "has $L/$1.log 'PREFLIGHT PASSED settings step=$2 passive_days=5 penalty=p2 eta_hours=$ETA world=battery v2 cap v2 kind=$3 arms=${4:--} commit=$C'"; }
prows() {                   # ROWS N KIND START_ARM [--end END --loop-arm A [--dual-limits WGT]]: rows after a day step
    local f=$1 n=$2 k=$3 a=$4; shift 4
    echo "python -B $D/preflight.py rows $f --step day --passive-days 5 --expect $n --kind $k --start-arm $a --day-arm VAL0 --commit $C${*:+ $*}"
}
prowsok() {                 # STEPNAME ROWS N KIND [END LOOP [DUAL_LIMITS]]: its PASSED line (every row battery 2, cap 2;
    local fill=; case $4 in rand-*) fill=" fill=repair" ;; esac             # RAND: fill repair)
    echo "has $L/$1.log 'PREFLIGHT PASSED rows ${2##*/} step=day passive_days=5 n=$3 kind=$4 worlds=battery:$3 versions=b2/c2:$3$fill${5:+ end=${5##*/} loop=$6}${7:+ dual_limits=$7}'"
}
dayc() { echo "PTID_ETA_HOURS=$ETA python -B $D/day_replay.py $*"; }
md5c() { echo "echo \"${2:-starts} ${1##*/} md5 \$(md5sum < $1 | cut -d' ' -f1)\""; }   # (the day's log names its inputs)
partc() { echo "python -B $D/participants_check.py $1 --expect $2${3:+ $3}"; }
dualc() { echo "PTID_ETA_HOURS=$ETA python -B $D/leader_fixed.py $1 $2 --dual --arms D --loop-arm $3${5:+ --dual-limits $5} --certs --whole-tree --audit --workers $4"; }
wrongc() { echo "PTID_ETA_HOURS=$ETA python -B $D/wrong_cert_check.py $1 --workers $2"; }
ofcc() { echo "PTID_ETA_HOURS=$ETA python -B $D/of_check.py $*"; }
v1c() {                     # LAYOUT GROUP: the named exception's rows preflight on P1.2R's NOORD M item (reuse)
    echo "python -B $D/preflight.py rows $IN/x5_WGTnoord_${1}_s$2.jsonl --step day --passive-days 5 --expect 4 --kind noord --start-arm WGT --day-arm VAL0 --end $IN/end_WGTnoord_${1}_s$2.json --loop-arm WG --dual-limits WGT --commit $ST_COMMIT --v1-noord-reuse"
}
v1ok() { echo "has $L/$1.log 'PREFLIGHT PASSED rows x5_WGTnoord_${2}_s$3.jsonl step=day passive_days=5 n=4 kind=noord worlds=battery:4 versions=b1/c1:4 end=end_WGTnoord_${2}_s$3.json loop=WG dual_limits=WGT v1_noord_reuse=P1.2M (2 listed files, code a6f837c)'"; }
BAD_DAY='not replayed|abandoned|missing data|no plan|Traceback'
TESTS="test_ablation_arms test_attached_questions test_battery_world test_builder_tol test_case_length test_edp_wg
 test_half_gap_weights test_households test_leader_fixed test_mg_cases test_no_crossing_trees test_of_check test_of_cleanup
 test_of_offers test_order_cap test_p0_baselines test_p0_dual_short test_p0_e2_arms test_p0_integration test_p0_preflight
 test_passive_tol test_phase_r test_power_factor test_probe_order test_question_weights test_random_probing test_run_safety
 test_w_node_price test_wgs_select_price test_wgt test_xd_simplify_arms test_xsf_arm"
TESTS=$(for t in $TESTS; do echo -n "ptid/tests/$t.py "; done)
IFS= read -r -d '' PICK_PY <<'PY'
import hashlib, json, os, sys
out, specs = sys.argv[1], sys.argv[2:]          # OUT FILE:NAME,NAME ...: the named rows of each file, line for line,
if os.path.exists(out):                         # sorted by name; every name exactly once
    sys.exit(f"PICK REFUSED: {out} exists (never overwritten)")
rows = {}
for spec in specs:
    path, want = spec.rsplit(":", 1)
    want = set(want.split(","))
    got = set()
    for line in open(path, encoding="utf-8", newline=""):
        if line.strip():
            n = json.loads(line)["feeder"]
            if n in want:
                if n in rows:
                    sys.exit(f"PICK REFUSED: {n} twice")
                rows[n] = line if line.endswith("\n") else line + "\n"
                got.add(n)
    if got != want:
        sys.exit(f"PICK REFUSED: {sorted(want - got)} not in {path}")
text = "".join(rows[k] for k in sorted(rows))
with open(out, "x", encoding="utf-8", newline="") as g:
    g.write(text)
print(f"picked {len(rows)} rows -> {os.path.basename(out)} md5 {hashlib.md5(text.encode('utf-8')).hexdigest()}: "
      + ", ".join(sorted(rows)))
PY
pickc() { echo "python -B -c \"\$PICK_PY\" $*"; }

# ------------------------------------------------------------------ 0. preflight (the gate)
{
echo "start $(utc) P1M (P1.2M: the M probing rows at battery 2, cap 2), NOORD_MODE=$MODE, commit $C, run dir $R, inputs $IN, slots $SLOTS (box $BOX, gate lock $GATE), lanes $LANES"
echo "queue ($(echo $QUEUE | wc -w) items) $QUEUE"
pre() { step "$@" || { echo "PREFLIGHT FAILED: $1 $(utc)"; echo "exit 1 $(utc)"; exit 1; }; }
pre g_env 0 must "python -c 'import sys, gurobipy; print(sys.prefix, gurobipy.gurobi.version())'; ls -d ../data/nonsynthetic_eu_lv_20261123/extracted/Sim_files_190128_OK_V0/RunDss ../outputs/topology_study/edp_profiles.npz ../data_external/pvgis_oviedo_2019/south.csv standalone/data/edp_profiles.npz; echo \"code against OFC's: \$(git diff --name-only $OFC_COMMIT HEAD | tr '\\n' ' ')\"" \
    "has $L/g_env.log '(13, 0, 0)' && has $L/g_env.log Topo311 && hasnt $L/g_env.log 'No such file' && grep -qxF \"code against OFC's: topology_study/experiments/node_miqp/diagnostics/preflight.py topology_study/ptid/tests/test_p0_preflight.py \" $L/g_env.log"
pre g_inputs 0 must "cd $IN && md5sum $(echo ${!IMD5[@]} | tr ' ' '\n' | sort | tr '\n' ' ')" \
    "$(for f in ${!IMD5[@]}; do echo -n "md5is $IN/$f ${IMD5[$f]} && "; done)$(for f in ${!INROWS[@]}; do echo -n "nrows $IN/$f ${INROWS[$f]} && "; done)$(for x in $LAYM; do for g in $GRP; do echo -n "nrows $IN/x5_WGTnoord_${x}_s$g.jsonl 4 && "; done; done)true"
pre g_tests 0 must "PTID_P0_STRICT=1 python -B -m pytest -q -p no:cacheprovider -rs $TESTS" \
    "tail -n 1 $L/g_tests.log | grep -Eq '(^|= )[0-9]+ passed' && ! tail -n 1 $L/g_tests.log | grep -Eq 'skipped|failed|error|deselected|xfail|xpass'"
pre g_set_day_prop 0 must "$(pset day proposed WGT $ST) --world-cases" "$(psetok g_set_day_prop day proposed)"
pre g_set_day_opt 0 must "$(pset day proposed W2 $OST)" "$(psetok g_set_day_opt day proposed)"
for k in rh rf exc; do pre g_set_day_$k 0 must "$(pset day ${KIND[$k]} WGT $ST)" "$(psetok g_set_day_$k day ${KIND[$k]})"; done
pre g_set_end_prop 0 must "$(pset end proposed WGT --arms WG,WGT $ST)" "$(psetok g_set_end_prop end proposed WG,WGT)"
pre g_set_end_opt 0 must "$(pset end proposed W2 $OST)" "$(psetok g_set_end_opt end proposed)"
if [ $MODE = rerun ]; then
    pre g_set_day_noord 0 must "$(pset day noord WGT $ST)" "$(psetok g_set_day_noord day noord)"
    pre g_set_end_noord 0 must "$(pset end noord WGT --arms WG,WGT $ST)" "$(psetok g_set_end_noord end noord WG,WGT)"
fi
pre g_rows_starts 0 must "python -B $D/preflight.py rows $ST --step start --passive-days 5 --expect 96 --start-arm WGT --commit $ST_COMMIT" \
    "has $L/g_rows_starts.log 'PREFLIGHT PASSED rows starts_WGT_s8186.jsonl step=start passive_days=5 n=96 kind=proposed worlds=battery:96 versions=b1/c1:96'"
pre g_rows_starts_opt 0 must "python -B $D/preflight.py rows $OST --step start --passive-days 5 --expect 96 --start-arm W2 --commit $OPT_COMMIT" \
    "has $L/g_rows_starts_opt.log 'PREFLIGHT PASSED rows starts_OPT_s8186.jsonl step=start passive_days=5 n=96 kind=proposed worlds=menus:96 versions=b-/c1:96'"
pre g_rows_ofc 0 must "python -B $D/preflight.py rows $OFX --step day --passive-days 5 --expect 8 --kind proposed --start-arm WGT --day-arm VAL0 --commit $OFC_COMMIT --end $OFE --loop-arm WG --dual-limits WGT" \
    "has $L/g_rows_ofc.log 'PREFLIGHT PASSED rows x5_WGT_M_s81.jsonl step=day passive_days=5 n=8 kind=proposed worlds=battery:8 versions=b2/c2:8 end=end_WGT_M_s81.json loop=WG dual_limits=WGT'"
pre g_plan 0 must "$(pickc $PLAN $OFX:$(cname M2p_0),$(cname M2s_0),$(cname M2p_1) $IN/x5_WGT_A2p_s8182.jsonl:$(cname A2p_0))" \
    "nrows $PLAN 4 && has $L/g_plan.log 'picked 4 rows -> plan_base.jsonl'" "$PLAN"
pre g_rows_plan 0 must "python -B $D/preflight.py rows $PLAN --step day --passive-days 5 --expect 4 --kind proposed --start-arm WGT --day-arm VAL0" \
    "has $L/g_rows_plan.log 'PREFLIGHT PASSED rows plan_base.jsonl step=day passive_days=5 n=4 kind=proposed worlds=battery:4 versions=b1/c1:1,b2/c2:3'"
if [ $MODE = reuse ]; then                  # P1.2M's named exception: P1.2R's 12 NOORD M items, by md5, battery 1, cap 1
    for x in $LAYM; do for g in $GRP; do pre g_v1_${x}_$g 0 must "$(v1c $x $g)" "$(v1ok g_v1_${x}_$g $x $g)"; done; done
fi
echo "PREFLIGHT PASSED $(utc) commit $C, NOORD_MODE=$MODE: strict test list $(grep -E '[0-9]+ passed' $L/g_tests.log 2>/dev/null | tail -n 1)"
} 2>&1 | tee -a $PLOG
[ -n "$DRYRUN" ] || grep -q "^PREFLIGHT PASSED" $PLOG || exit 1
if [ -n "$PREONLY" ]; then echo "PREONLY: the preflight ran (above); no item runs $(utc)"; exit 0; fi

# ------------------------------------------------------------------ the items
prop() {                    # LAYOUT GROUP (82, 8384, 8586): PROP's 5 + 1 day on the item's cases, DUAL with WGT's limits
    local x=$1 g=$2 n it=prop_$1_$2 X E
    n=$(ncase $x $g); X=$R/x5_WGT_${x}_s$g.jsonl; E=$R/end_WGT_${x}_s$g.json
    step ${it}_pre 0 must "$(pset day proposed WGT $ST)" "$(psetok ${it}_pre day proposed)" || return $?
    step ${it}_day $n must "$(md5c $ST); $(dayc $ST $X $n 1 $(names_csv $x $g) $D3 --arm VAL0)" \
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
opt() {                     # LAYOUT GROUP (8182, 8384, 8586): OPT's M day as P1.2R's opt items, on the item's 4 cases
    local x=$1 g=$2 n it=opt_$1_$2 X E
    n=$(ncase $x $g); X=$R/x5_OPT_${x}_s$g.jsonl; E=$R/end_OPT_${x}_s$g.json
    step ${it}_pre 0 must "$(pset day proposed W2 $OST)" "$(psetok ${it}_pre day proposed)" || return $?
    step ${it}_day $n must "$(md5c $OST); $(dayc $OST $X $n 1 $(names_csv $x $g) $D3 --arm VAL0)" \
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
noord() {                   # LAYOUT GROUP (8182, 8384, 8586; rerun): NOORD 5 + 1 on copies of PROP's starts (cap_day 0)
    local x=$1 g=$2 n it=noord_$1_$2 NS X E
    n=$(ncase $x $g); NS=$R/starts_WGTnoord_${x}_s$g.jsonl
    X=$R/x5_WGTnoord_${x}_s$g.jsonl; E=$R/end_WGTnoord_${x}_s$g.json
    step ${it}_copy 0 must "$(md5c $ST); python -B $D/noord_starts.py $ST $NS --feeders $(names_csv $x $g)" \
        "has $L/${it}_copy.log '$n NOORD starts (cap_day 0)' && nrows $NS $n" "$NS" || return $?
    step ${it}_srows 0 must "python -B $D/preflight.py rows $NS --step start --passive-days 5 --expect $n --start-arm WGT --kind noord --commit $ST_COMMIT" \
        "has $L/${it}_srows.log 'PREFLIGHT PASSED rows ${NS##*/} step=start passive_days=5 n=$n kind=noord worlds=battery:$n versions=b1/c1:$n'" || return $?
    step ${it}_pre 0 must "$(pset day noord WGT $NS)" "$(psetok ${it}_pre day noord)" || return $?
    step ${it}_day $n must "$(md5c $NS); $(dayc $NS $X $n 1 all $D3 --arm VAL0)" \
        "nrows $X $n && has $L/${it}_day.log '$n days to replay' && hasnt $L/${it}_day.log '^world: |$BAD_DAY'" "$X" || return $?
    step ${it}_rows 0 must "$(prows $X $n noord WGT)" "$(prowsok ${it}_rows $X $n noord)" || return $?
    step ${it}_part 0 must "$(partc $X $n --no-orders)" \
        "has $L/${it}_part.log '(NOORD: no order expected)' && has $L/${it}_part.log 'PARTICIPANTS CHECK PASSED'" || return $?
    step ${it}_live $n must "for f in $(names $x $g); do PTID_ETA_HOURS=$ETA python -B $D/noord_check.py $X --live --feeders \$f --expect 1 > $L/${it}_live_\$f.log 2>&1 & done; wait; for f in $(names $x $g); do tail -n 1 $L/${it}_live_\$f.log; done" \
        "for f in $(names $x $g); do has $L/${it}_live_\$f.log 'NOORD CHECK PASSED' && has $L/${it}_live_\$f.log 'rebuilt_hourly=0.0 ' || exit 1; done" || return $?
    step ${it}_dpre 0 must "$(pset end noord WGT --arms WG,WGT $X)" "$(psetok ${it}_dpre end noord WG,WGT)" || return $?
    step ${it}_dual $n must "$(dualc $E $X WG $n WGT)" "has $L/${it}_dual.log 'written $E $n' && hasnt $L/${it}_dual.log Traceback" "$E" || return $?
    step ${it}_end 0 must "$(prows $X $n noord WGT --end $E --loop-arm WG --dual-limits WGT)" "$(prowsok ${it}_end $X $n noord $E WG WGT)" || return $?
    step ${it}_wpre 0 must "$(pset end noord WGT --arms WG,WGT $X)" "$(psetok ${it}_wpre end noord WG,WGT)" || return $?
    step ${it}_wrong $n must "$(wrongc $X $n)" \
        "has $L/${it}_wrong.log '0 Algorithm 1 rows, $n probing rows' && hasnt $L/${it}_wrong.log 'Traceback|^ +skipped: '" || return $?
}
base() {                    # rh|rf|exc CASE: the baseline's day only (repetition 1), plan = plan_base.jsonl's day of the case
    local k=$1 c=$2 it=$1_$2 X fl= rk=${KIND[$1]}
    X=$R/x5_${RULE[$k]}1_${c}_s81.jsonl
    [ $k = exc ] || fl=" && has $L/${it}_day.log 'fill repair'"
    step ${it}_pre 0 must "$(pset day $rk WGT $ST)" "$(psetok ${it}_pre day $rk)" || return $?
    step ${it}_day 1 must "$(md5c $ST); $(md5c $PLAN plan); $(dayc $ST $X 1 1 $(cname $c) $D3 --arm VAL0 --baseline ${RULE[$k]}:$PLAN:1)" \
        "nrows $X 1 && has $L/${it}_day.log '1 days to replay' && hasnt $L/${it}_day.log '^world: |$BAD_DAY'$fl" "$X" || return $?
    step ${it}_part 0 must "$(partc $X 1)" "has $L/${it}_part.log 'PARTICIPANTS CHECK PASSED'" || return $?
    step ${it}_rows 0 must "$(prows $X 1 $rk WGT)" "$(prowsok ${it}_rows $X 1 $rk)" || return $?    # (A too: b2/c2)
}

# ------------------------------------------------------------------ final: merge, rows, of_check, gate, readout, md5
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
import glob, json, os, re, sys
from collections import defaultdict
sys.path.insert(0, "experiments/node_miqp/diagnostics")
import wgt_readout as ro                        # KEY=PATH[,PATH...]: st (PROP's starts); pm pe (PROP M days, ends: 48 at
from ptid.method.sets import canonical         # v2), om oe (OPT M v2), nm ne (NOORD M as used) and nlab (its label);
a = dict(x.split("=", 1) for x in sys.argv[1:])  # pa pae (P1.2R PROP A), na nae (P1.2R NOORD 96: its A half); hp hpe,
M = ro.M                                        # ho hoe, hn hne (P1.2R's M rows: historical); ofp ofpl, ofo ofol, ofb
LAY = ["M2p", "M2s", "M0", "M1", "A2p", "A2s2", "N0", "A1"]   # ofbl[, ofn ofnl] (of_check JSON and logs); br (the
#                                                 spend gate's log); logs (the step logs: *_wrong.log); json (out)


def paths(k):
    return [p for p in a.get(k, "").split(",") if p]


def rows(k):
    out = {}
    for p in paths(k):
        for x in open(p, encoding="utf-8"):
            if x.strip():
                r = json.loads(x)
                out[r["feeder"]] = r
    return out


def ends(k):
    out = {}
    for p in paths(k):
        out.update(json.load(open(p, encoding="utf-8")))
    return out


def is_m(c):
    return c.split("_")[3].startswith("M")


def order(c):
    return LAY.index(c.split("_")[3]), ro.seed(c), c


def short(c):
    return f"{ro.short(c)} s{ro.seed(c)}"


TRUTH = {}


def meas(c, tree):                              # wgt_readout's measures and the F1 of the grouping (node_study's
    m = ro.measures(c, tree)                    # grouping_f1 on the meters' lines)
    if c not in TRUTH:
        TRUTH[c] = set(canonical(ro.case(c).truth()[0]))
    got, t = set(m["meters"]), TRUTH[c]
    m["f1"] = 2.*len(got & t)/(len(got)+len(t)) if got or t else 1.
    return m


def node(rec):                                  # DUAL's node MIQPs (node_h): [proved, stopped, largest stopped gap in
    t, c = [0, 0, None], [0, 0, None]           # H], the topology steps and the certificates apart
    for k, v in (rec.get("node_h") or {}).items():
        x = c if k == "certificate" else t
        x[0] += v.get("proved", 0)
        x[1] += v.get("stopped", 0)
        g = [y for y in v.get("stopped_gaps_h") or [] if y is not None]
        if g:
            x[2] = max(g + ([x[2]] if x[2] is not None else []))
    return t, c


def cert_end(rec):                              # DUAL tree's certificates: its own (outcomes) or the day's reused
    o = (rec.get("outcomes") or {}).get("D")    # (logged_certs, with the reused tree's full check, D4)
    if o:
        s = o[1]
        return dict(certified=s.get("certified", 0), found=s.get("found", 0), wrong=s.get("wrong", 0),
                    full_wrong=s.get("full_wrong"), full=s.get("full") or [], source="own")
    lc = rec.get("logged_certs") or {}
    f = ((rec.get("cert_source") or {}).get("D") or {}).get("full") or {}
    return dict(certified=lc.get("certified", 0), found=lc.get("found", 0), wrong=lc.get("wrong", 0),
                full_wrong=f.get("full_wrong"), full=f.get("full") or [], source="the day's")


def entry_end(c, rec, day_row):
    t, cc = node(rec)
    return dict(m=meas(c, rec["trees"]["D"]), cert=cert_end(rec), topo=t, certnode=cc,
                day=day_row["splits"]["1"]["days"][0] if day_row else None)


def entry_start(c, r):
    s = r["splits"]["1"]["start"]
    st = ro.stopped(ro.topo(s.get("solve_log")))
    return dict(m=meas(c, s["tree"]), cert=dict(certified=sum(bool(x) for x in s.get("certified") or []),
                                                found=sum(bool(x) for x in s.get("found") or []),
                                                wrong=s.get("wrong", 0), full_wrong=None, full=[], source="start"),
                topo=[st["solves"]-st["n"], st["n"], st["max_gap"]], certnode=[0, 0, None], day=None)


def method(endk, rowk, only=None):
    E, X = ends(endk), rows(rowk)
    return {c: entry_end(c, E[c], X.get(c)) for c in sorted(E, key=order) if only is None or only(c)}


# ------------------------------------------------------------------ the methods (each {case: entry})
starts = {c: entry_start(c, r) for c, r in sorted(rows("st").items(), key=lambda x: order(x[0]))}
prop_m, opt_m, noord_m = method("pe", "pm"), method("oe", "om"), method("ne", "nm")
prop_a, noord_a = method("pae", "pa", lambda c: not is_m(c)), method("nae", "na", lambda c: not is_m(c))
hist = dict(prop=method("hpe", "hp"), opt=method("hoe", "ho"), noord=method("hne", "hn"))
nlab = a.get("nlab", "NOORD")
MC = sorted(prop_m, key=order)
AC = sorted(prop_a, key=order)
miss = {k: sorted(set(MC) ^ set(v)) for k, v in (("start", {c for c in starts if is_m(c)}), ("NOORD", noord_m),
                                                 ("OPT", opt_m), ("PROP v1", hist["prop"]))}
out = dict(cases={}, tables={}, missing=miss)


def tally(d, cases):
    t = defaultdict(float)
    for c in cases:
        if c not in d:
            continue
        e, m = d[c], d[c]["m"]
        t["cases"] += 1
        for k in ("kept", "n", "right", "rb", "nb", "cab", "cabs", "false", "f1"):
            t[k] += m[k]
        t["certified"] += e["cert"]["certified"] or 0
        t["found"] += e["cert"]["found"] or 0
        t["wrong"] += e["cert"]["wrong"] or 0
        t["full_wrong"] += e["cert"]["full_wrong"] or 0
        t["stopped"] += e["topo"][1]
        t["proved"] += e["topo"][0]
        t["cstopped"] += e["certnode"][1]
        if e["topo"][2] is not None:
            t["gap"] = max(t["gap"], e["topo"][2])
    return t


pc = lambda k, n: 100.*k/n if n else float("nan")
HEAD = ("| method | cases | MAST | right path | behind cabinets | F1 (mean) | extra lines | cabinet lines | certified "
        "cabinet lines (found) | wrong certificates (rows; full check) | topology solves stopped (largest gap, H) |")


def row_line(lab, t):
    if not t["cases"]:
        return f"| {lab} | 0 | - | - | - | - | - | - | - | - | - |"
    g = f" (max {t['gap']:.2f})" if t["stopped"] else ""
    return (f"| {lab} | {int(t['cases'])} | {pc(t['kept'], t['n']):.1f}% ({int(t['kept'])}/{int(t['n'])}) | "
            f"{pc(t['right'], t['n']):.1f}% | {pc(t['rb'], t['nb']):.1f}% | {t['f1']/t['cases']:.3f} | "
            f"{int(t['false'])} | {int(t['cab'])} of {int(t['cabs'])} | {int(t['certified'])} ({int(t['found'])}) | "
            f"{int(t['wrong'])}; {int(t['full_wrong'])} | {int(t['stopped'])}{g} |")


def wrong_names(lab, d):
    w = []
    for c, e in d.items():
        for x in e["cert"]["full"]:
            w.append(f"{lab} {short(c)}: a false {x.get('size')}-meter cabinet line certified (node {x.get('node')}, "
                     f"gap {x.get('node_gap')} H; m = {M})")
        if e["cert"]["wrong"] and not e["cert"]["full"]:
            w.append(f"{lab} {short(c)}: {e['cert']['wrong']} wrong in the row's restricted count ({e['cert']['source']})")
    return w


def compare(lab, x, y, cases):                  # y against x: MAST better / worse, cabinet lines, on stopped solves
    b = w = s = 0
    rest = []
    for c in cases:
        if c not in x or c not in y:
            continue
        kx, ky = x[c]["m"]["kept"], y[c]["m"]["kept"]
        b += ky > kx
        w += ky < kx
        s += x[c]["m"]["meters"] == y[c]["m"]["meters"]
        differ = kx != ky or x[c]["m"]["cab"] != y[c]["m"]["cab"] or x[c]["m"]["meters"] != y[c]["m"]["meters"]
        if differ and (x[c]["topo"][1] or y[c]["topo"][1]):
            rest.append(short(c))
    return dict(label=lab, better=b, worse=w, same_meters=s, on_stopped=rest)


print("# P1M readout: P1.2M, the M probing rows at the corrected resource model (battery 2, cap 2)\n")
print(f"MAST accuracy first (meters the root-preserving MAST keeps / meters); right path (meters whose lines to the "
      f"transformer are the true ones), behind cabinets (the same over the meters behind a cabinet line), F1 (the grouping "
      f"F1 of the tree's lines on the meters, mean per case), extra lines (lines not in the truth), cabinet lines the tree "
      f"has; then the certificates (cabinet lines certified and found, wrong: the row's restricted count; the full "
      f"false-certificate check of DUAL's tree, D4) and the stopped topology solves (DUAL: node_h; the start: its solve "
      f"log; gaps in H, m = {M}). Trees: the 5 + 0 start (PROP's starts) and DUAL's 5 + 1 tree (leader_fixed --dual "
      f"--arms D) of each day. NOORD: {nlab}.\n")
if any(miss.values()):
    print(f"CASES NOT ON EVERY SIDE (against PROP's {len(MC)} M cases): {miss}\n")
cols = (("5 + 0 start (PROP's)", starts), (f"NOORD 5 + 1 ({nlab})", noord_m), ("PROP 5 + 1 (v2)", prop_m),
        ("OPT 5 + 1 (v2; W2 starts, loop W2)", opt_m))
print(f"## 1. P1.2's M table ({len(MC)} M cases, seeds 81-86)\n")
print(HEAD)
print("| --- | ---: | ---: | ---: | ---: | ---: | ---: | --- | --- | --- | --- |")
for lab, d in cols:
    t = tally(d, MC)
    out["tables"][f"M {lab}"] = t
    print(row_line(lab, t))
cmp_m = [compare("PROP against the start", starts, prop_m, MC), compare("PROP against NOORD", noord_m, prop_m, MC),
         compare("OPT against PROP", prop_m, opt_m, MC), compare("NOORD against the start", starts, noord_m, MC)]
print()
for x in cmp_m:
    print(f"- {x['label']}: MAST better on {x['better']}, worse on {x['worse']} (the same meter groupings on "
          f"{x['same_meters']}); differences resting on a stopped topology solve: {', '.join(x['on_stopped']) or 'none'}")
wn = [w for lab, d in cols for w in wrong_names(lab.split(" ")[0] if not lab.startswith("5") else "start", d)]
print(f"- wrong certificates: {'; '.join(wn) or 'none'}")
wl = []
for p in sorted(glob.glob(os.path.join(a["logs"], "*_wrong.log"))):
    for line in open(p, encoding="utf-8", errors="replace"):
        if line.strip().startswith("WRONG: "):
            wl.append(f"{os.path.basename(p)[:-len('_wrong.log')]}: {line.strip()[7:][:160]}")
print(f"- wrong_cert_check on the new days' own trees (the items' *_wrong.log): {'; '.join(wl) or 'none'}")
out["compare_M"], out["wrong"], out["wrong_logs"] = cmp_m, wn, wl
print(f"\n## 2. Pooled A + M (A: P1.2R's rows, valid under battery 2, cap 2; M: section 1)\n")
print("| set | " + HEAD[2:])
print("| --- | --- | ---: | ---: | ---: | ---: | ---: | ---: | --- | --- | --- | --- |")
starts_a = {c: e for c, e in starts.items() if not is_m(c)}
pool = (("5 + 0 start", starts_a, starts), ("NOORD 5 + 1", noord_a, noord_m), ("PROP 5 + 1", prop_a, prop_m),
        ("OPT 5 + 1 (M only)", {}, opt_m))
for lab, da, dm in pool:
    both = dict(da, **dm)
    for s, d, cs in (("A", da, AC), ("M", dm, MC), ("A + M", both, AC + MC)):
        if s != "M" and not da:
            continue
        t = tally(d, cs)
        out["tables"][f"{s} {lab}"] = t
        print(f"| {s} " + row_line(lab, t))
cmp_a = [compare("A: PROP against NOORD", noord_a, prop_a, AC),
         compare("A + M: PROP against NOORD", dict(noord_a, **noord_m), dict(prop_a, **prop_m), AC + MC)]
for x in cmp_a:
    print(f"- {x['label']}: MAST better on {x['better']}, worse on {x['worse']}; on a stopped topology solve: "
          f"{', '.join(x['on_stopped']) or 'none'}")
out["compare_pooled"] = cmp_a


def spend(d):
    t = defaultdict(float)
    for c, e in d.items():
        day = e.get("day")
        if not day:
            continue
        t["days"] += 1
        t["committed"] += float(day.get("cost", 0.))
        t["settled"] += float(day.get("settled", 0.))
        t["kwh_delivered"] += float(day.get("kwh_delivered", 0.))
        for h in day.get("hourly", []):
            if h.get("order"):
                t["order_hours"] += 1
                t["orders"] += len(h["order"])
    return t


print("\n## 3. Spend (the days' own logs; of_check recomputes them in section 6)\n")
print("| method | days | committed CNY | settled CNY | delivered kWh | orders (order hours) |")
print("| --- | ---: | ---: | ---: | ---: | --- |")
for lab, d in (("PROP M (v2)", prop_m), ("OPT M (v2)", opt_m), (f"NOORD M ({nlab})", noord_m), ("PROP A (P1.2R)", prop_a),
               ("PROP M v1 (P1.2R, historical)", hist["prop"]), ("OPT M v1 (P1.2R, historical)", hist["opt"])):
    t = spend(d)
    out["tables"][f"spend {lab}"] = t
    print(f"| {lab} | {int(t['days'])} | {t['committed']:.1f} | {t['settled']:.1f} | {t['kwh_delivered']:.2f} | "
          f"{int(t['orders'])} ({int(t['order_hours'])}) |")
print("\n## 4. The new M rows case by case against P1.2R's v1 rows (historical: battery 1, the leaked cap)\n")
print("| case | PROP v1 MAST | PROP v2 MAST | same meters | cabinet lines v1 / v2 (of) | extra lines v1 / v2 | OPT v1 | "
      "OPT v2 | NOORD v1 | NOORD (as used) | stopped topology solves PROP v1 / v2, OPT v1 / v2 |")
print("| --- | ---: | ---: | --- | --- | --- | ---: | ---: | ---: | ---: | --- |")
g = lambda d, c, k="kept": "-" if c not in d else f"{d[c]['m'][k]}/{d[c]['m']['n']}" if k == "kept" else str(d[c]["m"][k])
st = lambda d, c: "-" if c not in d else str(d[c]["topo"][1])
for c in MC:
    hp = hist["prop"]
    same = "-" if c not in hp else "yes" if hp[c]["m"]["meters"] == prop_m[c]["m"]["meters"] else "no"
    print(f"| {short(c)} | {g(hp, c)} | {g(prop_m, c)} | {same} | {g(hp, c, 'cab')} / {g(prop_m, c, 'cab')} "
          f"({prop_m[c]['m']['cabs']}) | {g(hp, c, 'false')} / {g(prop_m, c, 'false')} | {g(hist['opt'], c)} | "
          f"{g(opt_m, c)} | {g(hist['noord'], c)} | {g(noord_m, c)} | {st(hp, c)} / {st(prop_m, c)}, "
          f"{st(hist['opt'], c)} / {st(opt_m, c)} |")
    out["cases"][c] = {k: {kk: vv for kk, vv in v[c]["m"].items() if kk != "meters"} for k, v in
                       (("prop_v1", hp), ("prop_v2", prop_m), ("opt_v1", hist["opt"]), ("opt_v2", opt_m),
                        ("noord_v1", hist["noord"]), ("noord", noord_m), ("start", starts)) if c in v}
cmp_h = [compare("PROP v2 against PROP v1", hist["prop"], prop_m, MC), compare("OPT v2 against OPT v1", hist["opt"], opt_m, MC),
         compare("NOORD as used against NOORD v1", hist["noord"], noord_m, MC)]
print()
for lab, d in (("PROP v1", hist["prop"]), ("OPT v1", hist["opt"]), ("NOORD v1", hist["noord"])):
    print(f"- {lab} (historical): {row_line(lab, tally(d, MC))[2:-2].replace(' | ', '; ')}")
for x in cmp_h:
    print(f"- {x['label']}: MAST better on {x['better']}, worse on {x['worse']} (the same meter groupings on "
          f"{x['same_meters']}); differences on a stopped topology solve: {', '.join(x['on_stopped']) or 'none'}")
out["compare_hist"] = cmp_h
print(f"\n## 5. Solver check (DUAL's node MIQPs; m = {M})\n")
for lab, d in ((f"NOORD M ({nlab})", noord_m), ("PROP M (v2)", prop_m), ("OPT M (v2)", opt_m),
               ("PROP A (P1.2R)", prop_a), ("NOORD A (P1.2R)", noord_a)):
    tp = sum(e["topo"][0] for e in d.values())
    ts = sum(e["topo"][1] for e in d.values())
    cp_ = sum(e["certnode"][0] for e in d.values())
    cs = sum(e["certnode"][1] for e in d.values())
    gx = max([e["topo"][2] for e in d.values() if e["topo"][2] is not None] or [0.])
    cg = max([e["certnode"][2] for e in d.values() if e["certnode"][2] is not None] or [0.])
    stopped_cases = [short(c) for c, e in d.items() if e["topo"][1]]
    print(f"- {lab}: topology steps {tp} proved, {ts} stopped (largest gap {gx:.2f} H"
          f"{', above m' if gx > M else ''}; cases: {', '.join(stopped_cases) or 'none'}); certificates {cp_} proved, {cs} "
          f"stopped (largest gap {cg:.2f} H)")
ss = sum(e["topo"][1] for e in starts.values())
print(f"- 5 + 0 starts: {ss} topology solves stopped (largest gap "
      f"{max([e['topo'][2] for e in starts.values() if e['topo'][2] is not None] or [0.]):.2f} H)")
rest = sorted({s for x in cmp_m + cmp_a + cmp_h for s in x["on_stopped"]})
print(f"- differences resting on a stopped topology solve (sections 1, 2, 4): {', '.join(rest) or 'none'}")


def verdicts(log):                              # of_check's log: {file: its line's violations}, the verdict
    per, final = {}, "not run"
    if log and os.path.isfile(log):
        final = "no verdict (of_check did not end)"
        for line in open(log, encoding="utf-8", errors="replace"):
            m = re.match(r"^(\S+): (\d+) rows, (\d+) days; (.*)$", line.rstrip("\n"))
            if m:
                per[os.path.basename(m.group(1))] = m.group(4)
            if line.startswith(("OF CHECK PASSED", "OF CHECK FAILED")):
                final = line.strip()
    return per, final


print("\n## 6. of_check (every new PROP, OPT and baseline day; NOORD's in a rerun)\n")
ofc = {}
for lab, k in (("PROP (new)", "ofpl"), ("OPT", "ofol"), ("baselines", "ofbl"), ("NOORD (rerun)", "ofnl")):
    if k not in a:
        continue
    per, final = verdicts(a[k])
    ofc[lab] = dict(final=final, files=per)
    bad = {f: v for f, v in per.items() if v != "no violation"}
    print(f"- {lab}: {final}" + (f"; files with a violation: {bad}" if bad else ""))
out["of_check"] = ofc
print("\n## 7. The D6 spend gate again at v2 (reported, not gated: input to the RAND revision; no P1.3 row)\n")
if os.path.isfile(a.get("br", "")):
    text = open(a["br"], encoding="utf-8", errors="replace").read()
    keep = [l for l in text.splitlines() if not l.startswith(("== check", "PREFLIGHT"))]
    print("```")
    print("\n".join(keep).strip())
    print("```")
    gl = [l.strip() for l in keep if l.strip().startswith("gate: ") or re.match(r"^(RAND-H|RAND-F|EXC): ", l)]
    out["spend_gate"] = gl
else:
    print("not run")
json.dump(out, open(a["json"], "w", encoding="utf-8"), indent=1, default=str)
PY
mergec() { echo "python -B -c \"\$MERGE_PY\" $*"; }
fl() { local p=$1 s=$2 gs=$3 x g; shift 3; for x in "$@"; do for g in $gs; do echo -n "$R/$p${x}_s$g$s "; done; done; }   # PREFIX SUFFIX GROUPS LAYOUTS...
items() { local k=$1 gs=$2 x g; shift 2; for x in "$@"; do for g in $gs; do echo -n "${k}_${x}_$g "; done; done; }
allin() { local c; for c in "$@"; do case " $QUEUE " in *" $c "*) ;; *) return 1 ;; esac; done; }
skipped() { echo "- [$1] skipped $(utc): not every item of it in CHAINS (a subset run)"; }
PX=$R/x5_WGT_M_s8186.jsonl; PE=$R/end_WGT_M_s8186.json                 # PROP M at v2: the 40 new + OFC's 8
OX=$R/x5_OPT_M_s8186.jsonl; OE=$R/end_OPT_M_s8186.json
NX=$R/x5_WGTnoord_M_s8186.jsonl; NE=$R/end_WGTnoord_M_s8186.json       # NOORD M: v1 copies (reuse) or new (rerun)
V1X=$(for x in $LAYM; do for g in $GRP; do echo -n "$IN/x5_WGTnoord_${x}_s$g.jsonl,"; done; done); V1X=${V1X%,}
V1E=$(for x in $LAYM; do for g in $GRP; do echo -n "$IN/end_WGTnoord_${x}_s$g.json,"; done; done); V1E=${V1E%,}
COPY="INPUTS_P1M.txt plan_base.jsonl x5_WGT_M_s8286.jsonl end_WGT_M_s8286.json x5_WGT_M_s8186.jsonl end_WGT_M_s8186.json
 x5_OPT_M_s8186.jsonl end_OPT_M_s8186.json starts_WGTnoord_M_s8186.jsonl x5_WGTnoord_M_s8186.jsonl end_WGTnoord_M_s8186.json
 x5_RAND-H1_*_s81.jsonl x5_RAND-F1_*_s81.jsonl x5_EXC1_*_s81.jsonl ofc_prop.json ofc_opt.json ofc_base.json ofc_noord.json
 READ_P1M.md READ_P1M.json md5_P1M.txt phaseP1M.sh chain_preflight.log"
chain_final() {             # 0 slots; every step runs, a failed "must" makes the chain exit 1 at its end; a family whose
    local rc=0 hp= ho= hn= bx= c k rd     # items are not all in CHAINS (a subset run) is skipped
    for c in $BASES; do for k in rh rf exc; do [ -s $R/x5_${RULE[$k]}1_${c}_s81.jsonl ] || [ -n "$DRYRUN" ] && bx="$bx$R/x5_${RULE[$k]}1_${c}_s81.jsonl "; done; done
    step fin_inputs 0 info "cd $IN && md5sum * > $R/INPUTS_P1M.txt; cat $R/INPUTS_P1M.txt" "" "$R/INPUTS_P1M.txt"
    if allin $(items prop "$PGRP" $LAYM); then hp=1     # PROP: the 40 new, then with OFC's 8
        step fin_merge_prop40 0 must "$(mergec $R/x5_WGT_M_s8286.jsonl $(fl x5_WGT_ .jsonl "$PGRP" $LAYM)) && $(mergec $R/end_WGT_M_s8286.json $(fl end_WGT_ .json "$PGRP" $LAYM))" \
            "nrows $R/x5_WGT_M_s8286.jsonl 40 && has $L/fin_merge_prop40.log 'merged 40 from 12 files -> $R/end_WGT_M_s8286.json'" "$R/x5_WGT_M_s8286.jsonl $R/end_WGT_M_s8286.json" || rc=1
        step fin_rows_prop40 0 must "$(prows $R/x5_WGT_M_s8286.jsonl 40 proposed WGT --end $R/end_WGT_M_s8286.json --loop-arm WG --dual-limits WGT)" \
            "$(prowsok fin_rows_prop40 $R/x5_WGT_M_s8286.jsonl 40 proposed $R/end_WGT_M_s8286.json WG WGT)" || rc=1
        step fin_merge_prop 0 must "$(mergec $PX $R/x5_WGT_M_s8286.jsonl $OFX) && $(mergec $PE $R/end_WGT_M_s8286.json $OFE)" \
            "nrows $PX 48 && has $L/fin_merge_prop.log 'merged 48 from 2 files -> $PE'" "$PX $PE" || rc=1
        step fin_rows_prop 0 must "python -B $D/preflight.py rows $PX --step day --passive-days 5 --expect 48 --kind proposed --start-arm WGT --day-arm VAL0 --end $PE --loop-arm WG --dual-limits WGT" \
            "$(prowsok fin_rows_prop $PX 48 proposed $PE WG WGT)" || rc=1
    else skipped fin_prop; fi
    if allin $(items opt "$GRP" $LAYM); then ho=1       # OPT: the 48 M days and ends
        step fin_merge_opt 0 must "$(mergec $OX $(fl x5_OPT_ .jsonl "$GRP" $LAYM)) && $(mergec $OE $(fl end_OPT_ .json "$GRP" $LAYM))" \
            "nrows $OX 48 && has $L/fin_merge_opt.log 'merged 48 from 12 files -> $OE'" "$OX $OE" || rc=1
        step fin_rows_opt 0 must "$(prows $OX 48 proposed W2 --end $OE --loop-arm W2)" "$(prowsok fin_rows_opt $OX 48 proposed $OE W2)" || rc=1
    else skipped fin_opt; fi
    if [ $MODE = reuse ]; then hn=1                     # NOORD: P1.2R's 12 v1 items, line for line (the exception's
        step fin_noord_reuse 0 must "$(mergec $NX ${V1X//,/ }) && $(mergec $NE ${V1E//,/ })" \
            "nrows $NX 48 && has $L/fin_noord_reuse.log 'merged 48 from 12 files -> $NE' && grep -q '^PREFLIGHT PASSED .* commit $C, NOORD_MODE=reuse' $R/chain_preflight.log" "$NX $NE" || rc=1
    elif allin $(items noord "$GRP" $LAYM); then hn=1   # rows preflights passed in the gate)
        step fin_merge_noord 0 must "$(mergec $R/starts_WGTnoord_M_s8186.jsonl $(fl starts_WGTnoord_ .jsonl "$GRP" $LAYM)) && $(mergec $NX $(fl x5_WGTnoord_ .jsonl "$GRP" $LAYM)) && $(mergec $NE $(fl end_WGTnoord_ .json "$GRP" $LAYM))" \
            "nrows $R/starts_WGTnoord_M_s8186.jsonl 48 && nrows $NX 48 && has $L/fin_merge_noord.log 'merged 48 from 12 files -> $NE'" "$R/starts_WGTnoord_M_s8186.jsonl $NX $NE" || rc=1
        step fin_srows_noord 0 must "python -B $D/preflight.py rows $R/starts_WGTnoord_M_s8186.jsonl --step start --passive-days 5 --expect 48 --start-arm WGT --kind noord --commit $ST_COMMIT" \
            "has $L/fin_srows_noord.log 'PREFLIGHT PASSED rows starts_WGTnoord_M_s8186.jsonl step=start passive_days=5 n=48 kind=noord worlds=battery:48 versions=b1/c1:48'" || rc=1
        step fin_rows_noord 0 must "$(prows $NX 48 noord WGT --end $NE --loop-arm WG --dual-limits WGT)" "$(prowsok fin_rows_noord $NX 48 noord $NE WG WGT)" || rc=1
    else skipped fin_noord; fi
    [ -n "$hp" ] && step fin_ofc_prop 0 info "$(ofcc $R/x5_WGT_M_s8286.jsonl --expect 40 --json $R/ofc_prop.json)" "has $L/fin_ofc_prop.log 'OF CHECK PASSED'" "$R/ofc_prop.json"
    [ -n "$ho" ] && step fin_ofc_opt 0 info "$(ofcc $OX --expect 48 --json $R/ofc_opt.json)" "has $L/fin_ofc_opt.log 'OF CHECK PASSED'" "$R/ofc_opt.json"
    [ $MODE = rerun ] && [ -n "$hn" ] && step fin_ofc_noord 0 info "$(ofcc $NX --expect 48 --json $R/ofc_noord.json)" "has $L/fin_ofc_noord.log 'OF CHECK PASSED'" "$R/ofc_noord.json"
    if [ -n "$bx" ]; then
        step fin_ofc_base 0 info "$(ofcc $bx --expect $(echo $bx | wc -w) --plan $PLAN --json $R/ofc_base.json)" "has $L/fin_ofc_base.log 'OF CHECK PASSED'" "$R/ofc_base.json"
        step fin_ratio 0 info "PTID_ETA_HOURS=$ETA python -B $D/baseline_ratio.py $PLAN $bx$IN/x5_RAND-H1_M2p_1_s81.jsonl $IN/x5_RAND-F1_M2p_1_s81.jsonl $IN/x5_EXC1_M2p_1_s81.jsonl --gate 0.95 --reps 1" \
            "has $L/fin_ratio.log 'BASELINE CHECK PASSED'"
    fi
    if [ -n "$hp$ho$hn" ]; then
        rd="st=$ST pm=$PX pe=$PE om=$OX oe=$OE nm=$NX ne=$NE pa=$IN/x5_WGT_A_s8186.jsonl pae=$IN/end_WGT_A_s8186.json na=$IN/x5_WGTnoord_s8186.jsonl nae=$IN/end_WGTnoord_s8186.json hp=$IN/x5_WGT_M_s8186.jsonl hpe=$IN/end_WGT_M_s8186.json ho=$IN/x5_OPT_M_s8186.jsonl hoe=$IN/end_OPT_M_s8186.json hn=$V1X hne=$V1E ofpl=$L/fin_ofc_prop.log ofol=$L/fin_ofc_opt.log ofbl=$L/fin_ofc_base.log br=$L/fin_ratio.log logs=$L json=$R/READ_P1M.json"
        [ $MODE = rerun ] && rd="$rd ofnl=$L/fin_ofc_noord.log"
        step fin_read 0 must "PTID_ETA_HOURS=$ETA python -B -c \"\$READ_PY\" $rd 'nlab=$([ $MODE = reuse ] && echo 'v1, equivalence verified at v2' || echo 'v2, rerun')' > $R/READ_P1M.md" \
            "grep -q '^## 1. P1.2.s M table (48 M cases' $R/READ_P1M.md && grep -q '^## 5. Solver check' $R/READ_P1M.md" "$R/READ_P1M.md $R/READ_P1M.json" || rc=1
    fi
    step fin_md5 0 must "cd $R && find . -type f ! -name '.*' ! -name phaseP1M.log ! -name chain_final.log ! -name md5_P1M.txt ! -name COPY_P1M.txt ! -path ./logs/fin_md5.log ! -path ./logs/fin_copy.log -print0 | sort -z | xargs -0 md5sum > $R/md5_P1M.txt; wc -l < $R/md5_P1M.txt" || rc=1
    step fin_copy 0 must "cd $R && ls -d $(echo $COPY) x5_*_s*.jsonl end_*_s*.json starts_*.jsonl chain_*.log logs/*.log 2>/dev/null | grep -v '^chain_final\.log\$\|^logs/fin_copy\.log\$' | sort -u > $R/.copy_list; xargs md5sum < $R/.copy_list > $R/COPY_P1M.txt; wc -l < $R/COPY_P1M.txt" \
        "nrows $R/COPY_P1M.txt \$(grep -c . $R/.copy_list)" || rc=1
    return $rc
}
chain_go() {                # NAME: run chain or item NAME
    case $1 in
        lane[1-9]|lane1[0-9]|lane2[0-4]) lane ${1#lane} ;;
        prop_*) local r=${1#prop_}; prop ${r%_*} ${r##*_} ;;
        opt_*) local r=${1#opt_}; opt ${r%_*} ${r##*_} ;;
        noord_*) local r=${1#noord_}; noord ${r%_*} ${r##*_} ;;
        rh_*|rf_*|exc_*) base ${1%%_*} ${1#*_} ;;
        final) chain_final ;;
        *) echo "unknown chain $1"; return 1 ;;
    esac
}
LN=$(echo $(for i in $(seq 1 $LANES); do echo lane$i; done))
echo "chains $LN start $(utc); NOORD_MODE=$MODE; queue ($(echo $QUEUE | wc -w) items) $QUEUE"
if [ -n "$DRYRUN" ]; then
    echo "DRYRUN: the queue in priority order (each item is claimed by the first free lane)"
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
gate=$(grep -h '^RAND-[HF]: ' $L/fin_ratio.log 2>/dev/null | sed 's/^\(RAND-[HF]\): .*r_S median \([0-9.]*\),.*$/\1 median r_S \2/' | tr '\n' ';' | sed 's/;$//; s/;/, /g')
if [ -n "$bad" ]; then bad="NOT CLEAN: $bad"; else bad="every chain exit 0"; fi
echo "P1M ended $(utc): $bad${skip:+; skipped: $skip}${left:+; never claimed: $left}; info steps with exit != 0: ${infobad:-none}; NOORD_MODE=$MODE; rows PROP M $(cnt $PX)/48 (new $(cnt $R/x5_WGT_M_s8286.jsonl)/40, ends $(ends $PE)), OPT M $(cnt $OX)/48 (ends $(ends $OE)), NOORD M $(cnt $NX)/48 (ends $(ends $NE); $([ $MODE = reuse ] && echo 'v1 copies, equivalence verified at v2' || echo 'v2, rerun')), baseline days $(cat $R/x5_RAND-H1_*_s81.jsonl $R/x5_RAND-F1_*_s81.jsonl $R/x5_EXC1_*_s81.jsonl 2>/dev/null | grep -c .)/9; of_check: PROP '$(verdict fin_ofc_prop)', OPT '$(verdict fin_ofc_opt)', baselines '$(verdict fin_ofc_base)'$([ $MODE = rerun ] && echo ", NOORD '$(verdict fin_ofc_noord)'"); spend gate (reported, not gated): ${gate:-not run} ($(grep -h '^BASELINE CHECK' $L/fin_ratio.log 2>/dev/null || echo 'no verdict')); readout $R/READ_P1M.md ($([ -s $R/READ_P1M.md ] && echo written || echo 'not written')); md5 of $(cnt $R/md5_P1M.txt) outputs in $R/md5_P1M.txt; copies-ready list $R/COPY_P1M.txt ($(cnt $R/COPY_P1M.txt) files)"
