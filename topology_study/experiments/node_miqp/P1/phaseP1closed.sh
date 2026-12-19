#!/bin/bash
# P1, the closed-loop first batch (EXPERIMENTS.md, "Decisions on the consolidated plan and phase P0": D20 "Reuse after
# the correction", D14, D1, D3, D4, D10, D23; the P0 registration "Registration of P0's tools and labelled baselines";
# PAPER_PLAN_2026-12-18.md section 5, rows N4 and N7 and P1.2's OPT M days; INVENTORY.md rows P1.2 and P1.4):
#   P1.2  WG's 48 M cases (M1, M2s, M2p, M0; seeds 81-86, 2 draws) given their proposed 5 + 1 day again in the corrected
#         battery world, and OPT's (arm W2) 48 M cases beside them in the same batch for D1's 5 + 1 judgement; the A
#         halves' days (A1, A2s2, A2p, N0) stay valid (D20) and are not rerun, but their DUAL ends, made before P0
#         without --whole-tree and --audit (no certificate source, no full false-certificate check of a reused tree, no
#         solve log: preflight rows --end refuses them), are made again from the same day rows with the P1 DUAL, so
#         that every one of the 96 ends of each arm is a P1 DUAL (the P0 registration, "DUAL (D2, D4)"; D23);
#   N4    NOORD 5 + 1 (cap_day 0 on copies of WG's starts) on all 96 development cases (E3's C3b);
#   N7    the 14 EDP own-load cases and the 2 FIEEE cases through edp_wg.py's P1.4 chain (P1.4).
# Every reported 5 + 1 result is the DUAL day end (D3): leader_fixed --dual --arms D --loop-arm WG (OPT: W2, its own
# loop, as its earlier ends) --certs --whole-tree --audit. Code $P1_COMMIT (branch exp/p1_20261218 = exp/p0m_20261218
# a8d61a5 + the Flynn merge + P1.1's passive_tol + arm_compare's Solver table; no closed-loop tool differs from a8d61a5:
# the gate checks it against the smoke's commit) in ~/Topo_P1 (P1C_TOPO; the checkout phaseP1passive.sh PART=tune
# makes and this script shares), read only. Development seeds 81-86
# only (EDP: seed 81); no seed above 92 and no EDP hold-out feeder is built or read (edp_wg.py's and preflight.py's
# refusals stay on); nothing is adopted, frozen or tagged. The user (2026-12-18): complete P0, validate the pipeline,
# then proceed directly to P1 with no further approval. Not here: P1.1 (passive), P1.3 (RAND, EXC), P1.5 (transfer),
# the builders on probed data (builder_tol --probed waits for D21's fixed tolerances), the P1 readout.
#
# GATE (before any chain; one gate for both P1 scripts: the block "GATE CODE" below is textually identical in this
# script and in phaseP1passive.sh, and so are its messages): the P0 server smoke P0S-2 (~/runs/P0S/smoke2,
# phaseP0smoke.sh md5 4f772733) has ended clean: the last line of ~/runs/P0S/smoke2/phaseP0smoke.log starts "P0S-2 smoke
# ended " and holds "every chain exit 0", AND (held otherwise: refused, for a person to decide) its info list names
# neither ratio_gate (D6's spend gate: "the procedure is revised and registered again before any P1 row") nor
# dualp_vs_p0s1 (the check that DUAL's --whole-tree --audit leave the D trees of P0S-1's days unchanged), and its D6
# field reads "BASELINE CHECK PASSED"; AND the smoke ran what P1 runs: its 16 default chains and its final chain each
# ended "exit 0", and its commit (chain_preflight.log's start line) differs from P1_COMMIT in ptid, the diagnostics, the
# standalone and P1tune only by the P1 branch's additions (Flynn, passive_tol, passive_baselines' params, their tests and
# golden file, diagnostics/arm_compare.py (a readout tool closed never runs: review F2's Solver table), *.md). Checked
# at the start, before anything is written (no such log, or a smoke ended NOT CLEAN or held: refused at once, nothing
# runs), then after the preflight: while the smoke runs (a log without its end line), polled every 10 min for at most
# 8 h (then refused). P1C_GATE_LOG (only ~/runs/P0S/smoke<N>/phaseP0smoke.log): the gate's log if P0S-2 is relaunched
# under another name.
# P1_D6_ACK=<the smoke's end time> (2026-12-19: P1_D6_ACK=2026-12-19T00:06:01Z): P0S-2 ended every chain exit 0, but
# D6's spend gate failed (RAND-F's median r_S 0.927 < 0.95; RAND-H 0.960, EXC 1.000). Acknowledged by EXPERIMENTS.md,
# "P1 first batch", D6 amendment: D6 binds P1.3's RAND and EXC rows, which wait for a revised registered procedure;
# neither P1 script runs a RAND or EXC row, so with this setting the gate passes (logged); a dualp failure still holds.
#
# Inputs (read only, never written; md5 checked): ~/runs/WGS/starts_WG_s8186.jsonl (WG's 96 5 + 0 starts, PART=full at
# ea6c5b7a, md5 56dc5a42; read in place), ~/runs/W/starts_OPT_s81.jsonl (16, 81908429, md5 326cba0f) and
# ~/runs/W/starts_OPT_s8286.jsonl (80, md5 1e3c46cb), OPT's starts, concatenated into the run dir as
# starts_OPT_s8186.jsonl (96 rows, md5 ad589aff); the reused day rows and their pre-P0 DUAL ends (the A halves'
# re-ends read the rows and compare their D trees with the old ends): ~/runs/WGS/x5_WG_s8186.jsonl (96, md5 4ecd3163),
# ~/runs/WGS/end_WG_s8186.json (md5 60532042), ~/runs/W/x5_OPT_s81.jsonl (16, md5 606e8286), x5_OPT_s8286.jsonl (80,
# md5 0f627417), end_OPT_s81.json (md5 5526c41f), end_OPT_s8286.json (md5 292a0fdb); the gate's log and the smoke's
# chain logs. Outputs: only new files under the run dir
# ~/runs/P1/closed (P1C_DIR: ~/runs/P1/closed<N> for another try). Never writes in another ~/runs or ~/Topo* directory,
# with one exception: SETUP=1 (below) runs git fetch and git worktree add in ~/Topo, which writes ~/Topo/.git (the
# fetched branch, the new worktree's metadata; no file of ~/Topo's own checkout). The W queues' lock ~/runs/W/.slot.lock
# is opened read only; without it (missing or unreadable) the script refuses to start, before anything is written (no
# lock of its own: P0S-2 and both P1 scripts share one box gate). SCHEDTEST=1 writes only in a new mktemp directory.
#
# Checkout (made once, by phaseP1passive.sh PART=tune's SETUP=1; this script shares it, read only): P1C_TOPO, default
# ~/Topo_P1 (or ~/Topo_P1C<N>, N one or two digits: a code-fix retry, below); SETUP=1 here makes it if it does not
# exist, and never touches it if it does:
#   git -C ~/Topo fetch -q origin exp/p1_20261218 && git -C ~/Topo worktree add --detach ~/Topo_P1 $P1_COMMIT
#   ln -s ~/Topo/data ~/Topo_P1/data; ln -s ~/Topo/outputs ~/Topo_P1/outputs
#   mkdir -p ~/Topo_P1/data_external/pvgis_oviedo_2019; cp ~/Topo/data_external/pvgis_oviedo_2019/*.csv there
#   cd ~/Topo_P1/topology_study/standalone && python setup_data.py
# Scheduler test, once on the server before the launch (as P0S-2's; DRYRUN returns before a step takes its slots):
#   SCHEDTEST=1 bash phaseP1closed.sh (about 5 min; a new mktemp directory and a lock of its own: three 1-slot steps of
#   90 s at SLOTS=2, HOLD=5; it ends "SCHEDULER TEST PASSED", exit 0, or "SCHEDULER TEST FAILED", exit 1).
# Launch, in a clean shell: the line first unsets every variable this script or phaseP1passive.sh reads (CHAINS, SLOTS,
# SETUP, DRYRUN, SCHEDTEST, PART, P1A_COMMIT, P0S2_LOG, P1P_*, P1C_*), so no setting left from the other script's launch
# leaks in; an option goes on the line itself, after the unset. ORDER: phaseP1passive.sh PART=tune first, with SETUP=1
# (it makes ~/Topo_P1); this line only after tune's log ~/runs/P1/passive/tune/phaseP1passive.log shows its line
# "start ... P1 passive tune, commit ..." (the checkout is ready then), and without SETUP. RD = the run dir; an existing
# RD is refused before anything is written, so an earlier try's log and script copy are never truncated or overwritten:
#   unset CHAINS SLOTS SETUP DRYRUN SCHEDTEST PART P1A_COMMIT P0S2_LOG ${!P1P_*} ${!P1C_*}; RD=~/runs/P1/closed; \
#   if [ -e $RD ]; then echo "$RD exists: set RD=~/runs/P1/closed<N>"; else mkdir -p $RD && cp phaseP1closed.sh $RD/ \
#   && cd ~ && P1C_DIR=$RD P1_COMMIT=<head of exp/p1_20261218, pushed> \
#   nohup bash $RD/phaseP1closed.sh > $RD/phaseP1closed.log 2>&1 & fi
#   (DRYRUN=1 prints every step and writes nothing; SLOTS=N: our processes at most, default 40, at least 16;
#   CHAINS="...": a subset, in launch order;
#   P1C_NOORD_LIVE=edp: noord_check --live only in the EDP NOORD block (P1.4's documented chain), the 96 main NOORD
#   days get the rebuilt check alone (one process per case; about 70 job-h less; default all: --live everywhere);
#   ABORT (no resume): touch $RD/.stop_p1c, each chain stops before its next step that takes slots, a running step
#   finishes, the final chain still runs; a stopped or failed chain is rerun only in a new run dir closed<N> with
#   CHAINS naming it, whose final chain skips every merge of a family not wholly in its CHAINS: such a family's
#   merged file is then made by hand from the md5-listed group files of both run dirs)
# RETRY: without a code change (a stopped or failed chain, a lost box), the launch line with a new run dir
#   RD=~/runs/P1/closed<N> and CHAINS naming the chains reuses ~/Topo_P1 at the same P1_COMMIT. After a CODE fix: a new
#   commit, a new checkout and a new script version (a checkout another run reads is never moved, and closed<N> never
#   reuses ~/Topo_P1 for it): the new script copied into the new run dir closed<N> by the launch line, and on the line,
#   after the unset, P1C_TOPO=~/Topo_P1C<N> SETUP=1 (it makes that checkout at the new P1_COMMIT as above) and the new
#   P1_COMMIT; the gate then checks the new commit against the smoke's (code beyond the P1 additions: refused).
#
# 0. PREFLIGHT (nothing else starts unless it passes; then the gate): the checkout (commit, clean, the data links,
#    standalone data), Gurobi 13.0.0, the inputs by md5, OPT's starts concatenated (md5), the strict P0 test list as
#    P0S-2 runs it (PTID_PENALTY=p2, PTID_P0_STRICT=1: every test passes, nothing skipped, failed or deselected); the
#    whole ptid/tests suite with P0S-2's three p2-environment deselects (info: logged, not a gate); preflight.py
#    settings for every step kind the chains run: x + 0 (EDP, 8 days, WG and SB), the EDP starts, the EDP proposed and
#    NOORD days and the EDP end, the proposed day from WG's starts (with --world-cases) and from OPT's (start arm W2),
#    the NOORD day, and the end for each; preflight.py rows on the 96 WG starts and the 96 OPT starts (start arm W2)
#    and, when a pa_ chain of the arm runs, on its 48 reused A days (worlds menus, no --commit).
# Then the chains, side by side; each step takes its processes as slots (one process per case: a step's workers equal
# its cases): ours at most SLOTS = 40 at a time, and the box's busy python processes + the step's at most 62
# (phaseWGS.sh's gate, checked under the W queues' lock ~/runs/W/.slot.lock, opened read only; without it the script
# refuses to start). A step "must" stops its chain on failure; "info" is logged and the chain goes on. Each step on
# probing-day data runs with PTID_ETA_HOURS=120 (D10) and has preflight.py around it (settings before, rows after; the
# EDP steps through edp_wg.py, which runs the settings preflight itself). Job-h from WG's and OPT's PART=full chains (ea6c5b7, 8190842:
# day, DUAL and starts minutes per case) and P0S-1/P0S-2; UNVERIFIED for the corrected world, NOORD and the EDP cases.
#   pm_WG_<L>, pm_OPT_<L>  (P1.2; L = M1, M2s, M2p, M0; 12 cases each: 8 chains) the settings preflight (day, the
#          start arm WG / W2), the proposed day (day_replay on the starts with FEEDER dev_<L>_, D3, --arm VAL0, eta 120;
#          the M rows move from the starts' world "menus" to "battery", checked in the log), participants_check, rows
#          (proposed, worlds battery), settings (end), DUAL (--loop-arm WG / W2 --certs --whole-tree --audit), rows
#          --end, settings, wrong_cert_check. Per arm about 61 job-h (days M2p 19, M2s 12, M0 6, M1 5; DUAL about 16,
#          whole-tree certificates and the audit included; wrong 1.5); both arms about 122; wall about 3.5 h (M2p).
#   pa_WG_<L>, pa_OPT_<L>  (P1.2, the A halves' ends; L = A1, A2s2, A2p, N0; 12 cases each: 8 chains) the 12 reused day
#          rows of L copied line for line from WG's / OPT's x5 rows into the run dir, rows (proposed, worlds menus: the
#          old kind of the reused A days, D20; no --commit: they were made at ea6c5b7 / 8190842), settings (end), DUAL
#          (--loop-arm WG / W2 --certs --whole-tree --audit), rows --end, and (info) the D trees against the old end's
#          (run-to-run variability, D23). No day and no wrong_cert_check: the day rows are reused as they are (their
#          checks ran in R0), and D4's full false-certificate count is in each DUAL record. About 16 job-h per arm (the
#          old ends' 13.5 and 14.1 h plus the whole-tree certificates); wall under 1 h (A2p).
#   n_<L>  (N4; L = A1, A2s2, A2p, N0, M1, M2s, M2p, M0; 12 cases each: 8 chains) noord_starts.py (cap_day 0) on WG's
#          starts with --feeders dev_<L>_, rows (start, noord), settings (day, noord), the NOORD day, rows (noord),
#          participants --no-orders, noord_check --live (one process per case; each also makes the rebuilt check, so no
#          separate one; P1C_NOORD_LIVE=edp: the rebuilt check alone, one process per case), settings (end), DUAL
#          (--loop-arm WG --certs --whole-tree --audit), rows --end (noord), settings, wrong_cert_check (P0S-2's noord
#          chain on 12 cases). About 175 job-h (days 64-79, --live 64-79: it runs the day's hourly loop again, DUAL
#          about 33, the rest 3); wall about 5 h (M2p: day, live, DUAL).
#   edp    the 16 EDP cases built and checked against E15's records (edp_wg.py cases --data), one hold-out refusal;
#          its marker starts every e_* and en_* chain (about 0.2 job-h).
#   e_d8, e_d6, e_d5  (N7, x + 0) WG and SB-P2 (the builders in SB's rows) at 8 + 0 and 6 + 0, SB-P2 at 5 + 0 beside the
#          starts, 16 cases each (main_cases run through the wrapper, --workers 16), rows (x0) and wrong_cert_check
#          (x0); about 6, 7.5 and 1.5 job-h (+1 for the three checks).
#   e_G<k> (N7, the proposed 5 + 1; k = 1-4: G1 F397,F34; G2 F95,F83; G3 F36,F100; G4 F101,FIEEE; 4 cases each)
#          edp_wg.py's P1.4 chain: the WG 5 + 0 starts (eta 120), rows (start), the D3 day with --arm VAL0, rows
#          (proposed), participants, DUAL (--whole-tree --audit), dual-check, rows --end, wrong (the wrapper's
#          settings step end). About 7 job-h each (starts 2, day 3.3, DUAL 1.4, wrong 0.2); 28 in all.
#   en_G<k> (N7, the NOORD block; waits for e_G<k>'s starts) the NOORD copies, rows (start, noord), the NOORD day,
#          rows (noord), participants --no-orders, noord_check --live (one process per case; the rebuilt check inside
#          it), DUAL, dual-check, rows --end (noord), wrong. About 8 job-h each (day 3, live 3, DUAL 1.4); 31 in all.
# Every wrong_cert_check step also fails when a row was skipped (its "skipped:" lines: a row that raised, e.g. a lost
# worker, is never counted as checked, D4). About 405 job-h in all (P1.2 122 + 32, N4 175, N7 77): at SLOTS=40 about
# 10 h if the slots stay full, 11-13 h with the tails and the slot gate; critical paths about 5 h (n_M2p), 3.5 h
# (pm_*_M2p), 3 h (e_G1 + en_G1). UNVERIFIED as above.
# FINAL (0 slots; every step runs; a failed "must" makes chain final exit 1): the group files merged into one file per
#    arm and kind (each case once, sorted by name; the merged file never overwrites) with the rows preflight on each
#    merged file (--end and the loop arm; EDP through the wrapper, dual-check of the merged ends):
#      x5_WG_M_s8186.jsonl + end_WG_M_s8186.json (48), x5_OPT_M_s8186.jsonl + end_OPT_M_s8186.json (48),
#      x5_WG_A_s8186.jsonl + end_WG_A_s8186.json (48), x5_OPT_A_s8186.jsonl + end_OPT_A_s8186.json (48: the reused A
#      rows' copies and their P1 ends), and per arm the 96 ends end_WG_P1_s8186.json, end_OPT_P1_s8186.json and the 96
#      day rows x5_WG_P1_s8186.jsonl, x5_OPT_P1_s8186.jsonl (the A and M rows, one row per case, a case twice refused,
#      md5 listed; P1.3's PLAN is the WG file) with the rows preflight on them (--expect 96, worlds battery:48,menus:48,
#      no --commit);
#      starts_WGnoord_s8186.jsonl + x5_WGnoord_s8186.jsonl + end_WGnoord_s8186.json (96),
#      edp_starts_WG_s81.jsonl + edp_x5_WG_s81.jsonl + edp_end_WG_s81.json (16), edp_starts_WGnoord_s81.jsonl +
#      edp_x5_WGnoord_s81.jsonl + edp_end_WGnoord_s81.json (16); the x + 0 files edp_d8_s81.jsonl, edp_d6_s81.jsonl,
#      edp_d5_SB_s81.jsonl as made;
#    SUMMARY_P1closed.md (info): per chain its exit, steps ended and those with exit != 0, rows per output file, DUAL
#      records with check (a) and node MIQPs proved / stopped, the wrong-certificate logs' headers, their certified
#      false lines and skipped rows (counts and exits only; no accuracy: the P1 readout is a separate task);
#    md5_P1closed.txt: md5 of every file in the run dir (but the growing phaseP1closed.log, chain_final.log,
#      logs/fin_md5.log and logs/fin_copy.log, the dotfiles and the list files); COPY_P1closed.txt: the copies-ready
#      list with md5 (the new merged and x + 0 rows and ends: not the A rows' copies nor the 96-row and 96-end files,
#      which are merges of copied files; the summary, md5_P1closed.txt, the script copy, the chain logs and every step
#      log but the two growing ones: the NOORD gate's, participants', rows / --end preflights', DUAL's and wrong's evidence).
# Logs: chain_<name>.log (ends "exit 0" / "exit 1" / "stopped"), logs/<step>.log, chain_preflight.log (preflight and
# gate), phaseP1closed.log (its last line: "P1 closed ended <UTC>: every chain exit 0" or "NOT CLEAN: <chains>", the
# info steps with exit != 0, the merged row and end counts, the md5 and copy lists).
HOMEDIR=${P1C_HOME:-/home/ubuntu}       # (P1C_HOME: a local DRYRUN test only)
TOPO=${P1C_TOPO:-$HOMEDIR/Topo_P1}      # (P1C_TOPO=~/Topo_P1C<N>: a code-fix retry's new checkout, made by SETUP=1)
TS=$TOPO/topology_study
P1R=$HOMEDIR/runs/P1
R=${P1C_DIR:-$P1R/closed}
SLOTS=${SLOTS:-40}; BOX=62; HOLD=90; MAXN=16    # MAXN: the largest step's processes (EDP x + 0, 16 cases)
GATE_POLL=${P1C_GATE_POLL:-600}; GATE_MAX=${P1C_GATE_MAX:-28800}    # the gate: every 10 min, at most 8 h (overrides:
#                                                                     local tests only)
P0S2_LOG=${P1C_GATE_LOG:-$HOMEDIR/runs/P0S/smoke2/phaseP0smoke.log}   # P1C_GATE_LOG: only if P0S-2 is relaunched in
#                                                                     ~/runs/P0S/smoke<N> (the same script and line)
STOPF=$R/.stop_p1c; GATE_EXTRA=         # (the gate code: the stop file; closed's commit adds no tuning file)
GATE=$HOMEDIR/runs/W/.slot.lock         # the box gate: the W queues' lock (opened read only; no lock of our own)
D=experiments/node_miqp/diagnostics
D3=START_CLIMB=0,SWITCH_CLIMB=0
ETA=120                                 # PTID_ETA_HOURS of every step on 5 + 1 data (24 x 5 passive days, D10)
SEEDS=81,82,83,84,85,86
S96=$HOMEDIR/runs/WGS/starts_WG_s8186.jsonl
O81=$HOMEDIR/runs/W/starts_OPT_s81.jsonl; O86=$HOMEDIR/runs/W/starts_OPT_s8286.jsonl
OST=$R/starts_OPT_s8186.jsonl           # OPT's 96 starts (O81 + O86), the copy the OPT chains read
XWG=$HOMEDIR/runs/WGS/x5_WG_s8186.jsonl; EWG=$HOMEDIR/runs/WGS/end_WG_s8186.json   # the reused A days and their old
XO81=$HOMEDIR/runs/W/x5_OPT_s81.jsonl; XO86=$HOMEDIR/runs/W/x5_OPT_s8286.jsonl     # ends (pre-P0 DUAL; compared only)
EO81=$HOMEDIR/runs/W/end_OPT_s81.json; EO86=$HOMEDIR/runs/W/end_OPT_s8286.json
NOORD_LIVE=${P1C_NOORD_LIVE:-all}       # all: noord_check --live in every NOORD chain; edp: only in en_G*
LAYM="M1 M2s M2p M0"; LAYA="A1 A2s2 A2p N0"; LAYALL="A1 A2s2 A2p N0 M1 M2s M2p M0"
declare -A NMET=([A1]=52 [M1]=52 [A2s2]=68 [M2s]=68 [A2p]=74 [M2p]=74 [N0]=55 [M0]=55)
EDP=F397,F34,F95,F83,F36,F100,F101,FIEEE
declare -A EG=([G1]=F397,F34 [G2]=F95,F83 [G3]=F36,F100 [G4]=F101,FIEEE)
declare -A ENM=([F397]=68 [F34]=78 [F95]=74 [F83]=51 [F36]=52 [F100]=49 [F101]=50 [FIEEE]=55)
B="--limits mid --budget 12,2000,30000,20000"
L=$R/logs
utc() { date -u +%FT%TZ; }
names() { local s d; for s in ${SEEDS//,/ }; do for d in 0 1; do echo -n "main_edp_dev_${1}_${d}_n${NMET[$1]}_s$s "; done; done; }
enames() { local x d; for x in ${1//,/ }; do for d in 0 1; do echo -n "main_edp_feeder_${x}_${d}_n${ENM[$x]}_s81 "; done; done; }

# ------------------------------------------------------------------ helpers (as phaseP0smoke.sh; checks inside steps)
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
        [ -e $R/.stop_p1c ] && return 2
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
    echo "+ [$name] ($mode, $n slots) $c"
    [ -n "$chk" ] && echo "  check: $chk"
    [ -n "$DRYRUN" ] && return 0
    if [ "$n" -gt 0 ]; then take "$n" || { echo "stopped before $name $(utc) (.stop_p1c)"; return 2; }; fi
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
waitmark() {                # OK BAD: wait until marker OK or BAD exists (BAD: return 1; .stop_p1c: return 2)
    [ -n "$DRYRUN" ] && return 0
    until [ -e "$R/.$1" ] || [ -e "$R/.$2" ]; do [ -e $R/.stop_p1c ] && return 2; sleep 60; done
    [ -e "$R/.$1" ] || { echo "$(utc) marker .$2: the step this chain needs failed in another chain"; return 1; }
}
chain_body() {
    local rc
    echo "start $(utc) chain $1, commit $C"
    chain_go $1; rc=$?
    case $rc in 0) echo "exit 0 $(utc)" ;; 2) echo "stopped $(utc) (.stop_p1c)" ;; *) echo "exit 1 $(utc)" ;; esac
}
run_chain() {               # NAME: the chain with its log chain_NAME.log (DRYRUN: printed)
    if [ -n "$DRYRUN" ]; then chain_body $1; else chain_body $1 > $R/chain_$1.log 2>&1; fi
}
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
[ -n "$P1C_LIB" ] && return 0 2>/dev/null          # (tests of the helpers source the file up to here)

# ------------------------------------------------------------------ SCHEDTEST=1: the slot scheduler for real (header)
if [ -n "$SCHEDTEST" ]; then
    [ -z "$DRYRUN" ] || { echo "SCHEDTEST runs the scheduler for real: not with DRYRUN"; exit 1; }
    R=$(mktemp -d "${TMPDIR:-/tmp}/p1c_sched.XXXXXX") || exit 1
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

# ------------------------------------------------------------------ arguments, checkout and environment
case "$R" in $P1R/closed|$P1R/closed[0-9]*) ;; *) echo "P1C_DIR must be $P1R/closed or $P1R/closed<N>"; exit 1 ;; esac
[ -n "$P1_COMMIT" ] || { echo "give P1_COMMIT (the head of exp/p1_20261218, pushed)"; exit 1; }
case "$P0S2_LOG" in $HOMEDIR/runs/P0S/smoke[0-9]*/phaseP0smoke.log) ;; *) echo "P1C_GATE_LOG must be $HOMEDIR/runs/P0S/smoke<N>/phaseP0smoke.log"; exit 1 ;; esac
case "$TOPO" in $HOMEDIR/Topo_P1|$HOMEDIR/Topo_P1C[0-9]|$HOMEDIR/Topo_P1C[0-9][0-9]) ;; *) echo "P1C_TOPO must be $HOMEDIR/Topo_P1 or $HOMEDIR/Topo_P1C<N> (N one or two digits: a code-fix retry's new checkout)"; exit 1 ;; esac
[ "$SLOTS" -ge $MAXN ] 2>/dev/null || { echo "SLOTS=$SLOTS: give at least $MAXN (the largest step's processes)"; exit 1; }
ALL="edp e_d8 e_d6 e_d5 $(for g in G1 G2 G3 G4; do echo -n "e_$g en_$g "; done)$(for a in WG OPT; do for x in $LAYM; do echo -n "pm_${a}_$x "; done; for x in $LAYA; do echo -n "pa_${a}_$x "; done; done)$(for x in $LAYALL; do echo -n "n_$x "; done)"
CHAINS=${CHAINS:-edp e_G1 e_G2 e_G3 e_G4 pm_WG_M2p pm_OPT_M2p n_M2p n_A2p pm_WG_M2s pm_OPT_M2s n_M2s n_A2s2 en_G1 en_G2 en_G3 en_G4 e_d8 e_d6 e_d5 pm_WG_M0 pm_OPT_M0 pm_WG_M1 pm_OPT_M1 n_M0 n_M1 n_N0 n_A1
 pa_WG_A2p pa_OPT_A2p pa_WG_A2s2 pa_OPT_A2s2 pa_WG_N0 pa_OPT_N0 pa_WG_A1 pa_OPT_A1}
CHAINS=$(echo $CHAINS)                  # one space between names (the " $CHAINS " tests below)
case "$NOORD_LIVE" in all|edp) ;; *) echo "P1C_NOORD_LIVE=$NOORD_LIVE: give all or edp"; exit 1 ;; esac
for c in $CHAINS; do
    case " $ALL " in *" $c "*) ;; *) echo "unknown chain $c (the chains: $ALL)"; exit 1 ;; esac
    case $c in e_*|en_*) case " $CHAINS " in *" edp "*) ;; *) echo "chain $c waits for chain edp's case check: give edp in CHAINS"; exit 1 ;; esac ;; esac
    case $c in en_G*) case " $CHAINS " in *" e_${c#en_} "*) ;; *) echo "chain $c waits for chain e_${c#en_}'s starts: give it in CHAINS"; exit 1 ;; esac ;; esac
done
[ -z "$(echo $CHAINS | tr ' ' '\n' | sort | uniq -d)" ] || { echo "a chain named twice in CHAINS"; exit 1; }
[ -f "$GATE" ] && [ -r "$GATE" ] || { echo "REFUSED: no readable $GATE (the W queues' lock: the box gate P0S-2 and both P1 scripts share; no lock of our own); nothing runs"; exit 1; }
GSTART=$(gate_start); rc=$?; echo "$GSTART"     # the gate at once (no log, NOT CLEAN or held: refused before anything
[ $rc = 0 ] || exit 1                           # is written, SETUP included); its lines go to chain_preflight.log too
source ~/miniconda3/etc/profile.d/conda.sh; conda activate Topo311
if [ -n "$SETUP" ] && [ -z "$DRYRUN" ] && [ ! -e $TOPO ]; then
    git -C $HOMEDIR/Topo fetch -q origin exp/p1_20261218 \
        && git -C $HOMEDIR/Topo worktree add --detach $TOPO $P1_COMMIT || { echo "SETUP FAILED"; exit 1; }
    ln -s $HOMEDIR/Topo/data $TOPO/data && ln -s $HOMEDIR/Topo/outputs $TOPO/outputs \
        && mkdir -p $TOPO/data_external/pvgis_oviedo_2019 \
        && cp $HOMEDIR/Topo/data_external/pvgis_oviedo_2019/*.csv $TOPO/data_external/pvgis_oviedo_2019/ \
        && (cd $TS/standalone && python setup_data.py) || { echo "SETUP FAILED"; exit 1; }
fi
cd $TS || exit 1
[ ${#P1_COMMIT} -ge 7 ] && case $(git rev-parse HEAD) in $P1_COMMIT*) true ;; *) false ;; esac \
    || { echo "checkout $TS is at $(git rev-parse --short=8 HEAD), not $P1_COMMIT"; exit 1; }
[ -z "$(git status --porcelain --untracked-files=no)" ] || { echo "checkout is dirty"; exit 1; }
C=$(git rev-parse HEAD)
export OMP_NUM_THREADS=1 MKL_NUM_THREADS=1 OPENBLAS_NUM_THREADS=1 PYTHONIOENCODING=utf-8 PYTHONPATH=$TS PTID_PENALTY=p2
unset PTID_ETA_HOURS PTID_BUILDER_TOL PTID_P0_PREFLIGHT PTID_P0_STRICT
if [ -z "$DRYRUN" ]; then
    if [ -d $R ] && [ -n "$(ls -A $R | grep -v '^phaseP1closed\.\(sh\|log\)$')" ]; then
        echo "$R holds files of an earlier try: give P1C_DIR=$P1R/closed<N>"; exit 1
    fi
    mkdir -p $R $L; echo 0 > $R/.used
    PLOG=$R/chain_preflight.log
    echo "$GSTART" >> $PLOG
else
    PLOG=/dev/null
fi

# ------------------------------------------------------------------ command builders
pset() {                    # STEP KIND START_ARM INPUT...: preflight.py settings before a step on probing-day data
    local st=$1 k=$2 a=$3; shift 3
    echo "PTID_ETA_HOURS=$ETA python -B $D/preflight.py settings --step $st --passive-days 5 --seeds $SEEDS --kind $k --start-arm $a$([ $st = day ] && echo " --overrides $D3") --input $* --commit $C"
}
psetok() { echo "has $L/$1.log 'PREFLIGHT PASSED settings step=$2 passive_days=5 penalty=p2 eta_hours=$ETA world=battery v1 kind=$3 arms=- commit=$C'"; }
prows() {                   # ROWS N KIND START_ARM [--end END --loop-arm A]: preflight.py rows after a probing-day step
    local f=$1 n=$2 k=$3 a=$4; shift 4
    echo "python -B $D/preflight.py rows $f --step day --passive-days 5 --expect $n --kind $k --start-arm $a --day-arm VAL0 --commit $C${*:+ $*}"
}
prowsok() {                 # STEPNAME ROWS N KIND [END LOOP]: its PASSED line (day rows: every world "battery")
    echo "has $L/$1.log 'PREFLIGHT PASSED rows ${2##*/} step=day passive_days=5 n=$3 kind=$4 worlds=battery:$3${5:+ end=${5##*/} loop=$6}'"
}
dayc() { echo "PTID_ETA_HOURS=$ETA python -B $D/day_replay.py $*"; }
partc() { echo "python -B $D/participants_check.py $1 --expect $2${3:+ $3}"; }
dualc() { echo "PTID_ETA_HOURS=$ETA python -B $D/leader_fixed.py $1 $2 --dual --arms D --loop-arm $3 --certs --whole-tree --audit --workers $4"; }
wrongc() { echo "PTID_ETA_HOURS=$ETA python -B $D/wrong_cert_check.py $1 --workers $2"; }
W="python -B $D/edp_wg.py --commit $C"
WR="$W run preflight.py rows"           # the rows preflight through the wrapper (its EDP registration)
TESTS="test_p0_integration test_p0_baselines test_p0_e2_arms test_p0_preflight test_p0_dual_short test_edp_wg test_builder_tol
 test_battery_world test_households test_random_probing test_probe_order test_wgs_select_price test_phase_r test_xd_simplify_arms
 test_leader_fixed test_run_safety test_mg_cases test_w_node_price test_attached_questions"
TESTS=$(for t in $TESTS; do echo -n "ptid/tests/$t.py "; done)
P2ENV="topology_study/ptid/tests/test_node_study.py::NodeStudyTest::test_node_price
 topology_study/ptid/tests/test_p2_penalty.py::test_default_penalty_is_the_method
 topology_study/ptid/tests/test_score_bounds.py::ScoreBoundsTest::test_fixed_price_changes_only_penalty"
DESELECT=$(for t in $P2ENV; do echo -n "--deselect $t "; done)

# ------------------------------------------------------------------ 0. preflight
{
echo "start $(utc) P1 closed-loop batch, commit $C, run dir $R, slots $SLOTS (box $BOX), gate lock ${GATE:-none}"
echo "chains $CHAINS"
pre() { step "$@" || { echo "PREFLIGHT FAILED: $1 $(utc)"; echo "exit 1 $(utc)"; exit 1; }; }
pre g_env 0 must "python -c 'import sys, gurobipy; print(sys.prefix, gurobipy.gurobi.version())'; ls -d ../data/nonsynthetic_eu_lv_20261123/extracted/Sim_files_190128_OK_V0/RunDss ../data/ieee_eu_lv_20261206 ../outputs/topology_study/edp_profiles.npz ../data_external/pvgis_oviedo_2019/south.csv standalone/data/edp_profiles.npz" \
    "has $L/g_env.log '(13, 0, 0)' && has $L/g_env.log Topo311 && hasnt $L/g_env.log 'No such file'"
pre g_inputs 0 must "md5sum $S96 $O81 $O86 $XWG $EWG $XO81 $XO86 $EO81 $EO86" \
    "md5is $S96 56dc5a42aefbcff3202130ae0b78c7af && nrows $S96 96 && md5is $O81 326cba0fbc966057960ee9b688e3095c && nrows $O81 16 && md5is $O86 1e3c46cb7d1c658bc7b778b3cf7384ae && nrows $O86 80 && md5is $XWG 4ecd3163ee2743d749583f9b02a4530f && nrows $XWG 96 && md5is $EWG 60532042e4bf527b28cb8e210f15e0b4 && md5is $XO81 606e8286b3353cd24daee6db6150e632 && nrows $XO81 16 && md5is $XO86 0f62741725c141b55de25f060fa07332 && nrows $XO86 80 && md5is $EO81 5526c41f0436106e1083415d5fe0172b && md5is $EO86 292a0fdbeebc1aef9fc748340708573a"
pre g_opt_starts 0 must "cat $O81 $O86 > $OST" "md5is $OST ad589affe7ac371bd3f791be129f6a41 && nrows $OST 96" "$OST"
pre g_tests 0 must "PTID_P0_STRICT=1 python -B -m pytest -q -p no:cacheprovider -rs $TESTS" \
    "tail -n 1 $L/g_tests.log | grep -Eq '^[0-9]+ passed' && ! tail -n 1 $L/g_tests.log | grep -Eq 'skipped|failed|error|deselected'"
step g_suite 0 info "python -B -m pytest -q -p no:cacheprovider -rs ptid/tests $DESELECT" \
    "tail -n 1 $L/g_suite.log | grep -Eq '^[0-9]+ passed.* 3 deselected' && ! tail -n 1 $L/g_suite.log | grep -Eq 'failed|error'"
pre g_set_x0 0 must "python -B $D/preflight.py settings --step x0 --passive-days 8 --seeds 81 --arms WG,SB --layouts $EDP --commit $C" \
    "has $L/g_set_x0.log 'PREFLIGHT PASSED settings step=x0 passive_days=8 penalty=p2 eta_hours=None world=battery v1 kind=proposed arms=WG,SB commit=$C'"
pre g_set_edp_start 0 must "PTID_ETA_HOURS=$ETA python -B $D/preflight.py settings --step start --passive-days 5 --seeds 81 --layouts $EDP --start-arm WG --commit $C" \
    "has $L/g_set_edp_start.log 'PREFLIGHT PASSED settings step=start passive_days=5 penalty=p2 eta_hours=$ETA world=battery v1 kind=proposed arms=- commit=$C'"
for k in proposed noord; do
    pre g_set_edp_$k 0 must "PTID_ETA_HOURS=$ETA python -B $D/preflight.py settings --step day --passive-days 5 --seeds 81 --layouts $EDP --overrides $D3 --kind $k --start-arm WG --commit $C" \
        "$(psetok g_set_edp_$k day $k)"
done
pre g_set_edp_end 0 must "PTID_ETA_HOURS=$ETA python -B $D/preflight.py settings --step end --passive-days 5 --seeds 81 --layouts $EDP --kind proposed --start-arm WG --commit $C" \
    "$(psetok g_set_edp_end end proposed)"
pre g_set_day_WG 0 must "$(pset day proposed WG $S96) --world-cases" "$(psetok g_set_day_WG day proposed)"
pre g_set_day_OPT 0 must "$(pset day proposed W2 $OST)" "$(psetok g_set_day_OPT day proposed)"
pre g_set_day_noord 0 must "$(pset day noord WG $S96)" "$(psetok g_set_day_noord day noord)"
pre g_set_end_WG 0 must "$(pset end proposed WG $S96)" "$(psetok g_set_end_WG end proposed)"
pre g_set_end_OPT 0 must "$(pset end proposed W2 $OST)" "$(psetok g_set_end_OPT end proposed)"
pre g_set_end_noord 0 must "$(pset end noord WG $S96)" "$(psetok g_set_end_noord end noord)"
pre g_rows_starts_WG 0 must "python -B $D/preflight.py rows $S96 --step start --passive-days 5 --expect 96 --start-arm WG" \
    "has $L/g_rows_starts_WG.log 'PREFLIGHT PASSED rows starts_WG_s8186.jsonl step=start passive_days=5 n=96 kind=proposed worlds=menus:96'"
pre g_rows_starts_OPT 0 must "python -B $D/preflight.py rows $OST --step start --passive-days 5 --expect 96 --start-arm W2" \
    "has $L/g_rows_starts_OPT.log 'PREFLIGHT PASSED rows starts_OPT_s8186.jsonl step=start passive_days=5 n=96 kind=proposed worlds=menus:96'"
for a in WG:W:WG OPT:O:W2; do               # the reused A days the pa_ chains re-end (no --commit: made before P0)
    IFS=: read -r a x sa <<< "$a"
    case " $CHAINS " in *" pa_${a}_"*) ;; *) continue ;; esac
    [ $x = W ] && x="$XWG" || x="$XO81 $XO86"
    pre g_rows_x5A_$a 0 must "python -B $D/preflight.py rows $x --only $(for l in $LAYA; do echo -n "dev_${l}_,"; done | sed 's/,$//') --step day --passive-days 5 --expect 48 --kind proposed --start-arm $sa --day-arm VAL0" \
        "has $L/g_rows_x5A_$a.log 'PREFLIGHT PASSED rows $(for f in $x; do echo -n "${f##*/} "; done)step=day passive_days=5 n=48 kind=proposed worlds=menus:48'"
done
echo "PREFLIGHT PASSED $(utc) commit $C: strict P0 list $(tail -n 1 $L/g_tests.log 2>/dev/null); whole suite (info) $(tail -n 1 $L/g_suite.log 2>/dev/null)"
} 2>&1 | tee -a $PLOG
[ -n "$DRYRUN" ] || grep -q "^PREFLIGHT PASSED" $PLOG || exit 1
if [ -n "$DRYRUN" ]; then
    gate_look
else
    gate_wait 2>&1 | tee -a $PLOG
    grep -q "^GATE PASSED" $PLOG || exit 1
fi

# ------------------------------------------------------------------ the chains
pm() {                      # ARM LAYOUT (P1.2): the proposed 5 + 1 day of LAYOUT's 12 M cases from ARM's starts in the
    local A=$1 x=$2 n=12 st sa g X E    # corrected world (VAL0's day, D3, eta 120), DUAL as the day end
    case $A in WG) st=$S96; sa=WG ;; OPT) st=$OST; sa=W2 ;; *) echo "unknown arm $A"; return 1 ;; esac
    g=pm_${A}_$x; X=$R/x5_${A}_${x}_s8186.jsonl; E=$R/end_${A}_${x}_s8186.json
    step ${g}_pre 0 must "$(pset day proposed $sa $st)" "$(psetok ${g}_pre day proposed)" || return $?
    step ${g}_day $n must "$(dayc $st $X $n 1 dev_${x}_ $D3 --arm VAL0)" \
        "nrows $X $n && has $L/${g}_day.log '$n days to replay' && has $L/${g}_day.log \"world: $n M rows ran in 'menus' and replay in 'battery'\" && hasnt $L/${g}_day.log 'not replayed|abandoned|missing data|Traceback'" \
        "$X" || return $?
    step ${g}_part 0 must "$(partc $X $n)" "has $L/${g}_part.log 'PARTICIPANTS CHECK PASSED'" || return $?
    step ${g}_rows 0 must "$(prows $X $n proposed $sa)" "$(prowsok ${g}_rows $X $n proposed)" || return $?
    step ${g}_dpre 0 must "$(pset end proposed $sa $X)" "$(psetok ${g}_dpre end proposed)" || return $?
    step ${g}_dual $n must "$(dualc $E $X $sa $n)" "has $L/${g}_dual.log 'written $E $n' && hasnt $L/${g}_dual.log Traceback" "$E" || return $?
    step ${g}_end 0 must "$(prows $X $n proposed $sa --end $E --loop-arm $sa)" "$(prowsok ${g}_end $X $n proposed $E $sa)" || return $?
    step ${g}_wpre 0 must "$(pset end proposed $sa $X)" "$(psetok ${g}_wpre end proposed)" || return $?
    step ${g}_wrong $n must "$(wrongc $X $n)" \
        "has $L/${g}_wrong.log '0 Algorithm 1 rows, $n probing rows' && hasnt $L/${g}_wrong.log 'Traceback|^ +skipped: '" || return $?
}
pa() {                      # ARM LAYOUT (P1.2, the A halves' ends): the P1 DUAL on LAYOUT's 12 reused A days of ARM (the
    local A=$1 x=$2 n=12 src old sa g X E   # day rows copied line for line; their pre-P0 ends only compared, info)
    case $A in WG) src=$XWG; old=$EWG; sa=WG ;; OPT) src="$XO81 $XO86"; old="$EO81 $EO86"; sa=W2 ;; *) echo "unknown arm $A"; return 1 ;; esac
    g=pa_${A}_$x; X=$R/x5_${A}_${x}_s8186.jsonl; E=$R/end_${A}_${x}_s8186.json
    step ${g}_copy 0 must "python -B -c \"\$PICK_PY\" $X dev_${x}_ $src" "has $L/${g}_copy.log 'picked $n rows' && nrows $X $n" "$X" || return $?
    step ${g}_rows 0 must "python -B $D/preflight.py rows $X --step day --passive-days 5 --expect $n --kind proposed --start-arm $sa --day-arm VAL0" \
        "has $L/${g}_rows.log 'PREFLIGHT PASSED rows ${X##*/} step=day passive_days=5 n=$n kind=proposed worlds=menus:$n'" || return $?
    step ${g}_dpre 0 must "$(pset end proposed $sa $X)" "$(psetok ${g}_dpre end proposed)" || return $?
    step ${g}_dual $n must "$(dualc $E $X $sa $n)" "has $L/${g}_dual.log 'written $E $n' && hasnt $L/${g}_dual.log Traceback" "$E" || return $?
    step ${g}_end 0 must "python -B $D/preflight.py rows $X --step day --passive-days 5 --expect $n --kind proposed --start-arm $sa --day-arm VAL0 --end $E --loop-arm $sa" \
        "has $L/${g}_end.log 'PREFLIGHT PASSED rows ${X##*/} step=day passive_days=5 n=$n kind=proposed worlds=menus:$n end=${E##*/} loop=$sa'" || return $?
    step ${g}_vsold 0 info "python -B -c \"\$VSOLD_PY\" $E $old" "has $L/${g}_vsold.log 'D trees equal to the old end in $n of $n'"
}
nd() {                      # LAYOUT (N4): NOORD 5 + 1 on LAYOUT's 12 cases from copies of WG's starts (cap_day 0)
    local x=$1 n=12 g=n_$1 S X E world="" lv=live lf=--live   # (the --live process makes the rebuilt check too)
    [ "$NOORD_LIVE" = edp ] && { lv=check; lf=; }          # P1C_NOORD_LIVE=edp: the rebuilt check alone, per case
    S=$R/starts_WGnoord_${x}_s8186.jsonl; X=$R/x5_WGnoord_${x}_s8186.jsonl; E=$R/end_WGnoord_${x}_s8186.json
    case $x in M*) world=" && has $L/${g}_day.log \"world: $n M rows ran in 'menus' and replay in 'battery'\"" ;; esac
    step ${g}_copy 0 must "python -B $D/noord_starts.py $S96 $S --feeders dev_${x}_" \
        "has $L/${g}_copy.log '$n NOORD starts (cap_day 0)' && nrows $S $n" "$S" || return $?
    step ${g}_srows 0 must "python -B $D/preflight.py rows $S --step start --passive-days 5 --expect $n --start-arm WG --kind noord" \
        "has $L/${g}_srows.log 'PREFLIGHT PASSED rows ${S##*/} step=start passive_days=5 n=$n kind=noord worlds=menus:$n'" || return $?
    step ${g}_pre 0 must "$(pset day noord WG $S)" "$(psetok ${g}_pre day noord)" || return $?
    step ${g}_day $n must "$(dayc $S $X $n 1 all $D3 --arm VAL0)" \
        "nrows $X $n && has $L/${g}_day.log '$n days to replay'$world && hasnt $L/${g}_day.log 'not replayed|abandoned|missing data|Traceback'" \
        "$X" || return $?
    step ${g}_rows 0 must "$(prows $X $n noord WG)" "$(prowsok ${g}_rows $X $n noord)" || return $?
    step ${g}_part 0 must "$(partc $X $n --no-orders)" \
        "has $L/${g}_part.log '(NOORD: no order expected)' && has $L/${g}_part.log 'PARTICIPANTS CHECK PASSED'" || return $?
    step ${g}_$lv $n must "for f in $(names $x); do PTID_ETA_HOURS=$ETA python -B $D/noord_check.py $X${lf:+ $lf} --feeders \$f --expect 1 > $L/${g}_${lv}_\$f.log 2>&1 & done; wait; for f in $(names $x); do tail -n 1 $L/${g}_${lv}_\$f.log; done" \
        "for f in $(names $x); do has $L/${g}_${lv}_\$f.log 'NOORD CHECK PASSED' && has $L/${g}_${lv}_\$f.log 'rebuilt_hourly=0.0 ' || exit 1; done" || return $?
    step ${g}_dpre 0 must "$(pset end noord WG $X)" "$(psetok ${g}_dpre end noord)" || return $?
    step ${g}_dual $n must "$(dualc $E $X WG $n)" "has $L/${g}_dual.log 'written $E $n' && hasnt $L/${g}_dual.log Traceback" "$E" || return $?
    step ${g}_end 0 must "$(prows $X $n noord WG --end $E --loop-arm WG)" "$(prowsok ${g}_end $X $n noord $E WG)" || return $?
    step ${g}_wpre 0 must "$(pset end noord WG $X)" "$(psetok ${g}_wpre end noord)" || return $?
    step ${g}_wrong $n must "$(wrongc $X $n)" \
        "has $L/${g}_wrong.log '0 Algorithm 1 rows, $n probing rows' && hasnt $L/${g}_wrong.log 'Traceback|^ +skipped: '" || return $?
}
edp_cases() {               # (N7) the 16 EDP cases against E15's records, one hold-out refusal; the marker of e_*, en_*
    local rc
    step edp_cases 1 must "$W cases --data" "has $L/edp_cases.log 'EDP CASES OK: 16 built, 16 checked against E15'" \
        && step edp_refusal 0 must "refused 'F35 is a reserved hold-out feeder' $W cases --layouts F35"
    rc=$?
    if [ $rc != 0 ]; then mark edp_cases_bad; return $rc; fi
    mark edp_cases_ok
}
edp_x0() {                  # DAYS ARMS FILE (N7): x + 0 on the 16 EDP cases through the wrapper, rows, wrong
    local X=$R/$3 g=e_d$1
    waitmark edp_cases_ok edp_cases_bad || return $?
    step $g 16 must "$W mc run --loads edp --layouts $EDP --per-seed 2 $B --days $1 --seeds 81 --arms $2 --out $X --workers 16" \
        "nrows $X 16 && has $L/$g.log 'PREFLIGHT PASSED settings step=x0 passive_days=$1 penalty=p2 eta_hours=None' && has $L/$g.log 'EDP PREFLIGHT PASSED mc step=x0 X=$1' && hasnt $L/$g.log Traceback" \
        "$X" || return $?
    step ${g}_rows 0 must "$WR $X --step x0 --passive-days $1 --expect 16 --arms $2 --commit $C" \
        "has $L/${g}_rows.log 'PREFLIGHT PASSED rows $3 step=x0 passive_days=$1 n=16'" || return $?
    step ${g}_wrong 16 must "$W wrong $X --workers 16" \
        "has $L/${g}_wrong.log 'EDP PREFLIGHT PASSED wrong step=x0 X=$1' && has $L/${g}_wrong.log '16 Algorithm 1 rows, 0 probing rows' && hasnt $L/${g}_wrong.log 'KeyError|differs from the row|Traceback|^ +skipped: '" || return $?
}
edpg() {                    # G (N7): edp_wg.py's P1.4 chain, the proposed 5 + 1, on group G's 4 cases (2 layouts)
    local G=$1 lays=${EG[$1]} n=4 g=e_$1 S X E rc
    S=$R/edp_starts_WG_${G}_s81.jsonl; X=$R/edp_x5_WG_${G}_s81.jsonl; E=$R/edp_end_WG_${G}_s81.json
    waitmark edp_cases_ok edp_cases_bad || return $?
    step ${g}_starts $n must "PTID_ETA_HOURS=$ETA $W day starts cases:dev:$lays:81:2:WG $S $n 1 all --days 6" \
        "nrows $S $n && has $L/${g}_starts.log 'EDP PREFLIGHT PASSED day step=start X=5 eta_hours=$ETA' && has $L/${g}_starts.log '$n starts to rebuild' && hasnt $L/${g}_starts.log Traceback" \
        "$S" \
    && step ${g}_srows 0 must "$WR $S --step start --passive-days 5 --expect $n --start-arm WG --commit $C" \
        "has $L/${g}_srows.log 'PREFLIGHT PASSED rows ${S##*/} step=start passive_days=5 n=$n kind=proposed'"
    rc=$?
    if [ $rc != 0 ]; then mark ${g}_starts_bad; return $rc; fi
    mark ${g}_starts_ok                 # chain en_G (the NOORD block) starts from here
    step ${g}_day $n must "PTID_ETA_HOURS=$ETA $W day $S $X $n 1 all $D3 --arm VAL0" \
        "nrows $X $n && has $L/${g}_day.log 'EDP PREFLIGHT PASSED day step=day X=5 eta_hours=$ETA' && has $L/${g}_day.log '$n days to replay' && hasnt $L/${g}_day.log 'not replayed|abandoned|missing data|Traceback'" \
        "$X" || return $?
    step ${g}_rows 0 must "$WR $X --step day --passive-days 5 --expect $n --kind proposed --start-arm WG --commit $C" \
        "has $L/${g}_rows.log 'PREFLIGHT PASSED rows ${X##*/} step=day passive_days=5 n=$n kind=proposed'" || return $?
    step ${g}_part 0 must "$W participants $X --expect $n" "has $L/${g}_part.log 'PARTICIPANTS CHECK PASSED'" || return $?
    step ${g}_dual $n must "PTID_ETA_HOURS=$ETA $W dual $E $X --dual --arms D --loop-arm WG --certs --whole-tree --audit --workers $n" \
        "has $L/${g}_dual.log 'PREFLIGHT PASSED settings step=end passive_days=5 penalty=p2 eta_hours=$ETA' && has $L/${g}_dual.log ' kind=proposed arms=' && has $L/${g}_dual.log 'EDP PREFLIGHT PASSED dual step=end X=5 eta_hours=$ETA' && has $L/${g}_dual.log 'written $E $n'" \
        "$E" || return $?
    step ${g}_dcheck 0 must "$W dual-check $E --expect $n" "has $L/${g}_dcheck.log 'DUAL CHECK PASSED'" || return $?
    step ${g}_end 0 must "$WR $X --step day --passive-days 5 --expect $n --kind proposed --start-arm WG --end $E --loop-arm WG --commit $C" \
        "has $L/${g}_end.log 'PREFLIGHT PASSED rows ${X##*/} step=day passive_days=5 n=$n kind=proposed' && has $L/${g}_end.log 'end=${E##*/} loop=WG'" || return $?
    step ${g}_wrong $n must "PTID_ETA_HOURS=$ETA $W wrong $X --workers $n" \
        "has $L/${g}_wrong.log 'PREFLIGHT PASSED settings step=end passive_days=5 penalty=p2 eta_hours=$ETA' && has $L/${g}_wrong.log ' kind=proposed arms=' && has $L/${g}_wrong.log 'EDP PREFLIGHT PASSED wrong step=end X=5 eta_hours=$ETA' && has $L/${g}_wrong.log '0 Algorithm 1 rows, $n probing rows' && hasnt $L/${g}_wrong.log 'KeyError|differs from the row|Traceback|^ +skipped: '" || return $?
}
edpn() {                    # G (N7): the NOORD block of edp_wg.py's P1.4 chain on group G's starts (rebuilt and live)
    local G=$1 lays=${EG[$1]} n=4 g=en_$1 S NS NX NE
    S=$R/edp_starts_WG_${G}_s81.jsonl; NS=$R/edp_starts_WGnoord_${G}_s81.jsonl
    NX=$R/edp_x5_WGnoord_${G}_s81.jsonl; NE=$R/edp_end_WGnoord_${G}_s81.json
    waitmark e_${G}_starts_ok e_${G}_starts_bad || return $?
    step ${g}_copy 0 must "$W run noord_starts.py $S $NS" "has $L/${g}_copy.log '$n NOORD starts (cap_day 0)' && nrows $NS $n" "$NS" || return $?
    step ${g}_srows 0 must "$WR $NS --step start --passive-days 5 --expect $n --start-arm WG --kind noord --commit $C" \
        "has $L/${g}_srows.log 'PREFLIGHT PASSED rows ${NS##*/} step=start passive_days=5 n=$n kind=noord'" || return $?
    step ${g}_day $n must "PTID_ETA_HOURS=$ETA $W day $NS $NX $n 1 all $D3 --arm VAL0" \
        "nrows $NX $n && has $L/${g}_day.log 'EDP PREFLIGHT PASSED day step=day X=5 eta_hours=$ETA' && has $L/${g}_day.log '$n days to replay' && hasnt $L/${g}_day.log 'not replayed|abandoned|missing data|Traceback'" \
        "$NX" || return $?
    step ${g}_rows 0 must "$WR $NX --step day --passive-days 5 --expect $n --kind noord --start-arm WG --commit $C" \
        "has $L/${g}_rows.log 'PREFLIGHT PASSED rows ${NX##*/} step=day passive_days=5 n=$n kind=noord'" || return $?
    step ${g}_part 0 must "$W participants $NX --expect $n --no-orders" \
        "has $L/${g}_part.log '(NOORD: no order expected)' && has $L/${g}_part.log 'PARTICIPANTS CHECK PASSED'" || return $?
    step ${g}_live $n must "for f in $(enames $lays); do PTID_ETA_HOURS=$ETA $W run noord_check.py $NX --live --feeders \$f --expect 1 > $L/${g}_live_\$f.log 2>&1 & done; wait; for f in $(enames $lays); do tail -n 1 $L/${g}_live_\$f.log; done" \
        "for f in $(enames $lays); do has $L/${g}_live_\$f.log 'NOORD CHECK PASSED' && has $L/${g}_live_\$f.log 'rebuilt_hourly=0.0 ' || exit 1; done" || return $?
    step ${g}_dual $n must "PTID_ETA_HOURS=$ETA $W dual $NE $NX --dual --arms D --loop-arm WG --certs --whole-tree --audit --workers $n" \
        "has $L/${g}_dual.log 'PREFLIGHT PASSED settings step=end passive_days=5 penalty=p2 eta_hours=$ETA' && has $L/${g}_dual.log ' kind=noord arms=' && has $L/${g}_dual.log 'EDP PREFLIGHT PASSED dual step=end X=5 eta_hours=$ETA' && has $L/${g}_dual.log 'written $NE $n'" \
        "$NE" || return $?
    step ${g}_dcheck 0 must "$W dual-check $NE --expect $n" "has $L/${g}_dcheck.log 'DUAL CHECK PASSED'" || return $?
    step ${g}_end 0 must "$WR $NX --step day --passive-days 5 --expect $n --kind noord --start-arm WG --end $NE --loop-arm WG --commit $C" \
        "has $L/${g}_end.log 'PREFLIGHT PASSED rows ${NX##*/} step=day passive_days=5 n=$n kind=noord' && has $L/${g}_end.log 'end=${NE##*/} loop=WG'" || return $?
    step ${g}_wrong $n must "PTID_ETA_HOURS=$ETA $W wrong $NX --workers $n" \
        "has $L/${g}_wrong.log 'PREFLIGHT PASSED settings step=end passive_days=5 penalty=p2 eta_hours=$ETA' && has $L/${g}_wrong.log ' kind=noord arms=' && has $L/${g}_wrong.log 'EDP PREFLIGHT PASSED wrong step=end X=5 eta_hours=$ETA' && has $L/${g}_wrong.log '0 Algorithm 1 rows, $n probing rows' && hasnt $L/${g}_wrong.log 'KeyError|differs from the row|Traceback|^ +skipped: '" || return $?
}

# ------------------------------------------------------------------ final readouts: merge, rows, summary, md5, copies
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
IFS= read -r -d '' PICK_PY <<'PY'
import json, os, re, sys
out, key, ins = sys.argv[1], sys.argv[2], sys.argv[3:]       # OUT KEY ROWS...: the rows whose name holds KEY, as written
if os.path.exists(out):
    sys.exit(f"PICK REFUSED: {out} exists (never overwritten)")
lines, seen = [], set()
for p in ins:
    with open(p, encoding="utf-8", newline="") as fh:
        for line in fh:
            if not line.strip():
                continue
            f = json.loads(line)["feeder"]
            name = f["name"] if isinstance(f, dict) else f
            if key not in name:
                continue
            if name in seen:
                sys.exit(f"PICK REFUSED: {name} twice ({p})")
            if int(re.search(r"_s(\d+)$", name).group(1)) > 92:
                sys.exit(f"PICK REFUSED: {name}: a seed above 92")
            seen.add(name)
            lines.append(line if line.endswith("\n") else line + "\n")
with open(out, "x", encoding="utf-8", newline="") as g:
    g.write("".join(lines))
print(f"picked {len(lines)} rows holding {key!r} from {len(ins)} files -> {out}")
PY
IFS= read -r -d '' VSOLD_PY <<'PY'
import json, sys
new, old = json.load(open(sys.argv[1], encoding="utf-8")), {}     # NEW_END OLD_END...: DUAL's D trees, new against old
for p in sys.argv[2:]:
    old.update(json.load(open(p, encoding="utf-8")))
same = 0
for k in sorted(new):
    o, n = old.get(k) or {}, new[k]
    t = sorted(map(tuple, (o.get("trees") or {}).get("D") or [])) == sorted(map(tuple, n["trees"]["D"]))
    same += t
    ow, nw = (o.get("why") or {}).get("D") or {}, n["why"]["D"]
    print(k, "D tree equal" if t else "D TREE DIFFERS", "path", ow.get("path"), nw.get("path"), "H", ow.get("H"),
          nw.get("H"), "cert_source", (n.get("cert_source") or {}).get("D", {}).get("reason"),
          "node_h", {s: (v.get("proved"), v.get("stopped")) for s, v in (n.get("node_h") or {}).items()})
print("D trees equal to the old end in", same, "of", len(new))
sys.exit(0 if same == len(new) else 1)
PY
IFS= read -r -d '' SUMMARY_PY <<'PY'
import glob, json, os, re, sys
R = sys.argv[1]
out = ["# P1 closed-loop first batch: what ran (counts and exits)", "",
       f"Run dir {R}. Per chain: its exit, the steps ended and those with exit != 0, the rows of each output file, the "
       "DUAL records with check (a) and the node MIQPs proved / stopped in them (node_h), the wrong-certificate logs' "
       "headers, their certified false lines and skipped rows. Counts and exits only: MAST accuracy and every other measure are the "
       "P1 readout (a separate task).", ""]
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
            ok = sum(bool(r.get("ok_a")) for r in d.values())
            nh = [v for r in d.values() for v in (r.get("node_h") or {}).values()]
            pr, st = sum(v.get("proved", 0) for v in nh), sum(v.get("stopped", 0) for v in nh)
            out.append(f"- {rel}: {len(d)} DUAL records, check (a) {ok} of {len(d)}; node MIQPs proved {pr}, "
                       f"stopped {st} (md5 {md5[:8]})")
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
files() { local p=$1 s=$2 x; shift 2; for x in "$@"; do echo -n "$R/$p$x$s "; done; }   # PREFIX SUFFIX PARTS...
COPY="x5_WG_M_s8186.jsonl end_WG_M_s8186.json x5_OPT_M_s8186.jsonl end_OPT_M_s8186.json end_WG_A_s8186.json
 end_OPT_A_s8186.json starts_WGnoord_s8186.jsonl
 x5_WGnoord_s8186.jsonl end_WGnoord_s8186.json edp_d8_s81.jsonl edp_d6_s81.jsonl edp_d5_SB_s81.jsonl edp_starts_WG_s81.jsonl
 edp_x5_WG_s81.jsonl edp_end_WG_s81.json edp_starts_WGnoord_s81.jsonl edp_x5_WGnoord_s81.jsonl edp_end_WGnoord_s81.json
 SUMMARY_P1closed.md md5_P1closed.txt phaseP1closed.sh chain_preflight.log"
allin() { local c; for c in "$@"; do case " $CHAINS " in *" $c "*) ;; *) return 1 ;; esac; done; }
skipped() { echo "- [$1] skipped $(utc): not every chain of it in CHAINS (a subset run)"; }
chain_final() {             # 0 slots; every step runs, a failed "must" makes the chain exit 1 at its end; a merge whose
    local rc=0 a sa x g hm ha   # chains are not all in CHAINS (a subset run) is skipped
    for a in WG:WG OPT:W2; do                       # P1.2: each arm's 48 M days, its 48 A ends, its 96 ends
        IFS=: read -r a sa <<< "$a"
        hm=; ha=
        if allin $(for x in $LAYM; do echo pm_${a}_$x; done); then hm=1
            step fin_merge_$a 0 must "$(mergec $R/x5_${a}_M_s8186.jsonl $(files x5_${a}_ _s8186.jsonl $LAYM)) && $(mergec $R/end_${a}_M_s8186.json $(files end_${a}_ _s8186.json $LAYM))" \
                "nrows $R/x5_${a}_M_s8186.jsonl 48" "$R/x5_${a}_M_s8186.jsonl $R/end_${a}_M_s8186.json" || rc=1
            step fin_rows_$a 0 must "$(prows $R/x5_${a}_M_s8186.jsonl 48 proposed $sa --end $R/end_${a}_M_s8186.json --loop-arm $sa)" \
                "$(prowsok fin_rows_$a $R/x5_${a}_M_s8186.jsonl 48 proposed $R/end_${a}_M_s8186.json $sa)" || rc=1
        else skipped fin_$a; fi
        if allin $(for x in $LAYA; do echo pa_${a}_$x; done); then ha=1
            step fin_merge_${a}_A 0 must "$(mergec $R/x5_${a}_A_s8186.jsonl $(files x5_${a}_ _s8186.jsonl $LAYA)) && $(mergec $R/end_${a}_A_s8186.json $(files end_${a}_ _s8186.json $LAYA))" \
                "nrows $R/x5_${a}_A_s8186.jsonl 48" "$R/x5_${a}_A_s8186.jsonl $R/end_${a}_A_s8186.json" || rc=1
            step fin_rows_${a}_A 0 must "python -B $D/preflight.py rows $R/x5_${a}_A_s8186.jsonl --step day --passive-days 5 --expect 48 --kind proposed --start-arm $sa --day-arm VAL0 --end $R/end_${a}_A_s8186.json --loop-arm $sa" \
                "has $L/fin_rows_${a}_A.log 'PREFLIGHT PASSED rows x5_${a}_A_s8186.jsonl step=day passive_days=5 n=48 kind=proposed worlds=menus:48 end=end_${a}_A_s8186.json loop=$sa'" || rc=1
        else skipped fin_${a}_A; fi
        if [ "$hm$ha" = 11 ]; then                  # the arm's 96 ends and 96 day rows (A and M, one row per case, a
            step fin_merge_${a}_P1 0 must "$(mergec $R/end_${a}_P1_s8186.json $R/end_${a}_A_s8186.json $R/end_${a}_M_s8186.json) && $(mergec $R/x5_${a}_P1_s8186.jsonl $R/x5_${a}_A_s8186.jsonl $R/x5_${a}_M_s8186.jsonl)" \
                "has $L/fin_merge_${a}_P1.log 'merged 96 from 2 files -> $R/end_${a}_P1_s8186.json' && has $L/fin_merge_${a}_P1.log 'merged 96 from 2 files -> $R/x5_${a}_P1_s8186.jsonl' && nrows $R/x5_${a}_P1_s8186.jsonl 96" \
                "$R/end_${a}_P1_s8186.json $R/x5_${a}_P1_s8186.jsonl" || rc=1   # case twice refused; P1.3's PLAN: WG's)
            step fin_rows_${a}_P1 0 must "python -B $D/preflight.py rows $R/x5_${a}_P1_s8186.jsonl --step day --passive-days 5 --expect 96 --kind proposed --start-arm $sa --day-arm VAL0 --end $R/end_${a}_P1_s8186.json --loop-arm $sa" \
                "has $L/fin_rows_${a}_P1.log 'PREFLIGHT PASSED rows x5_${a}_P1_s8186.jsonl step=day passive_days=5 n=96 kind=proposed worlds=battery:48,menus:48 end=end_${a}_P1_s8186.json loop=$sa'" || rc=1
        else skipped fin_${a}_P1; fi
    done
    if allin $(for x in $LAYALL; do echo n_$x; done); then
    step fin_merge_noord 0 must "$(mergec $R/starts_WGnoord_s8186.jsonl $(files starts_WGnoord_ _s8186.jsonl $LAYALL)) && $(mergec $R/x5_WGnoord_s8186.jsonl $(files x5_WGnoord_ _s8186.jsonl $LAYALL)) && $(mergec $R/end_WGnoord_s8186.json $(files end_WGnoord_ _s8186.json $LAYALL))" \
        "nrows $R/starts_WGnoord_s8186.jsonl 96 && nrows $R/x5_WGnoord_s8186.jsonl 96" \
        "$R/starts_WGnoord_s8186.jsonl $R/x5_WGnoord_s8186.jsonl $R/end_WGnoord_s8186.json" || rc=1
    step fin_srows_noord 0 must "python -B $D/preflight.py rows $R/starts_WGnoord_s8186.jsonl --step start --passive-days 5 --expect 96 --start-arm WG --kind noord" \
        "has $L/fin_srows_noord.log 'PREFLIGHT PASSED rows starts_WGnoord_s8186.jsonl step=start passive_days=5 n=96 kind=noord worlds=menus:96'" || rc=1
    step fin_rows_noord 0 must "$(prows $R/x5_WGnoord_s8186.jsonl 96 noord WG --end $R/end_WGnoord_s8186.json --loop-arm WG)" \
        "$(prowsok fin_rows_noord $R/x5_WGnoord_s8186.jsonl 96 noord $R/end_WGnoord_s8186.json WG)" || rc=1
    else skipped fin_noord; fi
    for a in WG:proposed WGnoord:noord; do          # N7: the 16 EDP cases of each kind, one file
        IFS=: read -r a sa <<< "$a"
        allin $(for g in G1 G2 G3 G4; do [ $sa = proposed ] && echo e_$g || echo en_$g; done) || { skipped fin_edp_$sa; continue; }
        step fin_merge_edp_$sa 0 must "$(mergec $R/edp_starts_${a}_s81.jsonl $(files edp_starts_${a}_ _s81.jsonl G1 G2 G3 G4)) && $(mergec $R/edp_x5_${a}_s81.jsonl $(files edp_x5_${a}_ _s81.jsonl G1 G2 G3 G4)) && $(mergec $R/edp_end_${a}_s81.json $(files edp_end_${a}_ _s81.json G1 G2 G3 G4))" \
            "nrows $R/edp_starts_${a}_s81.jsonl 16 && nrows $R/edp_x5_${a}_s81.jsonl 16" \
            "$R/edp_starts_${a}_s81.jsonl $R/edp_x5_${a}_s81.jsonl $R/edp_end_${a}_s81.json" || rc=1
        step fin_srows_edp_$sa 0 must "$WR $R/edp_starts_${a}_s81.jsonl --step start --passive-days 5 --expect 16 --start-arm WG --kind $sa --commit $C" \
            "has $L/fin_srows_edp_$sa.log 'PREFLIGHT PASSED rows edp_starts_${a}_s81.jsonl step=start passive_days=5 n=16 kind=$sa'" || rc=1
        step fin_rows_edp_$sa 0 must "$WR $R/edp_x5_${a}_s81.jsonl --step day --passive-days 5 --expect 16 --kind $sa --start-arm WG --end $R/edp_end_${a}_s81.json --loop-arm WG --commit $C" \
            "has $L/fin_rows_edp_$sa.log 'PREFLIGHT PASSED rows edp_x5_${a}_s81.jsonl step=day passive_days=5 n=16 kind=$sa' && has $L/fin_rows_edp_$sa.log 'end=edp_end_${a}_s81.json loop=WG'" || rc=1
        step fin_dcheck_edp_$sa 0 must "$W dual-check $R/edp_end_${a}_s81.json --expect 16" "has $L/fin_dcheck_edp_$sa.log 'DUAL CHECK PASSED'" || rc=1
    done
    step fin_summary 0 info "python -B -c \"\$SUMMARY_PY\" $R > $R/SUMMARY_P1closed.md; rc=\$?; cat $R/SUMMARY_P1closed.md; exit \$rc" "" "$R/SUMMARY_P1closed.md"
    step fin_md5 0 must "cd $R && find . -type f ! -name '.*' ! -name phaseP1closed.log ! -name chain_final.log ! -name md5_P1closed.txt ! -name COPY_P1closed.txt ! -path ./logs/fin_md5.log ! -path ./logs/fin_copy.log -print0 | sort -z | xargs -0 md5sum > $R/md5_P1closed.txt; wc -l < $R/md5_P1closed.txt" || rc=1
    step fin_copy 0 must "cd $R && ls -d $(echo $COPY) chain_*.log logs/*.log 2>/dev/null | grep -v '^chain_final\.log\$\|^logs/fin_copy\.log\$' | sort -u > $R/.copy_list; xargs md5sum < $R/.copy_list > $R/COPY_P1closed.txt; wc -l < $R/COPY_P1closed.txt" \
        "nrows $R/COPY_P1closed.txt \$(grep -c . $R/.copy_list)" || rc=1
    return $rc
}
chain_go() {                # NAME: run chain NAME
    case $1 in
        edp) edp_cases ;;
        e_d8) edp_x0 8 WG,SB edp_d8_s81.jsonl ;;
        e_d6) edp_x0 6 WG,SB edp_d6_s81.jsonl ;;
        e_d5) edp_x0 5 SB edp_d5_SB_s81.jsonl ;;
        e_G[1-4]) edpg ${1#e_} ;;
        en_G[1-4]) edpn ${1#en_} ;;
        pm_WG_*) pm WG ${1#pm_WG_} ;;
        pm_OPT_*) pm OPT ${1#pm_OPT_} ;;
        pa_WG_*) pa WG ${1#pa_WG_} ;;
        pa_OPT_*) pa OPT ${1#pa_OPT_} ;;
        n_*) nd ${1#n_} ;;
        final) chain_final ;;
        *) echo "unknown chain $1"; return 1 ;;
    esac
}
echo "chains $CHAINS start $(utc)"
for c in $CHAINS; do if [ -n "$DRYRUN" ]; then run_chain $c; else run_chain $c & sleep 5; fi; done
wait
echo "all chains ended $(utc): $(for c in $CHAINS; do echo -n "$c "; [ -n "$DRYRUN" ] || grep -h '^exit\|^stopped' $R/chain_$c.log | tail -n 1 | cut -d' ' -f1-2 | tr '\n' ' '; done)"
run_chain final
[ -n "$DRYRUN" ] && exit 0
cnt() { local n; n=$(grep -c . "$1" 2>/dev/null); echo ${n:-0}; }
ends() { python -B -c 'import json, sys; print(len(json.load(open(sys.argv[1]))))' "$1" 2>/dev/null || echo 0; }
bad=$(for c in $CHAINS final; do [ "$(grep -h '^exit\|^stopped' $R/chain_$c.log 2>/dev/null | tail -n 1 | cut -d' ' -f1-2)" = "exit 0" ] || echo -n "$c "; done)
infobad=$(grep -h '^  end .* exit [1-9][0-9]* (info)$' $R/chain_*.log 2>/dev/null | sed 's/^.*\[\(.*\)\] exit \([0-9]*\).*$/\1 (exit \2)/' | tr '\n' ' ')
echo "P1 closed ended $(utc): ${bad:+NOT CLEAN: $bad}${bad:-every chain exit 0}; info steps with exit != 0: ${infobad:-none}; merged rows: WG M $(cnt $R/x5_WG_M_s8186.jsonl)/48, OPT M $(cnt $R/x5_OPT_M_s8186.jsonl)/48, WG A $(cnt $R/x5_WG_A_s8186.jsonl)/48, OPT A $(cnt $R/x5_OPT_A_s8186.jsonl)/48 (96 rows: WG $(cnt $R/x5_WG_P1_s8186.jsonl), OPT $(cnt $R/x5_OPT_P1_s8186.jsonl); 96 ends: WG $(ends $R/end_WG_P1_s8186.json), OPT $(ends $R/end_OPT_P1_s8186.json)), NOORD $(cnt $R/x5_WGnoord_s8186.jsonl)/96, EDP proposed $(cnt $R/edp_x5_WG_s81.jsonl)/16, EDP NOORD $(cnt $R/edp_x5_WGnoord_s81.jsonl)/16; md5 of $(cnt $R/md5_P1closed.txt) outputs in $R/md5_P1closed.txt; copies-ready list $R/COPY_P1closed.txt ($(cnt $R/COPY_P1closed.txt) files)"
