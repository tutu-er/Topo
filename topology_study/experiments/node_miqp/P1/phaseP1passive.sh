#!/bin/bash
# P1 PASSIVE, the first batch (PAPER_PLAN_2026-12-18 rows N3, N3b, N19 and D21's passive baselines; INVENTORY P1.1):
# after P0S-2's smoke ended clean, the passive x + 0 rows that P1.1 still needs, on the 96 development cases (seeds 81-86,
# layouts L8 = A1, A2s2, A2p, N0, M1, M2s, M2p, M0, 2 draws each, pool dev) and the regime panel. No probing day, no
# Algorithm 1 change, nothing adopted or frozen; no seed above 92 is built; no EDP feeder is built or read.
#   N3   SB-P2 (arm SB, PTID_PENALTY=p2) and the nine builders at 5 + 0 (the first 120 h, the data of WG's 5 + 0 starts),
#        exactly as SB-P2 ran at 8 + 0 / 6 + 0 (phaseW/chain_SBP2_s8186.log's command with --days 5); rows preflight (x0).
#        The 8 + 0 / 6 + 0 SB-P2 rows are of 8190842, these of P1's commit (SB's code path unchanged on reading):
#        n3_sbrepro reruns SB at 8 days on the 8 seed-81 draw-0 cases and compares its trees with the stored rows
#        (information: a wall-clock limit can move a tree; review F9).
#   N3b  RG-t / RNJ-t (builder_tol.py, registered in EXPERIMENTS.md "P0 tools"): the grid and the registered choice on
#        the tuning cases (81-83, L8, 2 draws) at 8, 6, 5 days, every tol-0 tree reproduced against the stored rows
#        (tune); the chosen tolerances, committed, on all 96 at 8, 6, 5 days and on the regime panel (apply).
#   D21  Park and Flynn et al. (2023) (passive_tol.py, joined to the builder runner as the Flynn registration says):
#        tune: Park's original rows on all 96 at 8, 6, 5 (no tuning parameter); flynn's original rows (eps_r unpublished,
#        set to 0, labelled R), flynn_v0 (labelled sensitivity) and the lambda reading (labelled) on 81-83; Flynn's
#        calibration grid on 81-83 (eps_r x {0, .01, .02, .04, .08, .16} of the median fitted root depth, alpha x
#        {0.001, 0.01, 0.1} for flynn, both pair rules, one fit per (case-point, arm, alpha) saved and reused); the
#        registered choice per arm and length, then beta (logistic IRLS) -> flynn_tune_P1.json.
#        apply: the calibrated rows on 84-86 (held-out) with the original rows (and lambda readings) from the same fits,
#        and the calibrated rows on 81-83 (in-sample, labelled) from tune's fits.
#        (The registration: Flynn's values are "fixed and committed before any seed 84-86 row": so Flynn's original rows
#        on 84-86 run in apply, after the commit, from the same fits as the calibrated rows; Park's run in tune.)
#   N19  the regime panel at 8 + 0: layouts A2s, A1b, A2s3, A2p2 (main_cases.MAIN; 2 draws x seeds 81-86 = 48 A cases):
#        WG and SB-P2 with main_cases run's settings of the 96-case rows (--limits mid --budget 12,2000,30000,20000), the
#        rows preflight (x0, the arm's own search in its passes' logs), wrong certificates (WG), the stored builder
#        trees; apply adds RNJ-t / RG-t at the committed tolerances (builder_tol, tol 0 reproduced). The panel's WG rows
#        are of P1's commit, the 96-case WG rows of ea6c5b7: n19_wgrepro reruns WG at 8 days on the 8 seed-81 draw-0 L8
#        cases and compares its trees, data and settings with the stored d8_WG_s81.jsonl (information, as n3_sbrepro).
# Every passive method at x + 0 reads the data WG and SB-P2 read: main_cases' instances + with_settings(days) and
# node_study.Simulator(f).history() (main_cases.one; builder_tol.data_of; passive_tol); checked here by the information
# ratio (eta, relative 1e-12) against WG's 5 + 0 starts and between WG's and SB-P2's rows, by the data md5 between the
# Flynn / Park rows and builder_tol's rows, and by builder_tol's tol-0 reproduction of the stored builder trees.
#
# TWO LAUNCHES (PART=tune, then PART=apply): the tuned values must be committed (and pushed) between them, because
# builder_tol and passive_tol run a tuned value outside the tuning cases only from a file tracked and unmodified in the
# checkout they run from, and the registrations say the values are committed before any such row.
#   1. PART=tune, checkout ~/Topo_P1 at P1_COMMIT (exp/p1_20261218's head; SETUP=1 makes it), run dir RD =
#      ~/runs/P1/passive (P1P_RD; refused if it exists), outputs in RD/tune. It ends with the line "P1 passive tune
#      ended <time>: every chain exit 0; ..." and leaves bt_tol_P1.json (builder_tol choose) and flynn_tune_P1.json (passive_tol
#      choose), both registrations (partial false), their tables bt_choose_P1.md / flynn_choose_P1.md, and commit.txt.
#   2. The main session reviews them, copies the two files unchanged into the code branch as
#      topology_study/experiments/node_miqp/P1tune/builder_tol_P1.json and .../P1tune/flynn_tune_P1.json, commits only
#      them on exp/p1_20261218 on top of P1_COMMIT, pushes, and records the chosen values in EXPERIMENTS.md (the
#      registrations: copied there before any row with a tuned value outside the tuning cases).
#   3. PART=apply, a NEW checkout ~/Topo_P1A at P1A_COMMIT (that commit; SETUP=1 makes it), the same RD (P1P_RD) as the
#      tune it follows; ~/Topo_P1 is never moved
#      (a checkout in use is never moved; it stays at the commit tune's rows record). Apply refuses unless: tune's log
#      ends clean, P1A_COMMIT descends from tune's commit (commit.txt) and differs from it in exactly those two files,
#      each committed file's md5 equals tune's output, and this script equals tune's copy (cmp; P1P_ACCEPT_SCRIPT=1
#      accepts a changed script, logged with its diff). Outputs in RD/apply; tune's rows and fits (RD/tune) are read
#      in place, never written.
#   P1P_BTX=<run dir> (apply only; EXPERIMENTS.md, "Builder tolerance grid extended", 2026-12-19, recorded before any
#      row): the builder tuning is phaseP1btx.sh's, not tune's: the grid builder_tol.GRID extended to 1.00 at X1 (a
#      child of tune's commit that changes only builder_tol.py and test_builder_tol.py), rerun on tune's 144 tuning
#      case-points, run dir RD/btx (or RD/btx<N>). Then apply refuses unless, beside the checks above: P1A_COMMIT
#      descends from tune's commit and differs from it in exactly four files (the two P1tune files, builder_tol.py,
#      test_builder_tol.py) and from btx's commit (its commit.txt) in exactly the two P1tune files; the committed
#      builder_tol_P1.json equals btx's bt_tol_P1.json (md5; that file also equals its line in btx's md5_P1X.txt) and
#      flynn_tune_P1.json still equals tune's; btx's log ends clean ("P1 passive btx ended ...: every chain exit 0");
#      the bt_grid rows the apply tables read (ref/bt_grid_d8/d6/d5.jsonl: same_ain, table_insample) are btx's, copied
#      and md5 checked against btx's md5_P1X.txt (step g_btx) in place of tune's; and the gate's GATE_EXTRA adds
#      builder_tol.py and test_builder_tol.py (the smoke's commit differs from P1A_COMMIT in them too). This script then
#      differs from tune's copy: the launch needs P1P_ACCEPT_SCRIPT=1 (the diff is logged). Without P1P_BTX nothing
#      changes.
# Inputs (read only, copied into <part>/ref and md5 checked): ~/runs/W/d8_SBP2_s8186.jsonl, d6_SBP2_s8186.jsonl (SB-P2,
# 8190842), ~/runs/WGS/d8_WG_s81.jsonl, d8_WG_s8286.jsonl, d6_WG_s81.jsonl, d6_WG_s8286.jsonl (WG, ea6c5b7),
# ~/runs/WGS/starts_WG_s8186.jsonl (WG's 96 5 + 0 starts); apply also tune's outputs. Never writes outside the run dir
# except SETUP=1's git fetch / worktree add in ~/Topo (~/Topo/.git only) and the new checkout.
# GATE (both parts; one gate for both P1 scripts: the block "GATE CODE" below is textually identical in this script and
# in phaseP1closed.sh, and so are its messages): the P0 server smoke P0S-2 (~/runs/P0S/smoke2, phaseP0smoke.sh md5
# 4f772733) has ended clean: the last line of ~/runs/P0S/smoke2/phaseP0smoke.log starts "P0S-2 smoke ended " and holds
# "every chain exit 0", AND (held otherwise: refused, for a person to decide; the P0 registration: a failed D6 spend
# gate means the procedure is revised and registered again "before any P1 row") its info list names neither ratio_gate
# (D6's spend gate) nor dualp_vs_p0s1 (the D trees under DUAL's --whole-tree --audit), and its D6 field reads "BASELINE
# CHECK PASSED"; AND the smoke ran what P1 runs: its 16 default chains and its final chain each ended "exit 0", and its
# commit (chain_preflight.log's start line) differs from the part's commit in ptid, the diagnostics, the standalone and
# P1tune only by the P1 branch's additions (Flynn, passive_tol, passive_baselines' params, their tests and golden file,
# diagnostics/arm_compare.py (review F2's Solver table: a readout, here for the tables only), *.md) and, in apply only,
# by exactly the two P1tune files (with P1P_BTX also builder_tol.py and test_builder_tol.py: GATE_EXTRA, set before the
# gate code, whose own comment names the P1tune files only). Checked at the start, before anything is written, SETUP
# included (no such log, or a
# smoke ended NOT CLEAN or held: refused at once), then after the start line: while the smoke runs (a log without its
# end line), polled every 10 min for at most 8 h (then refused). P1P_GATE_LOG (only
# ~/runs/P0S/smoke<N>/phaseP0smoke.log): the gate's log if P0S-2 is relaunched under another name. Before the wait only
# these checks, SETUP (the checkout), the checkout's commit and clean checks and apply's two-launch checks run, and
# nothing is written in the part's dir before the gate passes: after a gate refusal on the 8 h
# limit, rerun the part's launch line without its "[ -e $RD ]" test (the part's dir holds only phaseP1passive.sh and
# its log). A second try after a later failure (review F4): the launch line with a new RD=~/runs/P1/passive<N>
# (P1P_RD=$RD: only ~/runs/P1/passive or ~/runs/P1/passive<N> with N one or two digits) and new checkouts ~/Topo_P1_<N> and ~/Topo_P1A_<N> (SETUP=1 makes them, at a new commit if the
# failure needed a fix); the first try's dir and checkouts are left as they are; apply takes the RD of its tune.
# P1_D6_ACK=<the smoke's end time> (2026-12-19: P1_D6_ACK=2026-12-19T00:06:01Z): P0S-2 ended every chain exit 0, but
# D6's spend gate failed (RAND-F's median r_S 0.927 < 0.95; RAND-H 0.960, EXC 1.000). Acknowledged by EXPERIMENTS.md,
# "P1 first batch", D6 amendment: D6 binds P1.3's RAND and EXC rows, which wait for a revised registered procedure;
# neither P1 script runs a RAND or EXC row, so with this setting the gate passes (logged); a dualp failure still holds.
#
# Launch, in a clean shell, from the directory holding this script on the server: each line first unsets every variable
# this script or phaseP1closed.sh reads (CHAINS, SLOTS, SETUP, DRYRUN, SCHEDTEST, PART, P1A_COMMIT, P0S2_LOG, P1P_*,
# P1C_*), so no setting left from the other script's launch leaks in; an option goes on the line itself, after the
# unset (DRYRUN=1 prints every step and writes nothing). ORDER: this PART=tune line first, with SETUP=1 (it makes
# ~/Topo_P1, which phaseP1closed.sh shares); phaseP1closed.sh only after this tune's log shows its line "start ... P1
# passive tune, commit ..." (the checkout is ready then), and without SETUP; PART=apply after step 2.
#   PART=tune:
#   unset CHAINS SLOTS SETUP DRYRUN SCHEDTEST PART P1A_COMMIT P0S2_LOG ${!P1P_*} ${!P1C_*}; RD=~/runs/P1/passive; \
#   if [ -e $RD ]; then echo "$RD exists: not launched"; else mkdir -p $RD/tune && cp phaseP1passive.sh $RD/tune/ \
#   && cd ~ && PART=tune P1P_RD=$RD P1_COMMIT=<exp/p1_20261218 head, pushed> SETUP=1 \
#   nohup bash $RD/tune/phaseP1passive.sh > $RD/tune/phaseP1passive.log 2>&1 & fi
#   PART=apply (after step 2; RD = the tune's):
#   unset CHAINS SLOTS SETUP DRYRUN SCHEDTEST PART P1A_COMMIT P0S2_LOG ${!P1P_*} ${!P1C_*}; RD=~/runs/P1/passive; \
#   if [ ! -d $RD/tune ] || [ -e $RD/apply ]; then echo "no tune run or apply exists: not launched"; \
#   else mkdir -p $RD/apply && cp phaseP1passive.sh $RD/apply/ && cd ~ && PART=apply P1P_RD=$RD P1A_COMMIT=<the \
#   tuning-file commit, pushed> SETUP=1 nohup bash $RD/apply/phaseP1passive.sh > $RD/apply/phaseP1passive.log 2>&1 & fi
#   PART=apply with the extended builder tuning (P1P_BTX; after phaseP1btx.sh ended clean and step 2 committed btx's
#   bt_tol_P1.json and tune's flynn_tune_P1.json on top of X1; the D6 acknowledgement as for tune):
#   unset CHAINS SLOTS SETUP DRYRUN SCHEDTEST PART P1A_COMMIT P0S2_LOG ${!P1P_*} ${!P1C_*} ${!P1X_*}; RD=~/runs/P1/passive; \
#   if [ ! -d $RD/tune ] || [ ! -d $RD/btx ] || [ -e $RD/apply ]; then echo "no tune or btx run, or apply exists: not \
#   launched"; else mkdir -p $RD/apply && cp phaseP1passive.sh $RD/apply/ && cd ~ && PART=apply P1P_RD=$RD \
#   P1P_BTX=$RD/btx P1P_ACCEPT_SCRIPT=1 P1_D6_ACK=2026-12-19T00:06:01Z P1A_COMMIT=<X1 + the two tuning files, pushed> \
#   SETUP=1 nohup bash $RD/apply/phaseP1passive.sh > $RD/apply/phaseP1passive.log 2>&1 & fi
#   (CHAINS="...": a subset of the part's chains (tune: n3 n19wg n19sb bt park fl1..flK; apply: abt afl1..aflK
#   ain1..ain4), others refused, bt only with n3;
#   pause: touch <part dir>/.stop_p1p: each chain stops before its next step that takes slots; a running step finishes.
#   P1P_SLOTS: our slots, default 24, at least the part's largest step (12 in tune, 1 in apply) and at most 62, else
#   refused at start; P1P_FLK: Flynn shards in tune, default 24; P1P_AFK: in apply, default 12; P1P_MEMGB, P1P_MEMRES:
#   a step of N slots starts only while MemAvailable >= N x P1P_MEMGB + P1P_MEMRES GB, default 2 and 8.)
#
# Slots: each step takes its processes as slots: ours at most P1P_SLOTS at a time and the box's busy python processes +
# the step's at most 62 (phaseWGS.sh's gate under ~/runs/W/.slot.lock, opened read only; without it, missing or
# unreadable, the script refuses to start, before anything is written: no lock of its own, so P0S-2 and both P1
# scripts share one box gate), and only while the box has MemAvailable >= slots x P1P_MEMGB + P1P_MEMRES GB (review
# F8: a Flynn fit at n 74 and 8 days holds a dense 5741 x 5741 Hessian, 264 MB a copy; each passive_tol row line prints
# its peak RSS).
# A "must" step stops its chain on failure; an "info" step is logged and the chain goes on.
# TUNE chains (job-h on the server; Flynn fits single thread, ~70 s at n 52 to ~670 s at n 74, flynn_v0 about half, up
#   to ~1 GB per process):
#   n3      main_cases SB at 5 days on the 96 (12 workers), rows preflight x0, eta against WG's 96 5 + 0 starts (must),
#           the arm_compare readout (info); n3_sbrepro (info, 4 workers): SB at 8 days on the 8 seed-81 draw-0 cases at
#           this commit, its trees (x0trees), data (samedata) and settings against d8_SBP2_s8186. ~12 job-h, ~1.2 h.
#   n19wg   main_cases WG at 8 days on the regime panel (8 workers), rows preflight x0, wrong certificates (8; also
#           failed by a skipped row or a Traceback, as closed's checks). ~15-17.
#   n19sb   main_cases SB at 8 days on the regime panel (4 workers), rows preflight x0; then n19_wgrepro (info, 4
#           workers, off the critical path): WG at 8 days on the 8 seed-81 draw-0 L8 cases at this commit, its trees
#           (x0trees), data (samedata) and settings against d8_WG_s81 (ea6c5b7, md5 4160c74a). ~5 + 1.5.
#   bt      builder_tol grid on 81-83 at 8 and 6 days (tol 0 reproduced against SB-P2's rows), then, after n3, at 5 days
#           (against n3's rows), choose (a registration, else the chain fails) -> bt_tol_P1.json, the table. ~1.
#   park    Park's original rows on 84-86 at 8, 6, 5 days (81-83: in the fl chains). <0.5.
#   fl1..flK  shard i of K of the 144 tuning case-points (48 x 3 lengths, largest first in a snake order): the original
#           rows (park, flynn, flynn_v0 + lambda readings; fits saved), then the grid (the other two alphas' fits; every
#           eps_r and pair rule; libraries' features). ~1150 s per case-point on average: ~46 job-h.
#   final   (after every chain) Flynn's choose (a registration, else the chain fails) -> flynn_tune_P1.json; data checks
#           (data md5 of the Flynn / Park rows = builder_tol's; WG vs SB-P2 on the regime panel; eta); tables, the
#           regime panel's arm_compare with its Solver table (WG's node MIQPs proved / stopped); md5.
#   About 82 job-h, ~4 h wall at 24 slots when the box has room (the strict pytest gate ~30 min before any chain).
# APPLY chains: abt (builder_tol at the committed tolerances on the 96 at 8, 6, 5 days and on the regime panel, tol 0
#   reproduced; ~1), afl1..aflK (Flynn calibrated + original on 84-86 from new fits, shards: ~18 job-h if the chosen
#   alpha is 0.01, else ~30), ain1..ain4 (calibrated on 81-83 from tune's fits, in-sample: libraries only, ~1-2), final
#   (data checks: the data md5 of the Flynn rows and of tune's Park rows = builder_tol's; tables: held-out 84-86 and
#   in-sample 81-83 (with tune's original rows) on the case-points common to every method, all rows, the regime panel
#   with RNJ-t / RG-t; md5). About 20-35 job-h, ~2 h wall at 24 slots.
# Logs: chain_<name>.log (ends "exit 0" / "exit 1" / "stopped"), logs/<step>.log, phaseP1passive.log (its last line: "P1
# passive <part> ended <time>: every chain exit 0" or "NOT CLEAN: <chains>", and the info steps with exit != 0);
# md5 of every output in md5_P1<T|A>.txt.
HOMEDIR=${P1P_HOME:-/home/ubuntu}       # (P1P_HOME: a local DRYRUN test only)
RD=${P1P_RD:-$HOMEDIR/runs/P1/passive}  # (P1P_RD: a second try in a new dir; apply takes its tune's)
case "$RD" in
    $HOMEDIR/runs/P1/passive|$HOMEDIR/runs/P1/passive[0-9]|$HOMEDIR/runs/P1/passive[0-9][0-9]) ;;
    *) echo "P1P_RD is $RD: give $HOMEDIR/runs/P1/passive or $HOMEDIR/runs/P1/passive<N> (N one or two digits)"; exit 1 ;;
esac
SUF=${RD#$HOMEDIR/runs/P1/passive}       # a second try's N: its own checkouts ~/Topo_P1_N, ~/Topo_P1A_N (none is moved)
case $PART in
    tune) TOPO=$HOMEDIR/Topo_P1${SUF:+_$SUF}; COMMIT=$P1_COMMIT; R=$RD/tune; TAG=P1T ;;
    apply) TOPO=$HOMEDIR/Topo_P1A${SUF:+_$SUF}; COMMIT=$P1A_COMMIT; R=$RD/apply; TAG=P1A ;;
    *) echo "give PART=tune or PART=apply"; exit 1 ;;
esac
TS=$TOPO/topology_study
SLOTS=${P1P_SLOTS:-24}; BOX=62; HOLD=90
MEMGB=${P1P_MEMGB:-2}; MEMRES=${P1P_MEMRES:-8}   # a step of N slots: MemAvailable >= N x MEMGB + MEMRES GB
FLK=${P1P_FLK:-24}; AFK=${P1P_AFK:-12}; INK=4
D=experiments/node_miqp/diagnostics
GATE_POLL=${P1P_GATE_POLL:-600}; GATE_MAX=${P1P_GATE_MAX:-28800}    # the gate: every 10 min, at most 8 h (overrides:
#                                                                     local tests only)
P0S2_LOG=${P1P_GATE_LOG:-$HOMEDIR/runs/P0S/smoke2/phaseP0smoke.log}   # P1P_GATE_LOG: only if P0S-2 is relaunched in
#                                                                     ~/runs/P0S/smoke<N> (the same script and line)
case "$P0S2_LOG" in $HOMEDIR/runs/P0S/smoke[0-9]*/phaseP0smoke.log) ;; *) echo "P1P_GATE_LOG must be $HOMEDIR/runs/P0S/smoke<N>/phaseP0smoke.log"; exit 1 ;; esac
W=$HOMEDIR/runs/W; WGS=$HOMEDIR/runs/WGS
SEEDS=81,82,83,84,85,86; TSEEDS=81,82,83; HSEEDS=84,85,86
L8=A1,A2s2,A2p,N0,M1,M2s,M2p,M0; REGIME=A2s,A1b,A2s3,A2p2
BUDGET=12,2000,30000,20000
N3W=12; N19WG=8; N19SB=4; SBRW=4; WGRW=4
NEED=1; [ $PART = tune ] && for x in $N3W $N19WG 8 $N19SB $SBRW $WGRW; do [ $x -gt $NEED ] && NEED=$x; done
{ [ "$SLOTS" -ge $NEED ] && [ "$SLOTS" -le $BOX ] && [ "$MEMGB" -ge 0 ] && [ "$MEMRES" -ge 0 ] && [ "$FLK" -ge 1 ] && [ "$AFK" -ge 1 ]; } 2>/dev/null || {
    echo "refused: P1P_SLOTS=$SLOTS (give $NEED to $BOX: the largest step of PART=$PART takes $NEED slots), P1P_MEMGB=$MEMGB, P1P_MEMRES=$MEMRES (whole GB, 0 or more), P1P_FLK=$FLK, P1P_AFK=$AFK (1 or more)"
    exit 1; }
TUNEDIR=experiments/node_miqp/P1tune     # in the code branch: the two committed tuning files (apply's checkout)
BTF=$TUNEDIR/builder_tol_P1.json; FLF=$TUNEDIR/flynn_tune_P1.json
STOPF=$R/.stop_p1p                      # (the gate code: the stop file, and the files apply's commit adds, each exactly)
GATE_EXTRA=; [ $PART = apply ] && GATE_EXTRA="topology_study/$BTF topology_study/$FLF"
BTX=${P1P_BTX:-}                        # apply with the extended builder tuning: phaseP1btx.sh's run dir (header)
BTXCODE="topology_study/experiments/node_miqp/diagnostics/builder_tol.py topology_study/ptid/tests/test_builder_tol.py"
if [ -n "$BTX" ]; then
    [ $PART = apply ] || { echo "P1P_BTX is for PART=apply only"; exit 1; }
    case "$BTX" in $RD/btx|$RD/btx[0-9]|$RD/btx[0-9][0-9]) ;; *) echo "P1P_BTX is $BTX: give $RD/btx or $RD/btx<N> (N one or two digits)"; exit 1 ;; esac
    GATE_EXTRA="$GATE_EXTRA $BTXCODE"   # (X1's two files: the smoke's commit differs from P1A_COMMIT in them too)
fi
GATE=$W/.slot.lock                      # the box gate: the W queues' lock (opened read only; no lock of our own)
L=$R/logs
utc() { date -u +%FT%TZ; }

# ------------------------------------------------------------------ helpers (as phaseP0smoke.sh; checks inside steps)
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
        [ -e $R/.stop_p1p ] && return 2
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
    if [ "$n" -gt 0 ]; then take "$n" || { echo "stopped before $name $(utc) (.stop_p1p)"; return 2; }; fi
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
waitmark() {                # OK BAD: wait until marker OK or BAD exists (BAD: return 1; .stop_p1p: return 2)
    [ -n "$DRYRUN" ] && return 0
    until [ -e "$R/.$1" ] || [ -e "$R/.$2" ]; do [ -e $R/.stop_p1p ] && return 2; sleep 60; done
    [ -e "$R/.$1" ] || { echo "$(utc) marker .$2: the step this chain needs failed in another chain"; return 1; }
}
chain_body() {
    local rc
    echo "start $(utc) chain $1, commit $C"
    chain_$1; rc=$?
    case $rc in 0) echo "exit 0 $(utc)" ;; 2) echo "stopped $(utc) (.stop_p1p)" ;; *) echo "exit 1 $(utc)" ;; esac
}
run_chain() {               # NAME: chain_NAME with its log chain_NAME.log (DRYRUN: printed)
    if [ -n "$DRYRUN" ]; then chain_body $1; else chain_body $1 > $R/chain_$1.log 2>&1; fi
}
registered() {              # MODULE FILE: the file is a registration (builder_tol / passive_tol `registered` empty)
    echo "python -B -c \"import json, sys; sys.path.insert(0, '$D'); import $1 as M; w = M.registered(json.load(open('$2'))); print(w or 'REGISTERED $2'); sys.exit(bool(w))\""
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
[ -n "$P1P_LIB" ] && return 0 2>/dev/null          # (tests of the helpers source the file up to here)

# ------------------------------------------------------------------ arguments, the gates at once, checkout, environment
[ -n "$COMMIT" ] || { echo "give $([ $PART = tune ] && echo P1_COMMIT || echo P1A_COMMIT) (pushed)"; exit 1; }
FLI=$(seq 1 $FLK); AFI=$(seq 1 $AFK); INI=$(seq 1 $INK)
if [ $PART = tune ]; then ALL="n3 n19wg n19sb bt park $(for i in $FLI; do echo -n "fl$i "; done)"
else ALL="abt $(for i in $AFI; do echo -n "afl$i "; done)$(for i in $INI; do echo -n "ain$i "; done)"; fi
CHAINS=$(echo ${CHAINS:-$ALL})          # one space between names (the " $CHAINS " tests below)
for c in $CHAINS; do
    case " $ALL " in *" $c "*) ;; *) echo "unknown chain $c (the chains of PART=$PART: $ALL)"; exit 1 ;; esac
done
[ -z "$(echo $CHAINS | tr ' ' '\n' | sort | uniq -d)" ] || { echo "a chain named twice in CHAINS"; exit 1; }
case " $CHAINS " in *" bt "*) case " $CHAINS " in *" n3 "*) ;; *) echo "chain bt waits for chain n3's rows: give n3 in CHAINS"; exit 1 ;; esac ;; esac
[ -f "$GATE" ] && [ -r "$GATE" ] || { echo "REFUSED: no readable $GATE (the W queues' lock: the box gate P0S-2 and both P1 scripts share; no lock of our own); nothing runs"; exit 1; }
gate_start || exit 1                      # the gate at once (no log, NOT CLEAN or held: refused before anything is
#                                           written, SETUP included); a running smoke is waited for after the start line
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
export OMP_NUM_THREADS=1 MKL_NUM_THREADS=1 OPENBLAS_NUM_THREADS=1 PYTHONIOENCODING=utf-8 PYTHONPATH=$TS PTID_PENALTY=p2
unset PTID_ETA_HOURS PTID_BUILDER_TOL PTID_P0_PREFLIGHT PTID_P0_STRICT
T=$RD/tune                                # tune's outputs (apply reads them in place)
if [ $PART = apply ]; then                # the two-launch flow's checks, before anything is written
    TC=$(cat $T/commit.txt 2>/dev/null)
    last=$(tail -n 1 $T/phaseP1passive.log 2>/dev/null)
    case "$last" in "P1 passive tune ended "*"every chain exit 0"*) ;; *) echo "APPLY REFUSED: tune's log does not end clean: '${last:-none}'"; exit 1 ;; esac
    [ ${#TC} = 40 ] && git merge-base --is-ancestor $TC $C || { echo "APPLY REFUSED: $C does not descend from tune's commit '$TC'"; exit 1; }
    changed=$(git diff --name-only $TC $C | sort | tr '\n' ' ')
    want=$(printf '%s\n' topology_study/$BTF topology_study/$FLF ${BTX:+$BTXCODE} | sort | tr '\n' ' ')
    [ "$changed" = "$want" ] || { echo "APPLY REFUSED: $C differs from tune's commit in '$changed', not exactly '$want'"; exit 1; }
    BTSRC="tune's output (bt_tol_P1.json, flynn_tune_P1.json)"
    [ -n "$BTX" ] && BTSRC="its source (builder_tol_P1.json: btx's $BTX/bt_tol_P1.json; flynn_tune_P1.json: tune's)"
    [ "$(md5sum < $BTF)" = "$(md5sum < ${BTX:-$T}/bt_tol_P1.json)" ] && [ "$(md5sum < $FLF)" = "$(md5sum < $T/flynn_tune_P1.json)" ] \
        || { echo "APPLY REFUSED: a committed tuning file differs from $BTSRC"; exit 1; }
    if [ -n "$BTX" ]; then                # P1P_BTX: btx ended clean, its code is apply's but for the two tuning files
        last=$(tail -n 1 $BTX/phaseP1btx.log 2>/dev/null)
        case "$last" in "P1 passive btx ended "*"every chain exit 0"*) ;; *) echo "APPLY REFUSED: btx's log does not end clean: '${last:-none}'"; exit 1 ;; esac
        XC=$(cat $BTX/commit.txt 2>/dev/null)
        [ ${#XC} = 40 ] && git merge-base --is-ancestor $XC $C || { echo "APPLY REFUSED: $C does not descend from btx's commit '$XC'"; exit 1; }
        changed=$(git diff --name-only $XC $C | sort | tr '\n' ' ')
        want=$(printf '%s\n' topology_study/$BTF topology_study/$FLF | sort | tr '\n' ' ')
        [ "$changed" = "$want" ] || { echo "APPLY REFUSED: $C differs from btx's commit $XC in '$changed', not exactly '$want'"; exit 1; }
        [ "$(md5sum < $BTX/bt_tol_P1.json | cut -d' ' -f1)" = "$(grep ' ./bt_tol_P1.json$' $BTX/md5_P1X.txt 2>/dev/null | cut -d' ' -f1)" ] \
            || { echo "APPLY REFUSED: btx's bt_tol_P1.json differs from its line in $BTX/md5_P1X.txt"; exit 1; }
        echo "P1P_BTX $BTX: btx ended clean at $XC; builder_tol_P1.json = its bt_tol_P1.json; its bt_grid rows replace tune's"
    fi
    if ! cmp -s "$0" $T/phaseP1passive.sh; then
        [ -n "$P1P_ACCEPT_SCRIPT" ] || { echo "APPLY REFUSED: this script differs from tune's copy $T/phaseP1passive.sh (P1P_ACCEPT_SCRIPT=1 accepts it)"; exit 1; }
        echo "this script differs from tune's copy (P1P_ACCEPT_SCRIPT=1):"; diff $T/phaseP1passive.sh "$0"
    fi
fi
if [ -z "$DRYRUN" ]; then
    case "$(dirname "$(readlink -f "$0")")" in $(readlink -f $R)) ;; *) echo "run the copy in $R (the launch line)"; exit 1 ;; esac
    if [ -d $R ] && [ -n "$(ls -A $R | grep -v '^phaseP1passive\.\(sh\|log\)$')" ]; then
        echo "$R holds files of an earlier try: not run"; exit 1
    fi
fi
echo "start $(utc) P1 passive $PART, commit $C, run dir $R, slots $SLOTS (box $BOX), chains $CHAINS"
if [ -n "$DRYRUN" ]; then                 # the P0S-2 gate (nothing written before it: after a refusal on the 8 h
    gate_look                             # limit the part's dir holds only this script and its log, and the same
else                                      # launch line minus its RD test reruns)
    gate_wait || exit 1
fi
if [ -z "$DRYRUN" ]; then
    mkdir -p $R $L; echo 0 > $R/.used
    [ $PART = tune ] && echo $C > $R/commit.txt
    PLOG=$R/chain_preflight.log
    echo "gate lock $GATE"
else
    PLOG=/dev/null
fi
PT="python -B $D/passive_tol.py"
BT="python -B $D/builder_tol.py"
TESTS="test_passive_tol test_flynn test_builder_tol"
[ $PART = tune ] && TESTS="$TESTS test_p0_integration test_p0_baselines test_p0_e2_arms test_p0_preflight test_p0_dual_short
 test_edp_wg test_battery_world test_households test_random_probing test_probe_order test_wgs_select_price test_phase_r
 test_xd_simplify_arms test_leader_fixed test_run_safety test_mg_cases test_w_node_price test_attached_questions"
TESTS=$(for t in $TESTS; do echo -n "ptid/tests/$t.py "; done)
REFS="$W/d8_SBP2_s8186.jsonl:acc3b02c4bab50cfa372ff24e1dccc4b:96 $W/d6_SBP2_s8186.jsonl:0775e4c08fcb819f826005d31d52af1d:96
 $WGS/d8_WG_s81.jsonl:4160c74a8a9c8b909f94abb0ba20e235:16 $WGS/d8_WG_s8286.jsonl:6f8f6110d6b63c66dc1bd5a0a2ed586b:80
 $WGS/d6_WG_s81.jsonl:ef928de87fa0fdbd5ec58020c44f8e90:16 $WGS/d6_WG_s8286.jsonl:858c3482c9855048421b245b08036f68:80
 $WGS/starts_WG_s8186.jsonl:56dc5a42aefbcff3202130ae0b78c7af:96"
F=$R/ref
copyrefs() { local x; for x in $REFS; do echo -n "cp ${x%%:*} $F/ && "; done; echo "md5sum $F/*.jsonl"; }
checkrefs() { local x p m n; for x in $REFS; do p=${x%%:*}; n=${x##*:}; m=${x#*:}; m=${m%:*}; echo -n "md5is $F/$(basename $p) $m && nrows $F/$(basename $p) $n && "; done; echo true; }
SB8=$F/d8_SBP2_s8186.jsonl; SB6=$F/d6_SBP2_s8186.jsonl; ST96=$F/starts_WG_s8186.jsonl
WG8="$F/d8_WG_s81.jsonl $F/d8_WG_s8286.jsonl"; WG6="$F/d6_WG_s81.jsonl $F/d6_WG_s8286.jsonl"
SB5=$R/d5_SBP2_s8186.jsonl; RWG=$R/d8_WG_regime_s8186.jsonl; RSB=$R/d8_SBP2_regime_s8186.jsonl
if [ $PART = apply ]; then
    SB5=$F/d5_SBP2_s8186.jsonl; RWG=$F/d8_WG_regime_s8186.jsonl; RSB=$F/d8_SBP2_regime_s8186.jsonl
    TUNED="d5_SBP2_s8186.jsonl d8_WG_regime_s8186.jsonl d8_SBP2_regime_s8186.jsonl park_s8486.jsonl bt_grid_d8.jsonl bt_grid_d6.jsonl bt_grid_d5.jsonl"
    if [ -n "$BTX" ]; then                # P1P_BTX: the bt_grid rows (the extended grid's) from btx, by btx's md5 list
        TUNED="d5_SBP2_s8186.jsonl d8_WG_regime_s8186.jsonl d8_SBP2_regime_s8186.jsonl park_s8486.jsonl"
        BTXF="bt_grid_d8.jsonl bt_grid_d6.jsonl bt_grid_d5.jsonl"
    fi
fi
mkdirs() { [ -n "$DRYRUN" ] || mkdir -p $F $R/fits $R/libs; }
mkdirs

# ------------------------------------------------------------------ 0. preflight
{
pre() { step "$@" || { echo "PREFLIGHT FAILED: $1 $(utc)"; echo "exit 1 $(utc)"; exit 1; }; }
pre g_env 0 must "python -c 'import sys, gurobipy; print(sys.prefix, gurobipy.gurobi.version())'; ls -d ../data/nonsynthetic_eu_lv_20261123/extracted/Sim_files_190128_OK_V0/RunDss ../outputs/topology_study/edp_profiles.npz ../data_external/pvgis_oviedo_2019/south.csv standalone/data/edp_profiles.npz" \
    "has $L/g_env.log '(13, 0, 0)' && has $L/g_env.log Topo311 && hasnt $L/g_env.log 'No such file'"
pre g_inputs 0 must "$(copyrefs)" "$(checkrefs)"
if [ $PART = apply ]; then                # tune's rows by their md5 in tune's md5 list; the two tuning files registered
    pre g_tuned 0 must "for f in $TUNED; do cp $T/\$f $F/; grep \" ./\$f\$\" $T/md5_P1T.txt; done" \
        "for f in $TUNED; do [ \"\$(md5sum < $F/\$f | cut -d' ' -f1)\" = \"\$(grep \" ./\$f\$\" $T/md5_P1T.txt | cut -d' ' -f1)\" ] || { echo \"CHECK FAILED: \$f\"; exit 1; }; done; $(registered builder_tol $BTF) && $(registered passive_tol $FLF)"
    if [ -n "$BTX" ]; then                # P1P_BTX: btx's bt_grid rows by their md5 in btx's md5 list
        pre g_btx 0 must "for f in $BTXF; do cp $BTX/\$f $F/; grep \" ./\$f\$\" $BTX/md5_P1X.txt; done" \
            "for f in $BTXF; do [ -s $F/\$f ] && [ \"\$(md5sum < $F/\$f | cut -d' ' -f1)\" = \"\$(grep \" ./\$f\$\" $BTX/md5_P1X.txt | cut -d' ' -f1)\" ] || { echo \"CHECK FAILED: \$f\"; exit 1; }; done"
    fi
fi
pre g_tests 0 must "PTID_P0_STRICT=1 python -B -m pytest -q -p no:cacheprovider -rs $TESTS" \
    "tail -n 1 $L/g_tests.log | grep -Eq '^[0-9]+ passed' && ! tail -n 1 $L/g_tests.log | grep -Eq 'skipped|failed|error|deselected'"
for d in 8 6 5; do
    pre g_set_x0_$d 0 must "python -B $D/preflight.py settings --step x0 --passive-days $d --seeds $SEEDS --arms WG,SB --commit $C" \
        "has $L/g_set_x0_$d.log 'PREFLIGHT PASSED settings step=x0 passive_days=$d penalty=p2 eta_hours=None'"
done
pre g_rows_starts 0 must "python -B $D/preflight.py rows $ST96 --step start --passive-days 5 --expect 96 --start-arm WG" \
    "has $L/g_rows_starts.log 'PREFLIGHT PASSED rows starts_WG_s8186.jsonl step=start passive_days=5 n=96'"
for d in 8 6; do                          # WG's and SB-P2's rows hold the same data (eta); their builder trees (info)
    pre g_same_$d 0 must "$PT samedata --a $(eval echo \$WG$d) --b $(eval echo \$SB$d) --expect 96" \
        "has $L/g_same_$d.log 'SAMEDATA OK: 96 case-points in common'"
    step g_rows_sb$d 0 info "python -B $D/preflight.py rows $(eval echo \$SB$d) --step x0 --passive-days $d --expect 96 --arms SB"
    step g_rows_wg$d 0 info "python -B $D/preflight.py rows $(eval echo \$WG$d) --step x0 --passive-days $d --expect 96 --arms WG"
done
echo "PREFLIGHT PASSED $(utc) commit $C: tests $(tail -n 1 $L/g_tests.log 2>/dev/null)"
} 2>&1 | tee -a $PLOG
[ -n "$DRYRUN" ] || grep -q "^PREFLIGHT PASSED" $PLOG || exit 1

# ------------------------------------------------------------------ TUNE chains
x0run() {                   # LAYOUTS DAYS ARM OUT WORKERS: main_cases run as the 96-case rows ran (phaseW's chains)
    echo "python -B ptid/runs/main_cases.py run --loads edp --layouts $1 --per-seed 2 --limits mid --budget $BUDGET --days $2 --seeds $SEEDS --arms $3 --out $4 --workers $5"
}
x0rows() {                  # ROWS DAYS N ARM: preflight rows x0 at this commit
    echo "python -B $D/preflight.py rows $1 --step x0 --passive-days $2 --expect $3 --arms $4 --commit $C"
}
chain_n3() {
    local rc
    { step n3 $N3W must "$(x0run $L8 5 SB $SB5 $N3W)" "nrows $SB5 96 && hasnt $L/n3.log Traceback" "$SB5" \
      && step n3_rows 0 must "$(x0rows $SB5 5 96 SB)" "has $L/n3_rows.log 'PREFLIGHT PASSED rows d5_SBP2_s8186.jsonl step=x0 passive_days=5 n=96'" \
      && step n3_same 0 must "$PT samedata --a $SB5 --b $ST96 --expect 96" "has $L/n3_same.log 'SAMEDATA OK: 96 case-points in common'" \
      && step n3_settings 0 must "$PT x0settings --a $SB5 --b $SB8 --days 5" "has $L/n3_settings.log 'X0SETTINGS SAME: 96 rows (A) and 96 rows (B)'"; } \
        || { rc=$?; mark n3_bad; return $rc; }
    mark n3_ok
    step n3_readout 0 info "python -B $D/arm_compare.py $SB5 > $R/N3_SBP2_d5.md" "" "$R/N3_SBP2_d5.md"
    local S=$R/sb_repro_d8_s81.jsonl         # SB at this commit against the stored SB-P2 rows of 8190842 (information)
    step n3_sbrepro $SBRW info "python -B ptid/runs/main_cases.py run --loads edp --layouts $L8 --per-seed 1 --limits mid --budget $BUDGET --days 8 --seeds 81 --arms SB --out $S --workers $SBRW && $PT x0trees --a $S --b $SB8 --expect 8; rc=\$?; $PT samedata --a $S --b $SB8 --subset --expect 8 || rc=1; $PT x0settings --a $S --b $SB8 --days 8 || rc=1; exit \$rc" \
        "has $L/n3_sbrepro.log 'X0TREES SAME: 8 of 8 arm trees identical' && has $L/n3_sbrepro.log 'SAMEDATA OK: 8 case-points in common' && has $L/n3_sbrepro.log 'X0SETTINGS SAME: 8 rows (A) and 96 rows (B)'" "$S"
}
chain_n19wg() {
    step n19wg $N19WG must "$(x0run $REGIME 8 WG $RWG $N19WG)" "nrows $RWG 48 && hasnt $L/n19wg.log Traceback" "$RWG" || return $?
    step n19wg_rows 0 must "$(x0rows $RWG 8 48 WG)" "has $L/n19wg_rows.log 'PREFLIGHT PASSED rows d8_WG_regime_s8186.jsonl step=x0 passive_days=8 n=48'" || return $?
    step n19wg_wrong 8 must "python -B $D/wrong_cert_check.py $RWG --workers 8 > $R/N19_WG_wrong_cert.md" \
        "has $R/N19_WG_wrong_cert.md '48 Algorithm 1 rows, 0 probing rows' && hasnt $R/N19_WG_wrong_cert.md 'Traceback|^ +skipped: ' && hasnt $L/n19wg_wrong.log 'Traceback|^ +skipped: '" \
        "$R/N19_WG_wrong_cert.md" || return $?     # (a skipped row is never counted as checked, D4; as closed's checks)
}
chain_n19sb() {
    step n19sb $N19SB must "$(x0run $REGIME 8 SB $RSB $N19SB)" "nrows $RSB 48 && hasnt $L/n19sb.log Traceback" "$RSB" || return $?
    step n19sb_rows 0 must "$(x0rows $RSB 8 48 SB)" "has $L/n19sb_rows.log 'PREFLIGHT PASSED rows d8_SBP2_regime_s8186.jsonl step=x0 passive_days=8 n=48'" || return $?
    local S=$R/wg_repro_d8_s81.jsonl WR=$F/d8_WG_s81.jsonl   # WG at this commit against the stored WG rows of ea6c5b7
    step n19_wgrepro $WGRW info "python -B ptid/runs/main_cases.py run --loads edp --layouts $L8 --per-seed 1 --limits mid --budget $BUDGET --days 8 --seeds 81 --arms WG --out $S --workers $WGRW && $PT x0trees --a $S --b $WR --expect 8; rc=\$?; $PT samedata --a $S --b $WR --subset --expect 8 || rc=1; $PT x0settings --a $S --b $WR --days 8 || rc=1; exit \$rc" \
        "has $L/n19_wgrepro.log 'X0TREES SAME: 8 of 8 arm trees identical' && has $L/n19_wgrepro.log 'SAMEDATA OK: 8 case-points in common' && has $L/n19_wgrepro.log 'X0SETTINGS SAME: 8 rows (A) and 16 rows (B)'" "$S"
}                           # (information, off the critical path: a wall-clock limit can move a tree, review F9)
btgrid() {                  # DAYS REF: builder_tol's registered grid on the tuning cases, every tol-0 tree reproduced
    step bt$1 1 must "$BT run --seeds $TSEEDS --days $1 --grid --check $2 --require-check --out $R/bt_grid_d$1.jsonl" \
        "has $L/bt$1.log 'BUILDER_TOL RUN DONE: 48 case-points, mode grid, passive data; 48 reproduced'" "$R/bt_grid_d$1.jsonl"
}
chain_bt() {
    btgrid 8 $SB8 || return $?
    btgrid 6 $SB6 || return $?
    waitmark n3_ok n3_bad || return $?
    btgrid 5 $SB5 || return $?
    step bt_choose 0 must "$BT choose $R/bt_grid_d8.jsonl $R/bt_grid_d6.jsonl $R/bt_grid_d5.jsonl --out $R/bt_tol_P1.json > $R/bt_choose_P1.md; rc=\$?; tail -n 3 $R/bt_choose_P1.md; exit \$rc" \
        "$(registered builder_tol $R/bt_tol_P1.json)" "$R/bt_tol_P1.json $R/bt_choose_P1.md" || return $?
    step bt_table 0 must "$BT table $R/bt_grid_d8.jsonl $R/bt_grid_d6.jsonl $R/bt_grid_d5.jsonl --tol-file $R/bt_tol_P1.json > $R/bt_table_P1.md" \
        "has $R/bt_table_P1.md original" "$R/bt_table_P1.md" || return $?
}
chain_park() {
    step park 1 must "$PT run --seeds $HSEEDS --days 8,6,5 --methods park --out $R/park_s8486.jsonl" \
        "has $L/park.log 'PASSIVE_TOL RUN DONE: 144 case-points, methods park' && nrows $R/park_s8486.jsonl 144" "$R/park_s8486.jsonl" || return $?
}
chain_fl() {                # I: shard I of FLK: the original rows (fits saved), then the grid (fits reused, libraries)
    step fl$1_orig 1 must "$PT run --seeds $TSEEDS --days 8,6,5 --shard $1/$FLK --save-fits $R/fits --out $R/fl_orig_$1.jsonl" \
        "has $L/fl$1_orig.log 'PASSIVE_TOL RUN DONE' && hasnt $L/fl$1_orig.log Traceback" "$R/fl_orig_$1.jsonl" || return $?
    step fl$1_grid 1 must "$PT grid --seeds $TSEEDS --days 8,6,5 --shard $1/$FLK --save-fits $R/fits --libs $R/libs --out $R/fl_grid_$1.jsonl" \
        "has $L/fl$1_grid.log 'PASSIVE_TOL GRID DONE' && hasnt $L/fl$1_grid.log Traceback" "$R/fl_grid_$1.jsonl" || return $?
}
for i in $FLI; do eval "chain_fl$i() { chain_fl $i; }"; done
X0="$SB8 $SB6 $SB5 $WG8 $WG6"
final_tune() {
    local rc=0 o g
    o=$(for i in $FLI; do echo -n "$R/fl_orig_$i.jsonl "; done); g=$(for i in $FLI; do echo -n "$R/fl_grid_$i.jsonl "; done)
    step fl_count 0 must "cat $o | grep -c .; cat $g | grep -c ." "nrows '$o' 144 && nrows '$g' 144" || return 1
    step fl_choose 0 must "$PT choose $g --libs $R/libs --out $R/flynn_tune_P1.json > $R/flynn_choose_P1.md; rc=\$?; tail -n 3 $R/flynn_choose_P1.md; exit \$rc" \
        "$(registered passive_tol $R/flynn_tune_P1.json)" "$R/flynn_tune_P1.json $R/flynn_choose_P1.md" || rc=1
    step same_fl 0 must "$PT samedata --a $o --b $R/bt_grid_d8.jsonl $R/bt_grid_d6.jsonl $R/bt_grid_d5.jsonl --expect 144" \
        "has $L/same_fl.log 'SAMEDATA OK: 144 case-points in common'" || rc=1
    step same_fl_grid 0 must "$PT samedata --a $g --b $o --expect 144" "has $L/same_fl_grid.log 'SAMEDATA OK: 144 case-points in common'" || rc=1
    step same_n19 0 must "$PT samedata --a $RWG --b $RSB --expect 48" "has $L/same_n19.log 'SAMEDATA OK: 48 case-points in common'" || rc=1
    step n19_settings 0 must "$PT x0settings --a $RWG --b $WG8 --days 8 && $PT x0settings --a $RSB --b $SB8 --days 8" \
        "[ \$(grep -c 'X0SETTINGS SAME: 48 rows (A) and 96 rows (B)' $L/n19_settings.log) = 2 ]" || rc=1
    step table_tuning 0 must "$PT table $o --bt $R/bt_grid_d8.jsonl $R/bt_grid_d6.jsonl $R/bt_grid_d5.jsonl --tol-file $R/bt_tol_P1.json --x0 $X0 --starts $ST96 --common > $R/P1T_table_tuning.md" \
        "has $R/P1T_table_tuning.md 'case-points (common to every method)'" "$R/P1T_table_tuning.md" || rc=1
    step table_all 0 must "$PT table $o $R/park_s8486.jsonl --bt $R/bt_grid_d8.jsonl $R/bt_grid_d6.jsonl $R/bt_grid_d5.jsonl --x0 $X0 --starts $ST96 --x0-builders > $R/P1T_table_all.md" \
        "has $R/P1T_table_all.md 'MAST accuracy'" "$R/P1T_table_all.md" || rc=1
    step table_n19 0 must "$PT table --x0 $RWG $RSB --x0-builders > $R/N19_table_P1T.md && python -B $D/arm_compare.py $RWG $RSB > $R/N19_arm_compare_P1T.md" \
        "has $R/N19_table_P1T.md 'MAST accuracy' && has $R/N19_arm_compare_P1T.md Solver" "$R/N19_table_P1T.md $R/N19_arm_compare_P1T.md" || rc=1
    return $rc
}

# ------------------------------------------------------------------ APPLY chains
chain_abt() {               # the committed tolerances on the 96 at each length and on the regime panel (tol 0 reproduced)
    local d ref
    for d in 8 6 5; do
        ref=$(eval echo \$SB$d)
        step abt$d 1 must "$BT run --seeds $SEEDS --days $d --tol-file $BTF --check $ref --require-check --out $R/bt_apply_d$d.jsonl" \
            "has $L/abt$d.log 'BUILDER_TOL RUN DONE: 96 case-points, mode apply, passive data; 96 reproduced'" "$R/bt_apply_d$d.jsonl" || return $?
    done
    step abt19 1 must "$BT run --seeds $SEEDS --layouts $REGIME --days 8 --tol-file $BTF --check $RSB --require-check --out $R/bt_apply_regime_d8.jsonl" \
        "has $L/abt19.log 'BUILDER_TOL RUN DONE: 48 case-points, mode apply, passive data; 48 reproduced'" "$R/bt_apply_regime_d8.jsonl" || return $?
}
chain_afl() {               # I: shard I of AFK on 84-86: calibrated + original rows (new fits; tune has none for 84-86)
    step afl$1 1 must "$PT apply --seeds $HSEEDS --days 8,6,5 --tune-file $FLF --with-original --fits $T/fits --save-fits $R/fits --shard $1/$AFK --out $R/fl_apply_$1.jsonl" \
        "has $L/afl$1.log 'PASSIVE_TOL APPLY DONE' && hasnt $L/afl$1.log Traceback" "$R/fl_apply_$1.jsonl" || return $?
}
chain_ain() {               # I: shard I of INK on 81-83 (in-sample): calibrated rows from tune's fits (read only)
    step ain$1 1 must "$PT apply --seeds $TSEEDS --days 8,6,5 --tune-file $FLF --fits $T/fits --shard $1/$INK --out $R/fl_insample_$1.jsonl" \
        "has $L/ain$1.log 'PASSIVE_TOL APPLY DONE' && hasnt $L/ain$1.log Traceback" "$R/fl_insample_$1.jsonl" || return $?
}
for i in $AFI; do eval "chain_afl$i() { chain_afl $i; }"; done
for i in $INI; do eval "chain_ain$i() { chain_ain $i; }"; done
final_apply() {
    local rc=0 a n b
    a=$(for i in $AFI; do echo -n "$R/fl_apply_$i.jsonl "; done); n=$(for i in $INI; do echo -n "$R/fl_insample_$i.jsonl "; done)
    b="$R/bt_apply_d8.jsonl $R/bt_apply_d6.jsonl $R/bt_apply_d5.jsonl"
    step fl_count 0 must "cat $a | grep -c .; cat $n | grep -c .; cat $T/fl_orig_[0-9]*.jsonl | grep -c ." \
        "nrows '$a' 144 && nrows '$n' 144 && nrows '$T/fl_orig_[0-9]*.jsonl' 144" || return 1
    step same_afl 0 must "$PT samedata --a $a $F/park_s8486.jsonl --b $b --subset --expect 144" "has $L/same_afl.log 'SAMEDATA OK: 144 case-points in common'" || rc=1
    step same_ain 0 must "$PT samedata --a $n --b $F/bt_grid_d8.jsonl $F/bt_grid_d6.jsonl $F/bt_grid_d5.jsonl --expect 144" \
        "has $L/same_ain.log 'SAMEDATA OK: 144 case-points in common'" || rc=1
    step table_heldout 0 must "$PT table $a $F/park_s8486.jsonl --bt $b --tol-file $BTF --x0 $X0 --starts $ST96 --tune-file $FLF --common > $R/P1A_table_heldout.md" \
        "has $R/P1A_table_heldout.md 'case-points (common to every method), seeds [84, 85, 86]'" "$R/P1A_table_heldout.md" || rc=1
    step table_insample 0 must "$PT table $n $T/fl_orig_[0-9]*.jsonl --bt $F/bt_grid_d8.jsonl $F/bt_grid_d6.jsonl $F/bt_grid_d5.jsonl --tol-file $BTF --x0 $X0 --starts $ST96 --tune-file $FLF --common > $R/P1A_table_insample.md" \
        "has $R/P1A_table_insample.md 'case-points (common to every method), seeds [81, 82, 83]'" "$R/P1A_table_insample.md" || rc=1
    step table_all 0 must "$PT table $a $n $F/park_s8486.jsonl --bt $b --tol-file $BTF --x0 $X0 --starts $ST96 --tune-file $FLF > $R/P1A_table_all.md" \
        "has $R/P1A_table_all.md 'MAST accuracy'" "$R/P1A_table_all.md" || rc=1
    step table_n19 0 must "$PT table --bt $R/bt_apply_regime_d8.jsonl --tol-file $BTF --x0 $RWG $RSB > $R/N19_table_P1A.md" \
        "has $R/N19_table_P1A.md 'RNJ-t'" "$R/N19_table_P1A.md" || rc=1
    return $rc
}

# ------------------------------------------------------------------ the chains, then the final readouts
echo "chains $CHAINS start $(utc)"
for c in $CHAINS; do if [ -n "$DRYRUN" ]; then run_chain $c; else run_chain $c & sleep 5; fi; done
wait
echo "all chains ended $(utc): $(for c in $CHAINS; do echo -n "$c "; [ -n "$DRYRUN" ] || grep -h '^exit\|^stopped' $R/chain_$c.log | tail -n 1 | cut -d' ' -f1-2 | tr '\n' ' '; done)"
chain_final() {
    local rc=0
    final_$PART || rc=1
    step reuse_starts 0 must "python -B $D/preflight.py rows $ST96 --step start --passive-days 5 --expect 96 --start-arm WG" \
        "md5is $ST96 56dc5a42aefbcff3202130ae0b78c7af && has $L/reuse_starts.log 'PREFLIGHT PASSED rows starts_WG_s8186.jsonl step=start passive_days=5 n=96'" || rc=1
    step md5_all 0 must "cd $R && find . -type f ! -name .used ! -name .slot.lock ! -name .stop_p1p ! -name '.n3_*' ! -name md5_$TAG.txt ! -name phaseP1passive.log -print0 | sort -z | xargs -0 md5sum > $R/md5_$TAG.txt; wc -l < $R/md5_$TAG.txt" || rc=1
    return $rc
}
run_chain final
[ -n "$DRYRUN" ] && exit 0
bad=$(for c in $CHAINS final; do [ "$(grep -h '^exit\|^stopped' $R/chain_$c.log 2>/dev/null | tail -n 1 | cut -d' ' -f1-2)" = "exit 0" ] || echo -n "$c "; done)
infobad=$(grep -h '^  end .* exit [1-9][0-9]* (info)$' $R/chain_*.log 2>/dev/null | sed 's/^.*\[\(.*\)\] exit \([0-9]*\).*$/\1 (exit \2)/' | tr '\n' ' ')
echo "P1 passive $PART ended $(utc): ${bad:+NOT CLEAN: $bad}${bad:-every chain exit 0}; info steps with exit != 0: ${infobad:-none}; md5 of $(wc -l < $R/md5_$TAG.txt) outputs in $R/md5_$TAG.txt"
