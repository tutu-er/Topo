#!/bin/bash
# WGT pilot on development seed 81 (2026-12-19; the user: "Just use WG, but give solver more time"). WGT = main_cases
# arm WG with node_seconds 3600 and first_seconds 3600 (XC's per-node limit; Gurobi stops when it proves, so the limit
# binds only on hard nodes); the DUAL gets the same two limits by leader_fixed --dual-limits WGT (its loop stays WG's).
# The hourly probing loop is not changed. WG's stored rows are the reference: every topology solve WG stopped was a
# node MIQP at 240 s (generation or swap; no first-tree or Re-selection MIQP stopped in these cases). A pilot, never a
# result: nothing is adopted or frozen; no seed above 92 is built; no EDP case is run.
#
# Code $WGT_COMMIT (branch exp/wgt_20261219 = exp/p1_20261218 9bdb0ab + WGT) in ~/Topo_WGT (WGT_TOPO), read only.
# Inputs (read only, md5 checked, never written): ~/runs/WGS/d8_WG_s81.jsonl, d6_WG_s81.jsonl (WG's x + 0 rows),
# ~/runs/WGS/starts_WG_s8186.jsonl (WG's 96 starts), P0S-1's 4 corrected-world days ~/runs/P0S/x5_WG_bat_s81.jsonl and
# their starts starts_WG_s81sub.jsonl (md5 only: read by no step), and P0S-2's DUAL of those days
# ~/runs/P0S/smoke2/end_WG_P0S1days_s81.json (--loop-arm WG --certs --whole-tree --audit: the 5 + 1 reference).
# Outputs: only new files under the run dir R (~/runs/WGT/pilot or ~/runs/WGT/pilot<N>).
#   x8    8 + 0, WGT, on A2p_1_n74 and M2p_1_n74 (node MIQPs stopped under WG) and A1_0, M1_0 (none stopped: controls,
#         their trees should be WG's); phaseWGS.sh's command with --arms WGT --names; preflight rows (x0) after.
#   x6    6 + 0, WGT, on N0_0, M1_0, M2s_0, M2s_1, A2p_1, M0_1, M2p_0, M2p_1, M0_0 (stopped under WG) and A1_0, A2s2_0
#         (controls); preflight rows after.
#   s5    the 5 + 0 starts, WGT (day_replay starts cases:dev:L8:81:2:WGT, PTID_ETA_HOURS=120, --days 6, as phaseWGS.sh
#         made starts_WG_s8186.jsonl) on A2p_1, A2p_0, M2p_0, M2p_1, M2s_1, M2s_0, M0_0, M1_0 (stopped under WG) and A1_0,
#         N0_0 (controls); preflight rows (start, --start-arm WGT) after.
#   dual  DUAL with --dual-limits WGT on P0S-1's 4 days (M2p_1, M2p_0, M2s_0, A2p_0), otherwise phaseP0smoke.sh's dualp
#         command; preflight rows --end --dual-limits WGT after.
#   final (0 slots, after every chain) wgt_readout.py against WG's stored rows: per case MAST first, then right paths,
#         behind cabinets, cabinet lines, false lines; tree identical; topology solves stopped before / after with the
#         largest gap in H; each solve stopped under WG and WGT's solve in its place (proved: its seconds); wall time per
#         case and job-h (WGT_pilot_s81.md, WGT_pilot_s81.json); md5 of every output (md5_WGT.txt).
# About 13 job-h if every previously stopped solve proves at once (WG's own times on these cases: 8 + 0 1.4, 6 + 0
# 4.3, 5 + 0 6.1, 5 + 1 1.3) and at most about 44 job-h on the same search paths (31 stopped node MIQPs, each up to
# 3600 s in place of 240 s: 8 + 0 +3.7, 6 + 0 +12.1, 5 + 0 +14.0, 5 + 1 +0.9). 29 processes at most (4 + 11 + 10 + 4):
# at SLOTS=29 every step runs at once and the wall time is the longest case, between about 1.2 h (M2p_1's start, 73 min
# under WG) and about 5 h (its four stopped node MIQPs each to 3600 s).
#
# Checkout (made once; SETUP=1 makes it if WGT_TOPO does not exist, and never touches it if it does; the branch must be
# pushed first):
#   git -C ~/Topo fetch -q origin exp/wgt_20261219 && git -C ~/Topo worktree add --detach ~/Topo_WGT $WGT_COMMIT
#   ln -s ~/Topo/data ~/Topo_WGT/data; ln -s ~/Topo/outputs ~/Topo_WGT/outputs
#   mkdir -p ~/Topo_WGT/data_external/pvgis_oviedo_2019; cp ~/Topo/data_external/pvgis_oviedo_2019/*.csv there
#   cd ~/Topo_WGT/topology_study/standalone && python setup_data.py
# Launch (an existing run dir with files other than this script and its log is refused before anything is written):
#   RD=~/runs/WGT/pilot; mkdir -p $RD && cp pilotWGT.sh $RD/ && WGT_DIR=$RD WGT_COMMIT=<commit> SETUP=1 \
#   nohup bash $RD/pilotWGT.sh > $RD/pilotWGT.log 2>&1 &
#   (DRYRUN=1 prints every step and writes nothing; SLOTS=N our processes at most, default 29, at least 11; CHAINS a
#   subset of "x8 x6 s5 dual"; pause: touch $RD/.stop_wgt, each chain stops before its next step that takes slots)
# Scheduler test, once before the launch: SCHEDTEST=1 bash pilotWGT.sh (about 5 min; a new mktemp directory and a lock
# of its own: three 1-slot steps of 90 s at SLOTS=2; it ends "SCHEDULER TEST PASSED", exit 0, or "... FAILED", exit 1).
# Slots (phaseWGS.sh's and the P1 scripts' gate): a step takes its processes as slots, ours at most SLOTS and the box's
# busy python processes + the step's at most 62 (load at most 64), checked under the W queues' lock ~/runs/W/.slot.lock,
# opened read only; without it the script refuses to start (no lock of our own). Each case is solved alone, one thread
# per solve; worker counts change no row.
# 0. PREFLIGHT (nothing else starts unless it passes): the checkout (commit, clean, the data links, standalone data),
#    Gurobi 13.0.0, the inputs by md5, pytest (PTID_PENALTY=p2, PTID_P0_STRICT=1: every test passes, nothing skipped,
#    failed or deselected) of test_wgt.py and the test files WGT touched or relies on, preflight.py settings for x + 0
#    (arms WGT,WG; eta unset), the start (--start-arm WGT, eta 120) and the DUAL end (eta 120, P0S-1's days).
# Logs: chain_<name>.log (ends "exit 0" / "exit 1" / "stopped"), logs/<step>.log, chain_preflight.log, pilotWGT.log
# (its last line: "WGT pilot ended <UTC>: every chain exit 0" or "NOT CLEAN: <chains>", the row counts, the readout).
HOMEDIR=${WGT_HOME:-/home/ubuntu}       # (WGT_HOME: a local DRYRUN test only)
TOPO=${WGT_TOPO:-$HOMEDIR/Topo_WGT}
TS=$TOPO/topology_study
WR=$HOMEDIR/runs/WGT
R=${WGT_DIR:-$WR/pilot}
SLOTS=${SLOTS:-29}; BOX=62; HOLD=90; MAXN=11    # MAXN: the largest step's processes (x6, 11 cases)
GATE=$HOMEDIR/runs/W/.slot.lock         # the box gate: the W queues' lock (opened read only; no lock of our own)
D=experiments/node_miqp/diagnostics
ETA=120                                 # PTID_ETA_HOURS of the 5 + 0 starts and the DUAL (24 x 5 passive days, D10)
L8=A1,A2s2,A2p,N0,M1,M2s,M2p,M0
B="--limits mid --budget 12,2000,30000,20000"
DEV="--loads edp --layouts $L8 --per-seed 2 $B"
REF8=$HOMEDIR/runs/WGS/d8_WG_s81.jsonl; REF6=$HOMEDIR/runs/WGS/d6_WG_s81.jsonl
S96=$HOMEDIR/runs/WGS/starts_WG_s8186.jsonl
PL=$HOMEDIR/runs/P0S/x5_WG_bat_s81.jsonl; ST4=$HOMEDIR/runs/P0S/starts_WG_s81sub.jsonl
EN2=$HOMEDIR/runs/P0S/smoke2/end_WG_P0S1days_s81.json
nm() { local x out=; for x in "$@"; do out=$out${out:+,}main_edp_dev_${x}_s81; done; echo $out; }
D8N=$(nm A2p_1_n74 M2p_1_n74 A1_0_n52 M1_0_n52)
D6N=$(nm N0_0_n55 M1_0_n52 M2s_0_n68 M2s_1_n68 A2p_1_n74 M0_1_n55 M2p_0_n74 M2p_1_n74 M0_0_n55 A1_0_n52 A2s2_0_n68)
S5N=$(nm A2p_1_n74 A2p_0_n74 M2p_0_n74 M2p_1_n74 M2s_1_n68 M2s_0_n68 M0_0_n55 M1_0_n52 A1_0_n52 N0_0_n55)
X8=$R/d8_WGT_s81.jsonl; X6=$R/d6_WGT_s81.jsonl; S5=$R/starts_WGT_s81.jsonl; EN=$R/end_WGT_P0S1days_s81.json
L=$R/logs
utc() { date -u +%FT%TZ; }

# ------------------------------------------------------------------ helpers (as phaseP1closed.sh; checks inside steps)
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
        [ -e $R/.stop_wgt ] && return 2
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
    if [ "$n" -gt 0 ]; then take "$n" || { echo "stopped before $name $(utc) (.stop_wgt)"; return 2; }; fi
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
    chain_go $1; rc=$?
    case $rc in 0) echo "exit 0 $(utc)" ;; 2) echo "stopped $(utc) (.stop_wgt)" ;; *) echo "exit 1 $(utc)" ;; esac
}
run_chain() {               # NAME: the chain with its log chain_NAME.log (DRYRUN: printed)
    if [ -n "$DRYRUN" ]; then chain_body $1; else chain_body $1 > $R/chain_$1.log 2>&1; fi
}
[ -n "$WGT_LIB" ] && return 0 2>/dev/null          # (tests of the helpers source the file up to here)

# ------------------------------------------------------------------ SCHEDTEST=1: the slot scheduler for real (header)
if [ -n "$SCHEDTEST" ]; then
    [ -z "$DRYRUN" ] || { echo "SCHEDTEST runs the scheduler for real: not with DRYRUN"; exit 1; }
    R=$(mktemp -d "${TMPDIR:-/tmp}/wgt_sched.XXXXXX") || exit 1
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
        last=$(sort -n $R/b1 $R/b2 $R/b3 | tail -n 1)
        ended=$(sort -n $R/e1 $R/e2 $R/e3 | head -n 1)
        echo "most at once $most (at most $SLOTS); the third start $((last - ended)) s after the first end; .used $(cat $R/.used)"
        [ "$most" -le $SLOTS ] && [ "$most" -ge 2 ] || { echo "CHECK FAILED: $most steps at once, not 2 (1: the box had no room for a second?)"; ok=; }
        [ $last -ge $ended ] || { echo "CHECK FAILED: the third step started before a slot was free"; ok=; }
        [ "$(cat $R/.used)" = 0 ] || { echo "CHECK FAILED: .used is $(cat $R/.used) after the steps, not 0"; ok=; }
    fi
    if [ -n "$ok" ]; then echo "SCHEDULER TEST PASSED $(utc) ($R)"; exit 0; else echo "SCHEDULER TEST FAILED $(utc) ($R)"; exit 1; fi
fi

# ------------------------------------------------------------------ checkout and environment
case "$R" in $WR/pilot|$WR/pilot[0-9]*) ;; *) echo "WGT_DIR must be $WR/pilot or $WR/pilot<N>"; exit 1 ;; esac
[ -n "$WGT_COMMIT" ] || { echo "give WGT_COMMIT (the head of exp/wgt_20261219, pushed)"; exit 1; }
case "$TOPO" in $HOMEDIR/Topo_WGT|$HOMEDIR/Topo_WGT[0-9]*) ;; *) echo "WGT_TOPO must be $HOMEDIR/Topo_WGT or $HOMEDIR/Topo_WGT<N>"; exit 1 ;; esac
[ "$SLOTS" -ge $MAXN ] 2>/dev/null || { echo "SLOTS=$SLOTS: give at least $MAXN (the largest step's processes)"; exit 1; }
ALL="x8 x6 s5 dual"
CHAINS=$(echo ${CHAINS:-$ALL})
for c in $CHAINS; do case " $ALL " in *" $c "*) ;; *) echo "unknown chain $c (the chains: $ALL)"; exit 1 ;; esac; done
[ -z "$(echo $CHAINS | tr ' ' '\n' | sort | uniq -d)" ] || { echo "a chain named twice in CHAINS"; exit 1; }
[ -f "$GATE" ] && [ -r "$GATE" ] || { echo "REFUSED: no readable $GATE (the W queues' lock, the box gate the P1 scripts share; no lock of our own); nothing runs"; exit 1; }
{ source ~/miniconda3/etc/profile.d/conda.sh && conda activate Topo311; } 2>/dev/null || [ -n "$DRYRUN" ] \
    || { echo "no conda env Topo311"; exit 1; }
if [ -n "$SETUP" ] && [ -z "$DRYRUN" ] && [ ! -e $TOPO ]; then
    git -C $HOMEDIR/Topo fetch -q origin exp/wgt_20261219 \
        && git -C $HOMEDIR/Topo worktree add --detach $TOPO $WGT_COMMIT || { echo "SETUP FAILED"; exit 1; }
    ln -s $HOMEDIR/Topo/data $TOPO/data && ln -s $HOMEDIR/Topo/outputs $TOPO/outputs \
        && mkdir -p $TOPO/data_external/pvgis_oviedo_2019 \
        && cp $HOMEDIR/Topo/data_external/pvgis_oviedo_2019/*.csv $TOPO/data_external/pvgis_oviedo_2019/ \
        && (cd $TS/standalone && python setup_data.py) || { echo "SETUP FAILED"; exit 1; }
fi
cd $TS || exit 1
[ ${#WGT_COMMIT} -ge 7 ] && case $(git rev-parse HEAD) in $WGT_COMMIT*) true ;; *) false ;; esac \
    || { echo "checkout $TS is at $(git rev-parse --short=8 HEAD), not $WGT_COMMIT"; exit 1; }
[ -z "$(git status --porcelain --untracked-files=no)" ] || { echo "checkout is dirty"; exit 1; }
C=$(git rev-parse HEAD)
export OMP_NUM_THREADS=1 MKL_NUM_THREADS=1 OPENBLAS_NUM_THREADS=1 PYTHONIOENCODING=utf-8 PYTHONPATH=$TS PTID_PENALTY=p2
unset PTID_ETA_HOURS PTID_BUILDER_TOL PTID_P0_PREFLIGHT PTID_P0_STRICT
if [ -z "$DRYRUN" ]; then
    if [ -d $R ] && [ -n "$(ls -A $R | grep -v '^pilotWGT\.\(sh\|log\)$')" ]; then
        echo "$R holds files of an earlier try: give WGT_DIR=$WR/pilot<N>"; exit 1
    fi
    mkdir -p $R $L; echo 0 > $R/.used
    PLOG=$R/chain_preflight.log
else
    PLOG=/dev/null
fi
TESTS="test_wgt test_p0_dual_short test_p0_preflight test_p0_integration test_p0_e2_arms test_wgs_select_price test_phase_r
 test_xd_simplify_arms test_leader_fixed"
TESTS=$(for t in $TESTS; do echo -n "ptid/tests/$t.py "; done)

# ------------------------------------------------------------------ 0. preflight
{
echo "start $(utc) WGT pilot, commit $C, run dir $R, slots $SLOTS (box $BOX), gate lock $GATE"
echo "chains $CHAINS"
pre() { step "$@" || { echo "PREFLIGHT FAILED: $1 $(utc)"; echo "exit 1 $(utc)"; exit 1; }; }
pre g_env 0 must "python -c 'import sys, gurobipy; print(sys.prefix, gurobipy.gurobi.version())'; ls -d ../data/nonsynthetic_eu_lv_20261123/extracted/Sim_files_190128_OK_V0/RunDss ../outputs/topology_study/edp_profiles.npz ../data_external/pvgis_oviedo_2019/south.csv standalone/data/edp_profiles.npz" \
    "has $L/g_env.log '(13, 0, 0)' && has $L/g_env.log Topo311 && hasnt $L/g_env.log 'No such file'"
pre g_inputs 0 must "md5sum $REF8 $REF6 $S96 $PL $ST4 $EN2" \
    "md5is $REF8 4160c74a8a9c8b909f94abb0ba20e235 && nrows $REF8 16 && md5is $REF6 ef928de87fa0fdbd5ec58020c44f8e90 && nrows $REF6 16 && md5is $S96 56dc5a42aefbcff3202130ae0b78c7af && nrows $S96 96 && md5is $PL e13fed869902b3863370bfa6b305ec37 && nrows $PL 4 && md5is $ST4 ef7130dd4569f53b5625c7f6410a9b80 && nrows $ST4 4 && md5is $EN2 ba7950f85ac79041d8e8c96192a7064d"
pre g_tests 0 must "PTID_P0_STRICT=1 python -B -m pytest -q -p no:cacheprovider -rs $TESTS" \
    "tail -n 1 $L/g_tests.log | grep -Eq '^[0-9]+ passed' && ! tail -n 1 $L/g_tests.log | grep -Eq 'skipped|failed|error|deselected'"
pre g_set_x0 0 must "python -B $D/preflight.py settings --step x0 --passive-days 8 --seeds 81 --arms WGT,WG --commit $C" \
    "has $L/g_set_x0.log 'PREFLIGHT PASSED settings step=x0 passive_days=8 penalty=p2 eta_hours=None world=battery v1 kind=proposed arms=WGT,WG commit=$C'"
pre g_set_start 0 must "PTID_ETA_HOURS=$ETA python -B $D/preflight.py settings --step start --passive-days 5 --seeds 81 --start-arm WGT --commit $C" \
    "has $L/g_set_start.log 'PREFLIGHT PASSED settings step=start passive_days=5 penalty=p2 eta_hours=$ETA world=battery v1 kind=proposed arms=- commit=$C'"
pre g_set_end 0 must "PTID_ETA_HOURS=$ETA python -B $D/preflight.py settings --step end --passive-days 5 --seeds 81 --kind proposed --start-arm WG --input $PL --commit $C" \
    "has $L/g_set_end.log 'PREFLIGHT PASSED settings step=end passive_days=5 penalty=p2 eta_hours=$ETA world=battery v1 kind=proposed arms=- commit=$C'"
pre g_rows_p0s1 0 must "python -B $D/preflight.py rows $PL --step day --passive-days 5 --expect 4 --start-arm WG --kind proposed --end $EN2 --loop-arm WG" \
    "has $L/g_rows_p0s1.log 'PREFLIGHT PASSED rows x5_WG_bat_s81.jsonl step=day passive_days=5 n=4 kind=proposed worlds=battery:4 end=end_WG_P0S1days_s81.json loop=WG'"
echo "PREFLIGHT PASSED $(utc) commit $C"
} 2>&1 | tee -a $PLOG
[ "${PIPESTATUS[0]}" = 0 ] || exit 1

# ------------------------------------------------------------------ the chains
x0() {                      # NAME DAYS NAMES FILE N
    local g=$1 X=$4 n=$5
    step $g $n must "python -B ptid/runs/main_cases.py run $DEV --days $2 --seeds 81 --arms WGT --names $3 --out $X --workers $n" \
        "nrows $X $n && has $L/$g.log '$n feeders to run' && hasnt $L/$g.log Traceback" "$X" || return $?
    step ${g}_rows 0 must "python -B $D/preflight.py rows $X --step x0 --passive-days $2 --expect $n --arms WGT --commit $C" \
        "has $L/${g}_rows.log 'PREFLIGHT PASSED rows ${X##*/} step=x0 passive_days=$2 n=$n'"
}
starts() {
    step s5 10 must "PTID_ETA_HOURS=$ETA python -B $D/day_replay.py starts cases:dev:$L8:81:2:WGT $S5 10 1 $S5N --days 6" \
        "nrows $S5 10 && has $L/s5.log '10 starts to rebuild' && hasnt $L/s5.log Traceback" "$S5" || return $?
    step s5_rows 0 must "python -B $D/preflight.py rows $S5 --step start --passive-days 5 --expect 10 --start-arm WGT --commit $C" \
        "has $L/s5_rows.log 'PREFLIGHT PASSED rows ${S5##*/} step=start passive_days=5 n=10 kind=proposed worlds=battery:10'"
}
dual() {
    step dual 4 must "PTID_ETA_HOURS=$ETA python -B $D/leader_fixed.py $EN $PL --dual --arms D --loop-arm WG --certs --whole-tree --audit --dual-limits WGT --workers 4" \
        "has $L/dual.log 'written $EN 4' && hasnt $L/dual.log Traceback" "$EN" || return $?
    step dual_end 0 must "python -B $D/preflight.py rows $PL --step day --passive-days 5 --expect 4 --start-arm WG --kind proposed --end $EN --loop-arm WG --dual-limits WGT" \
        "has $L/dual_end.log 'PREFLIGHT PASSED rows x5_WG_bat_s81.jsonl step=day passive_days=5 n=4 kind=proposed worlds=battery:4 end=${EN##*/} loop=WG dual_limits=WGT'"
}
chain_final() {             # 0 slots: the readout on what the chains wrote, the md5 list
    local new= rc=0
    [ -s $X8 ] && new="$new d8=$X8"; [ -s $X6 ] && new="$new d6=$X6"
    [ -s $S5 ] && new="$new starts=$S5"; [ -s $EN ] && new="$new end=$EN"
    [ -n "$new$DRYRUN" ] || { echo "no WGT output to read"; return 1; }
    step readout 0 must "python -B $D/wgt_readout.py --ref d8=$REF8 d6=$REF6 starts=$S96 end=$EN2 --new${new:- d8=$X8 d6=$X6 starts=$S5 end=$EN} --json $R/WGT_pilot_s81.json > $R/WGT_pilot_s81.md" \
        "grep -q '^# WGT pilot readout' $R/WGT_pilot_s81.md" "$R/WGT_pilot_s81.md $R/WGT_pilot_s81.json" || rc=1
    step md5 0 must "cd $R && find . -type f ! -name '.*' ! -name pilotWGT.log ! -name chain_final.log ! -name md5_WGT.txt ! -path ./logs/md5.log -print0 | sort -z | xargs -0 md5sum > $R/md5_WGT.txt; wc -l < $R/md5_WGT.txt" || rc=1
    return $rc
}
chain_go() {
    case $1 in
        x8) x0 x8 8 $D8N $X8 4 ;;
        x6) x0 x6 6 $D6N $X6 11 ;;
        s5) starts ;;
        dual) dual ;;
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
echo "WGT pilot ended $(utc): ${bad:+NOT CLEAN: $bad}${bad:-every chain exit 0}; rows 8 + 0 $(cnt $X8)/4, 6 + 0 $(cnt $X6)/11, 5 + 0 starts $(cnt $S5)/10, DUAL ends $(ends $EN)/4; readout $R/WGT_pilot_s81.md; md5 of $(cnt $R/md5_WGT.txt) outputs in $R/md5_WGT.txt"
