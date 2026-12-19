#!/bin/bash
# E2P: PROP's ablations (2026-12-19; the user: "We should do ablation as fast as possible, to check the method"). PROP =
# the code arm WGT (the user's name; WG with 3600 s per node MIQP and for the first tree's MIQP). E2's design (PAPER_PLAN
# E2, one batch) with PROP's limits in every arm: each main_cases run holds the 4 arms of a case in one row, run one
# after another in the same worker: WGT (PROP), W0T (PROP - node price), W0NT (PROP - node price - Re-selection),
# WGBT (PROP - node MIQP at nodes of more than K = 9 children; end steps as WGB). W0T, W0NT, WGBT = E2's W0, W0N, WGB
# with WGT's two limits (exp/prop_abl_20261219: main_cases, preflight, test_wgt). The 96 dev cases at 8 + 0 and 6 + 0;
# the same cases, days, budgets and commands as WG's 96-case rows (phaseWGS.sh), with --arms WGT,W0T,W0NT,WGBT. Seed 81
# first (both points), then seeds 82-86 one by one, so the first readout comes early. Dev seeds 81-86 only; no seed
# above 92 is built; nothing is adopted or frozen. Recorded in EXPERIMENTS.md before any row.
#
# Code $E2P_COMMIT (branch exp/prop_abl_20261219) in ~/Topo_E2P (E2P_TOPO; SETUP=1 makes it if it does not exist and
# never touches it if it does: git -C ~/Topo fetch origin exp/prop_abl_20261219, worktree add --detach, the data and
# outputs links, the pvgis csv files, standalone/setup_data.py).
# Inputs (read only, md5 checked): WG's stored rows ~/runs/WGS/d8_WG_s81.jsonl (16), d8_WG_s8286.jsonl (80),
# d6_WG_s81.jsonl (16), d6_WG_s8286.jsonl (80): the case list of the merge, and arm WG (PROP - longer limits, another
# batch) beside the batch's arms in the readout.
# Outputs: only new files under the run dir R (~/runs/E2P/run or ~/runs/E2P/run<N>).
#   x8_<seed>  main_cases run --days 8 --seeds <seed> --arms WGT,W0T,W0NT,WGBT -> parts/d8_E2P_s<seed>.jsonl (16 rows,
#              4 arms each); each step's rows preflight (x0, --arms WGT,W0T,W0NT,WGBT, n 16) after it.
#   x6_<seed>  the same at 6 + 0 -> parts/d6_E2P_s<seed>.jsonl.
#   merge (0 slots, in the lane that ends a point's last step, once) the point's six parts into d8_E2P_s8186.jsonl or
#         d6_E2P_s8186.jsonl: one row per case, exactly WG's 96 cases (a case twice or missing refused; written whole,
#         then renamed); then the merged file's rows preflight (n 96).
#   final (0 slots, after every lane) a point's merge if no lane ran it; arm_compare.py per point on the merged file
#         (or the parts that exist) and WG's stored rows: per case and pooled, MAST first, right paths, behind cabinets,
#         cabinet lines found, F1, extra lines, minutes, paired sign tests, the solver table (E2P_d8.md, E2P_d6.md); md5
#         of every output (md5_E2P.txt).
# Lanes: the 12 steps queue seed by seed, x8 before x6: x8_81 x6_81 x8_82 x6_82 ... x8_86 x6_86; LANES (default 4)
# chains each take their workers as slots (SLOTS split evenly: 9 9 9 9 at 36), claim the queue's next step under the
# gate lock, run it, give the slots back, and claim the next. A failed step is logged (its lane ends "exit 1") and the
# lane goes on with the next step.
# Estimate: WG took 62 job-h on these 192 tree-runs (8 + 0 27.2, 6 + 0 34.9); PROP about 1.1-1.5 times (the pilot);
# W0T and W0NT about PROP's, WGBT less (no wide-node MIQP): about 4 x 70-90 = 280-360 job-h; wall about 8-11 h at
# 36 slots on a free box, the first seed (81, both points) after about 2-3 h.
#
# Launch (an existing run dir with files other than this script and its log is refused before anything is written):
#   RD=~/runs/E2P/run; mkdir -p $RD && cp phaseE2P.sh $RD/ && E2P_DIR=$RD E2P_COMMIT=<commit> SETUP=1 \
#   nohup bash $RD/phaseE2P.sh > $RD/phaseE2P.log 2>&1 &
#   (DRYRUN=1 prints every step and writes nothing; SLOTS=N our processes at most, default 36; LANES=N, default 4;
#   CHAINS a subset of "x8 x6"; pause: touch $RD/.stop_e2p, each lane stops before its next step that takes slots, a
#   running step finishes)
# Scheduler test, once before the launch: SCHEDTEST=1 bash phaseE2P.sh (about 5 min; a new mktemp directory and a lock
# of its own: 2 lanes of 1 slot pulling three 90 s steps at SLOTS=2; it ends "SCHEDULER TEST PASSED", exit 0, or
# "... FAILED", exit 1).
# Slots (phaseWGT96.sh's gate): a step takes its processes as slots, ours at most SLOTS and the box's busy python
# processes + the step's at most 62 (load at most 64), checked under the W queues' lock ~/runs/W/.slot.lock, opened read
# only; without it the script refuses to start. Each case is solved alone, one thread per solve; worker counts change
# no row.
# 0. PREFLIGHT (nothing else starts unless it passes): the checkout (commit, clean, the data links, standalone data),
#    Gurobi 13.0.0, the inputs by md5 and their cases (96 at each point, the same cases, 16 per seed), pytest
#    (PTID_PENALTY=p2, PTID_P0_STRICT=1: every test passes, nothing skipped, failed or deselected) of phaseWGT96.sh's
#    test list (test_wgt holds the ablation arms' test), preflight.py settings for x + 0 at 8 and 6 days (arms
#    WGT,W0T,W0NT,WGBT; eta unset), seeds 81-86.
# Logs: chain_lane<i>.log (ends "exit 0" / "exit 1" / "stopped"), chain_final.log, logs/<step>.log,
# chain_preflight.log, .claimed (step, lane, UTC), phaseE2P.log (its last line: "E2P ended <UTC>: every chain exit 0"
# or "NOT CLEAN: <chains>", the row counts, the readouts).
HOMEDIR=${E2P_HOME:-/home/ubuntu}       # (E2P_HOME: a local DRYRUN test only)
TOPO=${E2P_TOPO:-$HOMEDIR/Topo_E2P}
TS=$TOPO/topology_study
WR=$HOMEDIR/runs/E2P
R=${E2P_DIR:-$WR/run}
SLOTS=${SLOTS:-36}; LANES=${LANES:-4}; BOX=62; HOLD=90
GATE=$HOMEDIR/runs/W/.slot.lock         # the box gate: the W queues' lock (opened read only; no lock of our own)
STOP=$R/.stop_e2p
D=experiments/node_miqp/diagnostics
ARMS=WGT,W0T,W0NT,WGBT                  # PROP, PROP - node price, PROP - node price - Re-selection, PROP - wide-node MIQP
L8=A1,A2s2,A2p,N0,M1,M2s,M2p,M0
B="--limits mid --budget 12,2000,30000,20000"
DEV="--loads edp --layouts $L8 --per-seed 2 $B"
GRP="81 82 83 84 85 86"                 # one step per point and seed, 16 cases each; seed 81 first
NG=16
WGS=$HOMEDIR/runs/WGS
REF8A=$WGS/d8_WG_s81.jsonl; REF8B=$WGS/d8_WG_s8286.jsonl
REF6A=$WGS/d6_WG_s81.jsonl; REF6B=$WGS/d6_WG_s8286.jsonl
PD=$R/parts
X8=$R/d8_E2P_s8186.jsonl; X6=$R/d6_E2P_s8186.jsonl
OUT8=$R/E2P_d8.md; OUT6=$R/E2P_d6.md; MD5=$R/md5_E2P.txt
L=$R/logs
utc() { date -u +%FT%TZ; }

# ------------------------------------------------------------------ helpers (the pilot's; checks inside steps)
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
        [ -e $STOP ] && return 2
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
step() {                    # NAME SLOTS must|info 'COMMAND' ['CHECK'] ['OUTPUTS'] [held]: log, run, check, md5
    # (held: the caller took the slots and holds the gate on fd 9, as take leaves it)
    local name=$1 n=$2 mode=$3 c=$4 chk=${5:-} outs=${6:-} held=${7:-} rc pid f out tb= log=$L/$1.log
    echo "+ [$name] ($mode, $n slots) $c"
    [ -n "$chk" ] && echo "  check: $chk"
    [ -n "$DRYRUN" ] && return 0
    if [ "$n" -gt 0 ] && [ -z "$held" ]; then take "$n" || { echo "stopped before $name $(utc) (.stop_e2p)"; return 2; }; fi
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
claimed() { cut -d' ' -f1 $R/.claimed 2>/dev/null | grep -qx -- "$1"; }
unclaimed() { local s; for s in $QUEUE; do claimed $s || echo $s; done; }
claim() {                   # LANE: (under the gate) the queue's first unclaimed step, recorded as claimed by LANE
    local s
    for s in $QUEUE; do
        claimed $s && continue
        echo "$s lane$1 $(utc)" >> $R/.claimed; echo $s; return 0
    done
    return 1
}
item() {                    # STEP W [held]: a queued step with W workers, then its rows preflight (0 slots)
    local s=$1 w=$2 held=${3:-} p=${1%_*} g=${1#*_} f X
    case $p in
        x8|x6) X=${p#x}; f=$PD/d${X}_E2P_s$g.jsonl
            step $s $w must "python -B ptid/runs/main_cases.py run $DEV --days $X --seeds $g --arms $ARMS --out $f --workers $w" \
                "nrows $f $NG && has $L/$s.log '$NG feeders to run' && hasnt $L/$s.log Traceback" "$f" $held || return 1
            step ${s}_rows 0 must "python -B $D/preflight.py rows $f --step x0 --passive-days $X --expect $NG --arms $ARMS --commit $C" \
                "has $L/${s}_rows.log 'PREFLIGHT PASSED rows ${f##*/} step=x0 passive_days=$X n=$NG kind=proposed'" ;;
        sched) step $s $w must "date +%s > $R/b$g; sleep 90; date +%s > $R/e$g" "" "" $held ;;
        *) echo "unknown step $s"; return 1 ;;
    esac
}
point_ended() { local g; for g in $GRP; do cut -d' ' -f1 $R/.ended 2>/dev/null | grep -qx -- "${1}_$g" || return 1; done; }
lane() {                    # I W: until the queue is empty, take W slots, claim the next step, run it, give them back
    local i=$1 w=$2 s p r rc=0
    echo "lane $i: $w workers; queue $QUEUE"
    while [ -n "$(unclaimed)" ]; do
        take $w || { echo "stopped before its next step $(utc) (.stop_e2p)"; [ $rc = 0 ] && return 2; return 1; }
        if ! s=$(claim $i); then flock -u 9; exec 9<&-; give $w; break; fi      # (another lane took the last one)
        echo "claimed $s $(utc)"
        item $s $w held; r=$?                   # step releases the gate after HOLD and gives the slots at its end
        [ $r = 0 ] || rc=1
        echo "$s $r $(utc)" >> $R/.ended
        p=${s%_*}
        case " $POINTS " in *" $p "*)           # the point's last step ended here: its merge, once (mkdir is atomic)
            if point_ended $p && mkdir $R/.merge_$p 2>/dev/null; then
                echo "the last step of $p ended: its merge here $(utc)"; merge_point $p || rc=1
            fi ;;
        esac
    done
    return $rc
}
chain_body() {
    local rc
    echo "start $(utc) chain $1, commit $C"
    chain_go $1; rc=$?
    case $rc in 0) echo "exit 0 $(utc)" ;; 2) echo "stopped $(utc) (.stop_e2p)" ;; *) echo "exit 1 $(utc)" ;; esac
}
run_chain() {               # NAME: the chain with its log chain_NAME.log (DRYRUN: printed)
    if [ -n "$DRYRUN" ]; then chain_body $1; else chain_body $1 > $R/chain_$1.log 2>&1; fi
}
lane_w() { echo $(( SLOTS / LANES + ($1 <= SLOTS % LANES ? 1 : 0) )); }     # lane I's workers (I = 1 .. LANES)
merged_of() { case $1 in x8) echo $X8 ;; x6) echo $X6 ;; esac; }
parts_of() { local g; for g in $GRP; do echo -n "$PD/d${1#x}_E2P_s$g.jsonl "; done; }
out_of() { case $1 in x8) echo $OUT8 ;; x6) echo $OUT6 ;; esac; }
refs_of() { case $1 in x8) echo "$REF8A $REF8B" ;; x6) echo "$REF6A $REF6B" ;; esac; }
label_of() { echo "${1#x} + 0"; }
pass96() { local f; f=$(merged_of $1); echo "PREFLIGHT PASSED rows ${f##*/} step=x0 passive_days=${1#x} n=96 kind=proposed"; }
merge_point() {             # P: the point's six parts merged (one row per case, WG's 96), then the rows preflight
    local p=$1 f
    f=$(merged_of $p)
    step merge_$p 0 must "merge $f $(refs_of $p | tr ' ' ',') $(parts_of $p)" "nrows $f 96" "$f" || return 1
    step rows96_$p 0 must "python -B $D/preflight.py rows $f --step x0 --passive-days ${p#x} --expect 96 --arms $ARMS --commit $C" \
        "has $L/rows96_$p.log '$(pass96 $p)'"
}
refnames() {                # SPEC...: each point's reference rows (files joined by commas): 96 cases, the same at each
    python -B - "$@" <<'PY'
import json, sys
from collections import Counter
sets = []
for spec in sys.argv[1:]:
    names = []
    for p in spec.split(","):
        for x in open(p, encoding="utf-8"):
            if x.strip():
                f = json.loads(x)["feeder"]
                names.append(f if isinstance(f, str) else f["name"])
    assert len(names) == len(set(names)) == 96, (spec, len(names), len(set(names)))
    seeds = Counter(int(n.rsplit("_s", 1)[1]) for n in names)
    assert seeds == {s: 16 for s in range(81, 87)}, (spec, dict(seeds))
    sets.append(set(names))
assert all(s == sets[0] for s in sets), "the points' cases differ"
print(f"reference cases: {len(sets[0])} at each of {len(sets)} points, the same cases, 16 per seed 81-86")
PY
}
merge() {                   # OUT REFS PART...: one row per case, exactly the reference's cases (REFS joined by commas)
    python -B - "$@" <<'PY'
import json, os, sys
out, refs, parts = sys.argv[1], sys.argv[2].split(","), sys.argv[3:]
def name(line):
    f = json.loads(line)["feeder"]
    return f if isinstance(f, str) else f["name"]
want = [name(x) for p in refs for x in open(p, encoding="utf-8") if x.strip()]
rows, where = [], {}
for p in parts:
    if not os.path.exists(p):
        sys.exit(f"MERGE REFUSED: no part {p}")
    for x in open(p, encoding="utf-8"):
        if x.strip():
            n = name(x)
            if n in where:
                sys.exit(f"MERGE REFUSED: {n} twice ({where[n]}, {p})")
            where[n] = p
            rows.append(x.rstrip("\n")+"\n")
missing, extra = sorted(set(want)-set(where)), sorted(set(where)-set(want))
if len(set(want)) != len(want) or missing or extra:
    sys.exit(f"MERGE REFUSED: {len(missing)} reference cases missing {missing[:3]}, {len(extra)} cases not in the "
             f"reference {extra[:3]}, {len(want)-len(set(want))} repeated in the reference")
if os.path.exists(out):
    sys.exit(f"MERGE REFUSED: {out} exists")
tmp = os.path.join(os.path.dirname(out) or ".", "."+os.path.basename(out)+".tmp")     # whole, then renamed: a reader
with open(tmp, "w", encoding="utf-8", newline="\n") as fh:                         # never sees a part of it
    fh.writelines(rows)
os.replace(tmp, out)
print(f"merged {len(rows)} rows (one per case, the reference's {len(set(want))} cases) from {len(parts)} parts -> {out}")
PY
}
[ -n "$E2P_LIB" ] && return 0 2>/dev/null          # (tests of the helpers source the file up to here)

# ------------------------------------------------------------------ SCHEDTEST=1: the lanes and the scheduler for real
if [ -n "$SCHEDTEST" ]; then
    [ -z "$DRYRUN" ] || { echo "SCHEDTEST runs the scheduler for real: not with DRYRUN"; exit 1; }
    R=$(mktemp -d "${TMPDIR:-/tmp}/e2p_sched.XXXXXX") || exit 1
    L=$R/logs; mkdir -p $L; echo 0 > $R/.used; : > $R/.claimed; GATE=$R/.slot.lock; : > $GATE; STOP=$R/.stop_e2p
    SLOTS=2; LANES=2; HOLD=5; C=schedtest; QUEUE="sched_1 sched_2 sched_3"
    echo "scheduler test $(utc) in $R: 2 lanes of 1 slot, queue $QUEUE (90 s each), SLOTS=$SLOTS, HOLD=$HOLD, box $BOX"
    lane 1 1 > $R/lane1.out 2>&1 & p1=$!; sleep 2
    lane 2 1 > $R/lane2.out 2>&1 & p2=$!
    wait $p1; r1=$?; wait $p2; r2=$?
    cat $R/lane1.out $R/lane2.out; echo "claimed:"; cat $R/.claimed
    ok=1
    [ $r1 = 0 ] && [ $r2 = 0 ] || { echo "CHECK FAILED: lane exits $r1 $r2, not 0 0"; ok=; }
    for i in 1 2 3; do
        [ "$(cut -d' ' -f1 $R/.claimed | grep -cx sched_$i)" = 1 ] || { echo "CHECK FAILED: sched_$i not claimed exactly once"; ok=; }
        [ -s $R/b$i ] && [ -s $R/e$i ] && [ "$(cat $R/lane1.out $R/lane2.out | grep -c "\[sched_$i\] exit 0 (must)")" = 1 ] \
            || { echo "CHECK FAILED: step sched_$i did not run to its end exactly once"; ok=; }
    done
    if [ -n "$ok" ]; then
        most=$(for t in $(cat $R/b1 $R/b2 $R/b3); do n=0; for i in 1 2 3; do
                   [ $(cat $R/b$i) -le $t ] && [ $t -lt $(cat $R/e$i) ] && n=$((n + 1)); done; echo $n; done | sort -n | tail -n 1)
        last=$(sort -n $R/b1 $R/b2 $R/b3 | tail -n 1)
        ended=$(sort -n $R/e1 $R/e2 $R/e3 | head -n 1)
        echo "most at once $most (at most $SLOTS); the third start $((last - ended)) s after the first end; .used $(cat $R/.used)"
        [ "$most" -le $SLOTS ] && [ "$most" -ge 2 ] || { echo "CHECK FAILED: $most steps at once, not 2 (1: the box had no room for a second?)"; ok=; }
        [ $last -ge $ended ] || { echo "CHECK FAILED: the third step started before a lane was free"; ok=; }
        [ "$(cat $R/.used)" = 0 ] || { echo "CHECK FAILED: .used is $(cat $R/.used) after the steps, not 0"; ok=; }
    fi
    if [ -n "$ok" ]; then echo "SCHEDULER TEST PASSED $(utc) ($R)"; exit 0; else echo "SCHEDULER TEST FAILED $(utc) ($R)"; exit 1; fi
fi

# ------------------------------------------------------------------ checkout and environment
case "$R" in $WR/run|$WR/run[0-9]*) ;; *) echo "E2P_DIR must be $WR/run or $WR/run<N>"; exit 1 ;; esac
[ -n "$E2P_COMMIT" ] || { echo "give E2P_COMMIT (the head of exp/prop_abl_20261219, pushed; the checkout's commit)"; exit 1; }
case "$TOPO" in $HOMEDIR/Topo_E2P|$HOMEDIR/Topo_E2P[0-9]*) ;; *) echo "E2P_TOPO must be $HOMEDIR/Topo_E2P or $HOMEDIR/Topo_E2P<N>"; exit 1 ;; esac
[ "$LANES" -ge 1 ] 2>/dev/null && [ "$LANES" -le 9 ] || { echo "LANES=$LANES: give 1 to 9"; exit 1; }
[ "$SLOTS" -ge "$LANES" ] 2>/dev/null || { echo "SLOTS=$SLOTS: give at least LANES=$LANES (a worker per lane)"; exit 1; }
ALL="x8 x6"
CHAINS=$(echo ${CHAINS:-$ALL})
for c in $CHAINS; do case " $ALL " in *" $c "*) ;; *) echo "unknown chain $c (the chains: $ALL)"; exit 1 ;; esac; done
[ -z "$(echo $CHAINS | tr ' ' '\n' | sort | uniq -d)" ] || { echo "a chain named twice in CHAINS"; exit 1; }
POINTS=$(echo $(for p in $ALL; do case " $CHAINS " in *" $p "*) echo $p ;; esac; done))     # the priority order
QUEUE=$(echo $(for g in $GRP; do for p in $POINTS; do echo ${p}_$g; done; done))     # seed by seed, x8 first
[ -f "$GATE" ] && [ -r "$GATE" ] || { echo "REFUSED: no readable $GATE (the W queues' lock, the box gate the P1 scripts share; no lock of our own); nothing runs"; exit 1; }
{ source ~/miniconda3/etc/profile.d/conda.sh && conda activate Topo311; } 2>/dev/null || [ -n "$DRYRUN" ] \
    || { echo "no conda env Topo311"; exit 1; }
if [ -n "$SETUP" ] && [ -z "$DRYRUN" ] && [ ! -e $TOPO ]; then
    git -C $HOMEDIR/Topo fetch -q origin exp/prop_abl_20261219 \
        && git -C $HOMEDIR/Topo worktree add --detach $TOPO $E2P_COMMIT || { echo "SETUP FAILED"; exit 1; }
    ln -s $HOMEDIR/Topo/data $TOPO/data && ln -s $HOMEDIR/Topo/outputs $TOPO/outputs \
        && mkdir -p $TOPO/data_external/pvgis_oviedo_2019 \
        && cp $HOMEDIR/Topo/data_external/pvgis_oviedo_2019/*.csv $TOPO/data_external/pvgis_oviedo_2019/ \
        && (cd $TS/standalone && python setup_data.py) || { echo "SETUP FAILED"; exit 1; }
fi
[ -d $TS ] || { echo "no checkout $TS (give SETUP=1 to make it)"; exit 1; }
cd $TS || exit 1
[ ${#E2P_COMMIT} -ge 7 ] && case $(git rev-parse HEAD) in $E2P_COMMIT*) true ;; *) false ;; esac \
    || { echo "checkout $TS is at $(git rev-parse --short=8 HEAD), not $E2P_COMMIT"; exit 1; }
[ -z "$(git status --porcelain --untracked-files=no)" ] || { echo "checkout is dirty"; exit 1; }
C=$(git rev-parse HEAD)
export OMP_NUM_THREADS=1 MKL_NUM_THREADS=1 OPENBLAS_NUM_THREADS=1 PYTHONIOENCODING=utf-8 PYTHONPATH=$TS PTID_PENALTY=p2
unset PTID_ETA_HOURS PTID_BUILDER_TOL PTID_P0_PREFLIGHT PTID_P0_STRICT
if [ -z "$DRYRUN" ]; then
    if [ -d $R ] && [ -n "$(ls -A $R | grep -v '^phaseE2P\.\(sh\|log\)$')" ]; then
        echo "$R holds files of an earlier try: give E2P_DIR=$WR/run<N>"; exit 1
    fi
    mkdir -p $R $L $PD; echo 0 > $R/.used; : > $R/.claimed
    PLOG=$R/chain_preflight.log
else
    PLOG=/dev/null
fi
TESTS="test_wgt test_p0_dual_short test_p0_preflight test_p0_integration test_p0_e2_arms test_wgs_select_price test_phase_r
 test_xd_simplify_arms test_leader_fixed"
TESTS=$(for t in $TESTS; do echo -n "ptid/tests/$t.py "; done)

# ------------------------------------------------------------------ 0. preflight
{
echo "start $(utc) E2P (PROP's ablations, arms $ARMS), commit $C, run dir $R, slots $SLOTS (box $BOX), lanes $LANES (workers$(for i in $(seq 1 $LANES); do echo -n " $(lane_w $i)"; done)), gate lock $GATE"
echo "chains $POINTS; queue $QUEUE"
pre() { step "$@" || { echo "PREFLIGHT FAILED: $1 $(utc)"; echo "exit 1 $(utc)"; exit 1; }; }
pre g_env 0 must "python -c 'import sys, gurobipy; print(sys.prefix, gurobipy.gurobi.version())'; ls -d ../data/nonsynthetic_eu_lv_20261123/extracted/Sim_files_190128_OK_V0/RunDss ../outputs/topology_study/edp_profiles.npz ../data_external/pvgis_oviedo_2019/south.csv standalone/data/edp_profiles.npz" \
    "has $L/g_env.log '(13, 0, 0)' && has $L/g_env.log Topo311 && hasnt $L/g_env.log 'No such file'"
pre g_inputs 0 must "md5sum $REF8A $REF8B $REF6A $REF6B" \
    "md5is $REF8A 4160c74a8a9c8b909f94abb0ba20e235 && nrows $REF8A 16 && md5is $REF8B 6f8f6110d6b63c66dc1bd5a0a2ed586b && nrows $REF8B 80 && md5is $REF6A ef928de87fa0fdbd5ec58020c44f8e90 && nrows $REF6A 16 && md5is $REF6B 858c3482c9855048421b245b08036f68 && nrows $REF6B 80"
pre g_names 0 must "refnames $REF8A,$REF8B $REF6A,$REF6B" \
    "has $L/g_names.log 'reference cases: 96 at each of 2 points, the same cases, 16 per seed 81-86'"
pre g_tests 0 must "PTID_P0_STRICT=1 python -B -m pytest -q -p no:cacheprovider -rs $TESTS" \
    "tail -n 1 $L/g_tests.log | grep -Eq '^[0-9]+ passed' && ! tail -n 1 $L/g_tests.log | grep -Eq 'skipped|failed|error|deselected'"
pre g_set_x8 0 must "python -B $D/preflight.py settings --step x0 --passive-days 8 --seeds 81,82,83,84,85,86 --arms $ARMS --commit $C" \
    "has $L/g_set_x8.log 'PREFLIGHT PASSED settings step=x0 passive_days=8 penalty=p2 eta_hours=None world=battery v1 kind=proposed arms=$ARMS commit=$C'"
pre g_set_x6 0 must "python -B $D/preflight.py settings --step x0 --passive-days 6 --seeds 81,82,83,84,85,86 --arms $ARMS --commit $C" \
    "has $L/g_set_x6.log 'PREFLIGHT PASSED settings step=x0 passive_days=6 penalty=p2 eta_hours=None world=battery v1 kind=proposed arms=$ARMS commit=$C'"
echo "PREFLIGHT PASSED $(utc) commit $C"
} 2>&1 | tee -a $PLOG
[ "${PIPESTATUS[0]}" = 0 ] || exit 1

# ------------------------------------------------------------------ the lanes and the final chain
chain_final() {             # 0 slots: a point's merge if no lane ran it, the readouts, the md5 list
    local p f rc=0 files x
    for p in $POINTS; do
        f=$(merged_of $p)
        if [ -n "$DRYRUN" ] || mkdir $R/.merge_$p 2>/dev/null; then       # (a lane that ended the point merged it)
            echo "no lane merged $p: its merge here $(utc)"; merge_point $p || rc=1
        fi
        if [ -s "$f" ] || [ -n "$DRYRUN" ]; then files=$f; else files=$(for x in $(parts_of $p); do [ -s $x ] && echo -n "$x "; done); fi
        if [ -z "$files" ]; then echo "no rows of $p to read"; rc=1; continue; fi
        step readout_$p 0 must "python -B $D/arm_compare.py $files $(refs_of $p) > $(out_of $p)" \
            "grep -q WGBT $(out_of $p) && grep -q W0NT $(out_of $p) && hasnt $L/readout_$p.log Traceback" "$(out_of $p)" || rc=1
    done
    step md5 0 must "cd $R && find . -type f ! -name '.*' ! -name phaseE2P.log ! -name chain_final.log ! -name ${MD5##*/} ! -path ./logs/md5.log -print0 | sort -z | xargs -0 md5sum > $MD5; wc -l < $MD5" || rc=1
    return $rc
}
chain_go() {
    case $1 in
        lane[1-9]) lane ${1#lane} $(lane_w ${1#lane}) ;;
        final) chain_final ;;
        *) echo "unknown chain $1"; return 1 ;;
    esac
}
LN=$(echo $(for i in $(seq 1 $LANES); do echo lane$i; done))
echo "lanes $LN start $(utc); queue $QUEUE"
if [ -n "$DRYRUN" ]; then
    echo "DRYRUN: the queue in priority order (each step is claimed by the first free lane; W = that lane's workers:$(for i in $(seq 1 $LANES); do echo -n " $(lane_w $i)"; done))"
    for s in $QUEUE; do item $s W; done
else
    for c in $LN; do run_chain $c & sleep 5; done
    wait
fi
echo "all chains ended $(utc): $(for c in $LN; do echo -n "$c "; [ -n "$DRYRUN" ] || grep -h '^exit\|^stopped' $R/chain_$c.log | tail -n 1 | cut -d' ' -f1-2 | tr '\n' ' '; done)"
run_chain final
[ -n "$DRYRUN" ] && exit 0
cnt() { local n; n=$(grep -c . "$1" 2>/dev/null); echo ${n:-0}; }
rows_of() { local f n=0 x; f=$(merged_of $1); if [ -s $f ]; then cnt $f; else for x in $(parts_of $1); do n=$((n + $(cnt $x))); done; echo "$n (parts)"; fi; }
bad=$(for c in $LN final; do [ "$(grep -h '^exit\|^stopped' $R/chain_$c.log 2>/dev/null | tail -n 1 | cut -d' ' -f1-2)" = "exit 0" ] || echo -n "$c "; done)
left=$(unclaimed | tr '\n' ' ')
echo "E2P ended $(utc): ${bad:+NOT CLEAN: $bad}${bad:-every chain exit 0}${left:+; never claimed: $left}; rows$(for p in $POINTS; do echo -n " $(label_of $p) $(rows_of $p)/96;"; done) readouts $OUT8 $OUT6; md5 of $(cnt $MD5) outputs in $MD5"
