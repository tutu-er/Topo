#!/bin/bash
# Phase M (EXPERIMENTS.md section 6; the user, 2026-12-11, "Ok" to planning the ablation one part at a time): the 2 x 2
# ablation of the wide-node price and the decided step. X240 has both (rows of Tables I-III), XSF neither (phase L),
# and this queue runs the two one-part arms: X0F (the price off in line generation, pair swap and prune; the decided
# step and the attached questions kept) and XD (the decided step off in Algorithm 1 and at the probing day's end; the
# price kept). Same cases and points as phase L: the 96 development cases (seeds 81-86, the 16 cases each) at 8 + 0
# and 6 + 0 (main_cases run) and the 5 + 1 rung (day_replay: the start from 120 passive hours, which is the 5 + 0
# point, then the probing day). Every new file is checked against X240's file of the same cases with same_cases.py.
# From ~/Topo_M at branch exp/xs_20261211 (phase L's commit plus arm X0F; ~/Topo is never moved, ~/Topo_L is phase L's
# record). Stage 1: seed 81, XD then X0F. Stage 2 (seeds 82-86, XD then X0F) starts only when stage 1 has no defect:
# a run that did not end "exit 0", a missing row, a .failed.jsonl, a case that differs from its baseline, a start
# that is not the arm's, an XD start with an undecided line (XD has no attached questions), or a wrong certificate
# (X240 has none on seed 81). Otherwise the script stops and says why. Every stage keeps python processes alive, so
# stop_when_done.sh does not stop the box mid-run.
cd /home/ubuntu/Topo_M/topology_study || exit 1
export OMP_NUM_THREADS=1 MKL_NUM_THREADS=1 OPENBLAS_NUM_THREADS=1 PYTHONPATH=/home/ubuntu/Topo_M/topology_study
source ~/miniconda3/etc/profile.d/conda.sh; conda activate Topo311
M=/home/ubuntu/runs/M; H=/home/ubuntu/runs/H; G2=/home/ubuntu/runs/G2; mkdir -p $M
LOG=$M/phaseM.log
D=experiments/node_miqp/diagnostics
mc="python ptid/runs/main_cases.py"
dr="python -B $D/day_replay.py"
L8=A1,A2s2,A2p,N0,M1,M2s,M2p,M0
common="--loads edp --layouts $L8 --per-seed 2 --limits mid --budget 12,2000,30000,20000"
say() { echo "$(date -u '+%F %T') $*" >> $LOG; }

# X240's baselines (phase H and stage 1 of phase G at freeze-20261206; E11's for seeds 84-86), as in phase L
B8_81=$H/d_8d_s81.jsonl; B6_81=$G2/g1_6d_s81.jsonl; BS_81=$G2/starts_x5_s81.jsonl; BD_81=$G2/g1_x5_s81.jsonl
B8_2=$H/d_8d_s82.jsonl,$H/d_8d_s83.jsonl,$H/e11_8d.jsonl
B6_2=$H/d_6d_s82.jsonl,$H/d_6d_s83.jsonl,$H/e11_6d.jsonl
BS_2=$H/starts_x5_s82.jsonl,$H/starts_x5_s83.jsonl,$H/starts_e11_x5_s84.jsonl,$H/starts_e11_x5_s85.jsonl,$H/starts_e11_x5_s86.jsonl
BD_2=$H/x5_s82.jsonl,$H/x5_s83.jsonl,$H/e11_x5_s84.jsonl,$H/e11_x5_s85.jsonl,$H/e11_x5_s86.jsonl

say "phaseM.sh from ~/Topo_M at $(git rev-parse --short HEAD) ($(git rev-parse --abbrev-ref HEAD)), dirty: $(git status --porcelain --untracked-files=no | wc -l) files"
python -c "
from ptid.runs import main_cases as m
a = m.arm_settings(m.limits('mid'))
part = lambda s: (s.node_gamma, s.prune_gamma, s.decided_step)
assert part(a['X0F']) == (0., 0., True) and part(a['XD']) == (.5, .5, False) and part(a['X240']) == (.5, .5, True)" \
    || { say "STOP: arm X0F or XD missing or wrong in this checkout"; exit 1; }
for f in $(echo $B8_81,$B6_81,$BS_81,$BD_81,$B8_2,$B6_2,$BS_2,$BD_2 | tr , ' '); do
    [ -s $f ] || { say "STOP: baseline $f missing"; exit 1; }
done

done_() {   # done_ FILE ROWS: the file's run already ended "exit 0" with all its rows (a restart skips it)
    [ -f $1.log ] && tail -n 1 $1.log | grep -q '^exit 0' && [ "$(grep -c . $1.jsonl 2>/dev/null)" = "$2" ]
}
check() {   # check FILE ROWS BASE: exit 0, all rows, no failures, the same cases as BASE
    local f=$1 n=$2 base=$3 last rows
    last=$(tail -n 1 $f.log); rows=$(grep -c . $f.jsonl 2>/dev/null)
    say "$(basename $f): $last, $rows rows"
    [ "$last" = "exit 0" ] && [ "$rows" = "$n" ] && [ ! -s $f.jsonl.failed.jsonl ] || { say "STOP: $(basename $f) failed"; return 1; }
    python -B $D/same_cases.py $base $f.jsonl > $f.same.log 2>&1 \
        || { say "STOP: $(basename $f) differs from its baseline ($(tail -n 1 $f.same.log))"; return 1; }
}

stage() {   # stage ARM NAME SEEDS ROWS W8 W6 WSTART WDAY BASE8 BASE6 BASESTART BASEDAY STOP_ON_WRONG
    local arm=$1 name=$2 seeds=$3 n=$4 w8=$5 w6=$6 wst=$7 wday=$8 b8=$9 b6=${10} bst=${11} bday=${12} strict=${13}
    local a=$(echo $arm | tr A-Z a-z) und got wrong
    local f8=$M/${a}_8d_$name f6=$M/${a}_6d_$name fst=$M/starts_${a}_x5_$name fday=$M/${a}_x5_$name
    done_ $f8 $n || ( $mc run $common --arms $arm --seeds $seeds --days 8 --out $f8.jsonl --workers $w8 > $f8.log 2>&1; echo "exit $?" >> $f8.log ) &
    done_ $f6 $n || ( $mc run $common --arms $arm --seeds $seeds --days 6 --out $f6.jsonl --workers $w6 > $f6.log 2>&1; echo "exit $?" >> $f6.log ) &
    if ! done_ $fst $n; then
        $dr starts cases:dev:$L8:$seeds:2:$arm $fst.jsonl $wst 1 all --days 6 > $fst.log 2>&1; echo "exit $?" >> $fst.log
    fi
    check $fst $n $bst || { wait; return 1; }
    und=$(python -c "import json,sys; print(sum(bool(json.loads(l)['splits']['1']['start']['undecided']) for l in open(sys.argv[1])))" $fst.jsonl)
    got=$(python -c "import json,sys; print(sorted({json.loads(l)['refit_arm'] for l in open(sys.argv[1])}))" $fst.jsonl)
    say "$arm $name starts: arm $got, starts with undecided lines (attached questions) $und"
    [ "$got" = "['$arm']" ] || { say "STOP: $arm $name starts are not $arm's (arm $got)"; wait; return 1; }
    [ "$arm" != XD ] || [ "$und" = 0 ] || { say "STOP: XD $name starts hold undecided lines ($und)"; wait; return 1; }
    if ! done_ $fday $n; then
        $dr $fst.jsonl $fday.jsonl $wday 1 all > $fday.log 2>&1; echo "exit $?" >> $fday.log
    fi
    wait
    check $f8 $n $b8 && check $f6 $n $b6 && check $fday $n $bday || return 1
    python -B $D/wrong_cert_check.py $f8.jsonl $f6.jsonl $fday.jsonl --workers 16 > $M/wrong_${a}_$name.log 2>&1
    echo "exit $?" >> $M/wrong_${a}_$name.log
    tail -n 1 $M/wrong_${a}_$name.log | grep -q '^exit 0' || { say "STOP: wrong_cert_check $arm $name failed"; return 1; }
    wrong=$(awk -F'|' -v arm="$arm" '$2 ~ "^ *(" arm "|start|day 1) *$" {s += $5} END {print s + 0}' $M/wrong_${a}_$name.log)
    say "$arm $name: wrong certificates $wrong (8 + 0, 6 + 0, 5 + 0 start, 5 + 1 end)"
    [ "$wrong" = 0 ] || [ "$strict" != strict ] || { say "STOP: $arm $name has $wrong wrong certificates"; return 1; }
}

for arm in XD X0F; do
    stage $arm s81 81 16 16 16 16 16 $B8_81 $B6_81 $BS_81 $BD_81 strict || exit 1
done
for arm in XD X0F; do
    stage $arm s8286 82,83,84,85,86 80 12 12 32 36 $B8_2 $B6_2 $BS_2 $BD_2 report || exit 1
done
say "phaseM: all done"
