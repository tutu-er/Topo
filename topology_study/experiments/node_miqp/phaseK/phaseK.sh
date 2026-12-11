#!/bin/bash
# Phase K (EXPERIMENTS.md section 6; the user, 2026-12-11: "Yes, set the rule"): the simpler version XS (X240 without
# the wide-node price and the decided step), Algorithm 1 at 8, 6 and 5 passive days, seed 81 first, then seeds 82-83.
# From ~/Topo5 at branch exp/xs_20261211 (freeze-20261206 plus the arm XS only; ~/Topo is never moved). Phase H's
# command, budget and cases, so X240's rows d_8d / g1_6d + d_6d / d_5d are the baselines.
# Stage 1: seed 81 at 8, 6, 5 days (3 x 16 trees, 16 workers each), then wrong_cert_check.py on its rows.
# Stage 2 starts only when every stage-1 log ends "exit 0", each file holds 16 rows, no .failed.jsonl exists and no XS
#   certificate is wrong; otherwise the script stops and says why (the rule: a defect stops the run).
# Stage 2: seeds 82-83 at 8, 6, 5 days (3 x 32 trees, 20 workers each), then wrong_cert_check.py on its rows.
# Every stage keeps python processes alive, so stop_when_done.sh does not stop the box mid-run.
cd /home/ubuntu/Topo5/topology_study || exit 1
export OMP_NUM_THREADS=1 MKL_NUM_THREADS=1 OPENBLAS_NUM_THREADS=1 PYTHONPATH=/home/ubuntu/Topo5/topology_study
source ~/miniconda3/etc/profile.d/conda.sh; conda activate Topo311
K=/home/ubuntu/runs/K; mkdir -p $K
LOG=$K/phaseK.log
D=experiments/node_miqp/diagnostics
mc="python ptid/runs/main_cases.py"
L8=A1,A2s2,A2p,N0,M1,M2s,M2p,M0
common="--loads edp --layouts $L8 --per-seed 2 --limits mid --budget 12,2000,30000,20000 --arms XS"
say() { echo "$(date -u '+%F %T') $*" >> $LOG; }

say "phaseK.sh from ~/Topo5 at $(git rev-parse --short HEAD) ($(git rev-parse --abbrev-ref HEAD)), dirty: $(git status --porcelain --untracked-files=no | wc -l) files"
python -c "from ptid.runs import main_cases as m; a = m.arm_settings(m.limits('mid')); assert (a['XS'].node_gamma, a['XS'].decided_step) == (0., False)" \
    || { say "STOP: arm XS missing or wrong in this checkout"; exit 1; }

stage() {   # stage NAME SEEDS WORKERS ROWS_PER_FILE
    local name=$1 seeds=$2 w=$3 n=$4 files="" d f
    for d in 8 6 5; do
        f=$K/xs_${d}d_$name
        files="$files $f.jsonl"
        if [ -f $f.log ] && tail -n 1 $f.log | grep -q '^exit 0' && [ "$(grep -c . $f.jsonl)" = "$n" ]; then
            say "$name ${d}d already done"; continue; fi
        ( $mc run $common --seeds $seeds --days $d --out $f.jsonl --workers $w > $f.log 2>&1; echo "exit $?" >> $f.log ) &
    done
    wait
    for d in 8 6 5; do
        f=$K/xs_${d}d_$name
        last=$(tail -n 1 $f.log); rows=$(grep -c . $f.jsonl 2>/dev/null)
        say "$name ${d}d: $last, $rows rows"
        [ "$last" = "exit 0" ] && [ "$rows" = "$n" ] && [ ! -s $f.jsonl.failed.jsonl ] || { say "STOP: $name ${d}d failed"; return 1; }
    done
    python -B $D/wrong_cert_check.py $files --workers 16 > $K/wrong_$name.log 2>&1; echo "exit $?" >> $K/wrong_$name.log
    tail -n 1 $K/wrong_$name.log | grep -q '^exit 0' || { say "STOP: wrong_cert_check $name failed"; return 1; }
    wrong=$(awk -F'|' '$2 ~ /^ *XS *$/ {s += $5} END {print s + 0}' $K/wrong_$name.log)
    say "$name: wrong certificates $wrong"
    [ "$wrong" = 0 ] || { say "STOP: $name has $wrong wrong certificates"; return 1; }
}

stage s81 81 16 16 || exit 1
stage s8283 82,83 20 32 || exit 1
say "phaseK: all done"
