#!/bin/bash
# PAPER_PLAN.md phases 1-2 on the server, queued behind the first batch (arm_SB81, arm_S_SB_82_83 from ~/Topo_S).
# 16 cores: E2 ablations 9 workers (started at once, run_ablation_now.sh), E4 ladders 5 and E5 twins 2 here.
while pgrep -f "runs/arm_S_SB_82_83.jsonl|runs/arm_SB81.jsonl" > /dev/null; do sleep 60; done
export OMP_NUM_THREADS=1 MKL_NUM_THREADS=1 OPENBLAS_NUM_THREADS=1
common="--loads edp --layouts A1,A2s2,A2p,N0,M1,M2s,M2p,M0 --per-seed 2 --limits mid --budget 12,2000,30000,20000"

# E4: 8 + 0 against 7 + 1 at equal data, seeds 81-83, the ladder started from the stored S trees;
# E5: E8 on seed 82 and unmetered generation (pv) twins on seed 81
cd ~/Topo_S && git fetch -q && git checkout -q --detach origin/exp/node_miqp_20261128
cd ~/Topo_S/topology_study
export PYTHONPATH=~/Topo_S/topology_study
cat ~/runs/arm_S81_fix.jsonl ~/runs/arm_S_SB_82_83.jsonl > ~/runs/e4_base.jsonl
nohup python ptid/runs/main_cases.py full $common --seeds 81,82,83 --arms S --splits 1 --out ~/runs/e4_base.jsonl --probe-out ~/runs/e4_ladder_S.jsonl --workers 5 > ~/runs/e4_ladder_S.log 2>&1 &
nohup python ptid/runs/main_cases.py run --hidden --hidden-arms S --no-controls --seeds 82 --layouts A1,M1,A2p --per-seed 2 --limits mid --budget 12,2000,30000,20000 --workers 1 --out ~/runs/e5_hidden_S82.jsonl > ~/runs/e5_hidden_S82.log 2>&1 &
nohup python ptid/runs/main_cases.py run --hidden --hidden-kind pv --hidden-arms S --no-controls --seeds 81 --layouts A1,M1,A2p --per-seed 2 --limits mid --budget 12,2000,30000,20000 --workers 1 --out ~/runs/e5_pv_S81.jsonl > ~/runs/e5_pv_S81.log 2>&1 &
echo "phases 1-2 started $(date -u)" >> ~/runs/queue.log
