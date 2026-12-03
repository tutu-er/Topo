#!/bin/bash
# E2 ablations, started at once (PAPER_PLAN.md)
export OMP_NUM_THREADS=1 MKL_NUM_THREADS=1 OPENBLAS_NUM_THREADS=1
common="--loads edp --layouts A1,A2s2,A2p,N0,M1,M2s,M2p,M0 --per-seed 2 --limits mid --budget 12,2000,30000,20000"
# E2: one part of S off at a time, seeds 81-83 (seed 81 first)
cd ~/Topo_study/topology_study
export PYTHONPATH=~/Topo_study/topology_study
nohup python ptid/runs/main_cases.py run $common --seeds 81,82,83 --arms XG,XW,X240 --workers 3 --out ~/runs/abl_a.jsonl > ~/runs/abl_a.log 2>&1 &
nohup python ptid/runs/main_cases.py run $common --seeds 81,82,83 --arms X1,XF --workers 2 --out ~/runs/abl_b.jsonl > ~/runs/abl_b.log 2>&1 &
nohup python ptid/runs/main_cases.py run $common --seeds 81,82,83 --arms XN,XE --workers 2 --out ~/runs/abl_c.jsonl > ~/runs/abl_c.log 2>&1 &
nohup python ptid/runs/main_cases.py run $common --seeds 81,82,83 --arms X0,X4,X15 --workers 2 --out ~/runs/abl_d.jsonl > ~/runs/abl_d.log 2>&1 &

echo "ablations started $(date -u)" >> ~/runs/queue.log
