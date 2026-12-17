#!/bin/bash
# D + D3 pilot, seed 81 (the user, 2026-12-17): D's own 5 + 0 starts (P2 study's ORIG chain = VLPE, the identical
# code at cf9eb02 with PTID_PENALTY=orig), VAL0's daytime with the intraday Climb off (S8's D3), then D's day end
# (leader_fixed --dual --arms D --certs: two starts, re-selection in every pass, Polish in the loop, no End Climb or
# out-of-loop Polish). D + D0 = the P2 study's ORIG chain on the same starts (its x5_orig + end_orig).
P2=/c/Users/Trace/AppData/Local/Temp/claude/s/641289761890/scratchpad/p2wt/topology_study/experiments/node_miqp/P2/s81
TS=$(cd "$(dirname "$0")/../../.." && pwd); OUT=$TS/experiments/node_miqp/DD3/s81; W=${W:-4}
PY="/c/Users/Trace/miniconda3/Scripts/conda.exe run --no-capture-output -n Topo310 --cwd $TS python -B"
export OMP_NUM_THREADS=1 MKL_NUM_THREADS=1 OPENBLAS_NUM_THREADS=1 PYTHONPATH=$TS PTID_PENALTY=orig PTID_ETA_HOURS=120
D=experiments/node_miqp/diagnostics
echo "wait for P2 ORIG starts $(date -u +%FT%TZ)"
until [ -f $P2/starts_orig.jsonl ] && [ "$(grep -c . $P2/starts_orig.jsonl)" -ge 16 ]; do sleep 60; done; sleep 30
[ "$(wc -l < $P2/starts_orig.jsonl)" -eq 16 ] || { echo "STOP: starts_orig has $(wc -l < $P2/starts_orig.jsonl) rows"; exit 1; }
cp $P2/starts_orig.jsonl $OUT/starts_D.jsonl; md5sum $OUT/starts_D.jsonl
echo "D3 day start $(date -u +%FT%TZ) W=$W"
$PY $D/day_replay.py $OUT/starts_D.jsonl $OUT/x5_DD3.jsonl $W 1 all START_CLIMB=0,SWITCH_CLIMB=0 --arm VAL0 &&
$PY $D/participants_check.py $OUT/x5_DD3.jsonl --expect 16 &&
echo "D day end start $(date -u +%FT%TZ)" &&
$PY $D/leader_fixed.py $OUT/end_DD3.json $OUT/x5_DD3.jsonl --dual --arms D --certs --workers $W
echo "exit $? $(date -u +%FT%TZ)"
