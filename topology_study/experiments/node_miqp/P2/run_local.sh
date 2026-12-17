#!/bin/bash
# The P2 study's local runs (PROTOCOL.md section 4): one chain per arm, W workers each, from topology_study.
# usage: bash run_local.sh SEEDS TAG W ARM [ARM ...]     e.g. bash run_local.sh 81 s81 2 orig bic p2
# Each chain: 5 + 0 starts -> 5 + 1 days (VAL0's daytime policy) -> participants check -> D's day end -> 8 + 0 -> 6 + 0.
SEEDS=$1; G=$2; W=$3; shift 3
TS=$(cd "$(dirname "$0")/../../.." && pwd)            # topology_study
OUT=$TS/experiments/node_miqp/P2/$G; mkdir -p $OUT
PY="/c/Users/Trace/miniconda3/Scripts/conda.exe run --no-capture-output -n Topo310 --cwd $TS python -B"
export OMP_NUM_THREADS=1 MKL_NUM_THREADS=1 OPENBLAS_NUM_THREADS=1 PYTHONPATH=$TS
D=experiments/node_miqp/diagnostics
L8=A1,A2s2,A2p,N0,M1,M2s,M2p,M0
NC=$(( $(echo $SEEDS | tr , "\n" | wc -l) * 16 ))
dev="--loads edp --layouts $L8 --per-seed 2 --limits mid --budget 12,2000,30000,20000"
chain() {
    a=$1
    export PTID_PENALTY=$a
    {
    echo "start $(date -u +%FT%TZ) arm $a seeds $SEEDS"
    PTID_ETA_HOURS=120 $PY $D/day_replay.py starts cases:dev:$L8:$SEEDS:2:VLPE $OUT/starts_$a.jsonl $W 1 all --days 6 &&
    PTID_ETA_HOURS=120 $PY $D/day_replay.py $OUT/starts_$a.jsonl $OUT/x5_$a.jsonl $W 1 all --arm VAL0 &&
    $PY $D/participants_check.py $OUT/x5_$a.jsonl --expect $NC &&
    PTID_ETA_HOURS=120 $PY $D/leader_fixed.py $OUT/end_$a.json $OUT/x5_$a.jsonl --dual --arms D --certs --workers $W &&
    $PY ptid/runs/main_cases.py run $dev --days 8 --seeds $SEEDS --arms VLPE --out $OUT/d8_$a.jsonl --workers $W &&
    $PY ptid/runs/main_cases.py run $dev --days 6 --seeds $SEEDS --arms VLPE --out $OUT/d6_$a.jsonl --workers $W
    echo "exit $? $(date -u +%FT%TZ)"
    } > $OUT/chain_$a.log 2>&1
}
for a in "$@"; do chain $a & done
wait
