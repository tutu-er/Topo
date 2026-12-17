#!/bin/bash
# The P2 study on the server: seeds 82-86 (80 development cases), PROTOCOL.md section 4, after seed 81's local run.
# Launch only through the coordinator session and only on the user's own yes there; never while phase S runs unless
# the coordinator gives slots. Development seeds only; no seed-93/94 case is built or run; nothing is adopted.
# Checkout: ~/Topo_P2, a worktree of branch exp/p2_penalty_20261217 at $P2_COMMIT, with the three links every new
#   checkout needs: data -> ~/Topo/data, outputs -> ~/Topo/outputs, data_external/pvgis_oviedo_2019/{east,south,west}.csv
#   -> ~/Topo's.
# One chain per arm (ORIG, BIC, P2), W workers each: 5 + 0 starts -> 5 + 1 days (VAL0's daytime policy) ->
# participants check -> D's day end (leader_fixed --dual --arms D --certs) -> 8 + 0 -> 6 + 0. Rows in ~/runs/P2.
# Usage: P2_COMMIT=<short> W=6 bash phaseP2.sh            (3 x W busy workers; DRYRUN=1 prints the commands)
# Workers per arm can grow while it runs: echo 20 > ~/runs/P2/W ; each step reads that file when it starts
#   (a running step keeps its count). Preflight: the P2 unit tests must pass before any chain starts.
TS=/home/ubuntu/Topo_P2/topology_study
[ -n "$P2_COMMIT" ] || { echo "give P2_COMMIT (the checkout's short commit, recorded at launch)"; exit 1; }
W0=${W:-6}
SEEDS=82,83,84,85,86; NC=80
OUT=/home/ubuntu/runs/P2; mkdir -p $OUT
cd $TS || exit 1
[ "$(git rev-parse --short HEAD)" = "$P2_COMMIT" ] || { echo "checkout is not at $P2_COMMIT"; exit 1; }
[ -z "$(git status --porcelain --untracked-files=no)" ] || { echo "checkout is dirty"; exit 1; }
[ -s $OUT/W ] || echo $W0 > $OUT/W
export OMP_NUM_THREADS=1 MKL_NUM_THREADS=1 OPENBLAS_NUM_THREADS=1 PYTHONPATH=$TS
source ~/miniconda3/etc/profile.d/conda.sh; conda activate Topo311
python -B -m pytest -q -p no:cacheprovider ptid/tests/test_p2_penalty.py > $OUT/preflight.log 2>&1 \
    || { echo "PREFLIGHT FAILED (see $OUT/preflight.log)"; exit 1; }
echo "PREFLIGHT PASSED $(date -u +%FT%TZ)"
D=experiments/node_miqp/diagnostics
L8=A1,A2s2,A2p,N0,M1,M2s,M2p,M0
dev="--loads edp --layouts $L8 --per-seed 2 --limits mid --budget 12,2000,30000,20000"
chain() {
    a=$1
    export PTID_PENALTY=$a
    cmds=(
        "PTID_ETA_HOURS=120 python -B $D/day_replay.py starts cases:dev:$L8:$SEEDS:2:VLPE $OUT/starts_${a}_s8286.jsonl \$W 1 all --days 6"
        "PTID_ETA_HOURS=120 python -B $D/day_replay.py $OUT/starts_${a}_s8286.jsonl $OUT/x5_${a}_s8286.jsonl \$W 1 all --arm VAL0"
        "python -B $D/participants_check.py $OUT/x5_${a}_s8286.jsonl --expect $NC"
        "PTID_ETA_HOURS=120 python -B $D/leader_fixed.py $OUT/end_${a}_s8286.json $OUT/x5_${a}_s8286.jsonl --dual --arms D --certs --workers \$W"
        "python -B ptid/runs/main_cases.py run $dev --days 8 --seeds $SEEDS --arms VLPE --out $OUT/d8_${a}_s8286.jsonl --workers \$W"
        "python -B ptid/runs/main_cases.py run $dev --days 6 --seeds $SEEDS --arms VLPE --out $OUT/d6_${a}_s8286.jsonl --workers \$W"
    )
    {
    echo "start $(date -u +%FT%TZ) arm $a seeds $SEEDS commit $P2_COMMIT"
    for c in "${cmds[@]}"; do
        W=$(cat $OUT/W 2>/dev/null); W=${W:-$W0}
        echo "+ [$(date -u +%FT%TZ) W=$W] $c"
        [ -n "$DRYRUN" ] && continue
        eval "$c" || { echo "exit 1 $(date -u +%FT%TZ)"; return 1; }
    done
    echo "exit 0 $(date -u +%FT%TZ)"
    } > $OUT/chain_${a}.log 2>&1
}
for a in orig bic p2; do chain $a & done
wait
