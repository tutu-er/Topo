#!/bin/bash
# F1 and the E14 psi sweep on the server (the user, 2026-12-05: "On server"; "Then finish F1 and use the planned E14
# \psi sweep"; EXPERIMENTS.md section 6, phase F; the model: PHASE_F_MODEL.md).
# The phase B scheduler (phaseB.sh, PID 73382) was paused with SIGSTOP before the first launcher started, so no new
# phase B, E7 or phase E group starts; its running groups go on. This script:
#   1. waits for ~/f1/GO, written only after V2b (the fixed-offer control on M2p_1 s81, PC and server) passes;
#   2. starts the waves in order (8 days a wave, 8 workers): F1's other 23 feeder-days, both arms (seed 81's 7 into
#      the control rows' files, which already hold M2p_1 s81, so it is not rerun), then the E14 psi sweep on seed
#      81's 8 M days (question value 2000, 5000, 80000 CNY; both arms). A wave starts only when the 1-minute load
#      leaves at least 8 of the 32 cores free and 14 GB of memory are available (a worker holds about 1.3 GB), so
#      nothing is oversubscribed (the time limits are wall-clock);
#   3. resumes the scheduler (SIGCONT 73382) when every wave has ended, and also if this script exits early (trap).
# Code: ~/f1/diagnostics/battery_replay.py (the repo's, f1_version 2) on ~/Topo at freeze-20261204 (not moved).
# Rows: ~/f1/phaseF/f1_<wave>.jsonl; the 5 + 1 rows read: ~/f1/phaseB (copies of ~/runs/B/e4_x5_s8x.jsonl).
cd /home/ubuntu/Topo/topology_study || exit 1
export PATH=/home/ubuntu/miniconda3/envs/Topo311/bin:/opt/gurobi1300/linux64/bin:$PATH
export OMP_NUM_THREADS=1 MKL_NUM_THREADS=1 OPENBLAS_NUM_THREADS=1 PYTHONPATH=/home/ubuntu/Topo/topology_study
F=/home/ubuntu/f1
LOG=$F/f1_server.log
SCHED=73382
CORES=32
NEED=8
MEM_GB=14
say() { echo "$(date -u '+%F %T') $*" >> $LOG; }
resume() { kill -CONT $SCHED 2>/dev/null && say "scheduler $SCHED resumed (SIGCONT)"; }
trap resume EXIT
# wave: OUT-name arm feeders [question value]
waves=("srv_fixed fixed _s81" "srv_soc soc _s81" "s82_fixed fixed _s82" "s82_soc soc _s82"
       "s83_fixed fixed _s83" "s83_soc soc _s83"
       "e14_v2000_fixed fixed _s81 2000" "e14_v2000_soc soc _s81 2000"
       "e14_v5000_fixed fixed _s81 5000" "e14_v5000_soc soc _s81 5000"
       "e14_v80000_fixed fixed _s81 80000" "e14_v80000_soc soc _s81 80000")
say "launcher v2 started (pid $$); waiting for $F/GO"
until [ -e $F/GO ]; do sleep 60; done
say "GO found"
for w in "${waves[@]}"; do
    set -- $w
    while :; do
        load=$(cut -d' ' -f1 /proc/loadavg)
        free=$(awk -v l="$load" -v c=$CORES 'BEGIN { print int(c-l) }')
        mem=$(awk '/MemAvailable/ { print int($2/1048576) }' /proc/meminfo)
        [ "$free" -ge $NEED ] && [ "$mem" -ge $MEM_GB ] && break
        sleep 120
    done
    extra=""
    [ -n "$4" ] && extra="--value $4"
    say "start $1 ($NEED workers, arm $2, feeders $3 $extra; load $load, memory $mem GB)"
    ( python -u -B $F/diagnostics/battery_replay.py run $F/phaseF/f1_$1.jsonl $NEED $2 $3 $extra \
          > $F/phaseF/f1_$1.log 2>&1
      echo "exit $?" >> $F/phaseF/f1_$1.log ) &
    sleep 300                                   # let the wave's workers show in the load before the next is read
done
wait
say "every wave ended"
