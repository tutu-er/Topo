#!/bin/bash
# F1 on the server (the user, 2026-12-05: "On server"; EXPERIMENTS.md section 6, phase F; the model: PHASE_F_MODEL.md).
# The phase B scheduler (phaseB.sh, PID 73382) was paused with SIGSTOP before this script started, so no new phase B
# or E7 group starts; its running groups go on. This script:
#   1. waits for ~/f1/GO, written only after V2b (the fixed-offer control on M2p_1 s81) passes;
#   2. starts F1's server days in waves (seeds 82 and 83, both arms, 8 days a wave, 8 workers), each only when the
#      1-minute load leaves at least 8 of the 32 cores free, so nothing is oversubscribed (the time limits are
#      wall-clock);
#   3. resumes the scheduler (SIGCONT 73382) when every wave has ended, and also if this script exits early (trap).
# Code: ~/f1/diagnostics/battery_replay.py (the repo's, commit adafd4e) on ~/Topo at freeze-20261204 (not moved).
# Rows: ~/f1/phaseF/f1_<wave>.jsonl; the 5 + 1 rows read: ~/f1/phaseB (copies of ~/runs/B/e4_x5_s8x.jsonl).
cd /home/ubuntu/Topo/topology_study || exit 1
export OMP_NUM_THREADS=1 MKL_NUM_THREADS=1 OPENBLAS_NUM_THREADS=1 PYTHONPATH=/home/ubuntu/Topo/topology_study
F=/home/ubuntu/f1
LOG=$F/f1_server.log
SCHED=73382
CORES=32
NEED=8
say() { echo "$(date -u '+%F %T') $*" >> $LOG; }
resume() { kill -CONT $SCHED 2>/dev/null && say "scheduler $SCHED resumed (SIGCONT)"; }
trap resume EXIT
waves=("s82_fixed fixed _s82" "s82_soc soc _s82" "s83_fixed fixed _s83" "s83_soc soc _s83")
say "launcher started (pid $$); waiting for $F/GO"
until [ -e $F/GO ]; do sleep 60; done
say "GO found"
for w in "${waves[@]}"; do
    set -- $w
    while :; do
        load=$(cut -d' ' -f1 /proc/loadavg)
        free=$(awk -v l="$load" -v c=$CORES 'BEGIN { print int(c-l) }')
        [ "$free" -ge $NEED ] && break
        sleep 120
    done
    say "start $1 ($NEED workers, arm $2, feeders $3; load $load)"
    ( python -u -B $F/diagnostics/battery_replay.py run $F/phaseF/f1_$1.jsonl $NEED $2 $3 > $F/phaseF/f1_$1.log 2>&1
      echo "exit $?" >> $F/phaseF/f1_$1.log ) &
    sleep 300                                   # let the wave's workers show in the load before the next is read
done
wait
say "every wave ended"
