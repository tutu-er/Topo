#!/bin/bash
# P0S-1 (EXPERIMENTS.md, "Decisions on the consolidated plan and phase P0", D20 and the validation V1 and V7; the
# review of 4538c48, F2): real closed-loop WG 5 + 1 days in the corrected M-set battery world before any batch.
# Code: branch exp/paper_p0_20261218 at $P0S_COMMIT (the battery world 4538c48 + c37c1b0, the checker 96071c4) in
# ~/Topo_P0S (a git worktree of ~/Topo; read only). Development seed 81 only; nothing is adopted or frozen.
#   1. preflight: p2 / eta 120 settings, the battery world the default, pytest of the battery-world tests;
#   2. the start rows of 4 seed-81 cases copied from WG's running 5 + 0 starts (complete lines only):
#      M2p_1 (meter 50, V1), M2p_0, M2s_0 (M) and A2p_0 (A: the households world inside the new code path);
#   3. each case's 5 + 1 day as phaseWGS.sh runs it (VAL0's day, START_CLIMB=0,SWITCH_CLIMB=0, eta 120), one process
#      per case, the live data kept (battery_day.py day);
#   4. the checks: switch check with battery_world, participants_check, the rebuild against the live data to 1e-12,
#      M orders within their hour's ranges, the battery limits, meter 50 (battery_day.py check);
#   5. DUAL as the reported 5 + 1 ending (leader_fixed --dual --arms D --loop-arm WG --certs) and the full
#      false-certificate check of the days.
# Rows ~/runs/P0S/x5_WG_bat_s81.jsonl, end_WG_bat_s81.json, check_WG_bat_s81.json; logs chain_P0S1.log, pytest_P0S1.log.
# Never touches ~/Topo_P0 or ~/runs/P0 (another run). About 6 job-h, at most 4 processes at a time.
# Usage: P0S_COMMIT=<short commit of ~/Topo_P0S> nohup bash phaseP0S1.sh > ~/runs/P0S/phaseP0S1.log 2>&1 &
TS=/home/ubuntu/Topo_P0S/topology_study
OUT=/home/ubuntu/runs/P0S
[ -n "$P0S_COMMIT" ] || { echo "give P0S_COMMIT"; exit 1; }
cd $TS || exit 1
[ "$(git rev-parse --short=8 HEAD)" = "${P0S_COMMIT:0:8}" ] || { echo "checkout is not at $P0S_COMMIT"; exit 1; }
[ -z "$(git status --porcelain --untracked-files=no)" ] || { echo "checkout is dirty"; exit 1; }
mkdir -p $OUT/npz
export OMP_NUM_THREADS=1 MKL_NUM_THREADS=1 OPENBLAS_NUM_THREADS=1 PYTHONPATH=$TS PTID_PENALTY=p2
unset PTID_ETA_HOURS
source ~/miniconda3/etc/profile.d/conda.sh; conda activate Topo311
D=experiments/node_miqp/diagnostics
CASES="M2p_1_n74_s81 M2p_0_n74_s81 M2s_0_n68_s81 A2p_0_n74_s81"
log=$OUT/chain_P0S1.log
{
echo "start $(date -u +%FT%TZ) P0S-1 commit $P0S_COMMIT"
PTID_ETA_HOURS=120 python -B - <<'PY' || { echo "PREFLIGHT FAILED: settings"; echo "exit 1 $(date -u +%FT%TZ)"; exit 1; }
from ptid.method import model
from ptid.runs import households as hh, probe_cert as P
assert model.PENALTY == "p2" and model.ETA_HOURS == 120, (model.PENALTY, model.ETA_HOURS)
assert hh.WORLD == "battery", hh.WORLD
assert hh.battery_world()["version"] == 1, hh.battery_world()
assert P.START_CLIMB is True and P.SWITCH_CLIMB is True     # the module defaults; the days turn both off by switches
print("settings as stated: p2 eta 120, world battery v1")
PY
python -B -m pytest -q -p no:cacheprovider ptid/tests/test_battery_world.py ptid/tests/test_households.py \
    ptid/tests/test_mg_cases.py > $OUT/pytest_P0S1.log 2>&1 \
    || { echo "PREFLIGHT FAILED: pytest ($OUT/pytest_P0S1.log)"; echo "exit 1 $(date -u +%FT%TZ)"; exit 1; }
echo "PREFLIGHT PASSED $(date -u +%FT%TZ): $(tail -n 1 $OUT/pytest_P0S1.log)"
python -B - /home/ubuntu/runs/WGS/starts_WG_s8186.jsonl $OUT/starts_WG_s81sub.jsonl $CASES <<'PY' || { echo "exit 1 $(date -u +%FT%TZ)"; exit 1; }
import json, sys
src, out, cases = sys.argv[1], sys.argv[2], sys.argv[3:]
rows = {}
for line in open(src):
    if line.strip().endswith("}"):                  # complete lines only (the file is still being appended)
        r = json.loads(line)
        rows[r["feeder"]] = line
pick = [rows[f"main_edp_dev_{c}"] for c in cases]   # KeyError: a start is missing
open(out, "w").writelines(pick)
print("starts copied:", len(pick), "from", src)
PY
echo "+ days: $CASES"
echo "  begin $(date -u +%FT%TZ)"
pids=""
for c in $CASES; do
    PTID_ETA_HOURS=120 python -B $D/battery_day.py day $OUT/starts_WG_s81sub.jsonl $c $OUT/day_$c.jsonl \
        $OUT/npz/main_edp_dev_$c.npz > $OUT/day_$c.log 2>&1 & pids="$pids $!"
done
rc=0; for p in $pids; do wait $p || rc=1; done
for c in $CASES; do tail -n 3 $OUT/day_$c.log; done
[ $rc = 0 ] || { echo "a day failed"; echo "exit 1 $(date -u +%FT%TZ)"; exit 1; }
cat $(for c in $CASES; do echo $OUT/day_$c.jsonl; done) > $OUT/x5_WG_bat_s81.jsonl
echo "  end $(date -u +%FT%TZ): $(wc -l < $OUT/x5_WG_bat_s81.jsonl) rows"
step() { echo "+ $*"; echo "  begin $(date -u +%FT%TZ)"; eval "$@" || { echo "exit 1 $(date -u +%FT%TZ)"; exit 1; }; echo "  end $(date -u +%FT%TZ)"; }
step "python -B $D/participants_check.py $OUT/x5_WG_bat_s81.jsonl --expect 4"
step "PTID_ETA_HOURS=120 python -B $D/battery_day.py check $OUT/x5_WG_bat_s81.jsonl $OUT/npz $OUT/check_WG_bat_s81.json WG"
step "PTID_ETA_HOURS=120 python -B $D/leader_fixed.py $OUT/end_WG_bat_s81.json $OUT/x5_WG_bat_s81.jsonl --dual --arms D --loop-arm WG --certs --workers 4"
step "PTID_ETA_HOURS=120 python -B $D/wrong_cert_check.py $OUT/x5_WG_bat_s81.jsonl --workers 4"
(cd $OUT && md5sum starts_WG_s81sub.jsonl x5_WG_bat_s81.jsonl end_WG_bat_s81.json check_WG_bat_s81.json)
echo "exit 0 $(date -u +%FT%TZ)"
} > $log 2>&1
