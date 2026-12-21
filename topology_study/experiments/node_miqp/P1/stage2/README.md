# P1.3 development stage 2

The user reviewed seed 81 and authorized the next stage on 2026-12-21.
This follows the study plan at 14334141. Use the research checkout fbe496d0.
Seed 81 is read only. Seeds 82 through 86 provide 80 additional cases and
640 baseline days, with five RAND-H repetitions, two RAND-F and one EXC.
Keep settled spending as the target, the registered repair, D3, the v2 M
resource model, and the WG dual search with WGT limits. No confirmation
case or EDP hold-out is used.

Put stage2.py, readout2.py, audit2.py, launch2.sh and finish2.sh next to
the exact stage1.py, audit_days.py, noise_gate.py and readout.py used on
seed 81, in a fresh control directory. Use LF on the server. Verify all
nine against scripts.sha256. Run bash launch2.sh gates before launching
finish2.sh with the new run name P13S82to86 and the expected instance ID.
ARM_IDLE_STOP opts in to guest shutdown on the dedicated stop-on-shutdown
host after a 20 minute collection window. HOLD prevents shutdown. No other
workload should be assigned to the host.

The gate checks seed 81 against its recovered SHA256SUMS and reruns G2
on the registered pair without placing new orders. A plans are filtered
from P1Min. M plans and ends must come from the corrected P1M s8286 files.
The old all-seed M rows in P1Min cannot supply these plans. G1 also replays
the matched random streams for every new baseline using its own orders.

Collect-Stage2.ps1 checks the server archive and individual hashes. It can
resume with an independently recorded ExpectedSHA256. STAGE2.md covers the
new 80 cases. REPORT.md pools all 96 development cases. The sampling unit
for A/M twins includes seed, paired layout and draw. Both reports have
companion JSON files. All generated data and logs stay off the public branch.
