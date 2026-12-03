"""How the cases' data are generated, and whether the runs that are compared see the same data (the user, 2026-12-03:
"why are there differences in data? we propose mostly 8 + 0 and 7 + 1, check how the data are generated; check the data
in standalone"). For seed 81, draw 0, every layout:
  1. the data files: the study's (outputs/topology_study/edp_profiles.npz, data_external/pvgis_oviedo_2019) against
     standalone/data, byte for byte;
  2. 8 + 0 against 7 + 1: the 8 passive days (Simulator.history) against 7 passive days and the 8th day hour by hour as
     a probing day reads it with no order (probe_cert.probe_day: sim.hours(h, 1, u)); they should be equal;
  3. the case's length: the first 8 days of the 9-day case (the trap test's --days 9) against the 8-day case;
  4. standalone against the study: standalone/topo's Simulator on the same case;
  5. the M cases' PV start day (Case.mg_net draws it from [PV_DAYS[0], PV_DAYS[1] - days - 1), so it depends on the
     case's length) for the 8-day and the 9-day case, seeds 81-83, draws 0-1.
Each of 2-4: the largest |difference| per quantity (P, Q, Y = V0^2 - V^2, V0sq, Ppcc, Qpcc). Findings (2026-12-03):
1 and 4 identical; 2 identical up to the power flow's round-off (1e-12); 3 differs, because Case.demand draws the load
noise (4H x n) and then the PCC voltage's hourly noise (H) from one stream, H = hours + 24, so a longer case moves the
voltage noise to other draws (P, Q unchanged; V0 and hence Y, Ppcc, Qpcc change), and in 11 of the 24 M cases the PV
window starts a day earlier (P changes too). Run from topology_study:
    python -B experiments/node_miqp/diagnostics/data_check.py
"""
from dataclasses import replace
import hashlib
from pathlib import Path
import sys

import numpy as np

sys.path.insert(0, "standalone")
from ptid.runs import main_cases as mc                      # noqa: E402
from ptid.runs.node_study import Simulator, join            # noqa: E402
from topo.runs import main_cases as smc                      # noqa: E402
from topo.runs.node_study import Simulator as SSimulator     # noqa: E402

REPO = Path("..")
LAYOUTS = ("A1", "A2s2", "A2p", "N0", "M1", "M2s", "M2p", "M0")
KEYS = ("P", "Q", "Y", "V0sq", "Ppcc", "Qpcc")


def sha(path):
    return hashlib.sha256(Path(path).read_bytes()).hexdigest()[:16]


def diff(a, b):
    return {k: float(np.abs(np.asarray(a[k])-np.asarray(b[k])).max()) for k in KEYS}


def show(d):
    return ", ".join(f"{k} {v:.1e}" if v else f"{k} 0" for k, v in d.items())


print("1. data files (sha256, first 16 hex):")
pairs = [(REPO/"outputs/topology_study/edp_profiles.npz", Path("standalone/data/edp_profiles.npz"))]
pairs += [(REPO/"data_external/pvgis_oviedo_2019"/n, Path("standalone/data/pvgis_oviedo_2019")/n)
          for n in ("east.csv", "south.csv", "west.csv")]
for a, b in pairs:
    print(f"   {b.name}: study {sha(a)}, standalone {sha(b)}, {'same' if sha(a) == sha(b) else 'DIFFERENT'}")

for layout in LAYOUTS:
    f = mc.make_main(layout, 81, 0, "dev")
    sim = Simulator(f)
    h8 = sim.history()
    day = sim.hours(0, f.hours-24)
    for h in range(24):
        day = join(day, sim.hours(f.hours-24+h, 1))
    nine = Simulator(replace(f, hours=f.hours+24)).hours(0, f.hours)
    alone = SSimulator(smc.make_main(layout, 81, 0, "dev")).history()
    print(f"\n{layout} (seed 81, draw 0, {f.hours} h):")
    print(f"   2. 8 + 0 against 7 + 1 with no order: {show(diff(h8, day))}")
    print(f"   3. first 8 days of the 9-day case:     {show(diff(h8, nine))}")
    print(f"   4. standalone against the study:      {show(diff(h8, alone))}")

print("\n5. the M cases' PV start day (day of 2019, from 0), 8-day case against 9-day case:")
for layout in ("M1", "M2s", "M2p", "M0"):
    for seed in (81, 82, 83):
        for draw in (0, 1):
            f = mc.make_main(layout, seed, draw, "dev")
            days = [int(np.random.default_rng([mc.SEED, 18, f.key]).integers(mc.PV_DAYS[0], mc.PV_DAYS[1]-(h+24)//24))
                    for h in (f.hours, f.hours+24)]
            print(f"   {layout}_{draw} s{seed}: {days[0]} against {days[1]}{'' if days[0] == days[1] else ', a day earlier'}")
