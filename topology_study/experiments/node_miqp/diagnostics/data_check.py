"""How the cases' data are generated, and whether the runs that are compared see the same data (the user, 2026-12-03:
"why are there differences in data? we propose mostly 8 + 0 and 7 + 1, check how the data are generated; check the data
in standalone"; then: "whenever we need a specific length of data, on the same seed, we should have the same data;
mainly 7 + 1 and 8 + 0, or fewer days"). For seed 81, draw 0, every layout:
  1. the data files: the study's (outputs/topology_study/edp_profiles.npz, data_external/pvgis_oviedo_2019) against
     standalone/data, byte for byte;
  2. x + 1 against (x + 1) + 0 for 2, 4, 6 and 8 days: the passive days (Simulator.history) against x passive days and
     the last day hour by hour as a probing day reads it with no order (probe_cert.probe_day: sim.hours(h, 1, u));
  3. the case's length: the 2-, 4-, 6-, 8- and 9-day cases against the first hours of the longest case that fits in the
     EDP profiles (10 days, or fewer when the case starts late in them);
  4. standalone against the study: standalone/topo's Simulator on the same 8-day and 4-day cases.
Each: the largest |difference| over the quantities (P, Q, Y = V0^2 - V^2, V0sq, Ppcc, Qpcc).
Before the fix of 2026-12-03 (main_cases.DATA_HOURS, later_days), 3 differed: Case.demand drew the load noise (4H x n)
and then the PCC voltage's hourly noise (H) from one stream, H = hours + 24, so another length redrew the voltage noise
(Y up to 5e-5 in the A cases), and Case.mg_net drew the PV window's first day from a range that shrank with the length
(in 11 of the 24 M cases of seeds 81-83 the 9-day case started a day earlier). The 8-day data did not change (bit for
bit, all layouts, seeds 81-83 and 91-92, every hidden source). Run from topology_study:
    python -B experiments/node_miqp/diagnostics/data_check.py
"""
from concurrent.futures import ProcessPoolExecutor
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


def gap(a, b, hours=None):
    """The largest |a - b| over the quantities, on a's hours (b may be longer)."""
    return max(float(np.abs(np.asarray(a[k])-np.asarray(b[k])[:len(a[k])]).max()) for k in KEYS)


def of(f, days):
    return replace(f, hours=24*days)


def layout_job(layout):
    f = mc.make_main(layout, 81, 0, "dev")
    pairing = {}
    for d in (2, 4, 6, 8):
        sim = Simulator(of(f, d))
        day = sim.hours(0, 24*(d-1))
        for h in range(24):
            day = join(day, sim.hours(24*(d-1)+h, 1))
        pairing[d] = gap(sim.history(), day)
    longest = min(10, (mc.pool_profiles(f.pool).shape[1]-f.start)//24-1)
    ref = Simulator(of(f, longest)).history()
    nested = {d: gap(Simulator(of(f, d)).history(), ref) for d in (2, 4, 6, 8, 9) if d < longest}
    g = smc.make_main(layout, 81, 0, "dev")
    alone = {d: gap(SSimulator(of(g, d)).history(), Simulator(of(f, d)).history()) for d in (4, 8)}
    return layout, pairing, longest, nested, alone


def show(d):
    return ", ".join(f"{k} days {v:.0e}" if v else f"{k} days 0" for k, v in d.items())


if __name__ == "__main__":
    print("1. data files (sha256, first 16 hex):")
    pairs = [(REPO/"outputs/topology_study/edp_profiles.npz", Path("standalone/data/edp_profiles.npz"))]
    pairs += [(REPO/"data_external/pvgis_oviedo_2019"/n, Path("standalone/data/pvgis_oviedo_2019")/n)
              for n in ("east.csv", "south.csv", "west.csv")]
    for a, b in pairs:
        print(f"   {b.name}: study {sha(a)}, standalone {sha(b)}, {'same' if sha(a) == sha(b) else 'DIFFERENT'}")
    print("\nthe largest |difference| over P, Q, Y, V0sq, Ppcc, Qpcc:")
    with ProcessPoolExecutor(4) as pool:
        for layout, pairing, longest, nested, alone in pool.map(layout_job, LAYOUTS):
            print(f"\n{layout} (seed 81, draw 0):")
            print(f"   2. (x + 1) + 0 against x + 1 with no order: {show(pairing)}")
            print(f"   3. against the first hours of the {longest}-day case:  {show(nested)}")
            print(f"   4. standalone against the study:            {show(alone)}")
