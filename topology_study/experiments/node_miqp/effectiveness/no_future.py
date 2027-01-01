"""Does anything of the day after the X ordinary days reach what is known when it begins?

    PTID_ETA_HOURS=96 python -B no_future.py OUT.json X CASE [CASE ...]        X + 1 days in all

The case is simulated twice: as it is, and with every customer's demand and the source voltage of the last day replaced (demand x 0.3 to 3, each quarter-hour and customer its own factor; voltage +- 1%).
What the start and the first hour of the probing day are made from must be the same in both: the readings of the first X days, eta, the line ratings, the batteries' charge, and the offers of the first
hour, which hold the customers' forecasts. The true demand of the last day must differ, or the test tests nothing."""
import json
import os
import sys
from unittest.mock import patch

import numpy as np


def view(f, X):
    from day_replay import penalty_of
    from ptid.runs import households
    from ptid.runs.node_study import Simulator
    sim = Simulator(f)
    data = sim.hours(0, 24*X)
    w = households.world(f, sim, 24*X)
    assert type(w).__name__ == ("Microgrids" if f.der else "Households") and hasattr(w, "soc") == bool(f.der), "another world"
    out = {k: np.array(v) for k, v in data.items()}
    out["eta"] = np.array(penalty_of(data)["eta"])
    out["rating"] = np.array(w.rating())
    out["charge"] = np.array(w.soc if hasattr(w, "soc") else w.S)
    out["offers"] = np.array(w.ranges(0) if hasattr(w, "ranges") else (w.D, w.Dpk))
    return out, np.array(sim.p[96*X:96*(X+1)])


def check(c, X):
    from ptid.runs import main_cases as mc
    from probed_baselines import case
    mc.probe_settings((None, None, None, 20000.), (), "WGT")
    f = case(c, X+1)
    real = type(f).demand

    def other(self, *a, **k):
        d, v = real(self, *a, **k)
        d, v, g = np.array(d), np.array(v), np.random.default_rng(7)
        d[96*X:96*(X+1)] *= g.uniform(.3, 3., d[96*X:96*(X+1)].shape)
        v[96*X:96*(X+1)] *= g.uniform(.99, 1.01, v[96*X:96*(X+1)].shape)
        return d, v
    a, last = view(f, X)
    with patch.object(type(f), "demand", other):
        b, changed = view(f, X)
    assert not np.allclose(last, changed), f"{c}: the last day did not change"
    off = {k: float(np.abs(a[k]-b[k]).max()) for k in a}
    bad = {k: v for k, v in off.items() if v > (1e-11 if k == "Y" else 0.)}       # Y: the power flow repeats until the worst hour of the whole record has settled
    return dict(case=c, days=X, same=sorted(a), largest_difference=off, ok=not bad, changed_demand=float(np.abs(last-changed).max()))


if __name__ == "__main__":
    out, X, cases = sys.argv[1], int(sys.argv[2]), sys.argv[3:]
    assert os.environ.get("PTID_ETA_HOURS") == str(24*X)
    R = [check(c, X) for c in cases]
    json.dump(R, open(out, "w", encoding="utf-8"), indent=1)
    for r in R:
        print("NO FUTURE" if r["ok"] else "THE LAST DAY IS SEEN", r["case"], r["largest_difference"])
    sys.exit(0 if all(r["ok"] for r in R) else 1)
