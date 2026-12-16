import numpy as np

from probe.model import build
from probe.replay import truth_audit
from stress import difference_range, stress_case


def test_long_history_can_exclude_the_physical_coefficients():
    short, long = [stress_case(t, 6) for t in (192, 3072)]
    bounds = []
    for name, values in short.inputs.history.items():
        assert np.array_equal(values, long.inputs.history[name][:192])
    for case in (short, long):
        h = build(case.inputs, 4)
        cap, ds = h.gate("broad")
        assert ds is not None
        bounds.append(difference_range(h, ds))
        assert truth_audit(case, h, cap)["truth_in_set"] == (case is short)
    assert bounds[0]["lo_mohm"] < -2. < bounds[1]["lo_mohm"]
    assert max(x["gap"] for x in bounds) < 1e-6
