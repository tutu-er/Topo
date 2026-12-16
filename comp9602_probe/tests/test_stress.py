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


def test_matched_histories_preserve_loads_and_change_coverage():
    for r in (0, 6):
        ac = stress_case(3072, r)
        ideal = stress_case(3072, r, linear=True)
        for k in ("P", "Q", "V0sq"):
            np.testing.assert_array_equal(ac.inputs.history[k], ideal.inputs.history[k])
        assert not np.array_equal(ac.inputs.history["Y"], ideal.inputs.history["Y"])
        for case in (ac, ideal):
            h = build(case.inputs, 4)
            cap, ds = h.gate("broad")
            assert ds is not None and difference_range(h, ds)["lo_mohm"] > -2.
            assert truth_audit(case, h, cap)["truth_in_set"] == (case is ideal)


def test_history_control_changes_only_the_time_mean_of_the_disputed_drop():
    no_line, line = [stress_case(192, r, linear=True) for r in (0, 6)]
    # Fixed A/B flows produce a constant physical offset. Remove the
    # common fixed and stochastic gains before taking this difference.
    obs = [c.inputs.history for c in (no_line, line)]
    dry = [d["V0sq"][:, None] - d["Y"] for d in obs]
    np.testing.assert_array_equal(dry[1][:, 4:], dry[0][:, 4:])
    # Restoring the two gain-free squared-voltage drops by replaying
    # the original measurement stream gives a check of sign and scaling.
    sim = no_line.simulator
    unit = np.ones((192, 6))
    gains = sim.meters.read(0, unit, unit, unit, unit[:, 0], unit[:, 0].astype(complex))
    factor = gains["V0sq"][:, None] - gains["Y"]
    offset = 2 * (.006 * 4*1.5 + .0024 * 4*.45) / (.8 * 200)
    np.testing.assert_allclose(((dry[0]-dry[1])/factor)[:, :4], offset, atol=2e-15, rtol=0)
