"""Checks of the hourly order bounds (no solver): kappa's bends and the piecewise-linear upper bound."""
import numpy as np

from ptid.method import probe
from ptid.runs.probe_order_exact import kappa_bends, kappa_upper

DELTAS = (.01, .12, .25, .3843, .49)


def second(delta, q, h=1e-4):
    return (probe.kappa(delta, q+h)-2*probe.kappa(delta, q)+probe.kappa(delta, q-h))/h**2


def test_bends():
    """kappa'' changes sign at q- and q+ (concave, convex, concave)."""
    for delta in DELTAS:
        lo, hi = kappa_bends(delta)
        for q, sign in ((lo*.8, -1), ((lo+hi)/2, 1), (hi*1.2, -1)):
            if q > 1e-3:
                assert np.sign(second(delta, q)) == sign, (delta, q)
    assert kappa_bends(.5)[0] == kappa_bends(.5)[1] == 1.


def test_upper():
    """U >= kappa on a fine grid (and beyond top), with equality at the touch points."""
    for delta in DELTAS:
        touch = list(np.geomspace(1e-3, 50., 25))+[.7, 2.2]
        xs, ys = kappa_upper(delta, touch, 50.)
        assert np.all(np.diff(xs) >= -1e-12)
        grid = np.concatenate([np.linspace(0., 5., 5001), np.linspace(5., 80., 3001)])
        u = np.interp(grid, xs, ys, right=np.nan)
        beyond = grid > xs[-1]
        u[beyond] = ys[-1]+(ys[-1]-ys[-2])/(xs[-1]-xs[-2])*(grid[beyond]-xs[-1])
        k = np.array([probe.kappa(delta, q) for q in grid])
        assert np.all(u >= k-1e-9), (delta, float((k-u).max()))
        for q in touch:
            assert abs(np.interp(q, xs, ys)-probe.kappa(delta, q)) < 1e-9


def test_probe_refit_settings():
    """Algorithm 1 inside probing runs with arm D's settings (warm node MIQP, the 'mid' limits)."""
    from ptid.runs import main_cases as mc, node_probe2
    mc.probe_settings((40, 2000, 30000, 20000))
    assert node_probe2.ST == mc.arm_settings(mc.limits(mc.PROBE_LIMITS))["D"]
    assert node_probe2.ST.node_warm and node_probe2.ST.node_seconds == 60
    assert node_probe2.DEVICES == mc.DEVICES and node_probe2.KEEP_MARGIN == mc.KEEP_MARGIN
    mc.probe_settings((40, 2000, 30000, 20000), ("devices", "keep_margin"))
    assert node_probe2.DEVICES == 2 and node_probe2.KEEP_MARGIN == node_probe2.M
    mc.probe_settings((40, 2000, 30000, 20000))
    assert node_probe2.DEVICES == mc.DEVICES and node_probe2.KEEP_MARGIN == mc.KEEP_MARGIN


def test_place_devices():
    """Devices go to the meters whose best move scores within m, the most open first, skipping meters that can
    already take an order of DEVICE_KW, at most DEVICES of them."""
    import numpy as np
    from ptid.runs import node_probe2 as P2
    old = P2.DEVICES
    P2.DEVICES = 2
    moves = {0: (9., None, ()), 1: (.5, None, ()), 2: (3., None, ()), 3: (1., None, ()), 4: (2., None, ())}
    room = np.zeros(5)
    room[3] = P2.DEVICE_KW/P2.BASE_KW
    assert P2.place_devices(moves, room) == [1, 4]
    P2.DEVICES = old


if __name__ == "__main__":
    test_bends()
    test_upper()
    test_probe_refit_settings()
    test_place_devices()
    print("ok")
