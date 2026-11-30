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
    mc.probe_settings((40, 2000, 30000, 20000), ("devices", "keep_margin", "pf_orders", "backoff", "moves_first"))
    assert node_probe2.DEVICES == 2 and node_probe2.KEEP_MARGIN == node_probe2.M and node_probe2.BACKOFF
    assert node_probe2.MOVES_FIRST
    assert abs(node_probe2.ORDER_TAN-mc.TAN_PF) < 1e-12
    mc.probe_settings((40, 2000, 30000, 20000))
    assert node_probe2.DEVICES == mc.DEVICES and node_probe2.KEEP_MARGIN == mc.KEEP_MARGIN
    assert node_probe2.ORDER_TAN == 0. and not node_probe2.BACKOFF and not node_probe2.MOVES_FIRST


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


def test_one_records_hours(monkeypatch):
    """node_probe2.one's day record (cost with the devices, the keep flag, the hourly log) with the heavy steps stubbed."""
    from types import SimpleNamespace
    from ptid.runs import node_probe2 as P2
    log = [dict(hour=h, lead="S", rivals=2, order={3: .01} if h == 1 else None, cost=5. if h == 1 else 0., fit=None,
                scale=1., gaps={"move 3": 1.2}, **({"expect": {"move 3": .4}} if h == 1 else {})) for h in range(24)]
    monkeypatch.setattr(P2, "Simulator", lambda f: SimpleNamespace(history=lambda: {}, hours=lambda a, b: {}))
    monkeypatch.setattr(P2, "model_of", lambda data: (None, False))
    monkeypatch.setattr(P2, "finish", lambda model, tree, seconds=0: (tree, []))
    monkeypatch.setattr(P2, "outcome", lambda model, tree, f, seconds=0: dict(f1=1.))
    monkeypatch.setattr(P2, "refit", lambda data, seconds=0, prev=None: ([(0, 1)], None, [], prev is not None))
    monkeypatch.setattr(P2, "probe_day", lambda f, sim, data, tree, arm, first, seconds=0:
                        (data, log, dict(moves=1, laterals=0, devices=[3])))
    row = P2.one(SimpleNamespace(name="x", hours=192), [(0, 1)], splits=(1,))
    day = row["splits"]["1"]["days"][0]
    assert day["kept"] is True and day["cost"] == 5.+P2.DEVICE_CNY and len(day["hourly"]) == 24
    assert day["hourly"][1]["order"] == {3: round(.01*P2.BASE_KW, 2)} and day["hourly"][1]["expect"] == {"move 3": .4}


if __name__ == "__main__":
    test_bends()
    test_upper()
    test_probe_refit_settings()
    test_place_devices()
    print("ok")
