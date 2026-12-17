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
    mc.probe_settings((12, 2000, 30000, 20000))
    from ptid.runs import probe_order_exact
    assert probe_order_exact.HOMES == 12 == node_probe2.HOMES       # the budget's customers per hour reach the orders
    assert node_probe2.DECIDED == mc.DECIDED is True                 # Algorithm 1 ends with the decided tree
    assert node_probe2.PREV_POLISH == node_probe2.M                  # the day's end moves a meter only by m
    from ptid.runs import probe_cert as P
    assert P.ADDITIONS and not hasattr(P, "REFRESH")                 # one-edit rivals with additions; no re-search
    assert node_probe2.ST == mc.arm_settings(mc.limits(mc.PROBE_LIMITS))["D"]
    assert node_probe2.ST.node_warm and node_probe2.ST.node_seconds == 60
    assert node_probe2.DEVICES == mc.DEVICES
    from ptid.runs import probe_cert
    assert node_probe2.KEEP_MARGIN == node_probe2.M and probe_cert.DEVICES == 0     # the certificate-driven day
    mc.probe_settings((12, 2000, 30000, 20000), ("devices",))
    assert probe_cert.DEVICES == 2 and node_probe2.DEVICES == mc.DEVICES             # the device sensitivity
    mc.probe_settings((12, 2000, 30000, 20000), ("no_devices",))
    assert probe_cert.DEVICES == 0
    mc.probe_settings((12, 2000, 30000, 20000), ("v1", "devices", "keep_margin", "pf_orders", "backoff", "moves_first"))
    assert node_probe2.DEVICES == 2 and node_probe2.KEEP_MARGIN == node_probe2.M and node_probe2.BACKOFF
    assert node_probe2.MOVES_FIRST
    assert abs(node_probe2.ORDER_TAN-mc.TAN_PF) < 1e-12
    mc.probe_settings((12, 2000, 30000, 20000), ("v1",))
    assert node_probe2.DEVICES == mc.DEVICES and node_probe2.KEEP_MARGIN == mc.KEEP_MARGIN
    assert node_probe2.ORDER_TAN == 0. and not node_probe2.BACKOFF and not node_probe2.MOVES_FIRST


def test_probe_runs_the_proposed_arm():
    """Algorithm 1 inside probing runs the run's proposed arm (until 2026-12-02 always arm D), and the ladder row says
    which one ran."""
    from ptid.runs import main_cases as mc, node_probe2
    for arm in ("S", "S2", "D"):
        mc.probe_settings((12, 2000, 30000, 20000), (), arm)
        assert node_probe2.ST == mc.arm_settings(mc.limits(mc.PROBE_LIMITS))[arm]
    assert mc.stamp({}, (12, 2000, 30000, 20000), (), "S")["refit_arm"] == "S"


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


def test_cert_lines_and_devices():
    """probe_cert: cabinet lines hold two or more lines; devices go to the meters of the open one-meter questions the
    participants cannot answer within the day, that cannot take DEVICE_UP_KW, smallest gap first, at most DEVICES."""
    from ptid.runs import probe_cert as P
    tree = [(1, 2), (3, 4), (1, 2, 3, 4, 5), (6, 7), (6, 7, 8), (1, 2, 3, 4, 5, 6, 7, 8)]
    assert P.cabinet_lines(tree) == [(1, 2, 3, 4, 5), (1, 2, 3, 4, 5, 6, 7, 8)]
    room = np.zeros(8)
    room[4] = P.DEVICE_UP_KW/P.BASE_KW
    gaps, meters = {"a": 1., "b": .5, "c": 3., "d": .2, "e": .1}, {"a": 4, "b": 2, "c": 7, "d": 2, "e": 5}
    old, P.DEVICES = P.DEVICES, 2
    assert P.place_devices(gaps, meters, room, {"a", "b", "c", "d"}) == [2, 7]      # e is answerable without one
    assert P.place_devices(gaps, meters, room, {"c"}) == [7]
    old_z, P.Z_DAY = P.Z_DAY, 1.64                  # the rule as it was until 2026-12-04 (Z_DAY dropped since)
    assert not P.day_enough(1.4, .37) and P.day_enough(11., 3.) and not P.day_enough(10., 3.)  # E - 1.64 sqrt(2E)
    P.Z_DAY = 0.
    assert P.day_enough(1.4, 1.4) and not P.day_enough(1.4, 1.41)                  # Z_DAY = 0: E itself
    P.DEVICES, P.Z_DAY = old, old_z


def test_cert_margin():
    """Since 2026-12-04 (Z_DAY = 0, the user) a question is answered at its target now: m, and m + ln 50 for the
    unmetered load's place. With Z_DAY = 1.64 (until then) the passive rest of the day had to keep its gap above m with
    95% confidence: the margin m + max(0, 1.64 sqrt(2E) - E), E = rate x hours left; m at the end of the day; at most
    m + 1.64^2 / 2."""
    from ptid.runs import probe_cert as P
    assert P.Z_DAY == 0. and all(P.margin(r, h) == P.M for r in (0., .05, 1.) for h in (0, 12, 24))
    assert P.target("load to L3") == P.PLACE_MARGIN and abs(P.PLACE_MARGIN-(P.M+np.log(50))) < 1e-12
    assert P.target("L3 meter 4") == P.M and P.margin(.05, 20, P.target("load to root")) == P.PLACE_MARGIN
    assert P.settled_by_end(P.PLACE_MARGIN-.1, 0., 24, P.PLACE_MARGIN) == 0. and P.settled_by_end(P.M, 0., 24) == 1.
    old_z, P.Z_DAY = P.Z_DAY, 1.64
    assert P.margin(.05, 0) == P.M and P.margin(0., 24) == P.M
    E = .05*20
    assert abs(P.margin(.05, 20)-(P.M+1.64*np.sqrt(2*E)-E)) < 1e-12               # 1.32 above m
    top = P.M+P.Z_DAY**2/2
    assert all(P.M <= P.margin(r, h) <= top+1e-12 for r in np.linspace(0, 1, 41) for h in range(25))
    assert abs(P.margin(P.Z_DAY**2/2/24, 24)-top) < 1e-12                           # the largest, at E = 1.64^2 / 2
    assert P.margin(.5, 24) == P.M                                                  # the passive day alone answers it
    # the gap passes the margin before it is answered: day_enough's rule for the passive hours left
    g = P.margin(.05, 20)
    assert P.day_enough(E, P.M-(g+1e-9)) and not P.day_enough(E, P.M-(g-1e-3))
    P.Z_DAY = old_z


def test_lateral_additions():
    """Missed-lateral questions: unions of 2-4 single-meter children of one node, never all its children, with a
    flexible meter among them."""
    from types import SimpleNamespace
    from ptid.runs import probe_cert as P
    model = SimpleNamespace(leaves=8, n=8)
    up = np.zeros(8)
    up[0] = 1.
    out = P.additions(model, [(0, 1, 2, 3, 4, 5)], up)
    assert len(out) == 5+10+10                                  # with meter 0, from 1-3 of the other 5 singles
    assert "add 0 1" in out and "add 0 3 4 5" in out and "add 6 7" not in out
    assert out["add 0 1"] == ((0, 1), (0, 1, 2, 3, 4, 5))


def toy_questions(monkeypatch, gain):
    """probe_cert with a toy score (H = 100 - each line's gain), no meter moves and no node MIQP."""
    from types import SimpleNamespace
    from ptid.runs import probe_cert as P
    monkeypatch.setattr(P, "score", lambda model, tree: 100.-sum(gain.get(tuple(C), 0.) for C in tree))
    monkeypatch.setattr(P, "meter_moves", lambda model, tree, n, cross=None: {})
    monkeypatch.setattr(P, "node_label", lambda model, tree, L, seconds: {"other": None})
    monkeypatch.setattr(P, "polish", lambda model, tree, n, margin=1e-3: (tree, []))
    monkeypatch.setattr(P, "passive_rate", lambda model, trees, lead, keys, data, first: dict.fromkeys(keys, 0.))
    monkeypatch.setattr(P, "union_search", lambda model, tree, kids: None)
    monkeypatch.setattr(P, "node_miqp", lambda model, tree, kids, seconds, start=None: (None, None, 0))
    return P, SimpleNamespace(leaves=8, n=8)


def test_one_edit_questions(monkeypatch):
    """The questions are the tree's one-edit rivals within reach, for every line (a lateral too, not only cabinet
    lines): remove it, or make it one child bigger or smaller at its node; and the additions."""
    P, model = toy_questions(monkeypatch, {(0, 1): 3., (0, 1, 2, 3): 1., (4, 5): 50.})
    up = np.zeros(8)
    up[6] = 1.
    trees, _ = P.questions(model, [(0, 1), (0, 1, 2, 3), (4, 5)], within=P.M, up=up)
    names = {k: T for k, T in trees.items() if k != "T"}
    assert P.canonical([(0, 1, 2, 3), (4, 5)]) in names.values()     # the lateral (0, 1) removed: 3 worse, kept
    assert P.canonical([(0, 1), (4, 5)]) in names.values()           # the line (0, 1, 2, 3) removed: 1 worse
    assert not any((0, 1) in T and (0, 1, 2, 3) in T and (4, 5) not in T for T in names.values())    # 50: out
    assert P.canonical([(0, 1), (6, 7), (0, 1, 2, 3), (4, 5)]) in names.values()    # "add 6 7" (6 is flexible)
    assert any(k.startswith("add") for k in names)


def test_new_line_question(monkeypatch):
    """At a node with NEW_LINE_KIDS or more children the node MIQP's best new line is a question (a cabinet line the
    tree misses); a narrower node gets none."""
    P, model = toy_questions(monkeypatch, {(2, 3, 4): 1.})
    monkeypatch.setattr(P, "node_miqp", lambda model, tree, kids, seconds, start=None: ((2, 3, 4), 0., 2))
    trees, _ = P.questions(model, [(0, 1)], within=P.M)
    assert trees["new at root"] == P.canonical([(0, 1), (2, 3, 4)])          # the root: (0, 1) and 6 single meters
    assert not any(k.startswith("new at L") for k in trees)                  # (0, 1) has 2 children


def test_ask_climbs_and_keeps_leaders(monkeypatch):
    """ask moves to a one-edit rival better by m (STEADY; here: without the line (2, 3), 6 better) and asks again from
    it; a rival better by less than m stays a question instead. The trees the questions were built from earlier that
    day stay rivals ("led j") while not answered."""
    P, model = toy_questions(monkeypatch, {(0, 1): 10., (2, 3): -6.})
    trees, _, _ = P.ask(model, [(0, 1), (2, 3)], None, 0, 24, led=[[(4, 5)]])
    assert trees["T"] == P.canonical([(0, 1)])                      # climbed: 6 >= m
    assert P.canonical([(4, 5)]) not in trees.values()               # 10 worse: answered, out
    P, model = toy_questions(monkeypatch, {(0, 1): 10., (2, 3): -2., (6, 7): -1.})
    trees, _, _ = P.ask(model, [(0, 1), (2, 3)], None, 0, 24, led=[[(0, 1), (2, 3), (6, 7)]])
    assert trees["T"] == P.canonical([(0, 1), (2, 3)])              # 2 better is not decided: no climb
    assert P.canonical([(0, 1)]) in trees.values()                   # ... it is a question
    assert trees["led 0"] == P.canonical([(0, 1), (2, 3), (6, 7)])  # 1 worse: still a rival


def test_decided_tree(monkeypatch):
    """The decided tree drops, one at a time, the line whose removal costs least while that cost is below m, and keeps
    a line whose removal costs m or more. A toy score: H = 100 - (each line's gain), lines disjoint."""
    from ptid.runs import node_probe2
    gain = {(0, 1): 10., (2, 3): 2., (4, 5): node_probe2.M-1e-6, (6, 7): node_probe2.M+1e-6}
    monkeypatch.setattr(node_probe2, "score", lambda model, tree: 100.-sum(gain[tuple(C)] for C in tree))
    tree, dropped = node_probe2.decided(None, list(gain))
    assert [tuple(C) for C in tree] == [(0, 1), (6, 7)]
    assert [tuple(C) for C, _ in dropped] == [(2, 3), (4, 5)] and abs(dropped[0][1]-2.) < 1e-9
    assert len(node_probe2.decided(None, [])[0]) == 0


def test_cert_feedback():
    """Realised against predicted evidence (probe_cert step 3b): kappa is the posterior mean of the realised share with
    the prior N(1, 1), within [KAPPA_MIN, 1]; shrinking the rival by sqrt(kappa)
    makes q_R(u) kappa times eq. 13's and leaves its voltages alone."""
    from ptid.method import probe
    from ptid.runs import probe_cert as P
    old = P.KAPPA
    try:
        P.KAPPA = "leader"                                             # the rule until 2026-12-03
        assert P.kappa_of(0., 0.) == 1.                                # nothing seen: the prior
        assert P.kappa_of(5., 3.) == 1.                                # more than predicted: never above 1
        assert abs(P.kappa_of(1., 4.)-(1+.5)/(1+2.)) < 1e-12           # 0.5
        assert P.kappa_of(-3., 4.) == P.KAPPA_MIN                      # (1 - 1.5) / 3 < 0: the floor
    finally:
        P.KAPPA = old
    assert P.kappa_of(0., 0., .3) > .99 and P.kappa_of(5., 3., .3) == 1.     # "usefulness": the same two limits
    assert P.kappa_of(-3., 4., .3) > .7 > .45 > P.kappa_of(-3., 4., 0.)     # the rival's way: useful unless ruled out
    rng = np.random.default_rng(3)
    n = 5
    tree = lambda: dict(s=rng.normal(size=n), ds=rng.normal(size=(n, n)), cov=np.diag(rng.uniform(.1, .2, n)),
                        y=rng.normal(size=n), dy=rng.normal(size=(n, n)))
    lead, rival, u = tree(), tree(), rng.normal(size=n)
    q = lambda R: (lambda d, G, W: float((d+G@u)@W@(d+G@u)))(*probe.separation(lead, R, .3))
    for k in (.25, .6, 1.):
        felt = P.shrink(lead, rival, k)
        assert abs(q(felt)-k*q(rival)) < 1e-9*q(rival)
        assert felt["y"] is rival["y"] and felt["dy"] is rival["dy"] and felt["cov"] is rival["cov"]


def oa_case(seed, n=4, rivals=3):
    """A random small hour: rivals separated by random sensitivities, shortfalls 0.2-4.6 (some below 1/2)."""
    from types import SimpleNamespace
    rng = np.random.default_rng(seed)
    tree = lambda s, ds: dict(s=s, ds=ds, y=np.zeros(n), dy=np.zeros((n, n)), cov=np.zeros((n, n)))
    lead = tree(np.zeros(n), np.zeros((n, n)))
    pred = {f"R{k}": tree(rng.normal(0, 4e-4, n), rng.normal(0, .05, (n, n))*(rng.random((n, n)) < .5))
            for k in range(rivals)}
    delta = {k: float(rng.uniform(.2, 4.6)) for k in pred}
    room = np.full(n, .015)
    return SimpleNamespace(model=SimpleNamespace(n=n, sigma2=1e-6), lead=lead, pred=pred, delta=delta,
                           fc=dict(v0sq=1., pcc=0.), up=room, down=room, cap=.03)


def test_cert_order_oa_exact():
    """probe_cert.order_oa run to a zero gap equals the exact enumeration of the same menu (probe_order_exact.exact),
    with D = lambda_max I (the note's L) and with the Gershgorin diagonal."""
    from types import SimpleNamespace
    from ptid.runs import probe_cert as P, probe_order_exact as X
    for seed in range(6):
        c = oa_case(seed)
        case = SimpleNamespace(model=c.model, lead=c.lead, rivals=c.pred, forecast=c.fc, up=c.up, down=c.down,
                               max_total=c.cap, now={k: dict(high=P.M-d, kind="inside") for k, d in c.delta.items()})
        best = X.exact(case, 150.)[0]
        for curvature in ("diagonal", "lambda_max"):
            pred = {"T": c.lead, **c.pred}
            u, info = P.order_oa(c.model, pred, "T", c.delta, c.fc, c.up, c.down, c.cap, 150., X.HOMES, gap=0.,
                                 rounds=500, seconds=60., curvature=curvature)
            assert abs(info["J"]-best) <= 1e-6*max(1., abs(best)), (seed, curvature, info, best)
            assert info["bound"] >= best-1e-6*max(1., abs(best))


def test_cert_order_rule():
    """probe_cert.order on the random small hours: the certified MIQP, started from the shortlist, reaches the exact
    enumeration's J (4 meters: the shortlist is the whole menu)."""
    from types import SimpleNamespace
    from ptid.runs import probe_cert as P, probe_order_exact as X
    for seed in range(3):
        c = oa_case(seed)
        case = SimpleNamespace(model=c.model, lead=c.lead, rivals=c.pred, forecast=c.fc, up=c.up, down=c.down,
                               max_total=c.cap, now={k: dict(high=P.M-d, kind="inside") for k, d in c.delta.items()})
        best = X.exact(case, 150.)[0]
        u, info = P.order(c.model, {"T": c.lead, **c.pred}, "T", c.delta, c.fc, c.up, c.down, c.cap, 150.)
        assert abs(info["J"]-best) <= 1e-6*max(1., abs(best)) and info["rule"] == "miqp", (seed, info)


def test_cert_order_oa_none():
    """No rival is separated by any meter: no order."""
    from ptid.runs import probe_cert as P
    c = oa_case(0)
    pred = {"T": c.lead, **{k: dict(p, ds=np.zeros((4, 4))) for k, p in c.pred.items()}}
    assert P.order_oa(c.model, pred, "T", c.delta, c.fc, c.up, c.down, c.cap, 150., 12)[0] is None


def test_polish_margin(monkeypatch):
    """The polish moves a meter only while the best move gains more than `margin` (a probing day's end: m)."""
    from types import SimpleNamespace
    from ptid.runs import node_probe2
    moves = {(): {3: (-.07, None, ((0, 1),))}, ((0, 1),): {}}
    monkeypatch.setattr(node_probe2, "meter_moves", lambda model, tree, n: moves.get(tuple(tree), {}))
    model = SimpleNamespace(n=4, leaves=4)
    assert node_probe2.polish(model, [], 4)[0] == ((0, 1),)          # the default: any gain above 0.001
    assert node_probe2.polish(model, [], 4, margin=node_probe2.M)[0] == ()    # 0.07 < m: no move



def test_stakes_weights():
    """STAKES: a question's weight is the share of meters whose path it decides; a weight of 0 removes it from eq. 15
    (no order for it), and weights of 1 leave the order as it was."""
    from types import SimpleNamespace
    from ptid.runs import probe_cert as P, probe_order_exact as X
    assert P.stakes([(0, 1), (0, 1, 2, 3)], [(0, 1, 2, 3)], 6) == 2          # the lateral (0, 1): its two meters
    assert P.stakes([(0, 1), (0, 1, 2, 3)], [(0, 1), (0, 1, 2)], 6) == 4     # meter 3 out of the cabinet: all 4
    c = oa_case(0)
    case = SimpleNamespace(model=c.model, lead=c.lead, rivals=c.pred, forecast=c.fc, up=c.up, down=c.down,
                           max_total=c.cap, now={k: dict(high=P.M-d, kind="inside") for k, d in c.delta.items()})
    ones = SimpleNamespace(**{**vars(case), "weight": dict.fromkeys(c.pred, 1.)})
    zeros = SimpleNamespace(**{**vars(case), "weight": dict.fromkeys(c.pred, 0.)})
    assert abs(X.exact(ones, 150.)[0]-X.exact(case, 150.)[0]) < 1e-9
    assert X.exact(zeros, 150.)[0] == 0.

if __name__ == "__main__":
    test_bends()
    test_upper()
    test_probe_refit_settings()
    test_place_devices()
    print("ok")



def test_day_end_climbs_before_the_rerun(monkeypatch):
    """Step 4: with END_CLIMB the day's leader climbs on all data first (here: adding the missing line (2, 3), 6
    better), and Algorithm 1's rerun is weighed against the climbed tree; without it, against the leader."""
    P, model = toy_questions(monkeypatch, {(0, 1): 10., (2, 3): 6.})
    seen = []
    monkeypatch.setattr(P, "model_of", lambda data: (model, False))
    monkeypatch.setattr(P.node_probe, "participants", lambda f: (None, None))
    monkeypatch.setattr(P.node_probe2, "refit", lambda data, seconds, prev=None, undecided=None: (seen.append(prev) or prev, model,
                                                                                  [], True))
    monkeypatch.setattr(P, "questions", lambda model, tree, seconds=0, within=0, up=None: (
        {"T": P.canonical(tree), "add 2 3": P.canonical([*tree, (2, 3)])}, {}))
    monkeypatch.setattr(P, "END_CLIMB", True)
    tree, *_, climbed = P.day_end(None, None, [(0, 1)])
    assert seen[-1] == P.canonical([(0, 1), (2, 3)]) and climbed == [[0, 1], [2, 3]]
    monkeypatch.setattr(P, "END_CLIMB", False)
    tree, *_, climbed = P.day_end(None, None, [(0, 1)])
    assert seen[-1] == [(0, 1)] and climbed is None


def test_closure_margin_reaches_every_order_path(monkeypatch):
    """P0 review (2026-12-17): the hour's order counts each question's shortfall delta against the margin the day
    closes questions at (probe_cert.M, which phase R's C arms set to ln K) in every evaluation path (exact,
    order_miqp, order_value, checked_score, the bench greedy, probe_cert.order), so the same shortfalls give the same
    order at any margin, and psi stays VALUE / 4.6 (the user: "Keep psi fixed at 20,000/4.6 across the C arms").
    Until the fix the solvers counted against node_study's 4.6: delta + 4.6 - m."""
    from types import SimpleNamespace
    from ptid.runs import main_cases as mc, node_probe, node_study, probe_cert as P, probe_order_exact as X
    mc.probe_settings((12, 2000, 30000, 20000))
    psi = node_probe.PS.psi
    assert psi == 20000/node_study.M
    stale = 0
    for seed in range(3):
        c = oa_case(seed)
        ref = None
        for m in (node_study.M, 2.302585, 3.401197, 5.703782, 6.907755):     # K100 and the C arms (phaseR.sh)
            monkeypatch.setattr(P, "M", m)
            case = SimpleNamespace(model=c.model, lead=c.lead, rivals=c.pred, forecast=c.fc, up=c.up, down=c.down,
                                   max_total=c.cap, now={k: dict(high=m-d, kind="inside") for k, d in c.delta.items()},
                                   margin=m)
            J, u, cost, *_ = X.exact(case, 150.)
            got = dict(exact=J, miqp=X.order_miqp(case, 150., seconds=20.)[0], value=X.order_value(case, u),
                       checked=X.checked_score(case, X.menu(case, 150.), u, 150.)[0],
                       greedy=node_probe.choose_order(c.model, c.lead, c.pred, case.now, c.fc, c.up, c.down, 150.,
                                                      X.HOMES, max_total=c.cap, m=X.margin_of(case))[0],
                       order=P.order(c.model, {"T": c.lead, **c.pred}, "T", c.delta, c.fc, c.up, c.down, c.cap,
                                     150.)[1]["J"])
            assert node_probe.PS.psi == psi
            assert abs(got["checked"]-J) <= 1e-9*max(1., abs(J)) and abs(got["value"]-cost-J) <= 1e-9*max(1., abs(J))
            ref = ref or got
            for k, v in got.items():
                assert abs(v-ref[k]) <= 1e-7*max(1., abs(ref[k])), (seed, m, k, v, ref[k])
            old = SimpleNamespace(**{k: v for k, v in vars(case).items() if k != "margin"})    # before the fix
            stale += m != node_study.M and abs(X.exact(old, 150.)[0]-J) > 1e-6*max(1., abs(J))
    assert stale > 0                                    # the old path differs: the check can see the fault


def test_order_rate_counts_against_the_day_margin(monkeypatch):
    """probe_cert.order_rate (PHI's day estimate) passes its margin to the shortlist too: the solver's delta is the
    question's shortfall at any probe_cert.M."""
    from ptid.runs import main_cases as mc, probe_cert as P, probe_order_exact as X
    mc.probe_settings((12, 2000, 30000, 20000))
    c = oa_case(1)
    seen = []

    def spy(case, budget, K=6):
        seen.append({k: X.margin_of(case)-s["high"] for k, s in case.now.items()})
        return X.shortlist_exact(case, budget, K)
    monkeypatch.setattr(P, "shortlist_exact", spy)
    monkeypatch.setattr(P, "leaf_flows", lambda data, model: ())
    monkeypatch.setattr(P.probe, "forecast", lambda *a: dict(c.fc))
    monkeypatch.setattr(P.probe, "prediction", lambda model, tree, fc: tree)
    trees = {"T": c.lead, **c.pred}
    rates = []
    for m in (4.6, 2.302585, 6.907755):
        monkeypatch.setattr(P, "M", m)
        seen.clear()
        rates.append(P.order_rate(c.model, trees, "T", "R0", 1.25, None, 0, c.up, c.down, c.cap, 150.))
        assert seen and all(abs(s["R0"]-1.25) < 1e-12 for s in seen), (m, seen)
    assert max(rates)-min(rates) <= 1e-9*max(1., max(rates))
