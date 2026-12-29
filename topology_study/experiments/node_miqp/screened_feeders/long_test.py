"""Tests of long_tool.py's chain on F101 and F34, load x 3 (no search, about a minute each): python long_test.py F101|F34 [DAY1.jsonl [SCENARIO]]      (scenario 0 without a number)

1 without orders three chained days are the ordinary days, and the charge is the ordinary one
2 with drawn orders on three days: the chained data are those of one world that runs through the 72 hours, and those of the batteries stepped quarter by quarter here; the next day starts with the
  charge the day before left; without the carry they would differ
3 DAY1.jsonl (a stored day): how far its orders move the charge and the readings of the next day"""

import sys
from dataclasses import replace

import long_tool as L
import sf_tool

DAYS, X = 3, 5


def straight(f, R):
    """One world through all the days: (data, its charge at each day's end)."""
    from ptid.runs import households as hh
    from ptid.runs.node_study import Simulator, join
    sim = Simulator(f)
    w, data, ends = hh.world(f, sim, 24*X, "battery"), sim.hours(0, 24*X), []
    for j, e in enumerate(h for r in R for h in L.one_day(r)):
        dp, dq, _ = w.deliver(j, L.accepted(e, f.n))
        data = join(data, sim.hours(24*X+j, 1, dp, dq))
        if j % 24 == 23:
            ends.append(w.soc.copy())
    return data, ends


def by_hand(f, R):
    """The net power of every quarter-hour of the chain from the battery rules alone: self-consumption, power, charge and import limits; an order shifts the battery's power."""
    import numpy as np
    from ptid.runs import households as hh
    B = hh.Batteries(f)
    s, out = B.kwh/2, []
    E = [None]*(24*X)+[e for r in R for e in L.one_day(r)]
    for h, e in enumerate(E):
        d = np.zeros(f.n)
        for i, a in (e["delivery"]["accepted"] if e and e["order"] else {}).items():
            d[int(i)] = a
        ref = s.copy()                                         # the charge without this hour's order
        for t in range(4*h, 4*h+4):
            net = B.pre[t]
            own = lambda c: np.minimum(np.clip(np.clip(-net, -B.bat, B.bat), -c/.25, (B.kwh-c)/.25), np.maximum(B.imp-net, 0.))
            b0 = own(ref)
            low = np.maximum(-B.bat, -s/.25)
            b = np.clip(b0+d, low, np.minimum(B.bat, (B.kwh-s)/.25))
            b = np.maximum(np.minimum(b, np.maximum(B.imp-net, b0)), low)
            ref, s = ref+.25*b0, s+.25*b
            out.append(net+b)
    return np.array(out), s


def main(x, stored=None, scenario=0):
    import numpy as np
    sf_tool.install()
    from ptid.runs import households as hh, node_study as ns, probe_cert as P, screened_case as SC
    from ptid.runs.node_study import BASE_KW, Simulator
    case = lambda days: replace(SC.make(x+"S3M", 81, int(scenario)), hours=24*days)
    f = case(X+DAYS)
    same = lambda a, b: a.keys() == b.keys() and all(np.array_equal(a[k], b[k]) for k in a)
    sim, rng = Simulator(f), np.random.default_rng(1)
    row = lambda d, H: dict(feeder=f.name, splits={"1": dict(hours=24*(X+d+1), switches=dict(world=dict(kind="battery")), days=[dict(hourly=H)])})
    assert hh.kind_of(row(0, [])["splits"]["1"]["switches"]) == "battery"

    def drawn(on):
        """Three stored days: one world runs through them, with orders drawn from its offers (or none)."""
        w, R = hh.world(f, sim, 24*X, "battery"), []
        for d in range(DAYS):
            H = []
            for h in range(24):
                u, offers = np.zeros(f.n), w.menu(24*d+h)
                for i in rng.permutation(sorted(offers))[:6] if on else ():
                    u[i] = offers[i][rng.integers(len(offers[i]))][0]
                _, _, log = w.deliver(24*d+h, u if on else None)
                H.append(dict(hour=h, order={int(i): float(u[i]) for i in np.flatnonzero(u)}, delivery=log))
            R.append(row(d, H))
        return R
    plain = hh.Microgrids.__init__, ns.Simulator.hours

    def chained(R):
        """What the tools see before the day after R: the data, and the charge at its start."""
        g = case(X+len(R)+1) if len(R) < DAYS else f
        L.carry(R, X), L.past(R, X)
        try:
            s = Simulator(g)
            return s.hours(0, 24*(X+len(R))), hh.world(g, s, 24*(X+len(R)), "battery").soc
        finally:
            hh.Microgrids.__init__, ns.Simulator.hours = plain
    quiet, base = drawn(False), sim.hours(0, 24*X)
    for h in range(24*X, 24*(X+2)):
        base = ns.join(base, sim.hours(h, 1))
    data, soc = chained(quiet[:2])
    assert same(data, base) and np.array_equal(soc, hh.world(f, sim, 24*(X+2), "battery").soc)
    print("1 without orders: the ordinary days, bit for bit")
    R = drawn(True)
    whole, ends = straight(f, R)
    net, s = by_hand(f, R)
    for k in (1, 2):
        data, soc = chained(R[:k])
        assert same(data, {q: a[:24*(X+k)] for q, a in whole.items()}) and np.array_equal(soc, ends[k-1])
    assert np.allclose(s, ends[-1], rtol=0, atol=1e-9)
    w, dev = hh.world(f, sim, 24*X, "battery"), 0.
    for j, e in enumerate(h for r in R for h in L.one_day(r)):
        dp = w.deliver(j, L.accepted(e, f.n))[0]
        rows = slice(4*(24*X+j), 4*(24*X+j)+4)
        dev = max(dev, float(np.abs((sim.p[rows]+dp)*BASE_KW-net[rows]).max()))
    assert dev < 1e-9, dev
    lost = P.rebuild_day(f, sim, {q: a[:24*(X+1)] for q, a in whole.items()}, 24*(X+1), L.one_day(R[1]), "battery")
    moved = float(np.abs(lost["P"][24*(X+1):]-whole["P"][24*(X+1):24*(X+2)]).max()*BASE_KW)
    assert moved > .01, moved
    print(f"2 with orders: one world through the days, bit for bit; the battery rules by hand agree to {dev:.1e} kW; without the carry a reading of day 2 would be wrong by up to {moved:.2f} kW")
    if stored:
        import jobs
        r, = jobs.rows(stored)
        _, soc = chained([r])
        usual = hh.world(f, sim, 24*(X+1), "battery").soc
        a, b = Simulator(case(X+2)), hh.Batteries(f)
        n0, n1 = (b.run(96*(X+1), 96*(X+2), c)[0] for c in (usual, soc))
        hour = np.abs(n1-n0).reshape(24, 4, f.n).mean(axis=1)
        print(f"3 {r['feeder']}: {int((np.abs(soc-usual) > .01).sum())} of {int(b.is_mg.sum())} batteries start the next day with another charge (up to {np.abs(soc-usual).max():.2f} kWh, "
              f"{np.abs(soc-usual).sum():.1f} kWh in all); its readings then differ by up to {hour.max():.2f} kW, the last time in hour {int(np.flatnonzero(hour.max(axis=1) > .01).max(initial=-1))}")
    print("LONG TEST PASSED", x, f"scenario {scenario}")


if __name__ == "__main__":
    main(*sys.argv[1:])
