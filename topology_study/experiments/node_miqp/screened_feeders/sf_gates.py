"""The gates of a finished probing day that its own checks do not state one by one (PLAN_SF.md, section 4: 4 to 8 and 10).

  python sf_gates.py DAYFOLDER [LIVE.npz]        a day of sf_job.py; LIVE: the readings the live day made (sf_tool.py, SF_SAVE_LIVE)

The world is run again from the case with the logged orders. Prints one line a gate and GATES PASSED, or fails."""

import json
import sys
from dataclasses import replace
from pathlib import Path

import numpy as np


def main(folder, live=None):
    import sf_tool
    sf_tool.install()
    from ptid.runs import households as hh, main_cases as mc, probe_cert as P, screened_case as SC
    from ptid.runs.node_study import BASE_KW, Simulator, join
    r, = [json.loads(x) for x in open(Path(folder)/"day.jsonl", encoding="utf-8")]
    name, S = r["feeder"], r["splits"]["1"]
    _, _, _, layout, k, _, _ = name.split("_")
    f = replace(SC.make(layout, 81, int(k)), hours=144)
    assert f.name == name and mc.is_microgrid(name)
    log, sim, start = S["days"][0]["hourly"], Simulator(f), 120
    w, data = hh.world(f, sim, start, "battery"), sim.hours(0, 120)
    cap = P.order_cap(data, replace(f, hours=120))*BASE_KW
    is_mg, orders, most, volts, over, trades = f.mg()[0], 0, 0., [], 0, 0
    for h, e in enumerate(log):
        menu, u = w.menu(h), np.zeros(f.n)
        got = e["delivery"]["accepted"] if e["order"] else {}
        assert {int(i) for i in got} == {int(i) for i in e["order"] or {}}
        for i, a in got.items():
            i = int(i)
            assert is_mg[i] and min(abs(q*BASE_KW-a) for q, _ in menu[i]) < 1e-9, f"hour {h}, meter {i}: {a} kW is not an offer"
            u[i] = a/BASE_KW
            orders += 1
        total = np.abs(u).sum()*BASE_KW
        most = max(most, total/cap)
        assert total <= cap*(1+1e-9), f"hour {h}: {total} kW above the cap {cap}"
        dp, dq, d = w.deliver(h, u if got else None)
        t = w.trace
        assert sum(d["violations"]) == 0 and (np.abs(t["battery"]) <= w.B.bat+1e-9).all() and (t["soc"] >= -1e-9).all() and (t["soc"] <= w.B.kwh+1e-9).all()
        over += int((t["executed"] > np.maximum(14.5, t["counterfactual"])+1e-6).sum())
        assert abs(d["settled"]-e["delivery"]["settled"]) < 1e-9 and d["settled"] <= e["cost"]+1e-9 or not got
        rows = slice(4*(start+h), 4*(start+h)+4)
        v, _ = f.flow(sim.p[rows]+dp, sim.q[rows]+dq, sim.v0[rows])
        volts += [v.min(), v.max()]
        data = join(data, sim.hours(start+h, 1, dp, dq))
    print(f"gate 5  {orders} accepted orders, each an offer of its hour from a participant")
    print(f"gate 6  battery power and charge in their limits in 96 quarter-hours; import above max(14.5 kW, without order): {over} meter quarter-hours")
    print(f"gate 7  orders of an hour at most {100*most:.1f}% of the cap of {cap:.2f} kW; true voltages of the day {min(volts):.4f} to {max(volts):.4f} pu")
    assert .9 <= min(volts) and max(volts) <= 1.1
    again = P.rebuild_day(f, sim, sim.hours(0, 120), start, log, "battery")
    assert all(np.array_equal(again[q], data[q]) for q in data)
    if live:
        z, n = np.load(live), 0
        for q in data:
            for h in range(24):
                a = z[f"{start+h}/{q}"]
                assert np.array_equal(a[0], data[q][start+h]), f"{q} at hour {h}: the live day differs from the rebuilt one"
                n += np.size(a)
        print(f"gate 8  the live day's {n} readings equal the rebuilt day's to the bit")
    if not orders:
        p = Simulator(f).history()
        print(f"gate 4  a day without orders: largest difference from the passive observations {max(np.abs(p[q]-data[q]).max() for q in p):.1e}")
        assert max(np.abs(p[q]-data[q]).max() for q in p) < 1e-11
    end, = json.loads((Path(folder)/"end.json").read_text()).values()
    c = end["cert_source"]["D"]
    full = dict(end["logged_certs"], **c["full"]) if c["logged"] else end["outcomes"]["D"][1]
    wrong = (Path(folder)/"wrong.log").read_text(encoding="utf-8", errors="replace")
    assert "skipped" not in wrong and end["feeder"] == name
    print(f"gate 10 full certificate: {full['certified']} lines certified, {full['full_wrong']} wrong; DUAL kept {end['why']['D']['path']}")
    print("GATES PASSED", name)


if __name__ == "__main__":
    main(*sys.argv[1:])
