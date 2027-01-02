"""Does a 4 + 1 day use exactly four ordinary days, and nothing of what comes later? (EXPERIMENTS.md, "Probing effectiveness and spending", checks added 2027-01-02)

    PTID_ETA_HOURS=96 python -B window.py OUT.json JOBS[,JOBS] X SHORT [SHORT ...] [--logs]        JOBS: the job folders of the 4 + 1 groups of one part, V = 20,000 and 5,000 together (EFDa81/jobs,EFDb81/jobs); X = 4; SHORT: M1_0_s81, or all:
                                                                     every registered case of the groups' seeds (one that is missing stops the check)
                                                                     --logs: only the logged part (seconds). The whole check needs the code of the runs; nothing is solved.

The two values share one start: EFDa made it, EFDb has no start job of its own. It is therefore looked for in all folders and must be there once.
From the logs of every finished day of the case, at every value:
  start      exactly the start that was made for the case: the tree and the whole record of its search, and the same switches
  hours      the start was made on 24 X hours, the day is the next 24, and eta is that of 24 X hours in the start, in the day and at its end
  batteries  the same charge and the same offers in hour 0 for every method and value
  world      one digest of the data and noise for every method and value
  days       a group that has passed holds every day: PROP, RAND-H 1 to 5 and EXC, and NOORD once for both values
Calculated again from the case; the last three for a PROP day of each value, with its stored orders delivered:
  history    the readings of the first 24 X hours are those of the longer cases (6 and 8 days), bit for bit, so 4 + 1 and the ordinary days of 5 + 0, 6 + 0 and 8 + 0 see the same record
  eta        from the eigenvalues of the first 24 X hours' (P, Q) scatter, written out here; eta of one day more must be another number
  charge     at hour 24 X: the batteries' own passive course in the 6-day case, and what the day logged
  forecasts  the customers' forecast of a quarter-hour is the mean of the same quarter-hour on the X ordinary days and no other; the method's forecast of hour 0 holds X values
  scores     H of the start tree on those hours, and H of the day's reported tree on all 24 (X + 1) hours with eta of the first 24 X, are the logged ones
  no future  for several hours k of the day: demand (each customer and quarter-hour its own factor, 0.3 to 3) and source voltage are changed from hour k on. All that is known when hour k is ordered must stay the same: the readings so far,
             eta, the cap, both forecasts, the charge, and every offer. The reading of hour k itself must change, or the test tests nothing"""
import json
import os
import sys
from pathlib import Path
from unittest.mock import patch

import numpy as np

sys.path.insert(0, str(Path(__file__).resolve().parents[1]))
from validation.values import TAGS  # noqa: E402

AT = (0, 1, 7, 13, 19, 23)
Y_TOL = 1e-11                                                                     # Y: the power flow repeats until the worst hour of its rows has settled


def eta_of(P, Q):
    """The smaller over the larger eigenvalue of the 2 x 2 scatter of (P, Q), each customer centred in time."""
    p, q = P-P.mean(0), Q-Q.mean(0)
    a, b, d = (p*p).sum(), (p*q).sum(), (q*q).sum()
    r = np.hypot(a-d, 2*b)
    return float((a+d-r)/(a+d+r))


def row(path):
    r, = (json.loads(t) for t in open(path, encoding="utf-8") if t.strip())
    return r


def logs(folders, X, short):
    """What the finished days of the case recorded, in the folders of all its values; (start, {job: row}, {job: end}, eta, problems)."""
    at = [J/f"start_{short}/start.jsonl" for J in folders if (J/f"start_{short}/start.jsonl").exists()]
    if len(at) != 1:
        raise ValueError(f"{short}: {len(at)} starts in {[str(J) for J in folders]}, must be one")
    start, D, E, W, bad = row(at[0]), {}, {}, {}, []
    for J in folders:
        here = []
        for p in sorted(J.glob(f"*_{short}/done.json")):
            j = p.parent.name
            if j.startswith("start"):
                continue
            if j in D:
                bad.append(f"{j}: twice")
            D[j] = row(p.parent/"day.jsonl")
            (E[j],) = json.loads((p.parent/"end.json").read_text(encoding="utf-8")).values()
            W[j] = json.loads((p.parent/"world.json").read_text(encoding="utf-8"))
            here.append(j)
            V = D[j]["budget"]["value"]
            if not j.startswith("NOORD") and f"_{TAGS.get(V)}_" not in j or D[j]["feeder"] != start["feeder"]:
                bad.append(f"{j}: V = {V} in the row, or another case")
        if (J.parent/"PASSED").exists():
            tags = {j.split("_")[1] for j in here if not j.startswith("NOORD")}
            want = sorted(f"{a}_{t}_{short}" for t in tags for a in ("PROP", "EXC1", *(f"RAND-H{k}" for k in range(1, 6))))+[f"NOORD_{short}"]*(J == at[0].parents[1])
            if len(tags) != 1 or sorted(here) != sorted(want):
                bad.append(f"{J.parent.name} has passed with the days {here}")
    if len({(w["case"], w["fields"], w["sha256"]) for w in W.values()}) != 1:
        bad.append("other data or noise in one of the days")
    S = start["splits"]["1"]
    eta = S["start"]["penalty"]["eta"]
    if S["start"]["hours"] != 24*X or S["start"]["penalty"] != dict(kind="p2", eta_hours=24*X, eta=eta):
        bad.append(f"the start: {S['start']['hours']} hours, {S['start']['penalty']}")
    first = {}
    for j, r in D.items():
        s, e = r["splits"]["1"], E[j]
        H = s["days"][0]["hourly"]
        if s["start"] != S["start"] or s["start_switches"] != S["switches"]:
            bad.append(f"{j}: another start: {[k for k in S['start'] if s['start'].get(k) != S['start'][k]] or 'its switches'}")
        if s["start"]["hours"] != 24*X or s["hours"] != 24*(X+1) or [h["hour"] for h in H] != list(range(24)) or s["start"]["tree"] != S["start"]["tree"]:
            bad.append(f"{j}: hours or start")
        if s["penalty"] != dict(kind="p2", eta_hours=24*X, eta=eta) or e["penalty"]["eta"] != eta or e["penalty"]["N"] != 24*(X+1)*e["n"]:
            bad.append(f"{j}: penalty {s['penalty']} and {e['penalty']}, eta of the start {eta}")
        z = H[0]["delivery"]
        first.setdefault(json.dumps([z["soc"], z["offered_up"], z["offered_down"]], sort_keys=True), []).append(j)
    if len(first) != 1:
        bad.append(f"other charges or offers in hour 0: {list(first.values())}")
    return S, D, E, eta, bad


def check(folders, X, short, at=AT):
    from ptid.method import probe
    from ptid.runs import households, main_cases as mc, probe_cert as P
    from ptid.runs.node_study import Simulator, join, model_of
    from probed_baselines import case
    S, D, E, eta, bad = logs(folders, X, short)
    props = [j for j in sorted(D) if j.startswith("PROP")] or sorted(D)[:1]
    r = D[props[0]]
    s, n0 = r["splits"]["1"], 24*X
    pf, c, hourly = mc.pf_of(s), r["feeder"], s["days"][0]["hourly"]
    mc.probe_settings((None, None, None, r["budget"]["value"]), (), "WGT")
    f = case(c, X+1, pf)
    sim = Simulator(f)
    history = sim.hours(0, n0)
    keys = sorted(history)
    say = lambda ok, x: None if ok else bad.append(x)
    # ---------------------------------------------------------------- the record, eta, the charge, the forecasts
    for days in (6, 8):
        other = Simulator(case(c, days, pf)).hours(0, n0)
        say(all(np.array_equal(history[k], other[k]) for k in keys), f"the first {n0} hours differ in the case of {days} days")
    mine, more = eta_of(history["P"], history["Q"]), eta_of(*(sim.hours(0, n0+24)[k] for k in "PQ"))
    say(abs(mine-eta) <= 1e-12*max(1, eta) and abs(more-eta) > 1e-9, f"eta {eta}, here {mine}; with a day more {more}")
    w = households.world(f, sim, n0)
    six = households.Batteries(case(c, 6, pf))
    charge = six.run(0, 4*n0, six.kwh/2)[2]
    log0 = hourly[0]["delivery"]["soc"]
    say(np.array_equal(charge, w.soc) and all(abs(charge[int(i)]-v) <= 5e-4+1e-12 for i, v in log0.items()), "the charge at the day's start")
    for q in range(4):
        t = 4*n0+q
        say(np.allclose(w.forecast(t), sum(w.B.pre[t-96*d] for d in range(1, X+1))/X, rtol=0, atol=1e-12), f"a customer's forecast of quarter-hour {q}")
    score = lambda data, T: P.score(model_of(data, load=False)[0], [tuple(L) for L in T])
    hs = s["start"]["end_trace"]["new"]["H"]
    h0 = score(history, s["start"]["tree"])
    say(abs(h0-hs) <= 2e-3, f"H of the start tree {h0}, logged {hs}")
    fc = lambda data, h: probe.forecast(data, *P.leaf_flows(data, model_of(data, load=False)[0]), h)
    a = fc(history, n0)
    hour0 = history["P"][0::24]
    say(len(hour0) == X and np.allclose(a["p"], hour0.mean(0)-history["P"].mean(0), rtol=0, atol=1e-12), "the method's forecast of hour 0")
    # ---------------------------------------------------------------- hour by hour, with another future: the PROP day of each value
    real, worst, end = type(f).demand, 0., {}
    for day in props:
        mc.probe_settings((None, None, None, D[day]["budget"]["value"]), (), "WGT")
        d, end[day] = future(f, sim, n0, D[day]["splits"]["1"]["days"][0]["hourly"], E[day], history, keys, fc, real, at, lambda ok, x: say(ok, f"{day}: {x}"))
        worst = max(worst, d)
    return dict(case=short, days=len(D), replayed=props, eta=eta, eta_of_a_day_more=more, H_start=[h0, hs], H_end=end, hours_tested=list(at), largest_difference=worst, problems=bad)


def future(f, sim, n0, hourly, ended, history, keys, fc, real, at, say):
    """One day: what each of its hours knows must not change with what comes later; H of its reported tree. Returns (largest difference, [H, the logged H])."""
    from ptid.runs import households, probe_cert as P
    from ptid.runs.node_study import Simulator, join, model_of

    def known(k, f, sim):
        """All that is known when hour k is ordered, and that hour's reading without an order."""
        w, data = households.world(f, sim, n0), sim.hours(0, n0)
        for e in hourly[:k]:
            u = np.zeros(f.n)
            for i, x in (e["delivery"].get("accepted") or {}).items():
                u[int(i)] = x/P.BASE_KW
            w.menu(e["hour"])
            dp, dq, _ = w.deliver(e["hour"], u)
            data = join(data, sim.hours(n0+e["hour"], 1, dp, dq))
        offers = w.menu(k)
        out = {f"reading {q}": data[q] for q in keys}
        out.update({f"forecast {q}": np.asarray(v) for q, v in fc(data, n0+k).items()})
        out.update(eta=np.array(eta_of(data["P"][:n0], data["Q"][:n0])), cap=np.array(P.order_cap(data, f)), charge=w.soc.copy(), offers=np.array([(i, *o) for i in sorted(offers) for o in offers[i]]),
                   users=np.array([w.forecast(4*(n0+k)+q) for q in range(4)]))
        return out, sim.hours(n0+k, 1), offers

    worst = 0.
    for k in at:
        def other(self, *a, **b):
            d, v = (np.array(x) for x in real(self, *a, **b))
            g, t = np.random.default_rng([7, k]), 4*(n0+k)
            d[t:] *= g.uniform(.3, 3., d[t:].shape)
            v[t:] *= g.uniform(.99, 1.01, v[t:].shape)
            return d, v
        A, now, offers = known(k, f, sim)
        with patch.object(type(f), "demand", other):
            B, then, _ = known(k, f, Simulator(f))
        for q in A:
            d = float(np.abs(A[q]-B[q]).max()) if A[q].shape == B[q].shape else np.inf
            tol = Y_TOL if "Y" in q or "ybar" in q else 0.
            worst = max(worst, d)
            say(d <= tol, f"hour {k}: {q} sees what comes later (largest difference {d:.3g})")
        say(not np.allclose(now["P"], then["P"]) and not np.allclose(now["V0sq"], then["V0sq"]), f"hour {k}: the change did not reach the meters")
        z = hourly[k]["delivery"]                                                                          # and these are the offers that the day logged
        up = {str(i): max([x*P.BASE_KW for x, _ in o if x > 0], default=0.) for i, o in offers.items()}
        say(all(abs(up.get(i, 0.)-v) <= 5e-4+.0101 for i, v in z["offered_up"].items()), f"hour {k}: other offers than the day's")
    # ---------------------------------------------------------------- the day's end
    data, w = sim.hours(0, n0), households.world(f, sim, n0)
    for e in hourly:
        u = np.zeros(f.n)
        for i, x in (e["delivery"].get("accepted") or {}).items():
            u[int(i)] = x/P.BASE_KW
        w.menu(e["hour"])
        dp, dq, _ = w.deliver(e["hour"], u)
        data = join(data, sim.hours(n0+e["hour"], 1, dp, dq))
    h1, want = P.score(model_of(data, load=False)[0], [tuple(L) for L in ended["trees"]["D"]]), ended["why"]["D"]["H"]
    say(len(data["P"]) == n0+24 and abs(h1-want) <= 2e-3, f"H of the day's tree {h1}, logged {want}")
    return worst, [h1, want]


if __name__ == "__main__":
    only = "--logs" in sys.argv
    out, folders, X, *cases = [a for a in sys.argv[1:] if a != "--logs"]
    folders, X = [Path(J) for J in folders.split(",")], int(X)
    if cases == ["all"]:
        from validation.settings import registered
        cases = sorted({"_".join(j.split("_")[-3:]) for J in folders for j in registered(J.resolve().parent.name)})
    if only:
        R = [dict(case=c, days=len(D), eta=eta, problems=bad) for c in cases for _, D, _, eta, bad in [logs(folders, X, c)]]
    else:
        assert os.environ.get("PTID_ETA_HOURS") == str(24*X), "PTID_ETA_HOURS must be the ordinary hours"
        R = [check(folders, X, c) for c in cases]
    json.dump(R, open(out, "w", encoding="utf-8"), indent=1)
    for r in R:
        print(("LOGS HELD" if only else "WINDOW HELD") if not r["problems"] else "PROBLEMS", r["case"], f"{r['days']} days; eta {r['eta']:.6f}", "" if only else f"(a day more: {r['eta_of_a_day_more']:.6f}); H start {r['H_start'][0]:.3f}; "
              + ", ".join(f"{j} replayed, H at its end {h[0]:.3f}" for j, h in r["H_end"].items()), r["problems"])
    sys.exit(any(r["problems"] for r in R))
