"""Does a DER-rich LV network (the user's microgrid idea, 2026-11-30) make the open questions easier or harder?
Synthetic DERs on the main cases, no new data: per (layout, draw, variant), 8 passive days, the TRUE tree; per cabinet
line its evidence (H without it - H) and the weakest one-meter moves across it, as hard_meters.py.
  base     the main case (EDP loads)
  pv       60% of homes with rooftop PV, 3-5 kWp: a common sun (clear-sky shape 6:30-19:30, a cloudiness factor per day
           U(0.35, 1), common hourly clouds N(1, 0.15)), a per-home orientation factor U(0.75, 1) and 5% shading noise;
           unity power factor
  pv_bat   pv, and 40% of the PV homes with a 3 kW / 7 kWh battery on self-consumption (charge from surplus, discharge
           while importing, quarter-hour steps)
The user's correction (2026-11-30): every meter is a microgrid's PCC (its inside is the microgrid's business):
  mg_self  every node a microgrid: PV 2-3.5 kWp (total within the transformer), a 2.5 kW / 5 kWh battery on
           self-consumption
  mg_tou   the same PV, the batteries on one time-of-use schedule (charge 01:00-04:00, discharge 18:00-21:00), as
           tariff-driven controllers do
Run from topology_study:
    python -B experiments/node_miqp/diagnostics/der_check.py > experiments/node_miqp/diagnostics/der_check_s81.jsonl
"""
from concurrent.futures import ProcessPoolExecutor
import json
import sys

import numpy as np

from ptid.method.sets import canonical
from ptid.runs import main_cases as mc
from ptid.runs.node_probe2 import meter_moves
from ptid.runs.node_study import BASE_KW, Simulator, model_of, score

VARIANTS = ("base", "pv", "pv_bat", "mg_self", "mg_tou")


def ders(n, quarters, seed, battery, every=False):
    """Quarter-hour PV generation (kW, n meters) and which meters have a battery."""
    rng = np.random.default_rng([20261130, 7, seed, n])
    has_pv = np.ones(n, bool) if every else rng.random(n) < .6
    kwp = np.where(has_pv, rng.uniform(2., 3.5, n) if every else rng.uniform(3., 5., n), 0.)*rng.uniform(.75, 1., n)
    hours = quarters//4
    hod = np.arange(hours) % 24+.5
    sun = np.clip(np.sin(np.pi*(hod-6.5)/13), 0., None)
    day = np.repeat(rng.uniform(.35, 1., hours//24+1), 24)[:hours]
    cloud = np.clip(rng.normal(1., .15, hours), .3, 1.3)
    common = np.repeat(sun*day*cloud, 4)
    pv = common[:, None]*kwp[None, :]*np.clip(1+.05*rng.normal(size=(quarters, n)), 0., None)
    bat = np.ones(n, bool) if every else has_pv & (rng.random(n) < .4) if battery else np.zeros(n, bool)
    return pv, bat


def apply(sim, variant, seed):
    if variant == "base":
        return dict(pv=0, bat=0)
    p = sim.p*BASE_KW
    mg = variant.startswith("mg")
    pv, bat = ders(p.shape[1], p.shape[0], seed, variant == "pv_bat", every=mg)
    kw, kwh = (2.5, 5.) if mg else (3., 7.)
    net = p-pv
    soc = np.full(p.shape[1], kwh/2)
    for t in range(len(net)):                       # 0.25 h steps
        hod = (t//4) % 24
        if variant == "mg_tou":
            want = kw if 1 <= hod < 4 else -kw if 18 <= hod < 21 else 0.
            charge = np.where(bat, np.clip(want, 0., None), 0.)
            charge = np.minimum(charge, (kwh-soc)/.25)
            dis = np.where(bat, np.minimum(np.minimum(np.clip(-want, 0., None), np.clip(net[t], 0., None)), soc/.25),
                           0.)
        else:                                       # self-consumption
            charge = np.where(bat & (net[t] < 0), np.minimum(np.minimum(-net[t], kw), (kwh-soc)/.25), 0.)
            dis = np.where(bat & (net[t] > 0), np.minimum(np.minimum(net[t], kw), soc/.25), 0.)
        soc += .25*(charge-dis)
        net[t] += charge-dis
    sim.p = net/BASE_KW                             # the meters see the net power; Q stays the loads' Q
    return dict(pv=int((pv.max(0) > 0).sum()), bat=int(bat.sum()))


def job(args):
    layout, draw, variant = args
    f = mc.make_main(layout, 81, draw, "dev")
    sim = Simulator(f)
    info = apply(sim, variant, 81*10+draw)
    data = sim.history()
    model, _ = model_of(data)
    n, true = f.n, canonical(f.truth()[0])
    h0, singles = score(model, true), set(f.singles())
    out = dict(layout=layout, draw=draw, variant=variant, **info,
               net_kw=round(float(data["P"].sum(1).mean()*BASE_KW), 1),
               net_min_kw=round(float(data["P"].sum(1).min()*BASE_KW), 1), lines=[])
    for L in f.root_lines():
        moves = meter_moves(model, true, n, cross=L)
        weak = sorted((g, i) for i, (g, _, _) in moves.items())[:5]
        out["lines"].append(dict(size=len(L), evidence=round(score(model, [C for C in true if C != L])-h0, 1),
                                 weak=[(i, round(g, 2), i in singles) for g, i in weak]))
    return out


if __name__ == "__main__":
    variants = sys.argv[2].split(",") if len(sys.argv) > 2 else VARIANTS
    jobs = [(lay, d, v) for v in variants for lay in ("A1", "A2s2", "A2p") for d in (0, 1)]
    with ProcessPoolExecutor(int(sys.argv[1]) if len(sys.argv) > 1 else 4) as pool:
        for r in pool.map(job, jobs):
            print(json.dumps(r), flush=True)
