"""F1 of phase F (EXPERIMENTS.md section 6; the model: PHASE_F_MODEL.md, written before this code): a battery
state-of-charge replay of the frozen hourly probing policy on the development M feeder-days at 5 + 1.

World. Each microgrid's battery runs main_cases.Case.mg_net's self-consumption controller quarter-hour by quarter-hour
(`Batteries`, a step-by-step re-implementation that must give mg_net's net power exactly: check V1), its charge
carried from the passive history. In the probing day (`StateSimulator`, arm "soc") every hour:
  offered   each microgrid's feasible range [-R_down, R_up] (kW, held over the hour), from its exact charge and its own
            forecast of its net power before the battery (the same quarter-hour's mean over the past days): the largest
            change it can hold in all four quarter-hours with no limit binding, at most the frozen room (its battery's
            power); flat prices as frozen. The frozen policy cuts each range into its four sizes (probe.feasible_blocks).
  accepted  the frozen hourly policy's order (probe_cert at the tag), the ranges handed to probe_cert's `order` and
            `order_rate` by a wrapper (`install`); nothing in the method's files is changed.
  delivered two tracks from the hour's starting charge, with the actual net power: without the order (the
            counterfactual baseline: the controller's dispatch) and with it (the user holds the baseline dispatch and
            adds the order, limited to the battery's power, the energy left in the executed battery and the import
            limit); delivered = executed minus baseline net power, per quarter-hour. The meters see the executed net
            power (Q: the loads' plus tan(phi) times the delivered change, the frozen convention). The charge after
            the hour is the executed track's, and the controller acts on it in later hours (the rebound).
  settled   pay-as-delivered: unit price x min(delivered kWh in the accepted direction, accepted kWh); nothing for
            over-delivery or the opposite direction; no penalty. The policy budgets with the committed cost, as frozen.
Arm "fixed": the frozen world (the order added to the precomputed net power, offers = the battery's power), through
the same class, which also logs a shadow charge (the baseline charge plus the accepted energy).

Run from topology_study (PYTHONPATH set; Topo310):
    python -B experiments/node_miqp/diagnostics/battery_replay.py check-passive              (V1 and V1b, 24 M days)
    python -B experiments/node_miqp/diagnostics/battery_replay.py check-data FEEDER          (V2a: logged orders)
    python -B experiments/node_miqp/diagnostics/battery_replay.py run OUT WORKERS ARM [FEEDER,...|all]
    python -B experiments/node_miqp/diagnostics/battery_replay.py compare OUT FEEDER [OTHER]  (V2b: vs its log or OTHER)
    python -B experiments/node_miqp/diagnostics/battery_replay.py wrong OUT WORKERS REPLAY [REPLAY ...]
    python -B experiments/node_miqp/diagnostics/battery_replay.py report FIXED SOC [WRONG]   (F1's outputs)
ARM: fixed or soc. Rows: experiments/node_miqp/phaseB/e4_x5_s<seed>.jsonl (the 5 + 1 rows, 6-day cases; their head
`proposed` is 6 + 0, Algorithm 1 on the same 6 days). Replay rows: experiments/node_miqp/phaseF/f1_<arm>.jsonl.
"""
import os
for _v in ("OMP_NUM_THREADS", "MKL_NUM_THREADS", "OPENBLAS_NUM_THREADS"):
    os.environ.setdefault(_v, "1")      # one BLAS thread per worker, as the server's runs (phaseB.sh); before numpy
import sys
import time
import traceback
from concurrent.futures import ProcessPoolExecutor, as_completed
from dataclasses import replace
from pathlib import Path

import numpy as np

from ptid.cases import physics
from ptid.runs import main_cases as mc, node_probe, probe_cert as P
from ptid.runs.node_study import BASE_KW, SEED, Simulator, model_of, read_rows, write_row

ROWS = Path(__file__).resolve().parents[1]/"phaseB"
DAYS = 6                        # the 5 + 1 cases: 5 passive days and the probing day
DT = .25                        # h per quarter-hour
TOL = 1e-7                      # kW: a change is delivered when it is within this of the order in every quarter-hour


def case(name, days=DAYS):
    pool, layout, draw, _, seed = name.replace("main_edp_", "").split("_")
    f = replace(mc.make_main(layout, int(seed[1:]), int(draw), pool), hours=24*days)
    assert f.name == name, (f.name, name)
    return f


def m_rows():
    """The 24 development M feeder-days of the 5 + 1 rows."""
    out = []
    for s in (81, 82, 83):
        for r in read_rows(ROWS/f"e4_x5_s{s}.jsonl"):
            if "_M" in r["feeder"] and (r.get("splits") or {}).get("1", {}).get("days"):
                out.append(r)
    return out


class Batteries:
    """An M case's batteries as main_cases.Case.mg_net runs them (kW, quarter-hours x meters), one step at a time."""

    def __init__(self, f, extra_hours=24):
        d = mc.DERS[f.der]
        is_mg, kwp, orient, bat, kwh, tou = f.mg()
        p = f.demand(extra_hours)[0]*BASE_KW
        self.no_surplus = is_mg & (np.random.default_rng([SEED, 19, f.key]).random(f.n) < d.get("no_surplus", 0.))
        rng = np.random.default_rng([SEED, 18, f.key])
        T = len(p)
        day0 = int(rng.integers(mc.PV_DAYS[0], mc.PV_DAYS[1]-mc.DATA_HOURS//24))
        sun = np.repeat(mc.pv_profiles()[orient][:, 24*day0:24*day0+T//4].T, 4, axis=0)
        self.pre = p-sun*kwp[None, :]*np.clip(1+.05*rng.normal(size=p.shape), 0., None)    # net power before battery
        self.is_mg, self.bat, self.kwh, self.tou, self.imp = is_mg, bat, kwh, tou, d.get("import_kw")
        self.T = T

    def control(self, t, soc, pre=None):
        """The controller's dispatch in quarter-hour t from charge `soc` (kWh), as mg_net computes it (in its order of
        operations, so the passive series is mg_net's to the bit): (net power before the battery, battery kW, +
        charging). `pre`: a forecast in place of the actual net power before the battery."""
        net = self.pre[t] if pre is None else pre
        h = (t//4) % 24+.5-.5
        bat, kwh = self.bat, self.kwh
        want = np.where(net < 0, np.minimum(-net, bat), -np.minimum(np.clip(net, 0., None), bat))
        sched = np.where(2 <= h < 6, bat/2, np.where(18 <= h < 22, -np.minimum(np.clip(net, 0., None), bat), 0.))
        b = np.where(self.tou, sched, want)
        b = np.clip(b, -soc/.25, (kwh-soc)/.25)
        if self.imp is not None:
            b = np.minimum(b, np.maximum(self.imp-net, 0.))
        return net, b

    def apply(self, net, soc, b):
        """(PCC net power, the charge after) for battery power b."""
        out = net+b
        if self.no_surplus.any():
            out = np.where(self.no_surplus, np.maximum(out, 0.), out)
        return out, soc+.25*b

    def step(self, t, soc, pre=None):
        """Quarter-hour t with no order: (net power, the charge after)."""
        net, b = self.control(t, soc, pre)
        return self.apply(net, soc, b)

    def order_step(self, t, sa, sb, delta, pre=None):
        """Quarter-hour t of an order hour, two tracks (PHASE_F_MODEL.md, section 3, item 4): the counterfactual from
        charge sb (the controller's dispatch b0), and the executed from charge sa: the user holds its counterfactual
        dispatch and adds the order, b = b0 + delta (kW, + more consumption), limited to the battery's power, to the
        energy left from sa and to the import limit. Returns (executed net, sa after, counterfactual net, sb after).
        delta 0 with sa = sb gives the counterfactual to the bit."""
        net, b0 = self.control(t, sb, pre)
        nb, sb = self.apply(net, sb, b0)
        b = np.clip(b0+delta, np.maximum(-self.bat, -sa/.25), np.minimum(self.bat, (self.kwh-sa)/.25))
        if self.imp is not None:
            b = np.minimum(b, np.maximum(self.imp-net, 0.))
        na, sa = self.apply(net, sa, b)
        return na, sa, nb, sb

    def run(self, t0, t1, soc):
        """Quarter-hours t0..t1-1 with no order: (net power, charge at the start of each quarter-hour, final charge)."""
        nets, socs = [], []
        for t in range(t0, t1):
            socs.append(soc)
            net, soc = self.step(t, soc)
            nets.append(net)
        return np.array(nets), np.array(socs), soc


class StateSimulator(Simulator):
    """node_study.Simulator with the batteries' state carried through the probing day (PHASE_F_MODEL.md, sections
    2-6). arm "soc": state-dependent offers and delivery; "fixed": the frozen world with the same logs; "ideal" (check
    V1b only): the soc code path with every order added to the counterfactual net power, which must equal "fixed"."""

    def __init__(self, f, start, arm):
        super().__init__(f)
        self.B, self.start, self.arm = Batteries(f), start, arm
        nets, _, self.soc = self.B.run(0, 4*start, self.B.kwh/2)
        diff = float(np.abs(nets/BASE_KW-self.p[:4*start]).max())
        assert diff <= 1e-12, f"passive trajectory differs from mg_net by {diff} pu"        # check V1, every run
        self.room = node_probe.participants(f)[0]*BASE_KW                                   # the frozen room (kW)
        _, socs, last = self.B.run(4*start, 4*(start+24), self.soc)                        # the fixed arm's shadow:
        self.base_soc = np.vstack([socs, last[None, :]])     # the untouched charge at the day's quarter-hour bounds
        self.shadow = np.zeros(f.n)                          # accepted energy so far (kWh, + charges)
        self.log = []
        self.menu(start)

    # -------------------------------------------------------------- offers
    def forecast(self, t):
        """The user's own forecast of quarter-hour t's net power before the battery: that quarter-hour's mean over
        every earlier day in the data."""
        return self.B.pre[[t-96*d for d in range(1, t//96+1)]].mean(axis=0)

    def holds(self, t0, fc, delta):
        """Per meter: whether the change `delta` (kW) is delivered in all four quarter-hours from the current charge
        under the forecast `fc` (no limit binds on the executed track against the counterfactual)."""
        sa, sb, ok = self.soc.copy(), self.soc.copy(), np.ones(len(delta), bool)
        for k in range(4):
            na, sa, nb, sb = self.B.order_step(t0+k, sa, sb, delta, pre=fc[k])
            ok &= np.abs(na-nb-delta) <= TOL
        return ok

    def ranges(self, hour):
        """(R_up, R_down) in kW: per meter the largest change it can hold over the hour, at most the frozen room."""
        t0 = 4*hour
        fc = [self.forecast(t0+k) for k in range(4)]
        out = []
        for sign in (1., -1.):
            full = self.holds(t0, fc, sign*self.room)
            lo, hi = np.zeros_like(self.room), self.room.copy()
            todo = ~full & (self.room > 0)
            for _ in range(40):
                mid = (lo+hi)/2
                ok = self.holds(t0, fc, sign*np.where(todo, mid, 0.))
                lo, hi = np.where(todo & ok, mid, lo), np.where(todo & ~ok, mid, hi)
            out.append(np.where(full, self.room, lo))
        return out

    def menu(self, hour):
        """The hour's offers, read by the policy through `install`: pu arrays (the frozen units of up and down)."""
        if hour >= self.start+24:
            return
        if self.arm == "soc":
            self.up_kw, self.down_kw = self.ranges(hour)
        else:
            self.up_kw, self.down_kw = self.room.copy(), self.room.copy()
        self.cur_up, self.cur_down = self.up_kw/BASE_KW, self.down_kw/BASE_KW

    # -------------------------------------------------------------- the hour
    def hours(self, first, count, order=None, order_q=None):
        if first < self.start:
            return super().hours(first, count, order, order_q)
        assert count == 1 and first < self.start+24, (first, count)
        acc = np.zeros(self.f.n) if order is None else np.asarray(order, float)*BASE_KW       # accepted, kW
        t0, mg, rows = 4*first, self.B.is_mg, slice(4*first, 4*first+4)
        soc0 = self.soc.copy()
        if self.arm == "fixed":
            reading = super().hours(first, count, order, order_q)                            # the frozen world
            deliv = np.tile(acc, (4, 1))
            _, _, self.soc = self.B.run(t0, t0+4, self.soc)                                 # the battery untouched
            k0 = t0-4*self.start
            soc0 = self.base_soc[k0]+self.shadow                                             # logged: the shadow
            ends = self.base_soc[k0+1:k0+5]+self.shadow+DT*np.arange(1, 5)[:, None]*acc     # at the quarters' ends
            self.shadow = self.shadow+acc*1.
            bad = mg & ((ends.min(0) < -1e-9) | (ends.max(0) > self.B.kwh+1e-9))
            out = dict(shadow_out={int(i): [round(float(ends.min(0)[i]), 2), round(float(ends.max(0)[i]), 2),
                                            round(float(self.B.kwh[i]), 2)] for i in np.flatnonzero(bad)})
        else:
            sa, sb, pa, nbs = self.soc.copy(), self.soc.copy(), [], []
            for k in range(4):
                if self.arm == "ideal":
                    nb, sb = self.B.step(t0+k, sb)
                    na, sa = nb+acc, sb
                else:
                    na, sa, nb, sb = self.B.order_step(t0+k, sa, sb, acc)
                pa.append(na)
                nbs.append(nb)
            self.soc = sa
            pa, nbs = np.array(pa), np.array(nbs)
            deliv = pa-nbs
            if self.arm == "ideal":                 # check V1b: the frozen Simulator's arithmetic on this path's baseline
                p = nbs/BASE_KW+(0. if order is None else np.asarray(order, float)[None, :])
                q = self.q[rows].copy()+(0. if order_q is None else np.asarray(order_q, float)[None, :])
            else:
                p = pa/BASE_KW
                q = self.q[rows].copy()+(P.ORDER_TAN*deliv/BASE_KW if order is not None else 0.)
            v0 = self.v0[rows]
            extra = None if self.extra is None else (self.extra[0], self.extra[1][rows], self.extra[2][rows])
            names, v, s, _ = physics.power_flow(self.net, self.labels, p, q, v0, extra)
            v = v[:, [names.index(b) for b in self.labels]]
            h = physics.hourly
            reading = self.meters.read(first, h(p), h(q), h(v), h(v0), h(s))
            off = DT*np.abs(pa-(self.p[rows]*BASE_KW+acc[None, :])).sum(axis=0)   # metered vs the frozen world
            out = dict(kwh_off_frozen=[round(float(off[acc != 0].sum()), 4), round(float(off[acc == 0].sum()), 4)])
        self.settle(first, soc0, acc, deliv, out)
        self.menu(first+1)
        return reading

    def settle(self, first, soc0, acc, deliv, out):
        """The hour's log entry: offered, accepted, delivered, settlement (PHASE_F_MODEL.md, section 3, item 6).
        out: the fixed arm's shadow charges outside [0, kWh] ({meter: [least, most, kWh]}), or the SoC arm's energy
        by which the metered net power differs from the frozen world's with the same order ([ordered meters, the
        others]: shortfalls, and the state left by earlier orders)."""
        ps = node_probe.PS
        mg = np.flatnonzero(self.B.is_mg)
        e_acc = np.abs(acc)*1.
        sign = np.sign(acc)
        e_del = DT*np.clip(sign*deliv, 0., None).sum(axis=0)                 # in the accepted direction
        e_rev = DT*np.clip(-sign*deliv, 0., None).sum(axis=0)*(sign != 0)    # in the opposite direction
        price = np.where(acc > 0, ps.price_up, ps.price_down)
        paid = price*np.minimum(e_del, e_acc)
        ordered = np.flatnonzero(acc)
        self.log.append(dict(
            hour=first-self.start,
            soc={int(i): round(float(soc0[i]), 3) for i in mg},
            offered_up={int(i): round(float(self.up_kw[i]), 3) for i in mg},
            offered_down={int(i): round(float(self.down_kw[i]), 3) for i in mg},
            accepted={int(i): round(float(acc[i]), 4) for i in ordered},
            delivered={int(i): [round(float(x), 4) for x in deliv[:, i]] for i in ordered},
            kwh_accepted=round(float(e_acc.sum()), 4), kwh_delivered=round(float(np.minimum(e_del, e_acc).sum()), 4),
            kwh_short=round(float(np.clip(e_acc-e_del, 0., None).sum()), 4),
            kwh_over=round(float(np.clip(e_del-e_acc, 0., None).sum()), 4), kwh_reverse=round(float(e_rev.sum()), 4),
            committed=round(float((price*e_acc).sum()), 3), settled=round(float(paid.sum()), 3), **out))


ORIGINAL = P.order, P.order_rate          # the tag's functions (a worker may run several days: never wrap a wrapper)


def install(sim):
    """Hand the hour's offers to the frozen policy: probe_cert's `order` and `order_rate` with `up` and `down` swapped
    for the simulator's current ranges (probe_day looks both up as module globals every hour). sim None: the tag's."""
    order, order_rate = ORIGINAL
    if sim is None:
        P.order, P.order_rate = ORIGINAL
        return

    def order_soc(model, pred, lead, delta, fc, up, down, cap, budget, weight=None):
        return order(model, pred, lead, delta, fc, sim.cur_up, sim.cur_down, cap, budget, weight)

    def order_rate_soc(model, trees, lead, k, delta, data, first_hour, up, down, cap, budget):
        return order_rate(model, trees, lead, k, delta, data, first_hour, sim.cur_up, sim.cur_down, cap, budget)

    P.order, P.order_rate = order_soc, order_rate_soc


def settings(row):
    b = row["budget"]
    mc.probe_settings((b["homes"], b["cap_hour"], b["cap_day"], b["value"]), row.get("switches") or (),
                      row.get("refit_arm", "D"))     # Algorithm 1 inside the day as the row ran it (X240)


def job(row, arm):
    settings(row)
    f = case(row["feeder"])
    start = f.hours-24
    t0 = time.perf_counter()
    sim = StateSimulator(f, start, arm)
    install(sim if arm == "soc" else None)
    S = row["splits"]["1"]
    _, _, day = P.probing_day(f, sim, sim.hours(0, start), S["start"]["tree"], start, 1)
    day["delivery"] = sim.log
    split = dict(S, days=[day], seconds=time.perf_counter()-t0, switches=P.run_switches(),
                 start_switches=S.get("switches"))
    return dict(row, splits={"1": split}, f1_arm=arm,
                replay=f"F1 {arm} arm (battery_replay.py): the 5 + 1 probing day from the logged start tree")


# ------------------------------------------------------------------ checks
def check_passive():
    """V1: the step-by-step batteries give mg_net's net power at every quarter-hour of the data, the charge stays in
    [0, kWh]; V1b: arm "ideal" (soc code path, orders added to the counterfactual) reads exactly as arm "fixed"."""
    rng = np.random.default_rng(5)
    for r in m_rows():
        f = case(r["feeder"])
        sim = Simulator(f)
        B = Batteries(f)
        nets, socs, _ = B.run(0, B.T, B.kwh/2)
        diff = float(np.abs(nets/BASE_KW-sim.p).max())
        out = float(max((-socs).max(), (socs-B.kwh).max()))
        start = f.hours-24
        s0 = socs[4*start][B.is_mg]/B.kwh[B.is_mg]
        a, b = StateSimulator(f, start, "fixed"), StateSimulator(f, start, "ideal")
        worst = 0.
        for h in range(start, start+24):
            u = np.zeros(f.n)
            pick = rng.choice(np.flatnonzero(B.is_mg), 3, replace=False)
            u[pick] = rng.uniform(-1, 1, 3)*a.room[pick]/BASE_KW
            ra, rb = a.hours(h, 1, u, P.ORDER_TAN*u), b.hours(h, 1, u, P.ORDER_TAN*u)
            worst = max(worst, max(float(np.abs(np.asarray(ra[k])-np.asarray(rb[k])).max()) for k in ra))
        print(f"{r['feeder'].replace('main_edp_dev_', ''):16s} V1: max |net - mg_net| {diff:.1e} pu over {B.T} "
              f"quarter-hours, charge outside [0, kWh] by {max(out, 0.):.1e}; probing day starts at charge "
              f"{s0.min():.2f}-{s0.max():.2f} of kWh (median {np.median(s0):.2f}); V1b: max reading difference "
              f"{worst:.1e}", flush=True)


def check_data(feeder):
    """V2a: the logged orders through the fixed simulator rebuild the day's data exactly as the frozen Simulator does,
    and the end gaps of the day's (non-union) questions to 0.01."""
    from ptid.method.sets import canonical
    from ptid.runs.node_study import join, score
    row = next(r for r in m_rows() if r["feeder"] == feeder)
    settings(row)
    f = case(feeder)
    start = f.hours-24
    day = row["splits"]["1"]["days"][-1]
    sims = Simulator(f), StateSimulator(f, start, "fixed")
    datas = [s.hours(0, start) for s in sims]
    for e in day["hourly"]:
        o = e.get("order") or {}
        u = None
        if o:
            u = np.zeros(f.n)
            for i, a in o.items():
                u[int(i)] = a/BASE_KW
        for j, s in enumerate(sims):
            datas[j] = join(datas[j], s.hours(start+e["hour"], 1, u, None if u is None else P.ORDER_TAN*u))
    same = max(float(np.abs(np.asarray(datas[0][k])-np.asarray(datas[1][k])).max()) for k in datas[0])
    print(f"V2a {feeder}: frozen and fixed-arm data differ by at most {same:.1e}")
    P.NEW_LINES = False
    P.node_label = lambda *a, **k: {"other": None}
    model0, load = model_of(sims[0].hours(0, start))
    if not load and any(max(C) >= f.n for C in row["splits"]["1"]["start"]["tree"]):
        load = True
    model, _ = model_of(datas[0], load=load)
    tg = day["targets"]
    T = canonical(tuple(C) for C in tg["lead_tree"])
    trees, _ = P.questions(model, T, P.SECONDS, within=2*P.M, up=node_probe.participants(f)[0])
    H0 = score(model, T)
    both = {k: (round(score(model, trees[k])-H0, 2), g) for k, g in tg["end"].items() if k in trees}
    worst = max((abs(a-b) for a, b in both.values()), default=None)
    print(f"V2a {feeder}: end gaps rebuilt for {len(both)} of {len(tg['end'])} logged questions (unions left out); "
          f"largest difference {worst}; {both}")


def end_of(day, f):
    """MAST accuracy (meters kept), right paths, cabinet certificates of a day's end tree."""
    from ptid.method.sets import canonical
    t = canonical(tuple(C) for C in day["tree"])
    return dict(mast=f.n-mc.mast_metrics(t, f)["mast_distance"], paths=mc.right_paths(t, f)[0],
                certified=sum(day["certified"]), tree=t)


def compare(out, feeder, against=None):
    """V2b: a replay row against its logged day (or against the same feeder's row in `against`, another replay),
    hour by hour (leader, questions and gaps, order), then at the end (tree, MAST accuracy, certificates, CNY)."""
    S0 = next(r for r in (m_rows() if against is None else read_rows(against)) if r["feeder"] == feeder)["splits"]["1"]
    S1 = next(r for r in read_rows(out) if r["feeder"] == feeder)["splits"]["1"]
    log, rep = S0["days"][-1], S1["days"][-1]
    sw = {k for k in set(S0["switches"]) | set(S1["switches"]) if k != "code"
          and S0["switches"].get(k) != S1["switches"].get(k)}
    print(f"switches (Algorithm 1 and the day's settings) differ in: {sorted(sw) or 'none'}; code "
          f"{S0['switches'].get('code')} / {S1['switches'].get('code')}")
    first = None
    for a, b in zip(log["hourly"], rep["hourly"]):
        oa, ob = a.get("order") or {}, b.get("order") or {}
        gap = max((abs(a["open"][k]-b["open"][k]) for k in set(a["open"]) & set(b["open"])), default=0.)
        parts = dict(lead=a["lead"] == b["lead"], questions=set(a["open"]) == set(b["open"]), gaps=gap <= .011,
                     order=set(oa) == set(ob) and all(abs(oa[i]-ob[i]) <= .011 for i in oa))
        if not all(parts.values()) and first is None:
            first = a["hour"]
        print(f"h{a['hour']:2d} {'same' if all(parts.values()) else 'DIFFERS in ' + ', '.join(k for k, v in parts.items() if not v)}:"
              f" lead {a['lead']} / {b['lead']}; open {len(a['open'])} / {len(b['open'])} (largest gap difference "
              f"{gap:.2f}); order {oa} / {ob}; solver {a.get('solver', {}).get('status')} / "
              f"{b.get('solver', {}).get('status')}", flush=True)
    f = case(feeder)
    x, y = end_of(log, f), end_of(rep, f)
    print(f"first differing hour: {first}; end tree the same: {x['tree'] == y['tree']}; MAST accuracy {x['mast']} / "
          f"{y['mast']} of {f.n}; right paths {x['paths']} / {y['paths']}; certified {x['certified']} / "
          f"{y['certified']}; cost {log['cost']:.1f} / {rep['cost']:.1f} CNY committed")


FLAGGED = ("M2s_0_n68_s81", "M2p_1_n74_s81", "M1_0_n52_s81", "M0_0_n55_s82", "M2p_1_n74_s83")   # note (e)


def wrong_job(row):
    """Wrong certificates of a replay's end tree (wrong_cert_check.py's measure: every false cabinet line, certified as
    the method certifies, on the data the tree was made from). The day's data are rebuilt in the arm's own world from
    the logged accepted orders (kW to 1e-4); the rebuild is checked against the logged delivered energy per hour."""
    sys.path.insert(0, str(Path(__file__).resolve().parent))
    import wrong_cert_check as W
    from ptid.runs.node_probe2 import SECONDS
    from ptid.runs.node_study import join
    settings(row)
    f, arm = case(row["feeder"]), row["f1_arm"]
    start = f.hours-24
    sim = StateSimulator(f, start, arm)
    data = sim.hours(0, start)
    day = row["splits"]["1"]["days"][0]
    for e in day["delivery"]:
        u = None
        if e["accepted"]:
            u = np.zeros(f.n)
            for i, a in e["accepted"].items():
                u[int(i)] = a/BASE_KW
        data = join(data, sim.hours(start+e["hour"], 1, u, None if u is None else P.ORDER_TAN*u))
    rebuild = max(abs(a["kwh_delivered"]-b["kwh_delivered"]) for a, b in zip(day["delivery"], sim.log))
    lines, false = W.false_cabinets(f, day["tree"])
    load = day.get("load") is not None
    res = W.certify_all(W.model_for(data, lines, f.n, load), lines, false, f.n, SECONDS) if false else []
    return dict(feeder=row["feeder"], arm=arm, false=res, rebuild_kwh=round(rebuild, 5))


def one_sided(better, worse):
    """The sign test's one-sided p (EXPERIMENTS.md's tables): P(X >= better), X ~ Bin(better + worse, 1/2)."""
    from math import comb
    n = better+worse
    return sum(comb(n, k) for k in range(better, n+1))/2**n if n else 1.


def report(fixed_path, soc_path, wrong_path=None):
    """F1's outputs (PHASE_F_MODEL.md, section 7), MAST accuracy first: per case and pooled, 6 + 0 (the rows' own
    head), the logged 5 + 1 (server), the fixed arm (this PC) and the SoC arm (this PC)."""
    logged = {r["feeder"]: r for r in m_rows()}
    arms = {"fixed": {r["feeder"]: r for r in read_rows(fixed_path)}, "soc": {r["feeder"]: r for r in read_rows(soc_path)}}
    wrong = {(w["feeder"], w["arm"]): w for w in read_rows(wrong_path)} if wrong_path else {}
    names = [n for n in logged if n in arms["fixed"] or n in arms["soc"]]
    cols = ("6+0", "logged", "fixed", "soc")
    tot = {c: dict(mast=0, n=0, paths=0, cert=0, lines=0) for c in cols}
    vs6 = {c: [0, 0, 0] for c in cols[1:]}
    soc_fixed, flagged = [0, 0, 0], {}
    money = {a: dict(committed=0., settled=0., acc=0., deliv=0., short=0., rev=0., hours=0, off_up=0., off_down=0.,
                     shadow=0, wrong=0, false=0, cases=0) for a in ("fixed", "soc")}
    print("| case | n | MAST 6+0 | logged 5+1 | fixed | SoC | certified (of cabinet lines) logged / fixed / SoC | "
          "CNY committed fixed / SoC (settled) | kWh accepted fixed / SoC (delivered, short) | order hours fixed / SoC |")
    print("| --- | ---: | ---: | ---: | ---: | ---: | --- | --- | --- | --- |")
    for name in names:
        f = case(name)
        days = {"6+0": dict(tree=logged[name]["proposed"]["tree"], certified=logged[name]["proposed"]["certified"]),
                "logged": logged[name]["splits"]["1"]["days"][-1]}
        for a in ("fixed", "soc"):
            if name in arms[a]:
                days[a] = arms[a][name]["splits"]["1"]["days"][0]
        res = {c: end_of(d, f) for c, d in days.items()}
        for c, x in res.items():
            t = tot[c]
            t["mast"], t["n"], t["paths"] = t["mast"]+x["mast"], t["n"]+f.n, t["paths"]+x["paths"]
            t["cert"], t["lines"] = t["cert"]+x["certified"], t["lines"]+len(days[c]["certified"])
            if c != "6+0":
                d = x["mast"]-res["6+0"]["mast"]
                vs6[c][0 if d > 0 else 1 if d < 0 else 2] += 1
        if "fixed" in res and "soc" in res:
            d = res["soc"]["mast"]-res["fixed"]["mast"]
            soc_fixed[0 if d > 0 else 1 if d < 0 else 2] += 1
        for k in FLAGGED:
            if k in name:
                flagged[k] = {c: res[c]["mast"] > res["6+0"]["mast"] for c in ("logged", "fixed", "soc") if c in res}
        for a in ("fixed", "soc"):
            if a not in days:
                continue
            m, dl = money[a], days[a]["delivery"]
            m["cases"] += 1
            m["committed"] += days[a]["cost"]
            m["settled"] += sum(e["settled"] for e in dl)
            m["acc"] += sum(e["kwh_accepted"] for e in dl)
            m["deliv"] += sum(e["kwh_delivered"] for e in dl)
            m["short"] += sum(e["kwh_short"] for e in dl)
            m["rev"] += sum(e["kwh_reverse"] for e in dl)
            m["hours"] += days[a]["hours"]
            m["off_up"] += sum(sum(e["offered_up"].values()) for e in dl)
            m["off_down"] += sum(sum(e["offered_down"].values()) for e in dl)
            m["shadow"] += sum(len(e.get("shadow_out") or {}) for e in dl)
            w = wrong.get((name, a))
            if w:
                m["false"] += len(w["false"])
                m["wrong"] += sum(x["decided"] for x in w["false"])
        g = lambda c, k: res[c][k] if c in res else "-"
        cert = " / ".join(f"{g(c, 'certified')}" for c in ("logged", "fixed", "soc"))
        dl = {a: days[a]["delivery"] for a in ("fixed", "soc") if a in days}
        cny = " / ".join(f"{days[a]['cost']:.0f}" for a in dl) + (
            f" ({sum(e['settled'] for e in dl['soc']):.0f})" if "soc" in dl else "")
        kwh = " / ".join(f"{sum(e['kwh_accepted'] for e in dl[a]):.0f}" for a in dl) + (
            f" ({sum(e['kwh_delivered'] for e in dl['soc']):.0f}, {sum(e['kwh_short'] for e in dl['soc']):.1f})"
            if "soc" in dl else "")
        hrs = " / ".join(f"{days[a]['hours']}" for a in dl)
        flag = " (flagged)" if any(x in name for x in FLAGGED) else ""
        print(f"| {name.replace('main_edp_dev_', '')}{flag} | {f.n} | {g('6+0', 'mast')} | {g('logged', 'mast')} | "
              f"{g('fixed', 'mast')} | {g('soc', 'mast')} | {cert} of {len(days['logged']['certified'])} | {cny} | "
              f"{kwh} | {hrs} |")
    print("\nPooled:")
    for c in cols:
        t = tot[c]
        if t["n"]:
            extra = "" if c == "6+0" else (f"; against 6 + 0 better / worse / equal {vs6[c][0]} / {vs6[c][1]} / "
                                           f"{vs6[c][2]} (p = {one_sided(vs6[c][0], vs6[c][1]):.1e})")
            print(f"  {c:7s} MAST accuracy {t['mast']}/{t['n']} ({100*t['mast']/t['n']:.1f}%); right paths "
                  f"{t['paths']}/{t['n']} ({100*t['paths']/t['n']:.1f}%); certified {t['cert']} of {t['lines']} "
                  f"cabinet lines{extra}")
    print(f"  SoC against fixed (MAST): better / worse / equal {soc_fixed[0]} / {soc_fixed[1]} / {soc_fixed[2]}")
    for a, m in money.items():
        if m["cases"]:
            print(f"  {a}: {m['cases']} days; CNY committed {m['committed']:.0f}, settled {m['settled']:.0f}; offered "
                  f"{m['off_up']:.0f} kWh up, {m['off_down']:.0f} down; accepted {m['acc']:.0f} kWh, delivered "
                  f"{m['deliv']:.0f}, short {m['short']:.1f}, opposite {m['rev']:.1f}; order hours {m['hours']}; "
                  f"shadow charge outside [0, E] in {m['shadow']} meter-hours; false cabinet lines {m['false']}, "
                  f"certified (wrong) {m['wrong']}" + ("" if wrong else " (wrong certificates not run)"))
    print("  flagged improvements (end-tree MAST above 6 + 0's): " + "; ".join(
        f"{k} " + ", ".join(f"{a} {'kept' if v else 'lost'}" for a, v in flagged[k].items()) for k in flagged))


if __name__ == "__main__":
    cmd = sys.argv[1]
    if cmd == "check-passive":
        check_passive()
    elif cmd == "check-data":
        check_data(sys.argv[2])
    elif cmd == "compare":
        compare(sys.argv[2], sys.argv[3], sys.argv[4] if len(sys.argv) > 4 else None)
    elif cmd == "report":
        report(sys.argv[2], sys.argv[3], sys.argv[4] if len(sys.argv) > 4 else None)
    elif cmd == "wrong":
        out, workers, rows = Path(sys.argv[2]), int(sys.argv[3]), [r for p in sys.argv[4:] for r in read_rows(p)]
        done = {(w["feeder"], w["arm"]) for w in read_rows(out)}
        rows = [r for r in rows if (r["feeder"], r["f1_arm"]) not in done]
        print(f"{len(rows)} replay days to check -> {out}", flush=True)
        with ProcessPoolExecutor(workers) as pool:
            for j in as_completed([pool.submit(wrong_job, r) for r in rows]):
                w = j.result()
                write_row(out, w)
                print(f"{w['feeder']} {w['arm']}: {len(w['false'])} false cabinet lines, certified "
                      f"{sum(x['decided'] for x in w['false'])}; rebuild differs by {w['rebuild_kwh']} kWh", flush=True)
    elif cmd == "run":
        out, workers, arm = sys.argv[2], int(sys.argv[3]), sys.argv[4]
        assert arm in ("fixed", "soc"), arm
        only = sys.argv[5].split(",") if len(sys.argv) > 5 and sys.argv[5] != "all" else None
        done = {r["feeder"] for r in read_rows(out)} if Path(out).exists() else set()
        rows = [r for r in m_rows() if r["feeder"] not in done and (only is None or r["feeder"] in only
                                                                     or any(x in r["feeder"] for x in only))]
        rows.sort(key=lambda r: -r["splits"]["1"].get("seconds", 0))        # longest first
        print(f"{len(rows)} days to replay, arm {arm} -> {out}", flush=True)
        with ProcessPoolExecutor(workers) as pool:
            jobs = {pool.submit(job, r, arm): r["feeder"] for r in rows}
            for j in as_completed(jobs):
                try:
                    r = j.result()
                except Exception:                       # one day's failure must not lose the others' rows
                    print(f"{jobs[j]}: FAILED\n{traceback.format_exc()}", flush=True)
                    continue
                write_row(Path(out), r)
                d = r["splits"]["1"]["days"][0]
                dl = d["delivery"]
                print(f"{r['feeder']}: cost {d['cost']:.1f} CNY committed, settled "
                      f"{sum(e['settled'] for e in dl):.1f}; kWh accepted {sum(e['kwh_accepted'] for e in dl):.1f}, "
                      f"delivered {sum(e['kwh_delivered'] for e in dl):.1f}, short {sum(e['kwh_short'] for e in dl):.2f}; "
                      f"certified {sum(d['certified'])}; {r['splits']['1']['seconds']:.0f} s", flush=True)
