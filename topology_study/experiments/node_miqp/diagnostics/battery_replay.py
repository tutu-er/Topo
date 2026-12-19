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
            power (Q: the loads' alone: the batteries run at unity power factor, as mg_net runs them; FLEX_MODEL.md
            section 5, since replay version 3; until then tan(phi) times the delivered change). The charge after
            the hour is the executed track's, and the controller acts on it in later hours (the rebound).
  settled   pay-as-delivered: unit price x min(delivered kWh in the accepted direction, accepted kWh); nothing for
            over-delivery or the opposite direction; no penalty. The policy budgets with the committed cost, as frozen.
Arm "fixed": the frozen world (the order added to the precomputed net power, offers = the battery's power), through
the same class, which also logs a shadow charge (the baseline charge plus the accepted energy).

Run from topology_study (PYTHONPATH set; Topo310):
    python -B experiments/node_miqp/diagnostics/battery_replay.py check-passive              (V1 and V1b, 24 M days)
    python -B experiments/node_miqp/diagnostics/battery_replay.py check-data FEEDER          (V2a: logged orders)
    python -B experiments/node_miqp/diagnostics/battery_replay.py run OUT WORKERS ARM [FEEDER,...|all] [--value V]
    python -B experiments/node_miqp/diagnostics/battery_replay.py compare OUT FEEDER [OTHER]  (V2b: vs its log or OTHER)
    python -B experiments/node_miqp/diagnostics/battery_replay.py wrong OUT WORKERS [REPLAY ...] [--arms 6+0,logged,fixed,soc]
    python -B experiments/node_miqp/diagnostics/battery_replay.py report --fixed F[,F] --soc F[,F] [--wrong W[,W]]
    python -B experiments/node_miqp/diagnostics/battery_replay.py sweep REPLAY ... [--wrong W[,W]]   (E14's psi sweep)
--value: the question's value in CNY for the E14 psi sweep (psi = value / m; the rows': 20 000). wrong: the audit of
corrections 1 and 2 (wrong certificates with coverage, import-limit totals), 6 + 0 and the logged day for all 24 M
feeder-days, the replay arms for the complete rows of the files given. report: F1's outputs with correction 3
(complete traces, the control classified, the complete-in-both count of 24).
ARM: fixed or soc. Rows: experiments/node_miqp/phaseB/e4_x5_s<seed>.jsonl (the 5 + 1 rows, 6-day cases; their head
`proposed` is 6 + 0, Algorithm 1 on the same 6 days), or --rows F[,F] (any command: e.g. the new 5 + 1 days of
phase G). Replay rows: experiments/node_miqp/phaseF/f1_<arm>.jsonl. Each day is replayed on the case its row ran on
(row_case: the rung's hours and power factors, main_cases.pf_of; rows before 2026-12-06: 6 days, every load at 0.95).
Its replay (install, the day) runs at commit 71769df or earlier: it wraps probe_cert.order_rate, removed at OF
(2026-12-19); Batteries and StateSimulator, the tests' reference for the live world, import at any commit.
"""
import os
for _v in ("OMP_NUM_THREADS", "MKL_NUM_THREADS", "OPENBLAS_NUM_THREADS"):
    os.environ.setdefault(_v, "1")      # one BLAS thread per worker, as the server's runs (phaseB.sh); before numpy
import platform
import sys
import time
import traceback
from concurrent.futures import ProcessPoolExecutor, as_completed
from dataclasses import replace
from pathlib import Path

import numpy as np

from ptid.cases import physics
from ptid.runs import households, main_cases as mc, node_probe, probe_cert as P
from ptid.runs.node_study import BASE_KW, SEED, Simulator, model_of, read_rows, write_row

ROWS = Path(__file__).resolve().parents[1]/"phaseB"
DAYS = 6                        # the 5 + 1 cases: 5 passive days and the probing day
DT = .25                        # h per quarter-hour
TOL = 1e-7                      # kW: a change is delivered when it is within this of the order in every quarter-hour
F1_VERSION = 3                  # replay rows from 2 on: the import limit on the executed net power (correction 1);
IMPORT_VERSION = 2              # from 3 on: the orders at unity power factor (households.order_tan; FLEX_MODEL.md)


def case(name, days=DAYS, pf=None):
    """The case of a name with `days`; pf: its data's power factors (main_cases.pf_of; None: make_main's)."""
    pool, layout, draw, _, seed = name.replace("main_edp_", "").split("_")
    f = replace(mc.make_main(layout, int(seed[1:]), int(draw), pool), hours=24*days)
    f = f if pf is None else replace(f, pf=pf)
    assert f.name == name, (f.name, name)
    return f


def row_case(row):
    """The case a 5 + 1 row (or its replay) ran on: its rung's hours (rows before 2026-12-06: DAYS) and power factors
    (main_cases.pf_of: rows before 2026-12-06 had every load at 0.95). Scoring alone (end_of) needs only the name."""
    S = row["splits"]["1"]
    return case(row["feeder"], (S.get("hours") or 24*DAYS)//24, mc.pf_of(S))


ROW_FILES = None                # --rows: the 5 + 1 rows to read (None: phase B's e4_x5_s81-83)


def m_rows():
    """The development M feeder-days of the 5 + 1 rows (phase B's 24, or those of --rows)."""
    out = []
    for path in ROW_FILES or [ROWS/f"e4_x5_s{s}.jsonl" for s in (81, 82, 83)]:
        for r in read_rows(path):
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
        dispatch and adds the order, b = b0 + delta (kW, + more consumption), limited to the battery's power and to
        the energy left from sa; then the import limit on the actual net power (the user, 2026-12-05, correction 1):
        the order never makes the PCC import above the limit, or more above it than the counterfactual already is,
        net + b <= max(limit, net + b0). (mg_net's own clause, b <= max(limit - net, 0), only stops charging past the
        limit; an up order at a meter whose battery discharges to cover a load above the limit would discharge less and
        push the import over it.) The battery's power and energy come first: where they cannot meet the import limit
        (a down order earlier in the hour emptied it) the import goes over, and the report counts it as caused by the
        order. Returns (executed net, sa after, counterfactual net, sb after). delta 0 with sa = sb gives the
        counterfactual to the bit (b0 already meets every bound)."""
        net, b0 = self.control(t, sb, pre)
        nb, sb = self.apply(net, sb, b0)
        lo = np.maximum(-self.bat, -sa/.25)
        b = np.clip(b0+delta, lo, np.minimum(self.bat, (self.kwh-sa)/.25))
        if self.imp is not None:
            b = np.maximum(np.minimum(b, np.maximum(self.imp-net, b0)), lo)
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

    def __init__(self, f, start, arm, tan=None):
        super().__init__(f)
        self.B, self.start, self.arm = Batteries(f), start, arm
        self.tan = households.order_tan(f) if tan is None else tan      # the order's Q per P (P.ORDER_TAN: rows
                                                                        # made before version 3)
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
            p_exec = self.p[rows]*BASE_KW+acc[None, :]                                       # what the meters see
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
                q = self.q[rows].copy()+(self.tan*deliv/BASE_KW if order is not None else 0.)
            v0 = self.v0[rows]
            extra = None if self.extra is None else (self.extra[0], self.extra[1][rows], self.extra[2][rows])
            names, v, s, _ = physics.power_flow(self.net, self.labels, p, q, v0, extra)
            v = v[:, [names.index(b) for b in self.labels]]
            h = physics.hourly
            reading = self.meters.read(first, h(p), h(q), h(v), h(v0), h(s))
            off = DT*np.abs(pa-(self.p[rows]*BASE_KW+acc[None, :])).sum(axis=0)   # metered vs the frozen world
            out = dict(kwh_off_frozen=[round(float(off[acc != 0].sum()), 4), round(float(off[acc == 0].sum()), 4)])
            p_exec = pa
        out["import_limit"] = self.import_check(p_exec, rows, acc)
        self.settle(first, soc0, acc, deliv, out)
        self.menu(first+1)
        return reading

    def import_check(self, p_exec, rows, acc):
        """Correction 1's report (the user, 2026-12-05): PCC import above the limit (14.5 kW: the microgrids'
        contracted import, the houses' main fuse), meter by meter and quarter by quarter of the hour, against the
        no-probing world (mg_net's passive series, the same for every arm):
          pre       [meter-quarters, kWh above the limit] where the no-probing world is already above it (baseline,
                    not caused by probing);
          caused    [at meters ordered this hour, at other meters (the state earlier orders left), kWh above the
                    limit, largest kW above] where the no-probing world is within the limit and the metered power is
                    not;
          worsened  [meter-quarters, kWh added, largest kW added] where both are above and the metered power is
                    higher;
          peak      [largest no-probing import, largest metered import] (kW, any meter): the headroom."""
        lim = self.B.imp if self.B.imp is not None else mc.FUSE_KW
        pas = self.p[rows]*BASE_KW
        op, oe = pas > lim+1e-9, p_exec > lim+1e-9
        ordered = np.broadcast_to((acc != 0)[None, :], op.shape)
        caused, worse = oe & ~op, oe & op & (p_exec > pas+1e-9)
        kwh = lambda m, a, b: round(float(DT*np.where(m, a-b, 0.).sum()), 4)
        top = lambda m, a, b: round(float(np.where(m, a-b, 0.).max(initial=0.)), 3)
        return dict(pre=[int(op.sum()), kwh(op, pas, lim)],
                    caused=[int((caused & ordered).sum()), int((caused & ~ordered).sum()), kwh(caused, p_exec, lim),
                            top(caused, p_exec, lim)],
                    worsened=[int(worse.sum()), kwh(worse, p_exec, pas), top(worse, p_exec, pas)],
                    peak=[round(float(pas.max()), 3), round(float(p_exec.max()), 3)])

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


ORIGINAL = P.order, getattr(P, "order_rate", None)    # the tag's functions (a worker may run several days: never
                                                      # wrap a wrapper); order_rate is gone since OF


def install(sim):
    """Hand the hour's offers to the frozen policy: probe_cert's `order` and `order_rate` with `up` and `down` swapped
    for the simulator's current ranges (probe_day looks both up as module globals every hour). sim None: the tag's."""
    order, order_rate = ORIGINAL
    if sim is None:
        P.order, P.order_rate = ORIGINAL
        return

    def order_soc(model, pred, lead, delta, fc, up, down, cap, budget, weight=None, offers=None):
        return order(model, pred, lead, delta, fc, sim.cur_up, sim.cur_down, cap, budget, weight, offers)

    def order_rate_soc(model, trees, lead, k, delta, data, first_hour, up, down, cap, budget, world=None):
        return order_rate(model, trees, lead, k, delta, data, first_hour, sim.cur_up, sim.cur_down, cap, budget,
                          world)

    P.order, P.order_rate = order_soc, order_rate_soc


def settings(row):
    """The row's settings; the participants' world stays "menus" (menus_world), as when F1 ran: the replay brings its
    own M world (Rooms without the import cap, and StateSimulator), and its rows record that kind (the default world
    is "battery" since 2026-12-18, D20, F1's arm "soc" made live as households.Microgrids)."""
    b = row["budget"]
    mc.probe_settings((b["homes"], b["cap_hour"], b["cap_day"], b["value"]),
                      (*(row.get("switches") or ()), "menus_world"),
                      row.get("refit_arm", "D"))     # Algorithm 1 inside the day as the row ran it (X240)


def job(row, arm, value=None):
    """One replayed probing day. value: the question's value in CNY (psi = value / m), for the E14 psi sweep (the
    user, 2026-12-05: "use the planned E14 psi sweep"); None keeps the row's (20 000, frozen)."""
    if value is not None:
        row = dict(row, budget=dict(row["budget"], value=float(value)))
    settings(row)
    f = row_case(row)
    start = f.hours-24
    t0 = time.perf_counter()
    sim = StateSimulator(f, start, arm)
    install(sim if arm == "soc" else None)
    S = row["splits"]["1"]
    world = households.Rooms(f, sim, start, cap_import=False)      # the M set's rooms and prices, P only; the
    _, _, day = P.probing_day(f, sim, sim.hours(0, start), S["start"]["tree"], start, 1,   # simulator delivers
                              world=world)
    day["delivery"] = sim.log
    split = dict(S, days=[day], seconds=time.perf_counter()-t0, switches=P.run_switches(),
                 start_switches=S.get("switches"))
    return dict(row, splits={"1": split}, f1_arm=arm, f1_version=F1_VERSION, host=platform.node(),
                psi_value=row["budget"]["value"],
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
            ra, rb = a.hours(h, 1, u, a.tan*u), b.hours(h, 1, u, b.tan*u)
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
    f = row_case(row)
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


def canon(tree):
    from ptid.method.sets import canonical
    return canonical(tuple(C) for C in tree)


def end_of(day, f):
    """MAST accuracy (meters kept), right paths, cabinet certificates of a day's end tree."""
    t = canon(day["tree"])
    return dict(mast=f.n-mc.mast_metrics(t, f)["mast_distance"], paths=mc.right_paths(t, f)[0],
                certified=sum(day["certified"]), tree=t)


# ------------------------------------------------------------------ correction 3: traces and control mismatches
def kw(o):
    return {int(i): float(a) for i, a in (o or {}).items()}


def same_hour(a, b):
    """The four parts of an hour of two traces: leader, open questions, their gaps (to 0.01), order (to 0.01 kW)."""
    oa, ob = kw(a.get("order")), kw(b.get("order"))
    gap = max((abs(a["open"][k]-b["open"][k]) for k in set(a["open"]) & set(b["open"])), default=0.)
    parts = dict(lead=a["lead"] == b["lead"], questions=set(a["open"]) == set(b["open"]), gaps=gap <= .011,
                 order=set(oa) == set(ob) and all(abs(oa[i]-ob[i]) <= .011 for i in oa))
    return parts, gap


def limited(e):
    return (e.get("solver") or {}).get("status") == "time limit"


def within_gap(a, b):
    """Two order MIQPs whose objectives lie within ORDER_GAP (of the larger bound) of each other: both stop there, so
    either order can come out on another machine."""
    sa, sb = a.get("solver") or {}, b.get("solver") or {}
    if sa.get("J") is None or sb.get("J") is None:
        return False
    ref = max(abs(sa["J"]), abs(sb["J"]), abs(sa.get("bound") or 0.), abs(sb.get("bound") or 0.))
    return abs(sa["J"]-sb["J"]) <= P.ORDER_GAP*ref+1e-9


def classify(log, rep):
    """Correction 3 (the user, 2026-12-05: "flag unexplained control mismatches"): a replay's hourly control against
    another trace of the same day (its logged day, or the same arm on the other machine). The first hour where the
    leader, the open questions, their gaps (to 0.01) or the order (to 0.01 kW) differ, and whether that is explained
    (every later difference follows from the first):
      build   hour 0 or a rebuild (`asked` in either trace): the leader and the questions come from MIQPs with
              wall-clock limits (P.SECONDS), whose incumbents depend on the machine and its load;
      order   the order alone differs: either order MIQP stopped at its time limit (ORDER_SECONDS), or the two
              objectives lie within ORDER_GAP of each other;
      drift   the gaps or the question set (a question closing) differ at a later hour under the same leader: an
              earlier order MIQP of either trace stopped at its time limit or returned another objective (the logs
              hold orders to 0.01 kW, so equal logs can hide different orders and slightly different data);
      UNEXPLAINED otherwise: a leader change without a rebuild, or a difference after every earlier order MIQP was
              proved to the same objective in both traces.
    The same 24 hours with another end tree: the day-end Algorithm 1 (wall-clock limits) explains it."""
    for k, (a, b) in enumerate(zip(log["hourly"], rep["hourly"])):
        parts, gap = same_hour(a, b)
        if all(parts.values()):
            continue
        diff, h = [p for p, v in parts.items() if not v], a["hour"]
        if h == 0 or a.get("asked") or b.get("asked"):
            why = f"build at hour {h} (time-limited question and leader MIQPs)"
        elif diff == ["order"]:
            why = ("order MIQP at its time limit" if limited(a) or limited(b) else
                   "order objectives within the order gap" if within_gap(a, b) else None)
        elif parts["lead"]:
            why = ("drift: an earlier order MIQP time-limited or with another objective (orders logged to 0.01 kW)"
                   if any(limited(x) or limited(y) or (x.get("solver") or {}).get("J") != (y.get("solver") or {}).get("J")
                          for x, y in zip(log["hourly"][:k], rep["hourly"][:k])) else None)
        else:
            why = None
        return dict(first=h, parts=diff, gap=round(gap, 2), explained=why is not None, why=why or "UNEXPLAINED")
    if canon(log["tree"]) != canon(rep["tree"]):
        return dict(first=None, parts=["end tree"], gap=0., explained=True, why="day-end Algorithm 1 (time-limited)")
    return dict(first=None, parts=[], gap=0., explained=True, why="same")


def trace_gaps(day, replay=True):
    """Correction 3 (the user, 2026-12-05: "Require complete 24-hour traces"): what a day's trace lacks ([] when
    complete): the hourly log at hours 0..23, the end tree and its certificates; for a replay also the delivery log at
    hours 0..23."""
    bad = []
    hrs = [e.get("hour") for e in day.get("hourly") or []]
    if hrs != list(range(24)):
        bad.append(f"hourly log at {len(hrs)} of 24 hours")
    if not day.get("tree") or day.get("certified") is None:
        bad.append("no end tree or certificates")
    if replay and [e.get("hour") for e in day.get("delivery") or []] != list(range(24)):
        bad.append(f"delivery log at {len(day.get('delivery') or [])} of 24 hours")
    return bad


def control_gaps(day):
    """Correction 3: hours where the simulator's accepted order is not the policy's logged order (to 0.01 kW), or
    exceeds the hour's offers (to 0.001 kW: the logs' rounding). Any such hour is an unexplained control mismatch."""
    out = []
    for e, x in zip(day.get("delivery") or [], day.get("hourly") or []):
        acc, pol = kw(e["accepted"]), kw(x.get("order"))
        if set(acc) != set(pol) or any(abs(acc[i]-pol[i]) > .006 for i in acc):
            out.append(f"h{e['hour']} accepted {acc} != order {pol}")
        up, dn = kw(e["offered_up"]), kw(e["offered_down"])
        over = {i: a for i, a in acc.items() if (a > up.get(i, 0.)+1e-3 if a > 0 else -a > dn.get(i, 0.)+1e-3)}
        if over:
            out.append(f"h{e['hour']} accepted above the offer {over}")
    return out


def machine(row, path):
    """"server" or "PC": a row from version 2 holds its host's name (the server's: AWS's ip-...); an older row its file's
    name (the server's control rows: f1_srv_*)."""
    h = row.get("host")
    return ("server" if h.startswith("ip-") else "PC") if h else ("server" if "srv" in Path(path).name else "PC")


def compare(out, feeder, against=None):
    """V2b: a replay row against its logged day (or against the same feeder's row in `against`, another replay),
    hour by hour (leader, questions and gaps, order), then the classification and the end (tree, MAST accuracy,
    certificates, CNY)."""
    S0 = next(r for r in (m_rows() if against is None else read_rows(against)) if r["feeder"] == feeder)["splits"]["1"]
    S1 = next(r for r in read_rows(out) if r["feeder"] == feeder)["splits"]["1"]
    log, rep = S0["days"][-1], S1["days"][-1]
    sw = {k for k in set(S0["switches"]) | set(S1["switches"]) if k != "code"
          and S0["switches"].get(k) != S1["switches"].get(k)}
    print(f"switches (Algorithm 1 and the day's settings) differ in: {sorted(sw) or 'none'}; code "
          f"{S0['switches'].get('code')} / {S1['switches'].get('code')}")
    for a, b in zip(log["hourly"], rep["hourly"]):
        parts, gap = same_hour(a, b)
        print(f"h{a['hour']:2d} {'same' if all(parts.values()) else 'DIFFERS in ' + ', '.join(k for k, v in parts.items() if not v)}:"
              f" lead {a['lead']} / {b['lead']}; open {len(a['open'])} / {len(b['open'])} (largest gap difference "
              f"{gap:.2f}); order {a.get('order')} / {b.get('order')}; solver {a.get('solver', {}).get('status')} / "
              f"{b.get('solver', {}).get('status')}", flush=True)
    f = case(feeder)
    x, y = end_of(log, f), end_of(rep, f)
    c = classify(log, rep)
    print(f"complete: {trace_gaps(log, False) or 'yes'} / {trace_gaps(rep, 'delivery' in rep) or 'yes'}; control "
          f"mismatches inside the replay: {control_gaps(rep) or 'none'}")
    print(f"first differing hour: {c['first']} ({', '.join(c['parts']) or '-'}): {c['why']}; end tree the same: "
          f"{x['tree'] == y['tree']}; MAST accuracy {x['mast']} / {y['mast']} of {f.n}; right paths {x['paths']} / "
          f"{y['paths']}; certified {x['certified']} / {y['certified']}; cost {log['cost']:.1f} / {rep['cost']:.1f} CNY "
          f"committed")


FLAGGED = ("M2s_0_n68_s81", "M2p_1_n74_s81", "M1_0_n52_s81", "M0_0_n55_s82", "M2p_1_n74_s83")   # note (e)


# ------------------------------------------------------------------ corrections 1 and 2: the audit
def import_sum(entries):
    """An arm's import-limit totals over a day's hours (import_check's parts summed; the largest kW kept)."""
    if not entries or any("import_limit" not in e for e in entries):
        return None
    t = dict(pre=[0, 0.], caused=[0, 0, 0., 0.], worsened=[0, 0., 0.], peak=[-np.inf, -np.inf])
    for e in entries:
        x = e["import_limit"]
        t["pre"] = [t["pre"][0]+x["pre"][0], round(t["pre"][1]+x["pre"][1], 4)]
        c, w = x["caused"], x["worsened"]
        t["caused"] = [t["caused"][0]+c[0], t["caused"][1]+c[1], round(t["caused"][2]+c[2], 4), max(t["caused"][3], c[3])]
        t["worsened"] = [t["worsened"][0]+w[0], round(t["worsened"][1]+w[1], 4), max(t["worsened"][2], w[2])]
        t["peak"] = [max(a, b) for a, b in zip(t["peak"], x.get("peak") or [-np.inf, -np.inf])]
    t["peak"] = [None if x == -np.inf else x for x in t["peak"]]
    return t


def audit_job(feeder, arm, row, where):
    """Corrections 1 and 2 (the user, 2026-12-05): one feeder-day's end tree in one arm, its wrong certificates
    (wrong_cert_check.py's measure: every false cabinet line, certified as the method certifies, node_probe2.SECONDS,
    on the data the tree was made from) and the import-limit totals of the arm's world, rebuilt:
      "6+0"     the rows' head (Algorithm 1 on the 6 passive days): the passive data, the load as the gate decides
                (wrong_cert_check's Algorithm 1 rows); no orders;
      "logged"  the logged 5 + 1 day (the server's log): the passive days, then the probing day with the logged orders
                (0.01 kW) in the frozen world (StateSimulator "fixed": the same data, check V2a, with the import log);
      "fixed", "soc"  a replay row: rebuilt in the arm's own world from its accepted orders (1e-4 kW); the rebuild is
                checked against the row's delivered energy per hour (rebuild_kwh: the largest difference).
    row: the 5 + 1 row ("6+0", "logged") or the replay row; where: "log" or the replay's machine."""
    sys.path.insert(0, str(Path(__file__).resolve().parent))
    import wrong_cert_check as W
    from ptid.runs.node_probe2 import SECONDS
    from ptid.runs.node_study import join
    settings(row)
    f = row_case(row)
    start = f.hours-24
    rebuild = imp = None
    if arm == "6+0":
        x, load = row["proposed"], None
        data = Simulator(f).history()
    else:
        x = row["splits"]["1"]["days"][-1 if arm == "logged" else 0]
        old = (households.kind_of(row["splits"]["1"].get("switches")) == "flat" if arm == "logged"   # orders at
               else row.get("f1_version", 1) < 3)                      # 0.95 in the first freeze's world
        sim = StateSimulator(f, start, "fixed" if arm == "logged" else arm, P.ORDER_TAN if old else None)
        data = sim.hours(0, start)
        orders = ([(e["hour"], e.get("order")) for e in x["hourly"]] if arm == "logged" else
                  [(e["hour"], e["accepted"]) for e in x["delivery"]])
        for h, o in orders:
            u = None
            if o:
                u = np.zeros(f.n)
                for i, a in o.items():
                    u[int(i)] = a/BASE_KW
            data = join(data, sim.hours(start+h, 1, u, None if u is None else sim.tan*u))
        if arm != "logged":
            rebuild = round(max(abs(a["kwh_delivered"]-b["kwh_delivered"]) for a, b in zip(x["delivery"], sim.log)), 5)
        imp = import_sum(sim.log)
        load = x.get("load") is not None        # outcome() records the load's place only when it is modelled
    lines, false = W.false_cabinets(f, x["tree"])
    res = W.certify_all(W.model_for(data, lines, f.n, load), lines, false, f.n, SECONDS) if false else []
    return dict(feeder=feeder, arm=arm, machine=where, false=res, rebuild_kwh=rebuild, import_limit=imp,
                psi_value=row["budget"]["value"], f1_version=F1_VERSION)


def one_sided(better, worse):
    """The sign test's one-sided p (EXPERIMENTS.md's tables): P(X >= better), X ~ Bin(better + worse, 1/2)."""
    from math import comb
    n = better+worse
    return sum(comb(n, k) for k in range(better, n+1))/2**n if n else 1.


def load_replays(fixed_paths, soc_paths):
    """{arm: {feeder: {machine: (row, path)}}}; SoC rows before version 2 (no import limit on the executed net power)
    are left out and listed."""
    reps, old = {"fixed": {}, "soc": {}}, []
    for arm, paths in (("fixed", fixed_paths), ("soc", soc_paths)):
        for p in paths:
            for r in read_rows(p):
                if r.get("f1_arm") != arm:
                    continue
                if arm == "soc" and r.get("f1_version", 1) < IMPORT_VERSION:
                    old.append(f"{r['feeder']} ({p})")
                    continue
                reps[arm].setdefault(r["feeder"], {})[machine(r, p)] = (r, p)
    return reps, old


def report(fixed_paths, soc_paths, wrong_paths=()):
    """F1's outputs (PHASE_F_MODEL.md, section 7), with the user's three corrections (2026-12-05). Complete traces
    first (a feeder-day counts when its logged day and both arms, from one machine, hold complete 24-hour traces; a
    day replayed on both machines uses the server's pair, the machine of the log); the fixed-offer control against the
    log, classified; then, on the complete days only, MAST accuracy first per case and pooled for 6 + 0 (the rows'
    head), the logged 5 + 1, the fixed arm and the SoC arm; wrong certificates with each arm's audit coverage ("not
    checked" where no audit row exists); money and energy; the import limit (pre-existing, caused, worsened)."""
    logged = {r["feeder"]: r for r in m_rows()}
    reps, old = load_replays(fixed_paths, soc_paths)
    audits = {(w["feeder"], w["arm"], w.get("machine", "log")): w for p in wrong_paths for w in read_rows(p)}
    psi = {r["psi_value"] for a in reps.values() for d in a.values() for r, _ in d.values() if "psi_value" in r}
    print(f"question value (psi x m) in the replay rows: {sorted(psi) or ['20000 (rows before the field)']}")
    if old:
        print(f"left out (SoC rows before the import limit on the executed net power): {old}")

    # ---------------- correction 3: complete traces and control mismatches
    print("\n## Complete 24-hour traces")
    pick, complete = {}, []
    for n, lr in logged.items():
        lbad = trace_gaps(lr["splits"]["1"]["days"][-1], replay=False)
        why = {}
        for a in ("fixed", "soc"):
            for m, (r, _) in reps[a].get(n, {}).items():
                why[(a, m)] = trace_gaps(r["splits"]["1"]["days"][0]) + control_gaps(r["splits"]["1"]["days"][0])
        both = [m for m in ("server", "PC") if ("fixed", m) in why and ("soc", m) in why]
        ok = [m for m in both if not why[("fixed", m)] and not why[("soc", m)]]
        pick[n] = (ok or both or [None])[0]
        if ok and not lbad:
            complete.append(n)
            continue
        short = n.replace("main_edp_dev_", "")
        parts = [f"logged day: {lbad}"] if lbad else []
        for a in ("fixed", "soc"):
            have = {m: why[(a, m)] for m in ("server", "PC") if (a, m) in why}
            parts.append(f"{a}: " + ("; ".join(f"{m} {v or 'complete'}" for m, v in have.items()) if have else "not run"))
        print(f"  incomplete {short}: " + " | ".join(parts))
    print(f"  complete in both arms (one machine, logged day complete): {len(complete)} of {len(logged)} feeder-days")

    print("\n## Fixed-offer control against the logged day (classify: first differing hour and its explanation)")
    print("| case | machine | first differing hour | parts | explained by | end tree same | MAST logged / fixed |")
    print("| --- | --- | ---: | --- | --- | --- | --- |")
    tally = {"same": 0, "explained": 0, "UNEXPLAINED": 0}
    for n in logged:
        f = None
        for m, (r, _) in sorted(reps["fixed"].get(n, {}).items()):
            day, lg = r["splits"]["1"]["days"][0], logged[n]["splits"]["1"]["days"][-1]
            if trace_gaps(day) or trace_gaps(lg, False):
                continue
            f = f or case(n)
            c = classify(lg, day)
            tally["same" if c["why"] == "same" else "explained" if c["explained"] else "UNEXPLAINED"] += 1
            x, y = end_of(lg, f), end_of(day, f)
            print(f"| {n.replace('main_edp_dev_', '')} | {m} | {c['first'] if c['first'] is not None else '-'} | "
                  f"{', '.join(c['parts']) or '-'} | {c['why']} | {x['tree'] == y['tree']} | {x['mast']} / {y['mast']} |")
    print(f"  same {tally['same']}, explained {tally['explained']}, UNEXPLAINED {tally['UNEXPLAINED']}")
    for n in logged:
        for a in ("fixed", "soc"):
            d = reps[a].get(n, {})
            if "server" in d and "PC" in d:
                x, y = d["server"][0]["splits"]["1"]["days"][0], d["PC"][0]["splits"]["1"]["days"][0]
                if not trace_gaps(x) and not trace_gaps(y):
                    c = classify(x, y)
                    print(f"  machines, {n.replace('main_edp_dev_', '')} {a}: server / PC first differing hour "
                          f"{c['first']} ({', '.join(c['parts']) or '-'}): {c['why']}")

    # ---------------- accuracy, MAST first, on the complete days
    cols = ("6+0", "logged", "fixed", "soc")
    tot = {c: dict(mast=0, n=0, paths=0, cert=0, lines=0) for c in cols}
    vs6 = {c: [0, 0, 0] for c in cols[1:]}
    soc_fixed, flagged = [0, 0, 0], {}
    cover = {c: dict(audited=0, false=0, wrong=0, missing=[]) for c in cols}
    money = {a: dict(committed=0., settled=0., acc=0., deliv=0., short=0., rev=0., hours=0, off_up=0., off_down=0.,
                     shadow=0) for a in ("fixed", "soc")}
    imps = {c: dict(days=0, missing=[], t=None) for c in ("logged", "fixed", "soc")}
    print(f"\n## Accuracy on the {len(complete)} complete feeder-days (MAST accuracy first)")
    print("| case | n | MAST 6+0 | logged 5+1 | fixed | SoC | right paths 6+0 / logged / fixed / SoC | certified "
          "(of cabinet lines) logged / fixed / SoC | wrong certificates 6+0 / logged / fixed / SoC |")
    print("| --- | ---: | ---: | ---: | ---: | ---: | --- | --- | --- |")
    rows2 = []
    for n in complete:
        f, m = case(n), pick[n]
        days = {"6+0": dict(tree=logged[n]["proposed"]["tree"], certified=logged[n]["proposed"]["certified"]),
                "logged": logged[n]["splits"]["1"]["days"][-1],
                "fixed": reps["fixed"][n][m][0]["splits"]["1"]["days"][0],
                "soc": reps["soc"][n][m][0]["splits"]["1"]["days"][0]}
        res = {c: end_of(d, f) for c, d in days.items()}
        for c, x in res.items():
            t = tot[c]
            t["mast"], t["n"], t["paths"] = t["mast"]+x["mast"], t["n"]+f.n, t["paths"]+x["paths"]
            t["cert"], t["lines"] = t["cert"]+x["certified"], t["lines"]+len(days[c]["certified"])
            if c != "6+0":
                d = x["mast"]-res["6+0"]["mast"]
                vs6[c][0 if d > 0 else 1 if d < 0 else 2] += 1
        d = res["soc"]["mast"]-res["fixed"]["mast"]
        soc_fixed[0 if d > 0 else 1 if d < 0 else 2] += 1
        for k in FLAGGED:
            if k in n:
                flagged[k] = {c: res[c]["mast"] > res["6+0"]["mast"] for c in ("logged", "fixed", "soc")}
        wc = []
        for c in cols:
            w = audits.get((n, c, "log" if c in ("6+0", "logged") else m))
            if w is None:
                cover[c]["missing"].append(n.replace("main_edp_dev_", ""))
                wc.append("not checked")
                continue
            cover[c]["audited"] += 1
            cover[c]["false"] += len(w["false"])
            cover[c]["wrong"] += sum(x["decided"] for x in w["false"])
            wc.append(f"{sum(x['decided'] for x in w['false'])} of {len(w['false'])}")
        for c in ("logged", "fixed", "soc"):
            src = None if c == "logged" else import_sum(days[c]["delivery"])
            if src is None:
                w = audits.get((n, c, "log" if c == "logged" else m))
                src = w and w.get("import_limit")
            if src is None:
                imps[c]["missing"].append(n.replace("main_edp_dev_", ""))
                continue
            imps[c]["days"] += 1
            t = imps[c]["t"]
            imps[c]["t"] = src if t is None else import_sum([dict(import_limit=t), dict(import_limit=src)])
        for a in ("fixed", "soc"):
            mm, dl = money[a], days[a]["delivery"]
            mm["committed"] += days[a]["cost"]
            mm["settled"] += sum(e["settled"] for e in dl)
            mm["acc"] += sum(e["kwh_accepted"] for e in dl)
            mm["deliv"] += sum(e["kwh_delivered"] for e in dl)
            mm["short"] += sum(e["kwh_short"] for e in dl)
            mm["rev"] += sum(e["kwh_reverse"] for e in dl)
            mm["hours"] += days[a]["hours"]
            mm["off_up"] += sum(sum(e["offered_up"].values()) for e in dl)
            mm["off_down"] += sum(sum(e["offered_down"].values()) for e in dl)
            mm["shadow"] += sum(len(e.get("shadow_out") or {}) for e in dl)
        g = lambda c, k: res[c][k]
        flag = " (flagged)" if any(x in n for x in FLAGGED) else ""
        short = n.replace("main_edp_dev_", "")
        print(f"| {short}{flag} ({m}) | {f.n} | {g('6+0', 'mast')} | {g('logged', 'mast')} | {g('fixed', 'mast')} | "
              f"{g('soc', 'mast')} | {' / '.join(str(g(c, 'paths')) for c in cols)} | "
              f"{' / '.join(str(g(c, 'certified')) for c in cols[1:])} of {len(days['logged']['certified'])} | "
              f"{' / '.join(wc)} |")
        dl = {a: days[a]["delivery"] for a in ("fixed", "soc")}
        rows2.append(f"| {short} | " + " | ".join(
            f"{days[a]['cost']:.0f} ({sum(e['settled'] for e in dl[a]):.0f})" for a in dl) + " | " + " | ".join(
            f"{sum(e['kwh_accepted'] for e in dl[a]):.1f} ({sum(e['kwh_delivered'] for e in dl[a]):.1f}, "
            f"{sum(e['kwh_short'] for e in dl[a]):.1f})" for a in dl) + " | " + " / ".join(
            f"{days[a]['hours']}" for a in dl) + " |")
    print("\nPooled:")
    for c in cols:
        t = tot[c]
        if t["n"]:
            extra = "" if c == "6+0" else (f"; against 6 + 0 better / worse / equal {vs6[c][0]} / {vs6[c][1]} / "
                                           f"{vs6[c][2]} (p = {one_sided(vs6[c][0], vs6[c][1]):.1e})")
            print(f"  {c:7s} MAST accuracy {t['mast']}/{t['n']} ({100*t['mast']/t['n']:.1f}%); right paths "
                  f"{t['paths']}/{t['n']} ({100*t['paths']/t['n']:.1f}%); certified {t['cert']} of {t['lines']} "
                  f"cabinet lines{extra}")
    print(f"  SoC against fixed (MAST): better / worse / equal {soc_fixed[0]} / {soc_fixed[1]} / {soc_fixed[2]} "
          f"(p = {one_sided(soc_fixed[0], soc_fixed[1]):.2f})")
    print("  flagged improvements (end-tree MAST above 6 + 0's): " + "; ".join(
        f"{k} " + ", ".join(f"{a} {'kept' if v else 'lost'}" for a, v in flagged[k].items()) for k in flagged))

    print(f"\n## Wrong certificates and audit coverage (of the {len(complete)} complete feeder-days)")
    for c in cols:
        v = cover[c]
        print(f"  {c:7s} audited {v['audited']} of {len(complete)}: false cabinet lines {v['false']}, certified "
              f"(wrong) {v['wrong']}" + (f"; not checked: {', '.join(v['missing'])}" if v["missing"] else ""))

    print("\n## Money and energy (CNY committed (settled); kWh accepted (delivered, short); order hours fixed / SoC)")
    print("| case | CNY fixed | CNY SoC | kWh fixed | kWh SoC | order hours |")
    print("| --- | --- | --- | --- | --- | --- |")
    print("\n".join(rows2))
    for a, mm in money.items():
        print(f"  {a}: CNY committed {mm['committed']:.0f}, settled {mm['settled']:.0f}; offered {mm['off_up']:.0f} kW "
              f"up, {mm['off_down']:.0f} down (summed over hours); accepted {mm['acc']:.1f} kWh, delivered "
              f"{mm['deliv']:.1f}, short {mm['short']:.1f}, opposite {mm['rev']:.1f}; order hours {mm['hours']}; "
              f"shadow charge outside [0, E] in {mm['shadow']} meter-hours")

    print("\n## Import limit (14.5 kW at the PCC; meter-quarters, kWh above, largest kW above)")
    for c in ("logged", "fixed", "soc"):
        v, t = imps[c], imps[c]["t"]
        if t is None:
            print(f"  {c:7s} not checked on any day")
            continue
        print(f"  {c:7s} {v['days']} of {len(complete)} days: pre-existing (no-probing world) {t['pre'][0]} "
              f"meter-quarters, {t['pre'][1]:.2f} kWh; caused by an order {t['caused'][0]} at meters ordered that hour + "
              f"{t['caused'][1]} at others (earlier orders' state), {t['caused'][2]:.2f} kWh, largest "
              f"{t['caused'][3]:.2f} kW; worsened {t['worsened'][0]} meter-quarters, +{t['worsened'][1]:.2f} kWh, largest "
              f"+{t['worsened'][2]:.2f} kW; largest import {t['peak'][1]} kW (no-probing world {t['peak'][0]} kW)"
              + (f"; not checked: {', '.join(v['missing'])}" if v["missing"] else ""))


def sweep(paths, default=20000., wrong_paths=()):
    """The E14 psi sweep in the F1 world (PHASE_F_MODEL.md, section 7; the user, 2026-12-05: "compare spending,
    purchase timing and end-tree accuracy"). paths: replay rows at every question value (F1's own rows are the
    default value's). Per value and arm, on the feeder-days whose rows are complete (correction 3) at every value in
    both arms: end-tree MAST accuracy first (and against the default value, case by case), right paths, certificates;
    wrong certificates with the audit's coverage (correction 2: `wrong` rows matched by question value, feeder, arm
    and machine; "not checked" where none exists); spending (committed and settled CNY); purchase timing (order
    hours, the first and last, accepted kWh by four-hour block of the day); delivery (delivered and short kWh)."""
    rows, mach = {}, {}
    for p in paths:
        for r in read_rows(p):
            v = float(r.get("psi_value", r["budget"]["value"]))
            d = r["splits"]["1"]["days"][0]
            if r.get("f1_arm") in ("fixed", "soc") and not trace_gaps(d) and not control_gaps(d) and (
                    r["f1_arm"] == "fixed" or r.get("f1_version", 1) >= IMPORT_VERSION):
                rows.setdefault((v, r["f1_arm"]), {})[r["feeder"]] = r
                mach[(v, r["f1_arm"], r["feeder"])] = machine(r, p)
    audits = {(float(w.get("psi_value", default)), w["feeder"], w["arm"], w.get("machine", "log")): w
              for p in wrong_paths for w in read_rows(p) if w["arm"] in ("fixed", "soc")}
    values = sorted({v for v, _ in rows})
    names = sorted(set.intersection(*[set(d) for d in rows.values()])) if rows else []
    print(f"question values {values}; feeder-days complete at every value in both arms: {len(names)}")
    print("| value | arm | MAST accuracy | against the default (better / worse / equal) | right paths | certified | "
          "wrong certificates (certified of false cabinet lines; days audited) | "
          "CNY committed (settled) | kWh accepted (delivered, short) | order hours (first-last, mean) | "
          "accepted kWh by 4-hour block from 00:00 |")
    print("| ---: | --- | --- | --- | --- | --- | --- | --- | --- | --- | --- |")
    cache, rebuilt, unchecked = {}, [], []
    for v in values:
        for a in ("fixed", "soc"):
            t = dict(mast=0, n=0, paths=0, cert=0, lines=0, com=0., set=0., acc=0., dl=0., sh=0., hours=0)
            first, last, blocks, vs = [], [], np.zeros(6), [0, 0, 0]
            aud, false, wrong = 0, 0, 0
            for n in names:
                f = cache.get(n) or cache.setdefault(n, case(n))
                d = rows[(v, a)][n]["splits"]["1"]["days"][0]
                x = end_of(d, f)
                w = audits.get((v, n, a, mach[(v, a, n)]))
                if w is None:
                    unchecked.append(f"{v:.0f} {a} {n.replace('main_edp_dev_', '')}")
                else:
                    aud, false, wrong = aud+1, false+len(w["false"]), wrong+sum(z["decided"] for z in w["false"])
                    if w.get("rebuild_kwh") is not None:
                        rebuilt.append(w["rebuild_kwh"])
                t["mast"], t["n"], t["paths"] = t["mast"]+x["mast"], t["n"]+f.n, t["paths"]+x["paths"]
                t["cert"], t["lines"] = t["cert"]+x["certified"], t["lines"]+len(d["certified"])
                dd = rows[(default, a)][n]["splits"]["1"]["days"][0] if (default, a) in rows else None
                if dd is not None:
                    k = x["mast"]-end_of(dd, f)["mast"]
                    vs[0 if k > 0 else 1 if k < 0 else 2] += 1
                dl = d["delivery"]
                t["com"] += d["cost"]
                t["set"] += sum(e["settled"] for e in dl)
                t["acc"] += sum(e["kwh_accepted"] for e in dl)
                t["dl"] += sum(e["kwh_delivered"] for e in dl)
                t["sh"] += sum(e["kwh_short"] for e in dl)
                hrs = [e["hour"] for e in dl if e["accepted"]]
                t["hours"] += len(hrs)
                if hrs:
                    first.append(min(hrs))
                    last.append(max(hrs))
                for e in dl:
                    blocks[e["hour"]//4] += e["kwh_accepted"]
            m = len(names) or 1
            print(f"| {v:.0f} | {a} | {t['mast']}/{t['n']} ({100*t['mast']/max(t['n'], 1):.1f}%) | "
                  f"{vs[0]} / {vs[1]} / {vs[2]} | {t['paths']}/{t['n']} | {t['cert']} of {t['lines']} | "
                  + (f"{wrong} of {false}; {aud} of {len(names)} audited" if aud else "not checked") + " | "
                  f"{t['com']:.0f} ({t['set']:.0f}) | {t['acc']:.0f} ({t['dl']:.0f}, {t['sh']:.1f}) | {t['hours']} "
                  f"({np.mean(first) if first else float('nan'):.1f}-{np.mean(last) if last else float('nan'):.1f}) | "
                  f"{' / '.join(f'{b:.0f}' for b in blocks)} |")
    print(f"(sums over the {len(names)} days; order hours: the days' total, then the mean first and last order hour)")
    print(f"wrong certificates: not checked on {len(unchecked)} arm-days" + (f" ({', '.join(unchecked)})" if unchecked
                                                                             else "")
          + (f"; the audit's rebuild matches the rows' delivered energy within {max(rebuilt)} kWh per hour"
             if rebuilt else ""))


def cli_list(args, flag):
    if flag not in args:
        return []
    i = args.index(flag)
    v = args[i+1]
    del args[i:i+2]
    return v.split(",")


if __name__ == "__main__":
    cmd, args = sys.argv[1], sys.argv[2:]
    ROW_FILES = cli_list(args, "--rows") or None
    if cmd == "check-passive":
        check_passive()
    elif cmd == "check-data":
        check_data(args[0])
    elif cmd == "compare":
        compare(args[0], args[1], args[2] if len(args) > 2 else None)
    elif cmd == "sweep":
        wrong = cli_list(args, "--wrong")
        sweep(args, wrong_paths=wrong)
    elif cmd == "report":
        fixed, soc, wrong = cli_list(args, "--fixed"), cli_list(args, "--soc"), cli_list(args, "--wrong")
        report(fixed, soc, wrong)
    elif cmd == "wrong":
        arms = cli_list(args, "--arms") or ["6+0", "logged", "fixed", "soc"]
        out, workers, paths = Path(args[0]), int(args[1]), args[2:]
        done = {(w["feeder"], w["arm"], w.get("machine", "log")) for w in read_rows(out)}
        todo = [(r["feeder"], a, r, "log") for r in m_rows() for a in ("6+0", "logged") if a in arms]
        reps, old = load_replays([p for p in paths], [p for p in paths])
        todo += [(n, a, r, m) for a in ("fixed", "soc") if a in arms for n, d in reps[a].items()
                 for m, (r, _) in d.items() if not trace_gaps(r["splits"]["1"]["days"][0])]
        todo = [t for t in todo if (t[0], t[1], t[3]) not in done]
        print(f"{len(todo)} end trees to audit -> {out}" + (f"; left out (old SoC rows): {old}" if old else ""),
              flush=True)
        with ProcessPoolExecutor(workers) as pool:
            jobs = {pool.submit(audit_job, *t): t for t in todo}
            for j in as_completed(jobs):
                n, a, _, m = jobs[j]
                try:
                    w = j.result()
                except Exception:
                    print(f"{n} {a} {m}: FAILED\n{traceback.format_exc()}", flush=True)
                    continue
                write_row(out, w)
                print(f"{n} {a} {m}: {len(w['false'])} false cabinet lines, certified "
                      f"{sum(x['decided'] for x in w['false'])}; rebuild differs by {w['rebuild_kwh']} kWh; import "
                      f"{w['import_limit']}", flush=True)
    elif cmd == "run":
        value = cli_list(args, "--value")
        value = float(value[0]) if value else None
        out, workers, arm = args[0], int(args[1]), args[2]
        assert arm in ("fixed", "soc"), arm
        only = args[3].split(",") if len(args) > 3 and args[3] != "all" else None
        done = {r["feeder"] for r in read_rows(out)}
        rows = [r for r in m_rows() if r["feeder"] not in done and (only is None or r["feeder"] in only
                                                                     or any(x in r["feeder"] for x in only))]
        rows.sort(key=lambda r: -r["splits"]["1"].get("seconds", 0))        # longest first
        print(f"{len(rows)} days to replay, arm {arm}, question value {value or 'the rows'} -> {out}", flush=True)
        with ProcessPoolExecutor(workers) as pool:
            jobs = {pool.submit(job, r, arm, value): r["feeder"] for r in rows}
            for j in as_completed(jobs):
                try:
                    r = j.result()
                except Exception:                       # one day's failure must not lose the others' rows
                    print(f"{jobs[j]}: FAILED\n{traceback.format_exc()}", flush=True)
                    continue
                write_row(Path(out), r)
                try:                                    # the summary line must not stop the other days
                    d = r["splits"]["1"]["days"][0]
                    dl = d["delivery"]
                    print(f"{r['feeder']}: cost {d['cost']:.1f} CNY committed, settled "
                          f"{sum(e['settled'] for e in dl):.1f}; kWh accepted {sum(e['kwh_accepted'] for e in dl):.1f}, "
                          f"delivered {sum(e['kwh_delivered'] for e in dl):.1f}, short "
                          f"{sum(e['kwh_short'] for e in dl):.2f}; certified {sum(d['certified'])}; import "
                          f"{import_sum(dl)}; complete {trace_gaps(d) or 'yes'}; control {control_gaps(d) or 'ok'}; "
                          f"{r['splits']['1']['seconds']:.0f} s", flush=True)
                except Exception:
                    print(f"{r['feeder']}: row written; summary failed\n{traceback.format_exc()}", flush=True)
