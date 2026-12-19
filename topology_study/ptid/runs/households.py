"""The participants of a probing day: who takes part, what each offers every hour, and what each delivers
(experiments/node_miqp/FLEX_MODEL.md, written before this code; 2026-12-06, the user: "Please address all six findings
before the second freeze").

Two worlds share one interface (`world`), used by probe_cert.probe_day:
  Households  the A set (homes). 40% of the homes take part, drawn from the case's own stream (its label and seed:
              independent draws differ, every method on a case sees the same homes). Each has a home battery (a
              quarter of them: 3 kW, 6 kWh, half full, idle without orders, authorised to export) or a deferrable
              load (2 kW, 2 kWh either way; a quarter of the current demand can be deferred; half the deviation
              returns each hour, as consumption the meter measures). Every hour each offers a discrete menu (four
              sizes per direction) from its own forecast (the same-hour mean of its past days) and its exact state,
              priced from the earlier flat prices with terms for the current demand and the state. Delivery uses the
              actual quarter-hour load: a deferrable load defers at most its share of the load that is there, nothing
              exceeds the main fuse, only authorised batteries export; the states carry the delivered energy into
              the later hours. Pay as delivered; the day budgets with the committed cost.
  Rooms       the M set (microgrid PCCs) of the "menus" world (2026-12-06 to 2026-12-18): each microgrid's battery
              power as its room at flat prices, every hour whatever its charge; the contracted import (the fuse) holds
              per quarter-hour at delivery (cap_import; F1's replay, diagnostics/battery_replay.py, runs the
              batteries' charge and enforces it itself). Rows of that world rebuild with it.
  Microgrids  the M set of the "battery" world (D20, the user's correction of 2026-12-18, EXPERIMENTS.md "The
              corrected M-set world"): F1's state-of-charge world (arm "soc", PHASE_F_MODEL.md), live. Each
              microgrid's battery runs mg_net's self-consumption controller quarter-hour by quarter-hour (`Batteries`),
              its charge carried from the passive history (which must equal mg_net's to 1e-12: F1's check V1, asserted
              every day); every hour it forms its own discrete menu, as a home does: each way, k / SIZES of the
              largest change it can hold in all four quarter-hours under its own forecast from its exact charge (at
              most its battery power), k = 1..SIZES, each at the flat prices, sizes below MIN_KW not made (OF,
              2026-12-19; until then the order code cut the ranges into four sizes after clipping them to the voltage
              band, the budget and the transformer, probe.feasible_blocks, so the network resized M offers); an
              order is executed on top of the counterfactual dispatch within the battery's power, its charge and the
              contracted import (F1's correction 1), and the charge it leaves drives the controller in later hours
              (the rebound the meters see). Pay as delivered at the flat prices.
Households and Microgrids form their menus before any network limit or budget: the operator (probe_order_exact.menu)
then drops an offer outside every tree's voltage band, the transformer or the hour's budget and never resizes one, for
PROP's order and for the baselines RAND-H, RAND-F and EXC alike (they choose among the same kept offers). MIN_KW, the
smallest offer a participant makes (0.01 kW), is the market's resolution: an assumption about the participants'
market, as the sizes and prices are, not a part of the identification algorithm (which reads only the offers kept).
Batteries run at unity power factor (as main_cases.Case.mg_net runs the M set's), a deferrable load and its rebound
at the device's own factor, 0.95 (assumed: the middle of the homes' 0.90-0.99, which vary by the hour with the rest
of the home's load, main_cases.Case.tan): `order_tan` gives one factor per meter, for the prediction
(probe.prediction), the simulation (Simulator.hours) and F1's replay alike.
WORLD = "flat" is the first freeze's world, for replays of earlier rows: the (n, seed) participants with 3 kW either
way, flat prices, every order at the loads' power factor, no delivery limits (bit for bit the earlier day). The
simulated feeders (node_study.Feeder: the method checks and the standalone's smoke day) have no homes' data, fuse or
label: they keep that world (`flat_only`).

Interface: rating() (up, down) in pu, each meter's largest possible offer (the questions' participants, `additions`);
menu(h) {meter: [(signed pu, CNY), ...]}, the hour's menus kept for committed (None in the legacy worlds, Rooms and
Flat: the room-based order, probe.feasible_blocks, for replays of their rows); offers_at(h), the same from the current
state without keeping it; tan, the order's Q per P (a number or one per meter); committed(u, offers), the accepted
offers' CNY; snap(u), each order replaced by the nearest current offer (a logged order is rounded); deliver(h, u) ->
(P change, Q change, log): the changes for Simulator.hours (pu, per meter or quarter-hours x meters; None: none) and
the hour's delivery log ({} if none).
"""
from __future__ import annotations

import zlib

import numpy as np

from ptid.runs.node_study import BASE_KW, SEED

WORLD = "battery"          # "battery": Households (A) and Microgrids (M), since 2026-12-18 (D20); "menus": Households
                           # and Rooms, 2026-12-06 to 2026-12-18; "flat": the first freeze's world (main_cases'
                           # probe_settings sets it per run: switches flat_world, menus_world)
SHARE = .4                 # participating share of the A homes (node_probe.SHARE until 2026-12-06)
BATTERY_SHARE = .25        # of the participants: a home battery (assumed)
BAT_KW, BAT_KWH, BAT_START = 3., 6., .5     # its power (the earlier flat room), energy (2 h) and starting charge
EXPORT_AUTH = 1.           # of the battery participants: authorised to export (as the M set's no_surplus = 0)
LOAD_KW, LOAD_KWH = 2., 2.                  # a deferrable load (a water heater's element; about a 50 l tank at 40 K)
DEFER = .25                # the share of the current demand that can be deferred (assumed; probe_cert.AGG_SHARE's 25%)
REBOUND = .5               # the share of a deferrable load's deviation that returns in an hour
SIZES = 4                  # offers per direction: k / SIZES of the largest, k = 1..SIZES
MIN_KW = .01               # the market's resolution (kW): smaller offers are not made (an assumption about the
#                            participants' market, separate from the identification algorithm; module docstring)
LOAD_TAN = float(np.tan(np.arccos(.95)))   # a deferrable device's power factor, 0.95 (main_cases.TAN_PF)
FLAT_KW, FLAT_SHARE = 3., .4               # the first freeze's participants (node_probe.FLEX_KW, SHARE)
DT = .25                   # h per quarter-hour
KQ = 4*(1-(1-REBOUND)**DT)                 # kW per kWh of deviation: half of it returns in an hour, quarter by quarter
NONE, BATTERY, LOAD = 0, 1, 2


def prices():
    """(CNY per kWh up, down): the flat prices of the probing settings (node_probe.PS), the menus' base."""
    from ptid.runs import node_probe
    return node_probe.PS.price_up, node_probe.PS.price_down


def flat_cost(u):
    """CNY of a room-based order at the flat prices (probe_cert.cost_of's arithmetic)."""
    up, down = prices()
    return float(np.sum(np.where(u > 0, up, down)*np.abs(u)))*BASE_KW


def mg_rating(f):
    """(up, down) pu of the M set (main_cases.Case.der): its microgrids, each with its battery's power (Case.mg_room)
    each way, 0 at the plain homes: node_probe.participants until 2026-12-06 and the M set's participants in every
    world since. Until the P0 review (2026-12-17) the households world's Rooms took Flat.rating, so its probing days
    asked and ordered from the flat share (40% of the meters at 3 kW) while the day's end climb used these."""
    room = f.mg_room()/BASE_KW
    return room, room.copy()


def flat_rating(f):
    """The first freeze's participants (node_probe.participants until 2026-12-06): a share of the homes from the
    (n, seed) stream with FLAT_KW each way; with main_cases.Case.single_flex_kw the single connections too; the M set
    (Case.der) its microgrids (mg_rating), as then."""
    if getattr(f, "der", ""):
        return mg_rating(f)
    rng = np.random.default_rng([20261128, 5, f.n, f.seed])
    room = np.where(rng.random(f.n) < FLAT_SHARE, FLAT_KW/BASE_KW, 0.)
    if getattr(f, "single_flex_kw", 0.):
        room[f.singles()] = np.maximum(room[f.singles()], f.single_flex_kw/BASE_KW)
    return room, room


def draw(f):
    """(kind, authorised to export) per A meter, from the case's own stream: its label (layout and draw) and seed."""
    rng = np.random.default_rng([SEED, 5, 20261206, zlib.crc32(f"{f.label}|{f.seed}".encode())])
    part = rng.random(f.n) < SHARE
    bat = part & (rng.random(f.n) < BATTERY_SHARE)
    auth = bat & (rng.random(f.n) < EXPORT_AUTH)
    return np.where(bat, BATTERY, np.where(part, LOAD, NONE)), auth


def flat_only(f):
    """Whether f runs the first freeze's world whatever WORLD says: a simulated feeder (no label, no fuse)."""
    return not hasattr(f, "label")


def rating(f):
    """(up, down) pu: each meter's largest possible offer (node_probe.participants)."""
    if WORLD == "flat" or flat_only(f):
        return flat_rating(f)
    if getattr(f, "der", ""):
        return mg_rating(f)
    if getattr(f, "single_flex_kw", 0.):
        raise NotImplementedError("single_flex_kw is a first-freeze sensitivity: run it with WORLD = 'flat'")
    kind, _ = draw(f)
    up = np.where(kind == BATTERY, BAT_KW, np.where(kind == LOAD, LOAD_KW, 0.))/BASE_KW
    return up, up.copy()


def order_tan(f):
    """The order's Q per P: one number (every meter alike) or one per meter (FLEX_MODEL.md section 5)."""
    if WORLD == "flat" or flat_only(f):
        return LOAD_TAN
    if getattr(f, "der", ""):
        return 0.
    return np.where(draw(f)[0] == LOAD, LOAD_TAN, 0.)


def kind_of(switches):
    """The world a row ran in, from its rung's `switches` (probe_cert.run_switches): rows without the field ran in
    the first freeze's ("flat")."""
    return ((switches or {}).get("world") or {}).get("kind", "flat")


def world(f, sim, first_hour, kind=None):
    """The participants of the probing day that starts at `first_hour` (its state at the day's start); kind: "flat",
    "menus" or "battery" (None: WORLD). The A set's homes are the same in "menus" and "battery"; the M set's
    microgrids are Rooms in "menus", Microgrids in "battery"."""
    kind = WORLD if kind is None else kind
    assert kind in ("flat", "menus", "battery"), f"unknown world {kind!r}"
    if kind == "flat" or flat_only(f):
        return Flat(f)
    if getattr(f, "der", ""):
        return Microgrids(f, sim, first_hour) if kind == "battery" else Rooms(f, sim, first_hour)
    return Households(f, sim, first_hour)


class Flat:
    """The first freeze's world: room-based orders at flat prices, every order at the loads' power factor, delivered
    as accepted. A legacy world (and the simulated feeders'): unchanged at OF (2026-12-19), it forms no menu."""

    def __init__(self, f):
        self.f, self.tan = f, LOAD_TAN

    def rating(self):
        return flat_rating(self.f)

    def menu(self, h):
        return None

    def offers_at(self, h):
        return None

    def committed(self, u, offers=None):
        return flat_cost(u)

    def snap(self, u):
        return u

    def deliver(self, h, u):
        return u, None if u is None else self.tan*u, {}


ROOM_TOL = 1e-9     # pu: an offer's largest block (probe.feasible_blocks: low + (high - low)) may pass the room by an ulp


class Rooms(Flat):
    """The M set: each microgrid's battery power as its room (mg_rating), flat prices, P only; an order is delivered
    within each battery's power (a meter without one delivers nothing), and the contracted import holds per
    quarter-hour (cap_import). The legacy "menus" world (2026-12-06 to 2026-12-18): unchanged at OF (2026-12-19), it
    forms no menu (the room-based order), so its rows replay as they ran; Microgrids extends its delivery."""

    def __init__(self, f, sim, first_hour, cap_import=True):
        super().__init__(f)
        self.tan = 0.
        self.sim, self.first, self.cap_import = sim, first_hour, cap_import
        from ptid.runs.main_cases import DERS
        self.limit = np.broadcast_to(np.asarray(DERS[f.der].get("import_kw", f.fuse_kw()), float), (f.n,))
        self.room = mg_rating(f)[0]
        self.hold_room = True                           # probe_cert.rebuild_day: False (a logged day as it ran)

    def rating(self):
        """The microgrids' battery power (mg_rating); before the P0 review (2026-12-17) Flat.rating's flat share."""
        return mg_rating(self.f)

    def deliver(self, h, u):
        if u is None:
            return u, None, {}
        u = np.asarray(u, float)
        over = self.hold_room and np.any(np.abs(u) > self.room+ROOM_TOL)
        held = np.clip(u, -self.room, self.room) if over else u      # a battery's power; 0 at a plain home
        room_cut = float(np.abs(u-held).sum())*BASE_KW  # kWh over the hour (0 for every order the day's menu offers)
        if not self.cap_import:
            info = dict(room_cut=round(room_cut, 4)) if over else {}
            return held, self.tan*held, info
        rows = slice(4*(self.first+h), 4*(self.first+h)+4)
        net = self.sim.p[rows]*BASE_KW                  # the PCCs' actual net power, kW
        acc = np.tile(held*BASE_KW, (4, 1))
        d = np.where(acc > 0, np.minimum(acc, np.clip(self.limit[None, :]-net, 0., None)), acc)
        cut = float(DT*(acc-d).sum())
        info = dict(fuse_cut=round(cut, 4), settled=round(self.settle(u, d), 3))
        if over:
            info["room_cut"] = round(room_cut, 4)
        return d/BASE_KW, self.tan*d/BASE_KW, info

    def settle(self, u, d):
        """Pay as delivered at the flat prices."""
        up, down = prices()
        acc = np.asarray(u, float)*BASE_KW
        e_del = DT*np.clip(np.sign(acc)[None, :]*d, 0., None).sum(axis=0)
        return float((np.where(acc > 0, up, down)*np.minimum(e_del, np.abs(acc))).sum())


HOLD_TOL = 1e-7     # kW: a change is held when it is delivered within this in every quarter-hour (F1's TOL)
BISECT = 40         # bisection steps of an hour's range (F1's): to 2^-40 of the battery's power
LIMIT_TOL = 1e-9    # kW and kWh: the tolerance of the limit-violation counters (Microgrids.deliver)
BATTERY_VERSION = 2     # Microgrids' revision, recorded in every row of the "battery" world (battery_world): 1 (D20,
                        # 2026-12-18) the hour's ranges, cut by the order code; 2 (OF, 2026-12-19) its own menu


def battery_world():
    """The "battery" world's own settings, recorded with its kind in every rung (probe_cert.run_switches; the review
    of 4538c48, F8), so a later revision of Microgrids can be told apart in the rows."""
    return dict(version=BATTERY_VERSION, hold_tol=HOLD_TOL, bisect=BISECT, limit_tol=LIMIT_TOL,
                forecast="the same quarter-hour's mean over every earlier day of the net power before the battery",
                start="the passive history's charge (one probing day per passive history)",
                offers=f"k/{SIZES} of each way's holdable range, k = 1..{SIZES}, at the flat prices, none below "
                       f"{MIN_KW} kW (the operator drops, never resizes)")


class Batteries:
    """An M case's batteries as main_cases.Case.mg_net runs them (kW, quarter-hours x meters), one step at a time.
    F1's `Batteries` (experiments/node_miqp/diagnostics/battery_replay.py, PHASE_F_MODEL.md section 2, 2026-12-05),
    ported with its arithmetic unchanged, so the passive series is mg_net's to the bit (F1's check V1); order_step
    also reports the parts the live world logs (`parts`). Ideal batteries (no conversion losses, as mg_net)."""

    def __init__(self, f, extra_hours=24):
        from ptid.runs import main_cases as mc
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

    def order_step(self, t, sa, sb, delta, pre=None, parts=None):
        """Quarter-hour t of an hour, two tracks (PHASE_F_MODEL.md, section 3, item 4): the counterfactual from charge
        sb (the controller's dispatch b0), and the executed from charge sa: the user holds its counterfactual dispatch
        and adds the order, b = b0 + delta (kW, + more consumption), limited to the battery's power and to the energy
        left from sa; then the import limit on the actual net power (F1's correction 1, the user, 2026-12-05): the
        order never makes the PCC import above the limit, or more above it than the counterfactual already is,
        net + b <= max(limit, net + b0). The battery's power and energy come first: where they cannot meet the import
        limit (a down order earlier in the hour emptied it) the import goes over (counted by Microgrids.deliver).
        Returns (executed net, sa after, counterfactual net, sb after); `parts` (a dict) receives the executed battery
        power b, the counterfactual b0 and the kW the import limit cut from the executed track (`cut`, >= 0). delta 0
        with sa = sb gives the counterfactual to the bit (b0 already meets every bound)."""
        net, b0 = self.control(t, sb, pre)
        nb, sb = self.apply(net, sb, b0)
        lo = np.maximum(-self.bat, -sa/.25)
        b = np.clip(b0+delta, lo, np.minimum(self.bat, (self.kwh-sa)/.25))
        held = b
        if self.imp is not None:
            b = np.maximum(np.minimum(b, np.maximum(self.imp-net, b0)), lo)
        na, sa = self.apply(net, sa, b)
        if parts is not None:
            parts.update(b=b, b0=b0, cut=held-b)
        return na, sa, nb, sb

    def run(self, t0, t1, soc):
        """Quarter-hours t0..t1-1 with no order: (net power, charge at the start of each quarter-hour, final charge)."""
        nets, socs = [], []
        for t in range(t0, t1):
            socs.append(soc)
            net, soc = self.step(t, soc)
            nets.append(net)
        return np.array(nets).reshape(-1, len(soc)), np.array(socs).reshape(-1, len(soc)), soc


class Microgrids(Rooms):
    """The M set in the "battery" world (D20, 2026-12-18; F1's arm "soc", PHASE_F_MODEL.md sections 2-6, live): each
    microgrid's battery carries its charge through the probing day, so what it offers and delivers depends on the
    charge the passive days and the day's earlier orders left.
      state     the charge at the day's first quarter-hour is the passive history's (the controller from half full at
                the data's start); the passive net power must equal the simulator's (mg_net's) to 1e-12, asserted;
      offers    each hour (`menu`), per microgrid and direction, the largest change it can hold in all four
                quarter-hours under its own forecast of its net power before the battery (the same quarter-hour's mean
                over the earlier days: no future information) from its exact charge, at most its battery power
                (`ranges`, by bisection, as F1); from it the microgrid's own menu (OF, 2026-12-19, as Households):
                k / SIZES of that change each way, k = 1..SIZES, each at the flat prices (CNY per kWh times the kWh
                over the hour), sizes below MIN_KW not made; homes without a battery offer nothing. The operator
                filters the menu (probe_order_exact.menu: dropped, never resized); rating() stays each battery's power
                (the questions);
      delivery  per quarter-hour, with the actual net power (`deliver`), the counterfactual track (the controller from
                the hour's starting charge, no order) and the executed track (Batteries.order_step); delivered =
                executed minus counterfactual net power; the charge after the hour is the executed track's, so the
                controller's rebound shows at the meters in later hours, also at meters with no order and in hours
                with none; P only (unity power factor);
      money     committed: the accepted offers' CNY (`committed`, each u_i one of the hour's offers; the flat cost of
                the order), probe_cert's entry "cost", which the budgets use (the delivery log held a rounded copy
                until OF's point 7, 2026-12-19); settled: pay as delivered at the flat prices (Rooms.settle: the
                delivered energy in the accepted direction, at most the accepted), logged at full precision (the
                reported expenditure and P0's plans and carry; to 0.001 CNY until OF's point 7);
      limits    each quarter-hour's battery power within [-P, P] and charge within [0, E] are asserted and counted
                (V3); the import above max(the contracted import, the counterfactual) is counted only (it can follow
                when the battery's own limits bind), for DER kinds with a contracted import (DERS' import_kw); the
                ordered meters' quarter-hours with the battery at its power or at an end of its charge are logged
                (at_limit, log only, from the hour's own arrays; since OF's point 6).
    Hours run in order from the day's first (menu(h), then deliver(h, u), h = 0, 1, ...).
    One probing day per passive history: the day starts from the passive history's charge, so a second probing day
    in a row would drop the first day's executed charge and its rebound. probe_cert.battery_days refuses it (the
    review of 4538c48, F1); multi-day M probing needs its own registration and the worlds chained across days.
    A day without an order (NOORD) is the passive simulator's day: dp is exactly 0 every hour, so its data equal the
    passive hours simulated hour by hour bit for bit (as every probing day is simulated); against one batch simulation
    of the same hours (the 6 + 0 case's sixth day) they differ by the power flow alone (physics.power_flow stops when
    the largest voltage step over its rows falls below 1e-11; measured up to 2e-12 pu in the PCC's P on the seed-81
    cases, in every world: the review's F3, test_battery_world.test_v2)."""

    def __init__(self, f, sim, first_hour):
        super().__init__(f, sim, first_hour)
        self.B = Batteries(f)
        nets, _, self.soc = self.B.run(0, 4*first_hour, self.B.kwh/2)
        diff = float(np.abs(nets/BASE_KW-sim.p[:4*first_hour]).max(initial=0.))
        assert diff <= 1e-12, f"{f.name}: the passive trajectory differs from mg_net by {diff} pu (F1's check V1)"
        self.room_kw = self.room*BASE_KW                # each battery's power (kW): the largest range (F1's room)
        self.hour = 0                                   # the day's next hour to deliver
        self.last = None                                # (hour, up kW, down kW) of the last menu
        self.offers = None                              # the last menu (committed)
        self.trace = None                               # the last hour's quarter-hour arrays (tests and audits)

    # -------------------------------------------------------------- offers
    def forecast(self, t):
        """The user's own forecast of quarter-hour t's net power before the battery: that quarter-hour's mean over
        every earlier day in the data."""
        assert t >= 96, "a forecast needs an earlier day"
        return self.B.pre[[t-96*d for d in range(1, t//96+1)]].mean(axis=0)

    def holds(self, t0, fc, delta):
        """Per meter: whether the change `delta` (kW) is delivered in all four quarter-hours from t0 from the current
        charge under the forecast `fc` (no limit binds on the executed track against the counterfactual)."""
        sa, sb, ok = self.soc.copy(), self.soc.copy(), np.ones(len(delta), bool)
        for k in range(4):
            na, sa, nb, sb = self.B.order_step(t0+k, sa, sb, delta, pre=fc[k])
            ok &= np.abs(na-nb-delta) <= HOLD_TOL
        return ok

    def ranges(self, h):
        """(up, down) in kW at hour h of the day: per meter the largest change it can hold over the hour from its
        current charge under its forecast, at most its battery power (0 without a battery)."""
        t0 = 4*(self.first+h)
        fc = [self.forecast(t0+k) for k in range(4)]
        out = []
        for sign in (1., -1.):
            full = self.holds(t0, fc, sign*self.room_kw)
            lo, hi = np.zeros_like(self.room_kw), self.room_kw.copy()
            todo = ~full & (self.room_kw > 0)
            for _ in range(BISECT):
                mid = (lo+hi)/2
                ok = self.holds(t0, fc, sign*np.where(todo, mid, 0.))
                lo, hi = np.where(todo & ok, mid, lo), np.where(todo & ~ok, mid, hi)
            out.append(np.where(full, self.room_kw, lo))
        return out

    def menu(self, h):
        """The hour's menus, kept for `committed` (and the hour's ranges, for the delivery log)."""
        assert h == self.hour, f"menu for hour {h} while the charge is at hour {self.hour}"
        up, down = self.ranges(h)
        self.last = (h, up, down)
        self.offers = self.menu_of(up, down)
        return self.offers

    def offers_at(self, h):
        """{meter: [(signed pu, CNY), ...]} at hour h of the day from the current charge (nothing kept)."""
        return self.menu_of(*self.ranges(h))

    @staticmethod
    def menu_of(up, down):
        """{meter: [(signed pu, CNY), ...]}: each microgrid's own menu from its ranges (kW): k / SIZES of each way's
        largest holdable change, k = 1..SIZES, down then up (as Households), each at the flat prices, CNY per kWh times
        its kWh over the hour; sizes below MIN_KW are not made, a meter without a range offers nothing."""
        p_up, p_down = prices()
        out = {}
        for i in np.flatnonzero((up > 0) | (down > 0)):
            opts = []
            for sign, top, price in ((-1., down[i], p_down), (1., up[i], p_up)):
                for k in range(1, SIZES+1):
                    q = sign*top*k/SIZES
                    if abs(q) >= MIN_KW:
                        opts.append((q/BASE_KW, abs(q)*price))
            if opts:
                out[int(i)] = opts
        return out

    def committed(self, u, offers=None):
        """The accepted offers' CNY (each u_i one of meter i's offers), as Households."""
        return Households.committed(self, u, offers)

    def snap(self, u):
        """u with each order replaced by the nearest of the meter's current offers, as Households (rebuild_day
        replays an M day from its delivery log's unrounded accepted kW instead)."""
        return Households.snap(self, u)

    # -------------------------------------------------------------- the hour
    def deliver(self, h, u):
        """Hour h quarter by quarter on the actual net power: (P change against the passive simulator, pu, 4 x n; Q
        change, zeros; the hour's log). u: the accepted order (pu per meter) or None (no order: the controller alone,
        from the charge earlier orders left)."""
        assert h == self.hour, f"hour {h} delivered while the charge is at hour {self.hour}"
        if self.last is None or self.last[0] != h:
            self.menu(h)                                # the hour's offers, for the log
        _, up, down = self.last
        u = np.zeros(self.f.n) if u is None else np.asarray(u, float)
        acc = u*BASE_KW                                 # accepted, kW (+: more consumption)
        t0 = 4*(self.first+h)
        rows = slice(t0, t0+4)
        soc0 = self.soc.copy()
        sa, sb, pa, nbs, bs, socs, cut = soc0.copy(), soc0.copy(), [], [], [], [], 0.
        for k in range(4):
            parts = {}
            na, sa, nb, sb = self.B.order_step(t0+k, sa, sb, acc, parts=parts)
            pa.append(na)
            nbs.append(nb)
            bs.append(parts["b"])
            socs.append(sa)
            cut += DT*float(parts["cut"].sum())
        self.soc, self.hour = sa, h+1
        pa, nbs, bs, socs = np.array(pa), np.array(nbs), np.array(bs), np.array(socs)
        self.trace = dict(hour=h, soc0=soc0, executed=pa, counterfactual=nbs, battery=bs, soc=socs)
        deliv = pa-nbs                                  # delivered: executed minus counterfactual net power (kW)
        dp = pa/BASE_KW-self.sim.p[rows]                # what the meters see against the passive simulator
        bad = [int((np.abs(bs) > self.B.bat+LIMIT_TOL).sum()),                       # battery power outside [-P, P]
               int(((socs < -LIMIT_TOL) | (socs > self.B.kwh+LIMIT_TOL)).sum()),     # charge outside [0, E]
               0 if self.B.imp is None else                                          # import over max(I, the
               int((pa > np.maximum(self.B.imp, nbs)+LIMIT_TOL).sum())]              # counterfactual): kinds with I
        assert bad[0] == 0 and bad[1] == 0, f"{self.f.name} hour {h}: a battery outside its limits {bad} (V3)"
        mg = np.flatnonzero(self.B.is_mg)
        sign = np.sign(acc)
        e_acc = np.abs(acc)*1.                          # kWh over the hour
        e_del = DT*np.clip(sign*deliv, 0., None).sum(axis=0)                 # in the accepted direction
        e_rev = DT*np.clip(-sign*deliv, 0., None).sum(axis=0)*(sign != 0)    # in the opposite direction
        ordered = np.flatnonzero(acc)
        on = (acc != 0) & self.B.is_mg                  # the ordered microgrids (at_limit; a plain home has no battery)
        off = DT*np.abs(dp).sum(axis=0)*BASE_KW         # kWh the meters differ from the passive world (the rebound)
        log = dict(
            soc={int(i): round(float(soc0[i]), 3) for i in mg},
            offered_up={int(i): round(float(up[i]), 3) for i in mg},
            offered_down={int(i): round(float(down[i]), 3) for i in mg},
            accepted={int(i): float(acc[i]) for i in ordered},       # kW unrounded: rebuild_day replays them exactly
            delivered={int(i): [round(float(x), 4) for x in deliv[:, i]] for i in ordered},
            kwh_accepted=round(float(e_acc.sum()), 4), kwh_delivered=round(float(np.minimum(e_del, e_acc).sum()), 4),
            kwh_short=round(float(np.clip(e_acc-e_del, 0., None).sum()), 4),
            kwh_over=round(float(np.clip(e_del-e_acc, 0., None).sum()), 4), kwh_reverse=round(float(e_rev.sum()), 4),
            settled=self.settle(u, deliv),
            fuse_cut=round(cut, 4), kwh_off_passive=[round(float(off[acc != 0].sum()), 4),
                                                     round(float(off[acc == 0].sum()), 4)],
            import_limit=self.import_check(pa, rows, acc), violations=bad,
            at_limit=dict(battery_power=int((on & (np.abs(bs) >= self.B.bat-LIMIT_TOL)).sum()),
                          battery_charge=int((on & ((socs <= LIMIT_TOL) | (socs >= self.B.kwh-LIMIT_TOL))).sum())))
        return dp, np.zeros_like(dp), log

    def import_check(self, p_exec, rows, acc):
        """F1's import-limit report (correction 1, the user, 2026-12-05): PCC import above the limit (the
        microgrids' contracted import, the houses' main fuse), meter by meter and quarter by quarter of the hour,
        against the no-probing world (the simulator's passive series):
          pre       [meter-quarters, kWh above the limit] where the no-probing world is already above it;
          caused    [at meters ordered this hour, at other meters (the state earlier orders left), kWh above the
                    limit, largest kW above] where the no-probing world is within the limit and the metered power is
                    not;
          worsened  [meter-quarters, kWh added, largest kW added] where both are above and the metered power is
                    higher;
          peak      [largest no-probing import, largest metered import] (kW, any meter): the headroom."""
        lim = self.limit[None, :]
        pas = self.sim.p[rows]*BASE_KW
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


class Households:
    """The A set's participants (FLEX_MODEL.md sections 2-4): menus from the homes' own forecasts and states, delivery
    on the actual load, states carried through the day."""

    def __init__(self, f, sim, first_hour):
        self.f, self.first = f, first_hour
        self.kind, self.auth = draw(f)
        self.tan = order_tan(f)
        self.fuse = np.broadcast_to(np.asarray(f.fuse_kw(), float), (f.n,))
        self.base = sim.p*BASE_KW                       # each home's actual consumption, kW per quarter-hour
        days = first_hour//24                           # the home's own forecast: the same hour of its past days
        past = self.base[:4*24*days].reshape(days, 24, 4, f.n)
        self.D, self.Dpk = past.mean(axis=(0, 2)), past.max(axis=2).mean(axis=0)     # (24, n) kW
        self.e = np.zeros(f.n)                          # deferrable load: energy beyond the baseline so far, kWh
        self.S = np.where(self.kind == BATTERY, BAT_KWH*BAT_START, 0.)               # battery charge, kWh
        self.offers = None

    def rating(self):
        kind = self.kind
        up = np.where(kind == BATTERY, BAT_KW, np.where(kind == LOAD, LOAD_KW, 0.))/BASE_KW
        return up, up.copy()

    def snap(self, u):
        """u with each order replaced by the nearest of the meter's current offers (a logged order is rounded)."""
        if u is None:
            return None
        u = np.array(u, float)
        for i in np.flatnonzero(u):
            a = min((o[0] for o in self.offers[int(i)]), key=lambda x: abs(x-u[i]))
            assert abs(a-u[i])*BASE_KW <= 1e-5, f"logged order {u[i]*BASE_KW} kW at meter {i}: no offer near it"
            u[i] = a
        return u

    def largest(self, h):
        """(down, up) kW: each participant's largest offer this hour."""
        hd = (self.first+h) % 24
        D, Dpk = self.D[hd], self.Dpk[hd]
        rebound = np.clip(-KQ*self.e, 0., None)         # the deferred energy coming back this hour (kW)
        head = np.clip(self.fuse-Dpk, 0., None)
        load, bat = self.kind == LOAD, self.kind == BATTERY
        down = np.where(load, np.minimum.reduce([DEFER*D, np.full(self.f.n, LOAD_KW), self.e+LOAD_KWH]), 0.)
        up = np.where(load, np.minimum.reduce([np.full(self.f.n, LOAD_KW), np.clip(head-rebound, 0., None),
                                               LOAD_KWH-self.e]), 0.)
        bdown = np.minimum(BAT_KW, self.S)
        bdown = np.where(self.auth, bdown, np.minimum(bdown, D))
        down = np.where(bat, bdown, down)
        up = np.where(bat, np.minimum.reduce([np.full(self.f.n, BAT_KW), BAT_KWH-self.S, head]), up)
        return np.clip(down, 0., None), np.clip(up, 0., None), D

    def price(self, i, q, D):
        """CNY per kWh for q kW over the hour at meter i (q < 0: down; FLEX_MODEL.md section 3)."""
        p_up, p_down = prices()
        if self.kind[i] == LOAD:
            after = self.e[i]+q
            state = 1.+abs(after)/LOAD_KWH
            return p_down*(1.+abs(q)/D[i])*state if q < 0 else p_up*state
        after = self.S[i]+q
        return p_down*(1.+(BAT_KWH-after)/BAT_KWH) if q < 0 else p_up*(1.+after/BAT_KWH)

    def menu(self, h):
        """The hour's bids, kept for `committed`."""
        self.offers = self.offers_at(h)
        return self.offers

    def offers_at(self, h):
        """{meter: [(signed pu, CNY), ...]} at hour h of the day from the current state (nothing kept)."""
        down, up, D = self.largest(h)
        out = {}
        for i in np.flatnonzero(self.kind != NONE):
            opts = []
            for sign, top in ((-1., down[i]), (1., up[i])):
                for k in range(1, SIZES+1):
                    q = sign*top*k/SIZES
                    if abs(q) >= MIN_KW:
                        opts.append((q/BASE_KW, abs(q)*self.price(i, q, D)))
            if opts:
                out[int(i)] = opts
        return out

    def committed(self, u, offers=None):
        """The accepted offers' CNY (each u_i one of meter i's offers)."""
        offers = self.offers if offers is None else offers
        total = 0.
        for i in np.flatnonzero(u):
            a, c = min(offers[int(i)], key=lambda o: abs(o[0]-u[i]))
            assert abs(a-u[i]) <= 1e-9*abs(a)+1e-15, f"order {u[i]} at meter {i} is not one of its offers"
            total += c
        return float(total)

    def deliver(self, h, u):
        """The hour quarter by quarter on the actual load b: (P change, Q change, log). The log: the accepted and
        delivered energy (kWh), the shortfall, the kWh the fuse cut, the rebound, the settled CNY (full precision: the
        reported expenditure, P0's plans and carry; committed is the order's, probe_cert's entry "cost"), each ordered
        meter's delivered kWh, and at_limit: the ordered participants' quarter-hours at a device limit after the
        delivery (a battery at its power or its charge's bounds, a deferrable load at its energy room; log only, from
        the hour's own arrays)."""
        rows = slice(4*(self.first+h), 4*(self.first+h)+4)
        b = self.base[rows]
        acc = np.zeros(self.f.n) if u is None else np.asarray(u, float)*BASE_KW
        load, bat = self.kind == LOAD, self.kind == BATTERY
        on = acc != 0
        at = np.zeros(3, int)                           # at_limit: battery power, battery charge, load energy
        unit = np.zeros(self.f.n)
        for i in np.flatnonzero(acc):
            unit[i] = self.committed(np.eye(self.f.n)[i]*acc[i]/BASE_KW)/abs(acc[i])
        x = np.zeros((4, self.f.n))
        d_all = np.zeros((4, self.f.n))
        cut = rebound_kwh = 0.
        for k in range(4):
            bk = b[k]
            r = np.where(load, -KQ*self.e, 0.)                                   # the rebound
            r = np.where(r > 0, np.minimum(r, np.clip(self.fuse-bk, 0., None)), np.maximum(r, -DEFER*bk))
            lo = np.where(load, -DEFER*bk-r, np.where(self.auth, -np.inf, -bk))  # the deviation's floor (no export
            hi = np.clip(self.fuse-bk-r, 0., None)                               # unless authorised) and the fuse
            lo = np.where(bat, np.maximum.reduce([lo, np.full(self.f.n, -BAT_KW), -self.S/DT]), lo)
            hi = np.where(bat, np.minimum.reduce([hi, np.full(self.f.n, BAT_KW), (BAT_KWH-self.S)/DT]), hi)
            lo = np.where(load, np.maximum(lo, (-LOAD_KWH-self.e)/DT-r), lo)     # the deferrable load's energy room
            hi = np.where(load, np.minimum(hi, (LOAD_KWH-self.e)/DT-r), hi)
            d = np.where(acc > 0, np.minimum(acc, np.clip(hi, 0., None)), np.where(acc < 0, np.maximum(acc, np.minimum(
                lo, 0.)), 0.))
            cut += float(DT*np.where(acc > 0, np.clip(acc-np.clip(self.fuse-bk-r, 0., None), 0., None), 0.).sum())
            self.e = np.where(load, self.e+DT*(d+r), self.e)
            self.S = np.where(bat, self.S+DT*d, self.S)
            x[k], d_all[k] = d+r, d
            at += [int((on & bat & (np.abs(d) >= BAT_KW-LIMIT_TOL)).sum()),
                   int((on & bat & ((self.S <= LIMIT_TOL) | (self.S >= BAT_KWH-LIMIT_TOL))).sum()),
                   int((on & load & (np.abs(self.e) >= LOAD_KWH-LIMIT_TOL)).sum())]
            rebound_kwh += float(DT*r.sum())
        sign = np.sign(acc)
        e_acc = np.abs(acc)
        e_del = DT*np.clip(sign*d_all, 0., None).sum(axis=0)
        settled = float((unit*np.minimum(e_del, e_acc)).sum())
        ordered = np.flatnonzero(acc)
        log = dict(kwh_accepted=round(float(e_acc.sum()), 4), kwh_delivered=round(float(np.minimum(e_del, e_acc).sum()),
                   4), kwh_short=round(float(np.clip(e_acc-e_del, 0., None).sum()), 4), fuse_cut=round(cut, 4),
                   rebound_kwh=round(rebound_kwh, 4), settled=settled,
                   delivered={int(i): round(float(e_del[i]*np.sign(acc[i])), 4) for i in ordered},
                   at_limit=dict(battery_power=int(at[0]), battery_charge=int(at[1]), load_energy=int(at[2])))
        dp = x/BASE_KW
        return dp, self.tan*dp, log
