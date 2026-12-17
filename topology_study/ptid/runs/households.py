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
  Rooms       the M set (microgrid PCCs): each microgrid's battery power as its room at flat prices, as before; the
              contracted import (the fuse) holds per quarter-hour at delivery (cap_import; F1's replay,
              diagnostics/battery_replay.py, runs the batteries' charge and enforces it itself).
Batteries run at unity power factor (as main_cases.Case.mg_net runs the M set's), a deferrable load and its rebound
at the device's own factor, 0.95 (assumed: the middle of the homes' 0.90-0.99, which vary by the hour with the rest
of the home's load, main_cases.Case.tan): `order_tan` gives one factor per meter, for the prediction
(probe.prediction), the simulation (Simulator.hours) and F1's replay alike.
WORLD = "flat" is the first freeze's world, for replays of earlier rows: the (n, seed) participants with 3 kW either
way, flat prices, every order at the loads' power factor, no delivery limits (bit for bit the earlier day). The
simulated feeders (node_study.Feeder: the method checks and the standalone's smoke day) have no homes' data, fuse or
label: they keep that world (`flat_only`).

Interface: rating() (up, down) in pu, each meter's largest possible offer (the questions' participants, `additions`);
menu(h) {meter: [(signed pu, CNY), ...]}, or None for the room-based order (the hour's bids, kept for committed);
offers_at(h), the same from the current state without keeping it (the day's evidence estimates at later hours); tan,
the order's Q per P (a number or one per meter); committed(u, offers), the accepted offers' CNY; deliver(h, u) -> (P
change, Q change, log): the changes
for Simulator.hours (pu, per meter or quarter-hours x meters; None: none) and the hour's delivery log ({} if none).
"""
from __future__ import annotations

import zlib

import numpy as np

from ptid.runs.node_study import BASE_KW, SEED

WORLD = "menus"            # "menus": Households (A) and Rooms (M), since 2026-12-06; "flat": the first freeze's world
SHARE = .4                 # participating share of the A homes (node_probe.SHARE until 2026-12-06)
BATTERY_SHARE = .25        # of the participants: a home battery (assumed)
BAT_KW, BAT_KWH, BAT_START = 3., 6., .5     # its power (the earlier flat room), energy (2 h) and starting charge
EXPORT_AUTH = 1.           # of the battery participants: authorised to export (as the M set's no_surplus = 0)
LOAD_KW, LOAD_KWH = 2., 2.                  # a deferrable load (a water heater's element; about a 50 l tank at 40 K)
DEFER = .25                # the share of the current demand that can be deferred (assumed; probe_cert.AGG_SHARE's 25%)
REBOUND = .5               # the share of a deferrable load's deviation that returns in an hour
SIZES = 4                  # offers per direction: k / SIZES of the largest, k = 1..SIZES
MIN_KW = .01               # smaller offers are not made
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
    """The participants of the probing day that starts at `first_hour` (its state at the day's start); kind: "flat"
    or "menus" (None: WORLD)."""
    if (WORLD if kind is None else kind) == "flat" or flat_only(f):
        return Flat(f)
    if getattr(f, "der", ""):
        return Rooms(f, sim, first_hour)
    return Households(f, sim, first_hour)


class Flat:
    """The first freeze's world: room-based orders at flat prices, every order at the loads' power factor, delivered
    as accepted."""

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
    quarter-hour (cap_import)."""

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
        """The hour quarter by quarter on the actual load b: (P change, Q change, log)."""
        rows = slice(4*(self.first+h), 4*(self.first+h)+4)
        b = self.base[rows]
        acc = np.zeros(self.f.n) if u is None else np.asarray(u, float)*BASE_KW
        load, bat = self.kind == LOAD, self.kind == BATTERY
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
            rebound_kwh += float(DT*r.sum())
        sign = np.sign(acc)
        e_acc = np.abs(acc)
        e_del = DT*np.clip(sign*d_all, 0., None).sum(axis=0)
        settled = float((unit*np.minimum(e_del, e_acc)).sum())
        ordered = np.flatnonzero(acc)
        log = dict(kwh_accepted=round(float(e_acc.sum()), 4), kwh_delivered=round(float(np.minimum(e_del, e_acc).sum()),
                   4), kwh_short=round(float(np.clip(e_acc-e_del, 0., None).sum()), 4), fuse_cut=round(cut, 4),
                   rebound_kwh=round(rebound_kwh, 4), settled=round(settled, 3),
                   delivered={int(i): round(float(e_del[i]*np.sign(acc[i])), 4) for i in ordered})
        dp = x/BASE_KW
        return dp, self.tan*dp, log
