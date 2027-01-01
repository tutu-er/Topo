"""The customers that sell an hour's change of their consumption: what they offer and what they deliver.

Each hour a participant offers up to four sizes each way, at k/4 of the most it can hold for the hour, with a price. The
operator takes an offer or leaves it; it never resizes one. An order is then delivered in quarter-hours on the participant's
real load and limits, and the meters see that. `settled` pays the energy delivered in the ordered direction, up to the order.

  Homes         the A cases: 40% of the homes take part, a quarter of them with a battery (3 kW, 6 kWh), the others with a
                deferrable load (2 kW, 2 kWh, a quarter of the demand, which comes back with a half-life of an hour)
  MicrogridPCC  the M and EDP-M cases: every microgrid's battery. An order is a change against what the battery would have
                done; the offers come from a forecast, the delivery from the real net power"""
from __future__ import annotations

import zlib

import numpy as np

from .. import config
from .cases import FUSE_KW
from .units import BASE_KW, QUARTER, SEED

LOAD_TAN = float(np.tan(np.arccos(config.HOME_LOAD_PF)))
RETURN_KW = 4*(1-(1-config.HOME_LOAD_RETURN)**QUARTER)      # kW per kWh deferred, quarter-hour by quarter-hour
NONE, BATTERY, LOAD = 0, 1, 2


def menu(up, down, price):
    """{meter: [(pu, CNY)]}: k/config.OFFER_SIZES of each way's most (kW), down first. price(i, kW) in CNY/kWh."""
    out = {}
    for i in np.flatnonzero((up > 0) | (down > 0)):
        offers = []
        for sign, top in ((-1., down[i]), (1., up[i])):
            for k in range(1, config.OFFER_SIZES+1):
                q = sign*top*k/config.OFFER_SIZES
                if abs(q) >= config.MIN_OFFER_KW:
                    offers.append((q/BASE_KW, abs(q)*price(i, q)))
        if offers:
            out[int(i)] = offers
    return out


class Participants:
    """What a probing day asks of them. sells: which meters can take part; tan: an order's Q per P at each meter."""
    offers = None                                       # this hour's menu

    def cost(self, u):
        """The price of the order u: every size must be one of this hour's offers. {meter: CNY}."""
        out = {}
        for i in np.flatnonzero(u):
            a, c = min(self.offers[int(i)], key=lambda o: abs(o[0]-u[i]))
            if abs(a-u[i]) > 1e-9*abs(a)+1e-15:
                raise ValueError(f"order {u[i]} at meter {i} is none of its offers")
            out[int(i)] = float(c)
        return out

    def committed(self, u):
        return float(sum(self.cost(u).values()))


def account(order_kw, change_kw, unit_price):
    """The energy and the money of an hour: change_kw, the change delivered in each quarter-hour (kW, slots x meters)."""
    sign, accepted = np.sign(order_kw), np.abs(order_kw)
    delivered = QUARTER*np.clip(sign*change_kw, 0., None).sum(axis=0)           # kWh in the ordered direction
    paid = np.minimum(delivered, accepted)
    on = [int(i) for i in np.flatnonzero(order_kw)]
    return dict(accepted={i: float(order_kw[i]) for i in on}, delivered={i: float(delivered[i]*sign[i]) for i in on},
                kwh_accepted=float(accepted.sum()), kwh_delivered=float(paid.sum()),
                kwh_short=float(np.clip(accepted-delivered, 0., None).sum()), settled=float((unit_price*paid).sum()))


# ------------------------------------------------------------------ homes
class Homes(Participants):
    def __init__(self, case, sim, first_hour):
        n = case.n
        rng = np.random.default_rng([SEED, 5, 20261206, zlib.crc32(f"{case.label}|{case.seed}".encode())])
        part = rng.random(n) < config.HOMES_TAKE_PART
        self.kind = np.where(part & (rng.random(n) < config.HOMES_WITH_BATTERY), BATTERY, np.where(part, LOAD, NONE))
        self.sells, self.tan = self.kind != NONE, np.where(self.kind == LOAD, LOAD_TAN, 0.)
        self.n, self.first = n, first_hour
        self.load_kw = sim.p*BASE_KW                                        # without orders, quarter-hours x meters
        days = first_hour//24                                               # a home's forecast: its past days' same hour
        past = self.load_kw[:96*days].reshape(days, 24, 4, n)
        self.mean, self.peak = past.mean(axis=(0, 2)), past.max(axis=2).mean(axis=0)            # hour of the day x meters
        self.moved = np.zeros(n)                                            # a load's energy beyond its plan so far, kWh
        self.charge = np.where(self.kind == BATTERY, config.HOME_BATTERY_KWH*config.HOME_BATTERY_START, 0.)

    def most(self, h):
        """The most each home can offer up and down (kW)."""
        hour, load = (self.first+h) % 24, self.kind == LOAD
        mean, room = self.mean[hour], np.clip(FUSE_KW-self.peak[hour], 0., None)
        returning = np.clip(-RETURN_KW*self.moved, 0., None)
        full = np.full(self.n, config.HOME_LOAD_KW)
        down = np.where(load, np.minimum.reduce([config.HOME_LOAD_SHARE*mean, full, self.moved+config.HOME_LOAD_KWH]), 0.)
        up = np.where(load, np.minimum.reduce([full, np.clip(room-returning, 0., None), config.HOME_LOAD_KWH-self.moved]), 0.)
        bat = self.kind == BATTERY
        down = np.where(bat, np.minimum(config.HOME_BATTERY_KW, self.charge), down)
        up = np.where(bat, np.minimum.reduce([np.full(self.n, config.HOME_BATTERY_KW), config.HOME_BATTERY_KWH-self.charge, room]), up)
        return np.clip(up, 0., None), np.clip(down, 0., None), mean

    def menu(self, h):
        """This hour's offers. A load asks more the more it defers and the further it is from its plan; a battery more the
        emptier (down) or fuller (up) it ends."""
        up, down, mean = self.most(h)
        p_up, p_down = config.PRICE_UP, config.PRICE_DOWN

        def price(i, q):
            if self.kind[i] == LOAD:
                state = 1.+abs(self.moved[i]+q)/config.HOME_LOAD_KWH
                return p_down*(1.+abs(q)/mean[i])*state if q < 0 else p_up*state
            after = self.charge[i]+q
            full = config.HOME_BATTERY_KWH
            return p_down*(1.+(full-after)/full) if q < 0 else p_up*(1.+after/full)
        self.offers = menu(up, down, price)
        return self.offers

    def deliver(self, h, u):
        """The hour with the order u (pu or None). Returns (the change the meters see in P, in Q, the hour's record)."""
        order = np.zeros(self.n) if u is None else np.asarray(u, float)*BASE_KW
        unit = np.zeros(self.n)
        for i, c in ({} if u is None else self.cost(u)).items():
            unit[i] = c/abs(order[i])
        load, bat = self.kind == LOAD, self.kind == BATTERY
        seen, change, cut, came_back = np.zeros((4, self.n)), np.zeros((4, self.n)), 0., 0.
        for k, now in enumerate(self.load_kw[4*(self.first+h):4*(self.first+h)+4]):
            back = np.where(load, -RETURN_KW*self.moved, 0.)                # what returns of the deferred energy
            back = np.where(back > 0, np.minimum(back, np.clip(FUSE_KW-now, 0., None)),
                            np.maximum(back, -config.HOME_LOAD_SHARE*now))
            low = np.where(load, -config.HOME_LOAD_SHARE*now-back, np.where(bat, -np.inf, -now))
            high = np.clip(FUSE_KW-now-back, 0., None)
            cut += float(QUARTER*np.where(order > 0, np.clip(order-high, 0., None), 0.).sum())       # by the fuse
            low = np.where(bat, np.maximum.reduce([low, np.full(self.n, -config.HOME_BATTERY_KW), -self.charge/QUARTER]), low)
            high = np.where(bat, np.minimum.reduce([high, np.full(self.n, config.HOME_BATTERY_KW),
                                                    (config.HOME_BATTERY_KWH-self.charge)/QUARTER]), high)
            low = np.where(load, np.maximum(low, (-config.HOME_LOAD_KWH-self.moved)/QUARTER-back), low)
            high = np.where(load, np.minimum(high, (config.HOME_LOAD_KWH-self.moved)/QUARTER-back), high)
            d = np.where(order > 0, np.minimum(order, np.clip(high, 0., None)),
                         np.where(order < 0, np.maximum(order, np.minimum(low, 0.)), 0.))
            self.moved = np.where(load, self.moved+QUARTER*(d+back), self.moved)
            self.charge = np.where(bat, self.charge+QUARTER*d, self.charge)
            seen[k], change[k] = d+back, d
            came_back += float(QUARTER*back.sum())
        outside = int(((self.charge < -config.LIMIT_TOL) | (self.charge > config.HOME_BATTERY_KWH+config.LIMIT_TOL)
                       | (np.abs(self.moved) > config.HOME_LOAD_KWH+config.LIMIT_TOL)).sum())
        dp = seen/BASE_KW
        return dp, self.tan*dp, dict(account(order, change, unit), kwh_cut=cut, kwh_returned=came_back, outside=outside,
                                     charge=[float(x) for x in np.where(bat, self.charge, self.moved)])


# ------------------------------------------------------------------ microgrids
class MicrogridPCC(Participants):
    tan = 0.                                            # the batteries' inverters run at unity power factor

    def __init__(self, case, sim, first_hour):
        self.mg, self.n, self.first, self.hour = case.microgrids, case.n, first_hour, 0
        passive, self.charge = self.mg.run(4*first_hour)
        if np.abs(passive/BASE_KW-sim.p[:4*first_hour]).max(initial=0.) > config.POWER_TOL:
            raise ValueError("the batteries' history is not the one the meters saw")
        self.without, self.sells = sim.p, self.mg.kw > 0                    # the net power of a day without any order, pu
        self.rating_kw = self.mg.kw/BASE_KW*BASE_KW                         # (rounded as the stored runs' ratings in pu)

    def holds(self, forecast, order):
        """Whether each battery delivers its order in full in every quarter-hour of the forecast."""
        a, b, ok = self.charge.copy(), self.charge.copy(), np.ones(self.n, bool)
        for net in forecast:
            (on, a, _), (off, b) = self.mg.ordered(net, a, b, order)
            ok &= np.abs(on-off-order) <= config.HOLD_TOL_KW
        return ok

    def most(self, h):
        """The largest change each way that the battery holds for the hour, by bisection. The forecast of the net power before
        the battery is the mean of the same quarter-hour over the earlier days."""
        t0 = 4*(self.first+h)
        forecast = [self.mg.before[[t-96*d for d in range(1, t//96+1)]].mean(axis=0) for t in range(t0, t0+4)]
        out = []
        for sign in (1., -1.):
            full = self.holds(forecast, sign*self.rating_kw)
            low, high = np.zeros(self.n), self.rating_kw.copy()
            todo = ~full & (self.rating_kw > 0)
            for _ in range(config.HOLD_BISECTIONS):
                mid = (low+high)/2
                ok = self.holds(forecast, sign*np.where(todo, mid, 0.))
                low, high = np.where(todo & ok, mid, low), np.where(todo & ~ok, mid, high)
            out.append(np.where(full, self.rating_kw, low))
        return out

    def menu(self, h):
        if h != self.hour:
            raise ValueError(f"offers for hour {h} while the batteries are at hour {self.hour}")
        up, down = self.most(h)
        self.offers = menu(up, down, lambda i, q: config.PRICE_DOWN if q < 0 else config.PRICE_UP)
        return self.offers

    def deliver(self, h, u):
        """The hour with the order u (pu or None). Returns (the change the meters see in P, in Q, the hour's record). The change
        is against the day without any order: an earlier order's effect on the charge is in it; the delivery is against the
        same hour without this order."""
        if h != self.hour:
            raise ValueError(f"hour {h} while the batteries are at hour {self.hour}")
        order = (np.zeros(self.n) if u is None else np.asarray(u, float))*BASE_KW
        rows, tol = slice(4*(self.first+h), 4*(self.first+h)+4), config.LIMIT_TOL
        a, b, net, change, outside, over = self.charge.copy(), self.charge.copy(), [], [], 0, 0
        for before in self.mg.before[rows]:
            (on, a, power), (off, b) = self.mg.ordered(before, a, b, order)
            net.append(on)
            change.append(on-off)
            outside += int(((np.abs(power) > self.mg.kw+tol) | (a < -tol) | (a > self.mg.kwh+tol)).sum())
            over += int((on > np.maximum(self.mg.import_kw, off)+tol).sum())
        self.charge, self.hour = a, h+1
        dp = np.array(net)/BASE_KW-self.without[rows]
        unit = np.where(order > 0, config.PRICE_UP, config.PRICE_DOWN)
        return dp, np.zeros_like(dp), dict(account(order, np.array(change), unit), outside=outside, over_import=over,
                                           charge=[float(x) for x in a])


def participants(case, sim, first_hour):
    """The participants of a probing day that starts at `first_hour`."""
    return (MicrogridPCC if case.has_microgrids else Homes)(case, sim, first_hour)
