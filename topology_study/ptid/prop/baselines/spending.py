"""The three rules that spend PROP's money without PROP's questions: RAND-H, RAND-F and EXC.

They buy on the same day, from the same offers, under the same cap, band and transformer as PROP, and each hour spends what
PROP's own day settled in an hour of its plan. What an hour leaves unspent is carried to the next hour of the plan.
  RAND-H   random offers, in PROP's hours
  RAND-F   random offers, in as many hours drawn from the day, PROP's amounts in random order
  EXC      the most power the money buys (then the most money), in PROP's hours: excitation without a question
NOORD, PROP's day without any order, needs no rule: probing.algorithm2.probe_day buys nothing."""
from __future__ import annotations

import time
import zlib

import gurobipy as gp
import numpy as np

from .. import config
from ..identification.model import env
from ..probing.orders import menu
from ..probing.prediction import stacked, within_limits
from ..resources.units import BASE_KW

SPENDING = ("RAND-H", "RAND-F", "EXC")
STREAM = 20261218               # the random rules' streams: (STREAM, kind, repetition, case, hour)
FILL = {"RAND-H": 1, "RAND-F": 2}
HOURS_OF_DAY = 3                # kind 3, slot 24: RAND-F's hours
STATUS = {2: "optimal", 3: "infeasible", 9: "time limit", 11: "interrupted"}


def stream(case_name, repetition, kind, slot):
    return np.random.default_rng([STREAM, kind, int(repetition), zlib.crc32(case_name.encode()), int(slot)])


def spent_by(day):
    """{hour: CNY settled} over the order hours of a PROP day's record: the money the rules may spend."""
    return {int(h["hour"]): float(h["delivery"]["settled"]) for h in day["hours"] if h["order"]}


class Spending:
    """One rule on one case. plan: spent_by of PROP's day on the same case; repetition: of a random rule."""

    def __init__(self, rule, plan, case_name, repetition=1):
        if rule not in SPENDING:
            raise ValueError(f"no such rule: {rule}")
        self.name, self.case_name, self.repetition, self.carry = rule, case_name, int(repetition), 0.
        if rule == "RAND-F" and plan:
            rng = stream(case_name, repetition, HOURS_OF_DAY, 24)
            hours = sorted(int(h) for h in rng.choice(24, size=len(plan), replace=False))
            amounts = [plan[h] for h in sorted(plan)]
            plan = {h: amounts[j] for h, j in zip(hours, rng.permutation(len(amounts)).tolist())}
        self.plan = dict(plan)

    def target(self, h, budget):
        """The CNY this hour may spend; 0 outside the plan's hours."""
        return min(budget, self.plan[h]+self.carry) if h in self.plan else 0.

    def order(self, hour, target, h):
        """(the order in pu per meter or None, its record)."""
        if self.name == "EXC":
            return most_power(hour, target)
        return random_fill(hour, target, stream(self.case_name, self.repetition, FILL[self.name], h))

    def close(self, h, settled):
        """Carry what the hour left."""
        if h in self.plan:
            self.carry = max(0., self.plan[h]+self.carry-settled)

    def record(self):
        return dict(rule=self.name, repetition=self.repetition, plan={str(h): c for h, c in sorted(self.plan.items())},
                    unspent=self.carry)


def allowed(hour, u):
    return float(np.abs(u).sum()) <= hour.cap+config.POWER_TOL and within_limits(hour.views, u, hour.forecast,
                                                                                 hour.model.sigma2)


def stopped_by(hour, groups, u, spent, target):
    """Why nothing more could be bought: no offer, target (the money), cap, transformer, band, or open. The limits are tried
    in this order on the customers that have not sold; the money and the cap that were left are recorded with it."""
    power = float(np.abs(u).sum())
    left = dict(left_cny=target-spent, left_kw=(hour.cap-power)*BASE_KW)
    rest = [(i, a, c) for i in sorted(groups) if u[i] == 0. for a, c in groups[i][1:]]
    if not rest:
        return dict(stop="no offer", **left)
    meters = np.arange(len(u))
    for cause, fits in (("target", lambda i, a, c: spent+c <= target+config.COST_TOL),
                        ("cap", lambda i, a, c: power+abs(a) <= hour.cap+config.POWER_TOL),
                        ("transformer", lambda i, a, c: hour.forecast["pcc"]+u.sum()+a <= config.TRANSFORMER_PU),
                        ("band", lambda i, a, c: allowed(hour, np.where(meters == i, a, u)))):
        rest = [o for o in rest if fits(*o)]
        if not rest:
            return dict(stop=cause, **left)
        if cause == "target":
            left["min_kw"] = min(abs(a) for _, a, _ in rest)*BASE_KW
    return dict(stop="open", **left)


def random_fill(hour, target, rng):
    """Random offers until nothing more fits. Fill: draw a customer, then a direction, among those with an offer that fits, and
    take the customer's largest one. Repair: draw a customer that sold and has a dearer offer that fits, and take the dearest;
    then fill again. So the money left does not depend on the order of the draws alone."""
    groups = menu(hour)
    low, high, y, dy = stacked(hour.views, hour.forecast, hour.model.sigma2)
    u, v, spent, power = np.zeros(hour.model.n), y.copy(), 0., 0.
    paid, refused, draws, repairs = {}, set(), 0, 0

    def fits(i, a, c):
        """Offer (a, c) at customer i in place of what it has sold (0 for none)."""
        if ((i, a) in refused or spent-paid.get(i, 0.)+c > target+config.COST_TOL
                or power-abs(u[i])+abs(a) > hour.cap+config.POWER_TOL
                or hour.forecast["pcc"]+u.sum()-u[i]+a > config.TRANSFORMER_PU):
            return False
        w = v+dy[:, i]*(a-u[i])
        return np.all((w >= low) & (w <= high))

    def take(i, a, c):
        """Buy it, unless the full test refuses what the incremental one let through (a rounding edge)."""
        nonlocal u, v, spent, power
        w = u.copy()
        w[i] = a
        if not allowed(hour, w):
            refused.add((i, a))
            return False
        spent, power = spent-paid.get(i, 0.)+c, power-abs(u[i])+abs(a)
        u, paid[i], v = w, c, y+dy@w
        return True

    while True:
        while True:
            can = {}
            for i in sorted(groups):
                for a, c in groups[i][1:] if u[i] == 0. else ():
                    if fits(i, a, c):
                        can.setdefault(i, {}).setdefault(1 if a > 0 else -1, []).append((a, c))
            if not can:
                break
            i = sorted(can)[int(rng.integers(len(can)))]
            ways = sorted(can[i])
            draws += take(i, *max(can[i][ways[int(rng.integers(len(ways)))]], key=lambda o: (abs(o[0]), o[1])))
        moved = False
        while True:
            dearer = {i: [(a, c) for a, c in groups[i][1:] if c > paid[i] and fits(i, a, c)] for i in sorted(paid)}
            dearer = {i: o for i, o in dearer.items() if o}
            if not dearer:
                break
            i = sorted(dearer)[int(rng.integers(len(dearer)))]
            done = take(i, *max(dearer[i], key=lambda o: (o[1], abs(o[0]))))
            repairs, moved = repairs+done, moved or done
        if not moved:
            break
    return (u if np.any(u) else None), dict(draws=draws, repairs=repairs, refused=len(refused),
                                            **stopped_by(hour, groups, u, spent, target))


def most_power(hour, target):
    """EXC: a MILP for the most power within the money, then one for the most money at that power. An answer that only the
    solver's tolerance allows is cut off and the MILP solved again."""
    t0 = time.perf_counter()
    groups, zero = menu(hour), np.zeros(hour.model.n)
    offers = [(i, a, c) for i in sorted(groups) for a, c in groups[i][1:] if c <= target+config.COST_TOL]
    info = dict(offers=len(offers), status=[], value=[], bound=[], cuts=[])
    if not offers:
        return None, dict(info, **stopped_by(hour, groups, zero, 0., target))
    n, N = hour.model.n, len(offers)
    P = np.zeros((n, N))
    for k, (i, a, _) in enumerate(offers):
        P[i, k] = a
    cost, size = np.array([c for *_, c in offers]), np.abs(P).sum(0)
    low, high, y, dy = stacked(hour.views, hour.forecast, hour.model.sigma2)
    D = dy@P
    big = np.abs(D).sum(1)+np.abs(y)+abs(low)+abs(high)+1.
    exact = lambda chosen: float(cost@chosen) <= target+config.COST_TOL and allowed(hour, P@chosen)
    with gp.Model(env=env()) as m:
        m.Params.OutputFlag, m.Params.Threads, m.Params.MIPGap = 0, 1, 0.
        m.Params.FeasibilityTol = m.Params.IntFeasTol = config.EXC_SOLVER_TOL
        x = m.addMVar(N, vtype=gp.GRB.BINARY)
        buy = m.addMVar(1, vtype=gp.GRB.BINARY)
        for i in sorted(groups):
            ks = [k for k, o in enumerate(offers) if o[0] == i]
            if ks:
                m.addConstr(x[ks].sum() <= 1)
        m.addConstr(x.sum() <= N*buy[0])
        m.addConstr(cost@x <= target)
        m.addConstr(size@x <= hour.cap+config.POWER_TOL)
        m.addConstr(P.sum(0)@x <= config.TRANSFORMER_PU-hour.forecast["pcc"])
        m.addConstr(D@x-big[:, None]@buy >= low-y-big)
        m.addConstr(D@x+big[:, None]@buy <= high-y+big)

        def solve(objective, gap, start, scale):
            """The best exactly allowed answer (None when there is none), logged."""
            m.setObjective(objective@x, gp.GRB.MAXIMIZE)
            m.Params.MIPGapAbs = gap
            began, cuts, spare = time.perf_counter(), 0, None
            while True:
                m.Params.TimeLimit = max(1., config.ORDER_SECONDS-(time.perf_counter()-began))
                if start is not None:
                    x.Start, buy.Start = start.astype(float), np.ones(1)
                m.optimize()
                status, bound = STATUS.get(m.Status, str(m.Status)), float(m.ObjBound) if m.SolCount else None
                chosen = x.X > .5 if m.SolCount else spare
                if not m.SolCount or exact(chosen):
                    break
                for k in range(1, m.SolCount):                  # the best allowed one of its other answers, in reserve
                    m.Params.SolutionNumber = k
                    other = np.asarray(x.Xn) > .5
                    if exact(other) and (spare is None or objective@other > objective@spare):
                        spare = other
                if cuts >= config.EXC_CUTS:
                    chosen, status = spare, "cut limit"
                    break
                cuts += 1
                m.addConstr(x[np.flatnonzero(chosen)].sum()-x[np.flatnonzero(~chosen)].sum() <= int(chosen.sum())-1)
            for key, value in dict(status=status, cuts=cuts, bound=None if bound is None else bound*scale,
                                   value=0. if chosen is None else float(objective@chosen)*scale).items():
                info[key].append(value)
            return chosen

        tol = config.EXC_POWER_TOL_KW/BASE_KW
        first = solve(size, tol, None, BASE_KW)
        if first is None or not first.any():
            return None, dict(info, **stopped_by(hour, groups, zero, 0., target))
        most = float(size@first)
        m.addConstr(size@x >= most-tol+config.EXC_SOLVER_TOL)
        chosen = solve(cost, config.EXC_COST_TOL_CNY, first, 1.)
        if chosen is None or float(size@chosen) < most-tol or float(cost@chosen) < float(cost@first):
            chosen = first
    u = P@chosen
    return u, dict(info, seconds=time.perf_counter()-t0, **stopped_by(hour, groups, u, float(cost@chosen), target))
