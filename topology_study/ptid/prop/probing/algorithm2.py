"""Algorithm 2: one day of 24 hours. Each hour: score the trees, update the leader and the questions, buy, deliver, read.

The day keeps a leader T and its questions, the rivals within reach. Another tree becomes T only when it scores lower by M.
The questions are then built anew from it. The old T is at least M behind at that moment, so it is no question yet; it is one
again ('led') when the questions are built another time and it is then within reach. kappa compares, for every question, the
gap changes that came with the ones predicted, over the hours since T last changed in which the question was open and an order
was considered. The same loop runs PROP, NOORD (nothing is bought, so nothing is predicted) and the spending rules."""
from __future__ import annotations

import numpy as np

from .. import config
from ..identification.model import model_of, score
from ..identification.sets import junction_lines, laminar, on_leaves
from ..resources.participants import participants
from ..resources.simulator import join
from ..resources.units import BASE_KW
from .orders import Hour, best_order, cap_kw
from .prediction import evidence, forecast, prediction, separation
from .questions import ask, target
from .weights import kappa, trusted, weights

PROP, NOORD = "PROP", "NOORD"


class Standing:
    """The leader T, its questions and what the hours have said about them."""

    def __init__(self, model, tree, sellers):
        self.sellers, self.led, self.asked = sellers, [], []
        self.ask(model, tree, 0)

    def ask(self, model, tree, h):
        """The questions of a new leader."""
        self.trees, self.sums, self.last = ask(model, tree, self.sellers, self.led), {}, {}
        self.asked.append(dict(hour=h, tree=[list(C) for C in self.trees["T"]], questions=[k for k in self.trees if k != "T"]))

    def update(self, model, h):
        """The scores on the readings so far, the leader and the evidence sums. Sets H and gaps."""
        H = {k: score(model, T) for k, T in self.trees.items()}
        best = min(H, key=H.get)
        if H[best] < H["T"]-config.M:
            self.led.append(self.trees["T"])
            self.ask(model, self.trees[best], h)
            H = {k: score(model, T) for k, T in self.trees.items()}
        else:
            for k, (gap, expected) in self.last.items():
                r, e = self.sums.get(k, (0., 0.))
                self.sums[k] = r+H[k]-H["T"]-gap, e+expected
        self.last, self.H = {}, H
        self.gaps = {k: H[k]-H["T"] for k in H if k != "T"}
        self.open = [k for k in self.gaps if self.gaps[k] < target(k)]
        self.kappa = {k: kappa(*self.sums[k]) if k in self.sums else 1. for k in self.open}


def buy(now, hour, rule, money, h):
    """(the order, its record) of the hour: PROP's own, or a spending rule's."""
    if rule == PROP:
        felt = {k: trusted(hour.lead, p, now.kappa[k]) for k, p in hour.rivals.items()}
        return best_order(Hour(hour.model, hour.lead, felt, hour.forecast, hour.offers, hour.cap, hour.budget,
                               gaps=hour.gaps, weights=hour.weights))
    return rule.order(hour, money, h)


def probe_day(case, sim, data, tree, first_hour, rule=PROP, eta_hours=None):
    """The 24 hours from `first_hour` on, from the start tree `tree` and the readings `data` before them. rule: PROP, NOORD or
    a baselines.spending.Spending. eta_hours: see model.Model (the readings before the first probing day).
    Returns (the readings with the day, dict(hours, leader, questions, ...): the day's record)."""
    if not laminar(tree):
        raise ValueError("the start tree's lines cross")
    model, load = model_of(data, eta_hours=eta_hours)
    if not load and any(max(C) >= model.n for C in tree):       # the start tree holds an unmetered load: keep it
        model, load = model_of(data, True, eta_hours)
    people = participants(case, sim, first_hour)
    now = Standing(model, on_leaves(tree, model.leaves), people.sells)
    junctions = len(junction_lines(now.trees["T"]))
    most, spent, log, nothing = cap_kw(case.n), 0., [], np.zeros(case.n)
    for h in range(24):
        model, _ = model_of(data, load, eta_hours)
        rebuilt = len(now.asked)
        now.update(model, h)
        open_ = now.open
        entry = dict(hour=h, rebuilt=len(now.asked) > rebuilt, gaps={k: now.gaps[k] for k in open_},
                     kappa=dict(now.kappa), order={}, cost=0.)
        budget = min(config.HOURLY_BUDGET_CNY, config.DAILY_BUDGET_CNY-spent)
        offers, u = people.menu(h), None
        money = (budget if open_ else 0.) if rule == PROP else 0. if rule == NOORD else rule.target(h, budget)
        if money > config.SPEND_TOL:
            ahead = forecast(data, model, first_hour+h, people.tan)
            pred = {k: prediction(model, now.trees[k], ahead) for k in ["T", *open_]}
            w = weights(now.H, "T", open_)
            hour = Hour(model, pred["T"], {k: pred[k] for k in open_}, ahead, offers, most/BASE_KW, budget, weights=w,
                        gaps={k: config.M-(target(k)-now.gaps[k]) for k in open_})
            u, info = buy(now, hour, rule, money, h)
            seps = {k: separation(pred["T"], pred[k], model.sigma2) for k in open_}
            passive, expected = evidence(seps, nothing), evidence(seps, nothing if u is None else u)
            now.last = {k: (now.gaps[k], expected[k]) for k in open_}
            entry.update(weight=w, passive=passive, expected=expected, buyer=info)
        if u is not None:
            entry.update(order={int(i): float(u[i]) for i in np.flatnonzero(u)}, cost=people.committed(u))
        dp, dq, entry["delivery"] = people.deliver(h, u)
        if rule not in (PROP, NOORD):
            entry["target"] = money
            rule.close(h, entry["delivery"]["settled"])
        spent += entry["cost"]
        log.append(entry)
        data = join(data, sim.hours(first_hour+h, 1, dp, dq))
    model, _ = model_of(data, load, eta_hours)
    H = {k: score(model, T) for k, T in now.trees.items()}
    best = min(H, key=H.get)
    lead = best if H[best] < H["T"]-config.M else "T"
    return data, dict(hours=log, leader=[list(C) for C in now.trees[lead]], leader_name=lead, asked=now.asked,
                      end_gaps={k: H[k]-H[lead] for k in H if k != lead}, start_junctions=junctions, cap_kw=most,
                      rule=rule if isinstance(rule, str) else rule.record())
