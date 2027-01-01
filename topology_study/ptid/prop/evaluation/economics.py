"""The money and the energy of a probing day, and how near its hours came to the power cap. Committed: the price of the accepted
offers; settled: what was paid for the energy delivered."""
from __future__ import annotations

from statistics import median

from .. import config
from ..resources.units import BASE_KW


def power_kw(hour):
    """The power an hour's orders move, up and down added."""
    return sum(map(abs, hour["order"].values()))*BASE_KW


def economics(day):
    """Sums over a day's record (probing.algorithm2.probe_day)."""
    hours = [h for h in day["hours"] if h["order"]]
    return dict(hours=len(hours), customers=len({i for h in hours for i in h["order"]}), orders=sum(len(h["order"]) for h in hours),
                committed=sum(h["cost"] for h in hours), settled=sum(h["delivery"]["settled"] for h in hours),
                kwh_accepted=sum(h["delivery"]["kwh_accepted"] for h in hours),
                kwh_delivered=sum(h["delivery"]["kwh_delivered"] for h in hours),
                hours_at_cap=sum(power_kw(h) >= day["cap_kw"]-config.AT_CAP_KW for h in hours))


def spend_ratio(days, reference):
    """The median over cases of a rule's settled money by PROP's. days: {case: [settled of each repetition]}; reference: {case:
    PROP's}. A case's repetitions are averaged first; a case where PROP spent nothing has no ratio and is counted apart."""
    if set(days) != set(reference):
        raise ValueError("the two methods are not on the same cases")
    used = {c: sum(x)/len(x)/reference[c] for c, x in days.items() if reference[c] > 0.}
    return dict(median=median(used.values()) if used else None, cases=len(used), without_spending=len(days)-len(used))
