"""Money, energy, participants and the hour's power cap of a probing day: the definitions that every table uses, and the check of every stored day. Plain Python.

  committed   CNY of the orders as accepted by the operator, before delivery                     settled    CNY paid for what was delivered
  ordered     kWh of the orders                   delivered   kWh of it that the customers delivered: ordered - short
  orders      (customer, hour) pairs              participants  different customers in the day
THE CAP of an hour limits the sum of all orders, both directions together. It is the same number for PROP, RAND-H, RAND-F and EXC of a case:
  adopted     max(1, round(0.2 N)) kW for N customers. The code rounds; the recorded setting says only kw_per_customer 0.2. 0.2 N without rounding is NOT the limit that the runs had
  earlier     a quarter of the mean demand of the ordinary days (probe_cert.order_cap, AGG_SHARE)
An hour is at the cap if its orders are within 1 W of it. The orders are sums of discrete offers, so a cap can stop a rule earlier: for RAND-H, RAND-F and EXC the reason is logged (`stop`).
THE SPEND RATIO of a rule is the median over cases of: mean settled money of its repetitions / PROP's settled money of the same case. A case in which PROP spent nothing has no ratio; it is named, never dropped in silence."""

import re
from statistics import median

from .tolerances import CAP_KW, CNY, KWH

customers = lambda case: int(re.search(r"_n(\d+)_", case)[1])


def adopted_cap(n):
    """The adopted hour's cap (kW), as probe_cert.order_cap computes it for every rule."""
    return float(max(1, round(.2*n)))


def at_cap(kw, cap):
    return kw >= cap-CAP_KW


def hour_kw(h):
    return sum(map(abs, h["order"].values())) if h.get("order") else 0.


def logged_cap(hourly):
    """The one cap that a benchmark's hours log (kW), or None for a day without such a log."""
    got = {round(h["baseline"]["cap_kw"], 6) for h in hourly if h.get("baseline")}
    if len(got) > 1:
        raise ValueError(f"several caps in one day: {sorted(got)}")
    return got.pop() if got else None


def problems(day, cap=None):
    """What is wrong with a stored day: sums that do not agree, or an order above the cap."""
    H, bad = day["hourly"], []
    D = [h["delivery"] for h in H if h.get("delivery")]
    total = lambda k: sum(d.get(k) or 0. for d in D)
    near = lambda a, b, tol: abs(a-b) <= tol
    if len(H) != 24 or [h["hour"] for h in H] != list(range(24)):
        bad.append("not the 24 hours of a day")
    if not near(sum(h.get("cost") or 0. for h in H), day["cost"], 24*.05+CNY):               # code a6f837cc logs an hour's cost with one decimal
        bad.append(f"the hours' committed money is {sum(h.get('cost') or 0. for h in H)}, the day's {day['cost']}")
    if D and "settled" in D[0] and not near(total("settled"), day["settled"], 24*5e-4+CNY):
        bad.append(f"the hours' settled money is {total('settled')}, the day's {day['settled']}")
    if day["settled"] > day["cost"]+CNY:
        bad.append("more was paid than committed")
    if not near(total("kwh_accepted"), day["kwh"], KWH) or not near(total("kwh_accepted")-total("kwh_short"), day["kwh_delivered"], KWH):
        bad.append(f"energy: accepted {total('kwh_accepted')}, short {total('kwh_short')}, ordered {day['kwh']}, delivered {day['kwh_delivered']}")
    if day["hours"] != sum(bool(h.get("order")) for h in H) or day["homes"] != sum(len(h.get("order") or {}) for h in H):
        bad.append("the counts of hours or orders differ")
    if cap is not None:
        bad += [f"hour {h['hour']}: {hour_kw(h):.4f} kW, above the cap of {cap} kW" for h in H if hour_kw(h) > cap+CAP_KW]
    return bad


def participants(day):
    return len({i for h in day["hourly"] for i in h.get("order") or {}})


def spend(X, ref):
    """X, ref: {case: [settled money of every repetition]}. The same cases in both, else an error. Returns dict(median, cases, least, zero=[the cases in which ref spent nothing])."""
    if set(X) != set(ref):
        raise ValueError(f"other cases: {sorted(set(X) ^ set(ref))[:5]}")
    mean = lambda v: sum(v)/len(v)
    zero = sorted(c for c in ref if mean(ref[c]) <= CNY)
    r = {c: mean(X[c])/mean(ref[c]) for c in X if c not in zero}
    return dict(median=median(r.values()) if r else None, cases=len(r), least=min(r.values(), default=None), zero=zero)


def main(runs):
    """Every stored probing day of the archive."""
    import collections

    from . import settings
    T, bad, caps, wait = collections.OrderedDict(), [], {}, []
    for g, job, method, rep, psi, case, r, e in settings.days(runs):
        S = r["splits"]["1"]
        day, adopted = S["days"][0], settings.GROUPS[g]["settings"] == "adopted"
        k = ("adopted" if adopted else "earlier", case, S["hours"])
        cap = logged_cap(day["hourly"])
        if adopted:
            if cap not in (None, adopted_cap(customers(case))):
                bad.append(f"{g} {job} {case}: cap {cap} kW, must be {adopted_cap(customers(case))}")
            cap = adopted_cap(customers(case))
        elif cap is not None:
            if caps.setdefault(k, cap) != cap:
                bad.append(f"{g} {job} {case}: cap {cap} kW, another rule had {caps[k]}")
        wait.append((g, job, method, case, day, k, cap))
    for g, job, method, case, day, k, cap in wait:
        cap = cap if cap is not None else caps.get(k)
        bad += [f"{g} {job} {case}: {x}" for x in problems(day, cap)]
        t = T.setdefault((g, method), collections.Counter())
        kw = [hour_kw(h) for h in day["hourly"] if h.get("order")]
        t.update(days=1, settled=day["settled"], committed=day["cost"], ordered=day["kwh"], delivered=day["kwh_delivered"], orders=day["homes"], people=participants(day), hours=len(kw), zero=int(day["settled"] <= CNY),
                 known=len(kw) if cap else 0, full=sum(at_cap(x, cap) for x in kw) if cap else 0, util=sum(x/cap for x in kw) if cap else 0., stop=sum((h.get("baseline") or {}).get("stop") == "cap" for h in day["hourly"]))
        t["most"] = max(t["most"], *(len(h.get("order") or {}) for h in day["hourly"]))
    print("| group, rule | days | CNY committed | settled | kWh ordered | delivered | orders | participants a day | most in an hour | hours with orders | at the cap | mean share of the cap | hours that the cap stopped (logged) | days without spending |\n|---|"+"---:|"*13)
    for (g, m), t in T.items():
        if m != "NOORD":
            print(f"| {g}, {m} | {t['days']} | {t['committed']:.0f} | {t['settled']:.0f} | {t['ordered']:.0f} | {t['delivered']:.0f} | {t['orders']} | {t['people']/t['days']:.1f} | {t['most']} | {t['hours']} | "
                  +(f"{t['full']} | {100*t['util']/t['known']:.1f}%" if t["known"] == t["hours"] and t["hours"] else "no log | no log")+f" | {t['stop'] if m in ('RAND-H', 'RAND-F') else ''} | {t['zero']} |")
    print("ECONOMICS PASSED" if not bad else f"{len(bad)} PROBLEMS", len(wait), "days")
    print("\n".join(bad[:20]))
    return bool(bad)


if __name__ == "__main__":
    import sys
    sys.exit(main(*sys.argv[1:]))
