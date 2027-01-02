"""Are the spending rules' days really matched to PROP's? Recomputed from the logs alone (EXPERIMENTS.md, "Probing effectiveness and spending", checks added 2027-01-02).

    python -B matched.py RUNS OUTDIR GROUP [GROUP ...] [--rec REC.json ...]        GROUP: BMK81, EFMa81, EFDb8286, ...; RUNS holds PIPE/<group>/jobs/<job>/

Plain Python: nothing of ptid and (but for the list of registered values) none of the tools that checked the days on the server is used, so a fault there cannot hide here. Microgrid cases only (flat prices). For every RAND-H and EXC day, against the PROP day it was planned from:

  pairing       the PROP day of the same case, the same ordinary days and the same value V = m psi, exactly; V is in the job's name and in the row, and both must agree with the register (../validation/values.py). The day's 24 targets must
                be this PROP day's hours and no other PROP day's of the case (two values can buy the same day, order by order: then it does not matter)
  start         the same start tree, line by line, with the same record of its search, and the same eta; and PROP's days of the case at all values have this one start (4 + 1: EFDb uses the start that EFDa made)
  world         the same digest of what no order can change (readings of the ordinary days, every noise draw and gain, demand, source voltage, PV, the batteries at the day's start), for every day of the case: PROP, rules, NOORD,
                every value. From the logs alone: the offers of hour 0, made before any order
  money         committed = 1.2 CNY a kWh up + 4 down on the accepted orders, settled = the same prices on the energy delivered in the order's direction, quarter-hour by quarter-hour and at most the order; hour by hour, and the day's sums
  targets       target(h) = PROP's settled money of hour h + the carry; carry = target less what this hour settled; nothing bought in other hours; committed never above the target; the last carry is what the day left unspent, and
                settled + unspent = PROP's settled money
  cap           max(1, round(0.2 N)) kW, the same for both
  cases         the eight registered microgrid cases of each seed (4 layouts, 2 draws), no more and no fewer: with a case missing in PROP's days and in the rules' the check would otherwise not notice
  repetitions   RAND-H 1 to 5 and EXC 1 for every case, and no two repetitions with the same orders (but where nothing could be bought)
  --rec         the records that the tables are made from hold these sums

So an hour of a rule can settle more than PROP did in it, but the rule's money from the start of the day to any hour is never above PROP's; what is left after PROP's last hour is not spent.

A day that differs stops the check. How close the money came is reported, not judged. Two ratios: that OF A DAY, one rule day's settled money over PROP's (RAND-H has five of them in a case), and that OF A CASE, the mean settled money of the
repetitions over PROP's. The registered criterion, a median of at least 0.95 (`MATCH`), is on the days."""
import csv
import json
import re
import sys
from collections import defaultdict
from pathlib import Path
from statistics import mean, median

sys.path.insert(0, str(Path(__file__).resolve().parents[1]))
from validation.values import VALUES, point, text  # noqa: E402

UP, DOWN, MATCH = 1.2, 4., .95                                                    # CNY a kWh of more and of less consumption; the registered criterion
REPS = {"RAND-H": {1, 2, 3, 4, 5}, "EXC": {1}}
M_LAYOUTS = ("M0", "M1", "M2s", "M2p")
PLAN = {**{f"BMK{p}": (5, 20000., f"CLN{p}", "new") for p in ("81", "8286")}, **{f"EFMa{p}": (5, 5000., f"PSN{p}", "psi5000") for p in ("81", "8286")},            # group: (ordinary days, V, the group and the prefix of its PROP days)
        **{f"EFMb{p}": (5, 1250., f"EFV{p}", "PROP_psi1250") for p in ("81", "8286")}, **{f"EFMc{p}": (5, 312.5, f"EFV{p}", "PROP_psi312") for p in ("81", "8286")}, **{f"EFDa{p}": (4, 20000., f"EFDa{p}", "PROP_psi20000") for p in ("81", "8286")},
        **{f"EFDb{p}": (4, 5000., f"EFDb{p}", "PROP_psi5000") for p in ("81", "8286")}}
CNY, KW = 1e-9, 5e-7+1e-9                                                         # equal money; an order is logged to 1e-6 kW
cases = lambda group: {f"{x}_{k}_s{s}" for s in ((81,) if group.endswith("81") else range(82, 87)) for x in M_LAYOUTS for k in (0, 1)}                   # the registered cases of a group
short = lambda case: "_".join(case.split("_")[i] for i in (3, 4, 6))


class Unmatched(Exception):
    pass


def need(ok, say):
    if not ok:
        raise Unmatched(say)


def row(path):
    rows = [json.loads(t) for t in open(path, encoding="utf-8") if t.strip()]
    need(len(rows) == 1, f"{path}: {len(rows)} rows")
    return rows[0]


def job_of(name):
    """(method, repetition, V or None, short case) of a job's name. A value that is not in the register, or a rule's day of this study without one, is refused."""
    m = re.fullmatch(r"(?:(PROP|NOORD|RAND-H|RAND-F|EXC)(\d?)_)?(?:(new|noord|psi\d+)_)?(\w+?_\d_s\d+)", name)
    need(m, f"{name}: no job of this study")
    tag = m[3]
    need(tag in (None, "new", "noord") or tag in VALUES, f"{name}: the value {tag} is not registered")
    return m[1] or ("NOORD" if tag == "noord" else "PROP"), int(m[2] or 0), 20000. if tag == "new" else VALUES.get(tag), m[4]


def money(kw):
    """CNY of an hour's energies (kWh, > 0: more consumption)."""
    return sum(UP*x if x > 0 else -DOWN*x for x in kw)


def spent(r):
    """The 24 hours of a day, recomputed: [dict(order, committed, settled, accepted, delivered)], each against what the log says."""
    S, out = r["splits"]["1"], []
    d = S["days"][0]
    need([h["hour"] for h in d["hourly"]] == list(range(24)), "not the hours 0 to 23")
    for h in d["hourly"]:
        o, D, at = h.get("order") or {}, h["delivery"], f"hour {h['hour']}"
        acc = {i: float(x) for i, x in (D.get("accepted") or {}).items()}
        got = {i: sum(max(0., x if acc.get(i, 0) > 0 else -x) for x in q)/4 for i, q in (D.get("delivered") or {}).items()}     # kWh of the four quarter-hours in the order's direction (what went the other way is not deducted)
        need(set(o) == set(acc) and all(abs(o[i]-acc[i]) <= KW for i in o), f"{at}: accepted is not the order")
        need(set(got) <= set(acc), f"{at}: a delivery without an order")
        paid = {i: min(got[i], abs(acc[i]))*(1 if acc[i] > 0 else -1) for i in got}              # paid as delivered, at most the order
        com, sett = money(acc.values()), money(paid.values())
        near = DOWN*5e-5*len(acc)+CNY                                                            # the delivered kW are logged to 4 decimals
        need(abs(com-h["cost"]) <= CNY*max(1, com), f"{at}: committed {com}, logged {h['cost']}")
        need(abs(sett-D["settled"]) <= near, f"{at}: settled {sett}, logged {D['settled']}")
        need(D["settled"] <= com+CNY, f"{at}: more settled than committed")
        out.append(dict(order=o, committed=com, settled=D["settled"], accepted=sum(map(abs, acc.values())), delivered=sum(map(abs, paid.values()))))
    for k, v in (("cost", "committed"), ("settled", "settled")):
        need(abs(sum(h[v] for h in out)-d[k]) <= 1e-6, f"the day's {v} is {d[k]}, its hours' {sum(h[v] for h in out)}")
    return out


def lines(tree):
    return sorted(tuple(sorted(L)) for L in tree)


def pair(r, p, rule, rep, V, X, others=()):
    """One rule's day r against the PROP day p it was planned from. others: [(targets, orders)] of the case's PROP days at other values. Returns the day's numbers."""
    R, P = r["splits"]["1"], p["splits"]["1"]
    b, case = R.get("baseline") or {}, r["feeder"]
    need(case == p["feeder"], f"the plan is {p['feeder']}'s")
    need(r["budget"] == p["budget"] == dict(homes=None, cap_hour=None, cap_day=None, value=V), f"budgets {r['budget']} and {p['budget']}, V must be {V}")
    need(R["hours"] == P["hours"] == 24*(X+1) and R["start"]["hours"] == P["start"]["hours"] == 24*X, "other days")
    need((b.get("rule"), b.get("rep"), b.get("basis")) == (rule, rep, "settled") and "baseline" not in P and not p.get("noord"), f"{b.get('rule')} {b.get('rep')} planned on a {P.get('baseline')} day")
    need(R["switches"]["code"] == P["switches"]["code"], "another code")
    # the start, and the penalty that both days use
    need(lines(R["start"]["tree"]) == lines(P["start"]["tree"]), "another start tree")
    need(R["start"] == P["start"], f"another start: {[k for k in R['start'] if R['start'][k] != P['start'].get(k)]}")
    need(R["penalty"] == P["penalty"] and R["penalty"]["eta_hours"] == 24*X, f"penalties {R['penalty']} and {P['penalty']}")
    a, z = (q["days"][0]["hourly"][0]["delivery"] for q in (R, P))
    need(a["offered_up"] == z["offered_up"] and a["offered_down"] == z["offered_down"] and a["offered_up"], "other offers in hour 0, before any order")
    # money, targets and carry
    mine, own, log = spent(r), spent(p), R["days"][0]["hourly"]
    want = {h: x["settled"] for h, x in enumerate(own) if x["order"]}
    plan = {int(h): x for h, x in b["plan"].items()}
    need(plan == want, "the targets are not this PROP day's settled money, hour by hour")
    need(all(t != plan or o == [x["order"] for x in own] for t, o in others), "the targets fit another PROP day of the case too, which bought other things")
    carry, n = 0., int(re.search(r"_n(\d+)_", case)[1])
    cap = float(max(1, round(.2*n)))
    for h, (x, e) in enumerate(zip(mine, log)):
        q = e.get("baseline")
        need((q is not None) == (h in plan), f"hour {h}: a target outside PROP's hours, or none in one")
        if q is None:
            need(not x["order"], f"hour {h}: bought outside PROP's hours")
            continue
        target = plan[h]+carry
        need(abs(q["carry_in"]-carry) <= 1e-6 and abs(q["target"]-target) <= 1e-6 and q["plan"] == plan[h], f"hour {h}: target {q['target']}, must be {target}")
        need(x["committed"] <= target+1e-6, f"hour {h}: {x['committed']} CNY committed, over the target {target}")
        need(abs(q["cap_kw"]-cap) <= 1e-9, f"hour {h}: cap {q['cap_kw']} kW, must be {cap}")
        carry = max(0., target-x["settled"])
        need(abs(q["carry_out"]-carry) <= 1e-6 and abs(q["settled"]-x["settled"]) <= CNY, f"hour {h}: carry {q['carry_out']}, must be {carry}")
    for who, H in (("the rule", mine), ("PROP", own)):
        need(max(h["accepted"] for h in H) <= cap+1e-3, f"{who} is over the cap of {cap} kW")
    run = [sum(h["settled"] for h in H[:k+1]) for H in (mine, own) for k in range(24)]
    need(all(a <= b+1e-6 for a, b in zip(run[:24], run[24:])), "the rule's money from the start of the day is above PROP's")
    above = sum(h["settled"] > want.get(k, 0.)+.01 for k, h in enumerate(mine))                     # hours that settled more than PROP in the same hour, out of the carry
    ends = [(s, (hi-lo) if hi is not None else None) for h in log if h.get("baseline") and rule == "EXC" for s, lo, hi in zip(*(h["baseline"].get(k) or () for k in ("status", "obj", "bound")))]      # EXC solves two problems an hour: power, then money
    S, T = sum(h["settled"] for h in mine), sum(want.values())
    need(abs(R["days"][0]["targets"]["baseline"]["unspent"]-carry) <= 1e-6 and abs(S+carry-T) <= 1e-6, f"settled {S} and unspent {carry} are not PROP's {T}")
    return dict(settled=S, prop=T, unspent=carry, ratio=S/T if T > 1e-6 else None, kwh=sum(h["delivered"] for h in mine), prop_kwh=sum(h["delivered"] for h in own), committed=sum(h["committed"] for h in mine),
                above=above, problems=len(ends), stopped=sum(s != "optimal" for s, _ in ends), unknown=sum(s != "optimal" and g is None for s, g in ends),
                hours=sum(bool(h["order"]) for h in mine), prop_hours=len(want), orders=sum(len(h["order"]) for h in mine), cap=mean([h["accepted"]/cap for h in mine if h["order"]] or [0.]),
                prop_cap=mean([h["accepted"]/cap for h in own if h["order"]] or [0.]), by_hour=[h["order"] for h in mine])


def check(runs, groups, rec=()):
    """[(group, V, X, rule, repetition, case, numbers)] of every rule day of the groups, or Unmatched."""
    J, out, world = Path(runs)/"PIPE", [], defaultdict(dict)
    R = {(r["case"], r["method"], r["point"], r.get("rep", 1)): r for f in rec for r in json.load(open(f, encoding="utf-8"))["records"]}
    used = 0
    for g in groups:
        X, V, source, prefix = PLAN[g]
        need((J/g/"PASSED").exists() and (J/source/"PASSED").exists(), f"{g} or {source} has not passed")
        props, seen = defaultdict(dict), defaultdict(dict)
        for h in {source, *(k for k in ("CLN81", "CLN8286", "PSN81", "PSN8286", "EFV81", "EFV8286", "EFVb81", "EFVb8286") if X == 5 and k.endswith("8286") == g.endswith("8286") and (J/k/"PASSED").exists()),
                  *(k for k in (g.replace("EFDb", "EFDa"), g.replace("EFDa", "EFDb")) if X == 4 and (J/k/"PASSED").exists())}:                  # 4 + 1: the other value's group of the same part too
            for D in (J/h/"jobs").iterdir():
                if D.name.startswith("start") or not (D/"done.json").exists():
                    continue
                m, _, v, c = job_of(D.name)
                if c.split("_")[0] in M_LAYOUTS:
                    world[X, c][f"{h}/{D.name}"] = json.load(open(D/"world.json", encoding="utf-8"))
                    if m == "PROP":
                        p = row(D/"day.jsonl")
                        need(p["budget"]["value"] == v and v not in props[c], f"{h}/{D.name}: V = {p['budget']['value']} in the row, or this value twice")
                        props[c][v] = (p, D.name)
        need({c for c in props if V in props[c]} == cases(g), f"{g}: PROP's days at V = {text(V)} are those of {sorted(c for c in props if V in props[c])}, must be {sorted(cases(g))}")
        for c, P in props.items():
            S = [(p["splits"]["1"]["start"], p["splits"]["1"]["penalty"]["eta"]) for p, _ in P.values()]
            need(all(s == S[0] for s in S), f"{c}: PROP's days at V = {', '.join(map(text, P))} have other starts or eta")
        for D in sorted((J/g/"jobs").iterdir()):
            m, rep, v, c = ("start", 0, None, "") if D.name.startswith("start") else job_of(D.name)
            if m not in REPS or c.split("_")[0] not in M_LAYOUTS:
                continue
            r = row(D/"day.jsonl")
            at = f"{g}/{D.name}"
            try:
                need(v == V or (v is None and g.startswith("BMK")), f"its name says V = {v}, the group has {V}")
                need(V in props[c] and props[c][V][1] == f"{prefix}_{c}", f"no PROP day at V = {V}")
                H = [q["splits"]["1"]["days"][0]["hourly"] for w, (q, _) in props[c].items() if w != V]
                others = [({h["hour"]: h["delivery"]["settled"] for h in d if h.get("order")}, [h.get("order") or {} for h in d]) for d in H]
                z = pair(r, props[c][V][0], m, rep, V, X, others)
                world[X, c][at] = json.load(open(D/"world.json", encoding="utf-8"))
                need(rep not in seen[c, m], "this repetition twice")
                need(all(z["by_hour"] != y for y in seen[c, m].values()) or z["orders"] == 0, "the same orders as another repetition")
                seen[c, m][rep] = z.pop("by_hour")
                q = R.get((r["feeder"], m, point(X, V), rep))
                need(q is not None or not rec or g.startswith("BMK"), "no record of the tables")
                if q is not None:
                    need(abs(q["settled"]-z["settled"]) <= 1e-6 and abs(q["kwh_delivered"]-z["kwh"]) <= 1e-2 and q["hours"] == z["hours"] and q["orders"] == z["orders"], "the record of the tables holds other sums")
                    used += 1
            except Unmatched as e:
                raise Unmatched(f"{at}: {e}") from None
            out.append((g, V, X, m, rep, c, z))
        for c in props:
            for m, want in REPS.items():
                need(set(seen[c, m]) == want, f"{g} {c}: {m} has the repetitions {sorted(seen[c, m])}, must have {sorted(want)}")
    for (X, c), W in world.items():
        need(len({(w["case"], w["fields"], w["sha256"]) for w in W.values()}) == 1, f"{c}, {X} ordinary days: other data or noise in {sorted(W)[:4]} ...")
    return out, {k: len(w) for k, w in world.items()}, used


HEAD = ["V", "ordinary days", "rule", "cases", "days", "PROP, CNY a day", "the rule", "ratio of a day: median", "lowest", "days below 0.95", "ratio of a case (mean of its repetitions): median", "lowest", "cases below 0.95", "left unspent, CNY a day",
        "hours a day that settled more than PROP's same hour, from the carry", "delivered kWh: PROP / rule", "hours: PROP / rule",
        "mean share of the cap, %: PROP / rule", "the rule's own order problems: proved / stopped / of them with an unknown gap"]


def table(D):
    """One line a level and rule; repetitions are averaged within a case first."""
    T = defaultdict(lambda: defaultdict(list))
    for g, V, X, m, rep, c, z in D:
        T[X, V, m][c].append(z)
    out = []
    for (X, V, m), C in sorted(T.items(), key=lambda k: (-k[0][0], k[0][1], k[0][2] != "RAND-H")):
        per = {c: {k: mean(z[k] for z in zs) for k in ("settled", "prop", "unspent", "above", "kwh", "prop_kwh", "hours", "prop_hours", "cap", "prop_cap")} for c, zs in C.items()}
        q = {c: x["settled"]/x["prop"] for c, x in per.items() if x["prop"] > 1e-6}
        d = [z["ratio"] for zs in C.values() for z in zs if z["ratio"] is not None]
        a, n = lambda k: mean(x[k] for x in per.values()), {k: sum(z[k] for zs in C.values() for z in zs) for k in ("problems", "stopped", "unknown")}
        out.append([text(V), X, m, len(per), sum(map(len, C.values())), f"{a('prop'):.0f}", f"{a('settled'):.0f}", f"{median(d):.3f}", f"{min(d):.3f}", sum(x < MATCH for x in d), f"{median(q.values()):.3f}", f"{min(q.values()):.3f} ({min(q, key=q.get)})", sum(x < MATCH for x in q.values()),
                    f"{a('unspent'):.1f}", f"{a('above'):.1f}", f"{a('prop_kwh'):.0f} / {a('kwh'):.0f}", f"{a('prop_hours'):.1f} / {a('hours'):.1f}", f"{100*a('prop_cap'):.0f} / {100*a('cap'):.0f}",
                    "none (draws)" if m == "RAND-H" else f"{n['problems']-n['stopped']} / {n['stopped']} / {n['unknown']}"])
    return out


def main(runs, out, *rest):
    rec = rest[rest.index("--rec")+1:] if "--rec" in rest else ()
    groups = rest[:rest.index("--rec")] if "--rec" in rest else rest
    try:
        D, worlds, used = check(runs, groups, rec)
    except Unmatched as e:
        print("NOT MATCHED", e)
        return 1
    Path(out).mkdir(parents=True, exist_ok=True)
    T = table(D)
    with open(Path(out)/"matched.csv", "w", encoding="utf-8", newline="") as f:
        csv.writer(f, lineterminator="\n").writerows([HEAD, *T])
    with open(Path(out)/"matched_days.csv", "w", encoding="utf-8", newline="") as f:
        k = [x for x in D[0][-1]]
        csv.writer(f, lineterminator="\n").writerows([["V", "ordinary days", "rule", "repetition", "case", *k], *([V, X, m, rep, c, *("" if z[i] is None else round(z[i], 6) for i in k)] for _, V, X, m, rep, c, z in D)])
    print("\n".join(["| "+" | ".join(HEAD)+" |", "|---:|---:|---|"+"---:|"*(len(HEAD)-3), *("| "+" | ".join(map(str, t))+" |" for t in T)]))
    print(f"MATCHED {len(D)} days of {', '.join(groups)}; one world for each of {len(worlds)} cases over {sum(worlds.values())} days; {used} records of the tables hold the same sums")
    return 0


if __name__ == "__main__":
    sys.exit(main(*sys.argv[1:]))
