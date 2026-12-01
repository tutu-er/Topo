"""Where does a probing day's attention go? (the user, 2026-12-01: do the lateral questions draw too much attention?)
For logged 7 + 1 days: the open question-hours and the expected evidence of the orders (each hour's "expect", eq. 13)
by question kind: cabinet-line questions (a meter across a cabinet line, its removal, one child more or less, the node
MIQP's other union), lateral-line questions (the same edits on a line holding no other line), added laterals ("add"),
earlier trees ("drop", "led", "T" when another tree leads), new lines. Also the open questions left at the end by kind
(gap below m). Old-day names L<c> count cabinet lines only; simplified-day names L<c> count all lines, mapped through
the day's start tree (approximate after a rebuild). Run from topology_study:
    python -B experiments/node_miqp/diagnostics/attention_check.py ROWS [ROWS ...]
"""
import json
import sys
from collections import Counter

from ptid.method.sets import canonical
from ptid.runs.node_study import M
from ptid.runs.probe_cert import cabinet_lines


def kind_of(name, simplified, lines, cabinets):
    if name.startswith("add"):
        return "added lateral"
    if name.startswith(("drop", "led")) or name == "T":
        return "earlier tree"
    if name.startswith("new"):
        return "new line"
    c = int(name.split()[0][1:])
    if not simplified:
        return "cabinet line"
    return "cabinet line" if c < len(lines) and lines[c] in cabinets else "lateral line"


for path in sys.argv[1:]:
    hours, evid, left, short, days, order_hours, cost = Counter(), Counter(), Counter(), Counter(), 0, 0, 0.
    for line in open(path):
        r = json.loads(line)
        S = r["splits"]["1"]
        d = S["days"][-1]
        simplified = "asks" in d["targets"]
        lines = list(canonical(S["start"]["tree"]))
        cabinets = set(cabinet_lines(lines))
        days += 1
        cost += d["cost"]
        for e in d["hourly"]:
            for k, g in e["open"].items():
                hours[kind_of(k, simplified, lines, cabinets)] += 1
                short[kind_of(k, simplified, lines, cabinets)] += max(e["need"][k]-g, 0.)    # delta_R: its weight in eq. 15
            if e.get("order"):
                order_hours += 1
            for k, x in (e.get("expect") or {}).items():
                evid[kind_of(k, simplified, lines, cabinets)] += x
        for k, g in d["targets"].get("end", {}).items():
            if g < M:
                left[kind_of(k, simplified, lines, cabinets)] += 1
    th, te, ts = sum(hours.values()), sum(evid.values()), sum(short.values())
    print(f"\n{path.split('/')[-1]}: {days} days, {order_hours} order hours, {cost/days:.0f} CNY a day")
    print("| question kind | open question-hours | shortfall (eq. 15's weight) | orders' expected evidence | "
          "open at the end (per day) |")
    print("| --- | ---: | ---: | ---: | ---: |")
    for k in ("cabinet line", "lateral line", "added lateral", "new line", "earlier tree"):
        if hours[k] or evid[k] or left[k]:
            print(f"| {k} | {100*hours[k]/max(th, 1):.0f}% | {100*short[k]/max(ts, 1e-9):.0f}% | "
                  f"{100*evid[k]/max(te, 1e-9):.0f}% | {left[k]/days:.1f} |")
