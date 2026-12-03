"""What does a probing day ask about? (the user, 2026-12-03: "does the probe intend to identify the root line, or fix it by
the way?") From the hourly logs of the stakes days in mg_bal81_7p1_stakes_end, mg_bal82_83_stakes and a82_stakes (M seeds
81-83, A seed 82; before the crossing-tree fix, the same question logic): the expected evidence of each hour's order by
question type, summed over the day; and, for the days that started without a cabinet line, how the line came in (the
leader during the day, and whether the day kept its leader over Algorithm 1's rerun).
Run from topology_study:
    python -B experiments/node_miqp/diagnostics/probe_targets.py
"""
import ast
from collections import defaultdict
import json

from ptid.method.sets import canonical
from ptid.runs import main_cases as mc

FILES = ("mg_bal81_7p1_stakes_end.jsonl", "mg_bal82_83_stakes.jsonl", "a82_stakes.jsonl")


def parsed(v):
    return {} if v in (None, "None") else (ast.literal_eval(v) if isinstance(v, str) else v)


def kind(q):
    """The question's type from its label in the hourly log."""
    if " meter " in q or q.startswith(("move", "meter")):
        return "move a meter"
    if q.startswith("new at root"):
        return "new line at the top node"
    if q.startswith("new"):
        return "new line at a node"
    if q.startswith("add"):
        return "add a small lateral"
    if " none" in q:
        return "remove a line"
    if "flip" in q:
        return "move a child"
    return q.split()[0]


def days():
    for fn in FILES:
        for r in (json.loads(x) for x in open("experiments/node_miqp/"+fn)):
            name = r["feeder"] if isinstance(r["feeder"], str) else r["feeder"]["name"]
            _, _, _, layout, draw, _, seed = name.split("_")
            f = mc.make_main(layout, int(seed[1:]), int(draw), "dev")
            roots = [tuple(C) for C in f.root_lines()]
            if roots:
                yield name.replace("main_edp_dev_", ""), roots, r["splits"]["1"]


lines = lambda T: set(map(tuple, canonical(tuple(C) for C in T)))
total, n = defaultdict(float), 0
print("| case | cabinet lines at start | at end | most evidence went to | evidence for 'new line at the top node' | all evidence |")
print("| --- | ---: | ---: | --- | ---: | ---: |")
for name, roots, split in days():
    day = split["days"][0]
    ev = defaultdict(float)
    for e in day["hourly"]:
        for q, x in parsed(e.get("expect")).items():
            ev[kind(q)] += x
    n += 1
    for k, v in ev.items():
        total[k] += v
    start, end = lines(split["start"]["tree"]), lines(day["tree"])
    print(f"| {name} | {sum(C in start for C in roots)}/{len(roots)} | {sum(C in end for C in roots)}/{len(roots)} | "
          f"{max(ev, key=ev.get) if ev else '-'} | {ev.get('new line at the top node', 0):.1f} | {sum(ev.values()):.1f} |")
s = sum(total.values())
print(f"\n{n} days; share of all expected evidence by question type: "
      + ", ".join(f"{k} {100*v/s:.0f}%" for k, v in sorted(total.items(), key=lambda kv: -kv[1])))
print("\nthe days that started without a cabinet line: how the line came in")
for name, roots, split in days():
    day = split["days"][0]
    if all(C in lines(split["start"]["tree"]) for C in roots):
        continue
    hours = day["hourly"]
    changes = [(e["hour"], e["lead"]) for i, e in enumerate(hours) if i == 0 or e["lead"] != hours[i-1]["lead"]]
    print(f"  {name}: leader during the day {changes}; the day kept its leader: {day['kept']}; cabinet lines at the end "
          f"{sum(C in lines(day['tree']) for C in roots)}/{len(roots)}; open at the end: "
          f"{list(parsed(hours[-1].get('open')).keys())[:6]}")
