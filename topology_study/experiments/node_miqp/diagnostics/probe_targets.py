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

# 3. What each day changed (the user, 2026-12-03: "what was corrected by the probing?"), against the truth: lines it added
#    or removed, true or false; meters whose path it fixed or broke; certificates; and the same case's 8 passive days.
from ptid.runs.main_cases import right_paths  # noqa: E402

crosses = lambda A, B: bool(set(A) & set(B)) and not (set(A) <= set(B) or set(B) <= set(A))
tally, cmp_rows = defaultdict(int), []
for fn in FILES:
    for r in (json.loads(x) for x in open("experiments/node_miqp/"+fn)):
        name = r["feeder"] if isinstance(r["feeder"], str) else r["feeder"]["name"]
        _, _, _, layout, draw, _, seed = name.split("_")
        f = mc.make_main(layout, int(seed[1:]), int(draw), "dev")
        true, roots = set(canonical(f.truth()[0])), [tuple(C) for C in f.root_lines()]
        sp = r["splits"]["1"]
        S0, S1, E8 = lines(sp["start"]["tree"]), lines(sp["days"][0]["tree"]), lines(r["proposed_finished"]["tree"])
        for C in S1-S0:
            tally["added: " + ("cabinet line" if C in roots else "true line" if C in true else "false line")] += 1
        for C in S0-S1:
            tally["removed: " + ("cabinet line" if C in roots else "true line" if C in true else "false line")] += 1
        path = lambda T, i: {C for C in T if i in C} == {C for C in true if i in C}
        for i in range(f.n):
            a, b = path(S0, i), path(S1, i)
            tally["meters fixed"] += (not a) and b
            tally["meters broken"] += a and not b
        cert = lambda x: sum(x.get("certified") or [])
        tally["crossing trees (the old bug)"] += any(crosses(A, B) for T in (S0, S1, E8) for A in T for B in T)
        cmp_rows.append((name.replace("main_edp_dev_", ""), right_paths(S0, f)[0], right_paths(S1, f)[0],
                         right_paths(E8, f)[0], f.n, cert(sp["start"]), cert(sp["days"][0]), cert(r["proposed_finished"]),
                         len(roots)))
print("\nwhat the probing days changed (all days of these files, against the truth):")
for k in sorted(tally):
    print(f"  {k}: {tally[k]}")
print("\n| case | right paths: 7 days / after the day / 8 days | cabinet lines certified: 7 days / after the day / 8 days |")
print("| --- | --- | --- |")
for x in cmp_rows:
    print(f"| {x[0]} | {x[1]} / {x[2]} / {x[3]} of {x[4]} | {x[5]} / {x[6]} / {x[7]} of {x[8]} |")
w = lambda i, j: (sum(x[i] > x[j] for x in cmp_rows), sum(x[i] < x[j] for x in cmp_rows))
print(f"\nafter the day against 8 passive days: right paths better/worse in {w(2, 3)} of {len(cmp_rows)} days; "
      f"cabinet lines certified more/fewer in {w(6, 7)}; totals right {sum(x[2] for x in cmp_rows)} vs {sum(x[3] for x in cmp_rows)} "
      f"of {sum(x[4] for x in cmp_rows)}, certified {sum(x[6] for x in cmp_rows)} vs {sum(x[7] for x in cmp_rows)} of {sum(x[8] for x in cmp_rows)}")
