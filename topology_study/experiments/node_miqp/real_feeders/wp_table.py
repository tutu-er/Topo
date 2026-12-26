"""The tables of the width-price test (PLAN_WP.md): wp_table.py FOLDER   (wp_rf*.jsonl, wp_s*.jsonl from `wp_test.py replay`, wp_go*.jsonl from `wp_test.py go`)"""
import glob
import json
import random
import sys
from collections import defaultdict

HERE = sys.argv[1]
read = lambda pattern: [json.loads(x) for p in sorted(glob.glob(f"{HERE}/{pattern}")) for x in open(p, encoding="utf-8")]
A = {q["key"]: q for q in read("wp_rf*.jsonl")+read("wp_s[0-9]*.jsonl")}
G = {(g["key"], g["rule"], g["at"]): g for g in read("wp_go*.jsonl")}
FEEDERS, DAYS, RULES = ("F83", "F101", "F100", "F397", "F34", "F95", "F36"), (8, 12, 16, 20), ("NOW", "NOISE", "NOISE99", "NONE")
mean = lambda v: sum(v)/len(v) if v else float("nan")
acc = lambda s: 100*s["kept"]/s["n"]
F1 = lambda s: 200*s["found"]/(s["true"]+s["lines"]) if s["true"]+s["lines"] else 100.


def interval(D, n=20000):
    g = random.Random(20261226)
    s = sorted(mean([g.choice(D) for _ in D]) for _ in range(n))
    return f"{mean(D):+.1f} [{s[int(.025*n)]:+.1f}, {s[int(.975*n)]:+.1f}]"


def final(q, rule, short=False):
    """The score of a rule's last tree. short: PROP's price with the short time limit where the rule's run went on (NOW beside `rule`)."""
    a = q["rules"][rule]
    if rule == "NOW" or (short and a["end"] == "stored"):
        return q["prop"]
    if a["end"] == "stored":
        return a["score"]
    g = G.get((q["key"], "NOW" if short else rule, a["at"]))
    return g and g["score"]


print("### 1. The price at the nodes of the stored runs, by the number of branches (mean, H)\n")
B = defaultdict(list)
for q in A.values():
    for v in q["nodes"]:
        B[next(i for i, hi in enumerate((5, 10, 14, 18, 22, 26, 32, 45, 999)) if v["c"] <= hi)].append((v, q["kind"]))
print("| branches | nodes | largest gain of noise: mean / 95% / 99% | line price | width price NOW | NOISE | NOISE99 |\n|---|---:|---|---:|---:|---:|---:|")
for i, name in enumerate(("3-5", "6-10", "11-14", "15-18", "19-22", "23-26", "27-32", "33-45", "46 and more")):
    V = [v for v, _ in B[i]]
    if V:
        m = lambda k: mean([v[k] for v in V])
        print(f"| {name} | {len(V)} | {m('mean'):.1f} / {m('q95'):.1f} / {m('q99'):.1f} | {m('beta'):.1f} | {m('NOW'):.1f} | {m('NOISE'):.1f} | {m('NOISE99'):.1f} |")

rf = {tuple([k.split("|")[0], int(k.split("|")[1]), int(k.split("|")[2])]): q for k, q in A.items() if q["kind"] == "rf"}
syn = defaultdict(dict)
for k, q in A.items():
    if q["kind"] == "syn":
        syn[int(k.split("|")[1])][k.split("|")[0]] = q
print("\n### 2. Runs whose selection changes\n\n| rule | real feeders, of", len(rf), "|", " | ".join(f"synthetic, {d} days, of {len(syn[d])}" for d in sorted(syn, reverse=True)), "|\n|---|---:|"+"---:|"*len(syn))
moved = lambda q, r: q["rules"][r]["end"] != "stored" or {tuple(c) for c in q["rules"][r]["tree"]} != {tuple(c) for c in q["rules"]["NOW"]["tree"]}
for r in RULES[1:]:
    print(f"| {r} | {sum(moved(q, r) for q in rf.values())} | "+" | ".join(str(sum(moved(q, r) for q in syn[d].values())) for d in sorted(syn, reverse=True))+" |")

print("\n### 3. MAST accuracy on the real feeders, %\n")
for r in RULES[1:]:
    lack = [k for k, q in rf.items() if final(q, r) is None]
    if lack:
        print(f"({r}: {len(lack)} runs not finished; left out of this table)")
ok = [r for r in RULES if all(final(q, r) is not None for q in rf.values())]
print("| feeder (8 runs) | "+" | ".join(ok)+" | "+" | ".join(f"{r} less NOW" for r in ok[1:])+" |\n|---|"+"---:|"*(2*len(ok)-1))
D = {r: [] for r in ok}
for x in FEEDERS:
    v = {r: mean([acc(final(q, r)) for k, q in rf.items() if k[0] == x]) for r in ok}
    for r in ok:
        D[r].append(v[r])
    print(f"| {x} | "+" | ".join(f"{v[r]:.1f}" for r in ok)+" | "+" | ".join(f"{v[r]-v['NOW']:+.1f}" for r in ok[1:])+" |")
print("| **mean** | "+" | ".join(f"**{mean(D[r]):.1f}**" for r in ok)+" | "+" | ".join(interval([a-b for a, b in zip(D[r], D["NOW"])]) for r in ok[1:])+" |")
print("\n| days | "+" | ".join(ok)+" | "+" | ".join(f"{r} less NOW" for r in ok[1:])+" |\n|---|"+"---:|"*(2*len(ok)-1))
for d in DAYS:
    v = {r: [mean([acc(final(q, r)) for k, q in rf.items() if k[0] == x and k[2] == d]) for x in FEEDERS] for r in ok}
    print(f"| {d} | "+" | ".join(f"{mean(v[r]):.1f}" for r in ok)+" | "+" | ".join(interval([a-b for a, b in zip(v[r], v["NOW"])]) for r in ok[1:])+" |")
print("\n| mean of the 56 runs | "+" | ".join(ok)+" |\n|---|"+"---:|"*len(ok))
for name, g in (("customers with the right path, %", lambda s: 100*s["right"]/s["n"]), ("line F1, %", F1), ("true lines found, of all", None), ("false lines a tree", lambda s: s["false"])):
    if g is None:
        print(f"| {name} | "+" | ".join(f"{sum(final(q, r)['found'] for q in rf.values())} of {sum(q['prop']['true'] for q in rf.values())}" for r in ok)+" |")
    else:
        print(f"| {name} | "+" | ".join(f"{mean([g(final(q, r)) for q in rf.values()]):.{1 if name[0] != 'f' else 2}f}" for r in ok)+" |")
both = [r for r in ok[1:] if all(final(q, r, True) is not None for q in rf.values())]
for r in both:
    print(f"\nWith the short time limit on both sides, {r} less NOW: {interval([mean([acc(final(q, r))-acc(final(q, r, True)) for k, q in rf.items() if k[0] == x]) for x in FEEDERS])}")

print("\n### 4. The runs that went on from a new selection (20 s a node problem)\n\n| run | rule | from pass | customers right: PROP / NOW, short limit / rule | lines (false): PROP / rule | H less PROP's: NOW, short limit / rule | node problems stopped |\n|---|---|---:|---|---|---|---:|")
for (k, r, at), g in sorted(G.items(), key=lambda t: (t[0][1], A[t[0][0]]["kind"], FEEDERS.index(t[0][0].split("|")[0]) if t[0][0].split("|")[0] in FEEDERS else 9, t[0][0])):
    if r not in ("NOW", "NONE") and k in A:
        c, p = G.get((k, "NOW", at)), A[k]["prop"]
        print(f"| {k.replace('|PROP|0.5', '').replace('main_edp_dev_', '')} | {r} | {at+1} | {p['kept']} / {c['score']['kept'] if c else '-'} / {g['score']['kept']} of {p['n']} | {p['lines']} ({p['false']}) / {g['score']['lines']} ({g['score']['false']}) | "
              f"{c['score']['H']-p['H'] if c else float('nan'):+.1f} / {g['score']['H']-p['H']:+.1f} | {g['info']['stopped']} of {g['info']['solves']} |")

print("\n### 5. Synthetic cases\n")
for d in sorted(syn, reverse=True):
    S = syn[d]
    for r in RULES[1:]:
        have = [q for q in S.values() if final(q, r) is not None]
        diff = [acc(final(q, r))-acc(q["prop"]) for q in have]
        print(f"{d} days, {r}: {len(have)} of {len(S)} cases; PROP {mean([acc(q['prop']) for q in have]):.2f}, rule {mean([acc(final(q, r)) for q in have]):.2f}, difference {mean(diff):+.2f} points; {sum(x > 1e-9 for x in diff)} better, {sum(x < -1e-9 for x in diff)} worse; "
              f"false lines a tree {mean([q['prop']['false'] for q in have]):.2f} / {mean([final(q, r)['false'] for q in have]):.2f}; F1 {mean([F1(q['prop']) for q in have]):.1f} / {mean([F1(final(q, r)) for q in have]):.1f}")
