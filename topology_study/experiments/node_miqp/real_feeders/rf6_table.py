"""The tables of RF6, step 1 (PLAN_RF6.md): rf6_table.py FOLDER   (the outputs of rf6_probe.py: rf6_main, _other, _sens, _one, _passive, _own .json)"""
import json
import sys
from pathlib import Path

HERE = Path(sys.argv[1])
load = lambda n: json.loads((HERE/f"rf6_{n}.json").read_text()) if (HERE/f"rf6_{n}.json").exists() else []
R = {(r["feeder"], r["draw"], r["plan"], r["line"]): r for n in ("main", "other", "sens", "one") for r in load(n)}
P = {(r["feeder"], r["draw"], r["days"]): r for r in load("passive")}
for r in load("redo"):                                    # measure 3 of draw 1 with its own noise (rf6_probe.redo)
    if r["plan"].isdigit():
        P[r["feeder"], r["draw"], int(r["plan"])]["end"] = r["end"]
    else:
        R[r["feeder"], r["draw"], r["plan"], None]["at"][-1]["end"] = r["end"]
MARGIN = 4.6
cases = sorted({(x, k) for x, k, _, _ in R}, key=lambda c: (["F34", "F95", "F36", "F100"].index(c[0]), c[1]))
f1 = lambda v: "-" if v is None else f"{v:.1f}"

print("### D of the weak lines on error-free readings (three days after eight passive ones)\n")
print("| case | line, customers | price | 8 days | 8 + 3 none | 20 days | all: 1 / 2 / 3 days | one line only, 3 days | every customer takes part | twice the cap |\n|---|---:|---:|---:|---:|---:|---|---:|---:|---:|")
count = {}
for x, k in cases:
    base = R[x, k, "none", None]
    for a in base["weak"]:
        D = lambda plan, line=None: [q["D"][a] for q in R[x, k, plan, line]["at"]] if (x, k, plan, line) in R else [None]*3
        beta = base["at"][-1]["beta"]
        p20 = P.get((x, k, 20))
        print(f"| {x}, {k} | {len(base['lines'][a])} | {beta:.1f} | {base['D0'][a]:.1f} | {f1(D('none')[-1])} | {f1(p20 and p20['D'][a])} | {' / '.join(map(f1, D('all')))} | {f1(D('one', a)[-1])} | {f1(D('every')[-1])} | {f1(D('cap')[-1])} |")
        for plan, v in (("8 days", base["D0"][a]), ("none", D("none")[-1]), ("20 days", p20 and p20["D"][a]), ("all", D("all")[-1]), ("one", D("one", a)[-1]), ("every", D("every")[-1]), ("cap", D("cap")[-1])):
            if v is not None:
                for g in (("F34 and F95",) if x in ("F34", "F95") else ())+(x,):
                    c = count.setdefault((g, plan), [0, 0, 0])
                    c[0], c[1], c[2] = c[0]+1, c[1]+(v > beta), c[2]+(v >= beta+MARGIN)
print("\n### How many weak lines pay their price / are clear (price + 4.6)\n")
groups, plans = ["F34 and F95", "F34", "F95", "F36", "F100"], ["8 days", "none", "20 days", "all", "one", "every", "cap"]
print("| | weak lines | "+" | ".join(plans)+" |\n|---|---:|"+"---|"*len(plans))
for g in groups:
    if (g, "none") in count:
        print(f"| {g} | {count[g, 'none'][0]} | "+" | ".join(f"{count[g, p][1]} / {count[g, p][2]}" if (g, p) in count else "-" for p in plans)+" |")

print("\n### Customers whose closest wrong place is within 3 (error-free), and the accuracy from the truth (noisy readings), %\n")
print("| case | customers | close: 8 days / none / all / 20 days | from the truth: 8 / 12 / 16 / 20 days | 8 + 3 none | all | every | cap |\n|---|---:|---|---|---:|---:|---:|---:|")
mean = {}
for x, k in cases:
    n, a = R[x, k, "none", None]["n"], lambda plan: R.get((x, k, plan, None))
    end = lambda plan: a(plan) and 100*a(plan)["at"][-1]["end"]["kept"]/n
    ps = [P.get((x, k, d)) for d in (8, 12, 16, 20)]
    pe = [p and 100*p["end"]["kept"]/n for p in ps]
    print(f"| {x}, {k} | {n} | {ps[0]['close'] if ps[0] else '-'} / {a('none')['at'][-1]['close']} / {a('all')['at'][-1]['close'] if a('all') else '-'} / {ps[3]['close'] if ps[3] else '-'} | {' / '.join(map(f1, pe))} | "
          +" | ".join(f1(end(p)) for p in ("none", "all", "every", "cap"))+" |")
    if x in ("F34", "F95"):
        for q, v in [*zip((8, 12, 16, 20), pe), *((p, end(p)) for p in ("none", "all", "every", "cap"))]:
            mean.setdefault(q, []).append(v)
if all(None not in v for v in mean.values()):
    m = {q: sum(v)/len(v) for q, v in mean.items()}
    print(f"| **F34 and F95** | | | {' / '.join(f1(m[d]) for d in (8, 12, 16, 20))} | "+" | ".join(f1(m[p]) for p in ("none", "all", "every", "cap") if p in m)+" |")

print("\n### What the orders cost (three days)\n\n| case | plan | CNY | kWh | kW an hour (cap) | customers used | hours | order problems solved / stopped |\n|---|---|---:|---:|---|---:|---:|---|")
for (x, k, plan, line), r in R.items():
    s = r["spend"]
    if plan in ("all", "every", "cap"):
        print(f"| {x}, {k} | {plan} | {s['cny']:.0f} | {s['kwh']:.0f} | {s['kw_hour']:.1f} ({s['cap']:.1f}) | {len(s['customers'])} of {r['n']} | {s['hours']} | {s['proved']} / {s['stopped']} |")

pick = {(r["feeder"], r["draw"], r["plan"]): r for n in ("pick", "pick1") for r in load(n)}       # pick1: draw 1 again, with its own noise
if pick:
    print("\n### Measure 5: customers in the right place after PROP's own selection step, from its tree of the 8 passive days, % (the readings of the run's own noise)\n")
    names = ("none", "all", "12", "16", "20")
    print("| case | PROP at 8 days | 8 + 3 none | 8 + 3 targeted | 12 / 16 / 20 days | PROP really at 12 / 16 / 20 days |\n|---|---:|---:|---:|---|---|")
    tot = {}
    for x, k in cases:
        if (x, k, "20") in pick:
            r = {p: pick[x, k, p] for p in names}
            v = [100*r["none"]["prop8"]/r["none"]["n"]]+[100*r[p]["kept"]/r[p]["n"] for p in names]+[100*r[p]["prop"]/r[p]["n"] for p in names[2:]]
            print(f"| {x}, {k} | {v[0]:.1f} | {v[1]:.1f} | {v[2]:.1f} | {v[3]:.1f} / {v[4]:.1f} / {v[5]:.1f} | {v[6]:.1f} / {v[7]:.1f} / {v[8]:.1f} |")
            tot.setdefault("F34 and F95" if x in ("F34", "F95") else "F36 and F100", []).append(v)
    for g, V in tot.items():
        v = [sum(c)/len(c) for c in zip(*V)]
        print(f"| **{g}** | {v[0]:.1f} | {v[1]:.1f} | {v[2]:.1f} | {v[3]:.1f} / {v[4]:.1f} / {v[5]:.1f} | {v[6]:.1f} / {v[7]:.1f} / {v[8]:.1f} |")
noise = {(r["feeder"], r["draw"], r["plan"]): r for n in ("noise_a", "noise_b") for r in load(n)}
if noise:
    print("\n### Other noise records: how often a weak line pays (20 records; the other true lines in place), and measure 5 (5 records)\n")
    print("| case | line, customers | pays its price: 8 + 3 none / targeted / 20 days | pays price and width price | customers right, %: none / targeted / 20 days |\n|---|---:|---|---|---|")
    tot = {}
    for x, k in cases:
        r = [noise.get((x, k, p)) for p in ("none", "all", "20")]
        if None in r:
            continue
        acc = [100*sum(q["kept"])/len(q["kept"])/q["n"] for q in r]
        tot.setdefault(x, []).append(acc)
        for j, c in enumerate(r[0]["weak"]):
            share = lambda q, w: 100*sum(d[j] > q["beta"]+w*q["width"][j] for d in q["D"])/len(q["D"])
            print(f"| {x}, {k} | {c} | {' / '.join(f'{share(q, 0):.0f}' for q in r)}% | {' / '.join(f'{share(q, 1):.0f}' for q in r)}% | {' / '.join(f1(a) for a in acc) if not j else ''} |")
    for x, V in tot.items():
        print(f"| **{x}** | | | | {' / '.join(f1(sum(c)/len(c)) for c in zip(*V))} |")
    both = [v for x in ("F34", "F95") for v in tot.get(x, [])]
    if both:
        print(f"| **F34 and F95** | | | | {' / '.join(f1(sum(c)/len(c)) for c in zip(*both))} |")

own = load("own")
if own:
    print("\n### PROP's own orders of P1.1b beside the targeted ones (5 passive days, then three days; D on error-free readings)\n\n| case | line, customers | 5 days | none | PROP's orders | targeted | CNY PROP / targeted |\n|---|---:|---:|---:|---:|---:|---|")
    Q = {(r["feeder"], r["draw"], r["plan"]): r for r in own}
    total = [0., 0., 0.]
    for x, k in sorted({(x, k) for x, k, _ in Q}, key=lambda c: (c[0] != "F34", c[0], c[1])):
        r = [Q[x, k, p] for p in ("none", "PROP", "all") if (x, k, p) in Q]
        for a, d in enumerate(r[0]["D0"]):
            if d < r[0]["beta0"]+MARGIN and len(r) == 3:
                v = [q["at"][-1]["D"][a] for q in r]
                total = [t+w-d for t, w in zip(total, v)]
                print(f"| {x}, {k} | {len(r[0]['lines'][a])} | {d:.1f} | {v[0]:.1f} | {v[1]:.1f} | {v[2]:.1f} | {r[1]['spend']['cny']:.0f} / {r[2]['spend']['cny']:.0f} |")
    print(f"\nAdded to these lines in three days, sum: none {total[0]:.1f}, PROP {total[1]:.1f}, targeted {total[2]:.1f}")
