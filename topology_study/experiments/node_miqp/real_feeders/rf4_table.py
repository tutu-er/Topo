"""RF4's tables from the files of rf4_oracle.py and rf3_events.py in runs_mirror/RFX (PLAN_RF.md, section 4). Standard library only.

  python rf4_table.py stored     PROP against the oracles on the stored runs' own data (1 milliohm, 8 / 12 / 16 days)
  python rf4_table.py rf2        the same on RF2's data (0.5 milliohm, 8 / 12 / 16 / 20 days from the first hour)
  python rf4_table.py lines      every true line from the first hour, 0.5 milliohm: what it shows, its price, the best wrong line at its node
  python rf4_table.py customers  how well single customers are placed, by length"""

import collections
import glob
import json
import sys
from statistics import median

M = "C:/0-workspace/Topo/runs_mirror/RFX/"
FEEDERS = ("F83", "F101", "F100", "F397", "F34", "F95", "F36")
mean = lambda v: sum(v)/len(v) if v else float("nan")
read = lambda pattern: [r for p in sorted(glob.glob(M+pattern)) for r in json.load(open(p, encoding="utf-8"))]


def stored(new=False):
    ev, o3, sub, one = ("ev_rf2_*.json", "o23_rf2_*.json", "subsets_rf2.json", "o1_rf2_*.json") if new else ("ev_old_*.json", "o23s_*.json", "subsets.json", "o1_F*.json")
    P = {tuple(r["key"].split("|")[:3]): r for r in read(ev)}
    O = {(r["feeder"], str(r["draw"]), str(r["days"])): r for r in read(o3)}
    S = {(r["feeder"], str(r["draw"]), str(r["days"])): r for r in json.load(open(M+sub)) if r["stored"] != new}
    o1 = {tuple(r["key"].split("|")[:3]): r for r in read(one)}
    for r in o1.values():                                                  # the better of the two width-price settings, chosen with the truth
        r["two"] = max(r["kept"], r["a"]["kept"])
    print(f"runs {len(P)}, O3 {len(O)}, line subsets {len(S)}, O1 {len(o1)}")
    print("MAST accuracy in %, mean over a feeder's runs            ")
    print("feeder  PROP   O1 pool   O1 (no width price)   O3 structure given   true lines that pay: readings   error-free readings   better of two width prices")
    rows = {}
    for x in FEEDERS:
        ks = [k for k in P if k[0] == x]
        a = lambda T, get: mean([100*get(T[k])/P[k]["n"] for k in ks if k in T])
        rows[x] = (a(P, lambda r: r["kept"]), a(o1, lambda r: r["b"]["kept"]), a(o1, lambda r: r["a"]["kept"]), a(O, lambda r: r["o3"]["kept"]), a(S, lambda r: r["seen"]["kept"]), a(S, lambda r: r["clean"]["kept"]), a(o1, lambda r: r["two"]))
        print(f"{x:6s} {rows[x][0]:5.1f} {rows[x][1]:9.1f} {rows[x][2]:21.1f} {rows[x][3]:20.1f} {rows[x][4]:31.1f} {rows[x][5]:21.1f} {rows[x][6]:21.1f}")
    print("mean  "+" ".join(f"{mean([rows[x][i] for x in FEEDERS]):{w}.1f}" for i, w in enumerate((6, 9, 21, 20, 31, 21, 21))))
    for d in ("8", "12", "16", "20")[:3+new]:
        r = []
        for x in FEEDERS:
            ks = [k for k in P if k[0] == x and k[2] == d]
            a = lambda T, get: mean([100*get(T[k])/P[k]["n"] for k in ks if k in T])
            r.append((a(P, lambda r: r["kept"]), a(O, lambda r: r["o3"]["kept"]), a(S, lambda r: r["seen"]["kept"]), a(S, lambda r: r["clean"]["kept"]), a(o1, lambda r: r["a"]["kept"]), a(o1, lambda r: r["two"])))
        print(f"{d:>2s} days: PROP {mean([q[0] for q in r]):.1f}, without the width price {mean([q[4] for q in r]):.1f}, better of the two {mean([q[5] for q in r]):.1f}, O3 {mean([q[1] for q in r]):.1f}, lines that pay on the readings {mean([q[2] for q in r]):.1f}, on error-free readings {mean([q[3] for q in r]):.1f}")
    ch = [r for r in o1.values() if r["b"]["changed"]]
    print(f"O1: with the width price {len(ch)} of {len(o1)} trees change; without it {sum(r['a']['changed'] for r in o1.values())} change, {sum(r['a']['new_true'] > 0 for r in o1.values())} gain a true line, "
          f"MAST up in {sum(r['a']['kept'] > r['kept'] for r in o1.values())}, down in {sum(r['a']['kept'] < r['kept'] for r in o1.values())}")


def lines():
    R = [r for r in read("o23_F*.json") if r["ohm"] == .5e-3]
    T = collections.defaultdict(dict)
    for r in R:
        for q in r["lines"]:
            T[r["feeder"], tuple(q["line"])].setdefault(r["days"], []).append((q, r["beta"]))
    print("feeder customers |  D on error-free readings at 8 / 12 / 16 / 20 days (price) | pays from about (days) | D on the readings, 20 days | best line at its node instead: customers out / in, H better by | nearest wrong variant, error-free, 20 days")
    for (x, line), v in sorted(T.items(), key=lambda t: (FEEDERS.index(t[0][0]), -len(t[0][1]))):
        D = {d: mean([q["D_clean"] for q, _ in v[d]]) for d in v}
        b = {d: mean([p for _, p in v[d]]) for d in v}
        # D grows with the hours, the price with their logarithm: the day where they meet, from the 20-day value (an extrapolation)
        import math
        day = next((t for t in range(1, 2000) if D[20]*t/20 > b[20]+math.log(t/20)), None)
        q20 = v[20]
        rep = " ".join(f"-{q['best']['left_out']}/+{q['best']['put_in']} {q['best']['gain']:.1f}" for q, _ in q20)
        print(f"{x:6s} {len(line):8d}  | "+" / ".join(f"{D[d]:7.1f}" for d in sorted(D))+f"  ({b[20]:.1f}) | {str(day):>5s} | {mean([q['D'] for q, _ in q20]):7.1f} | {rep:22s} | {mean([q['toggle_clean'] for q, _ in q20]):6.1f}")


def customers():
    R = [r for r in read("o23_F*.json") if r["ohm"] == .5e-3]
    print("feeder days  accuracy O3  customers wrong  expected from the separations  smallest separation: below 1 / below 3 / median  starts that agree")
    for x in FEEDERS:
        for d in (8, 12, 16, 20):
            q = [r for r in R if r["feeder"] == x and r["days"] == d]
            if q:
                S = sorted(c["S"] for r in q for c in r["customers"])
                print(f"{x:6s} {d:3d} {mean([100*r['o3']['kept']/r['n'] for r in q]):10.1f} {mean([r['o3']['wrong'] for r in q]):12.1f} {mean([sum(c['p'] for c in r['customers']) for r in q]):18.1f} "
                      f"{sum(s < 1 for s in S)/len(q):22.1f} / {sum(s < 3 for s in S)/len(q):.1f} / {median(S):.1f}   {sum(r['o3']['same'] for r in q)} of {sum(r['o3']['starts'] for r in q)}")
    for d in (8, 12, 16, 20):
        q = [mean([100*r['o3']['kept']/r['n'] for r in R if r['feeder'] == x and r['days'] == d]) for x in FEEDERS]
        print(f"all  {d:3d} {mean(q):10.1f}")


if __name__ == "__main__":
    dict(stored=stored, rf2=lambda: stored(True), lines=lines, customers=customers)[sys.argv[1]]()
