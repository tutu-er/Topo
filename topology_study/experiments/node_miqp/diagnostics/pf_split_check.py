"""Why each meter's power factor varies by the hour (main_cases.PF_RANGE; the user, 2026-12-06: "0.90-0.99 power
factors, instead of 0.95?"). With one factor for every load, Q is P times one number, so the passive data fix each
line's r + x tan(phi) but not r and x apart, and the voltage response of an order that changes P alone (a battery at
unity power factor, FLEX_MODEL.md section 5) is predicted from a split the data do not fix. For each start tree of
ROWS (split K's start), the tree's lines are fitted on the start's passive hours (probe's Fitter, as the day's
prediction fits them), once with every load at 0.95 (Case.pf = ()) and once with a factor per meter and hour
(PF_RANGE), and a 3 kW order is added at the first participants (batteries, then deferrable loads; households.draw)
in the probing day's first hour, at unity power factor (a battery) and at 0.95 (a deferrable device). Printed per
order: the true response (the simulator: V0^2 - V^2 summed over the meters) and the predicted one
(2 sum_j Z_jk Z_ji (r_j + x_j tan) u), their ratio, and the ratio at the ordering meter itself and at the others.
Seed 81 (2026-12-06, rebuilt 5 + 1 starts of A2s2_0 and A2p_0): at 0.95 a unity-PF order was predicted at 0-17% of
its response (the fit put r = 0 on 11 and 12 of the 26 and 28 lines of 2+ meters), an order at the loads' factor at
97-103%. One fixed factor per home (72ee8bf): 94-115% and 96-105% in all, but 50-103% at the ordering meter (its own
service cable still saw only r + x tan of its home). The M set (M2s_1: its PV breaks the tie) 94-107% either way.
Run from topology_study:
    python -B experiments/node_miqp/diagnostics/pf_split_check.py ROWS FEEDER [FEEDER ...] [--k K] [--days D]
"""
import argparse
import json
from dataclasses import replace

import numpy as np

from ptid.method.model import Fitter
from ptid.method.sets import basis, canonical
from ptid.runs import households, main_cases as mc, node_probe2
from ptid.runs.node_study import BASE_KW, Simulator, model_of

KW = 3.                                             # the order (a home battery's power)


def check(f, tree, start):
    sim = Simulator(f)
    m, load = model_of(sim.hours(0, start))
    if not load and any(max(C) >= m.n for C in tree):
        m, _ = model_of(sim.hours(0, start), load=True)
    fam = canonical([*node_probe2.on_leaves(tree, m), *basis(m.leaves)])
    theta = Fitter(m, fam).rss(fam)[1]
    k, n = len(fam), f.n
    r, x = theta[:k], theta[k:]
    Z = np.zeros((k, n))
    for j, C in enumerate(fam):
        Z[j, [i for i in C if i < n]] = 1.
    multi = [j for j, C in enumerate(fam) if Z[j].sum() >= 2]
    print(f"  {len(multi)} lines of 2+ meters: r = 0 on {sum(r[j] < 1e-9 for j in multi)}, "
          f"x = 0 on {sum(x[j] < 1e-9 for j in multi)}")
    kind = households.draw(f)[0]
    base = sim.hours(start, 1)["Y"]
    base = base.mean(0) if base.ndim == 2 else base
    u = KW/BASE_KW
    print("  | meter | kind | order | true response | predicted | predicted / true | at the meter itself | at the "
          "others |")
    print("  | ---: | --- | --- | ---: | ---: | ---: | ---: | ---: |")
    ratios = {"P only": [], "at 0.95": []}
    own = {"P only": [], "at 0.95": []}
    for i in [*np.flatnonzero(kind == households.BATTERY)[:4], *np.flatnonzero(kind == households.LOAD)[:3]]:
        for label, t in (("P only", 0.), ("at 0.95", households.LOAD_TAN)):
            o = np.zeros(n)
            o[i] = u
            Y = sim.hours(start, 1, o, o*t)["Y"]
            true = (Y.mean(0) if Y.ndim == 2 else Y)-base
            pred = 2*Z.T@((r+t*x)*Z[:, i])*u
            ratios[label].append(pred.sum()/true.sum())
            rest = np.arange(n) != i
            own[label].append(pred[i]/true[i])
            print(f"  | {i} | {['none', 'battery', 'load'][kind[i]]} | {label} (tan {t:.3f}) | {true.sum():.5f} | "
                  f"{pred.sum():.5f} | {pred.sum()/true.sum():.2f} | {pred[i]/true[i]:.2f} | "
                  f"{pred[rest].sum()/true[rest].sum():.2f} |")
    print("  predicted / true: " + "; ".join(f"{k} {min(v):.2f}-{max(v):.2f}" for k, v in ratios.items())
          + "; at the meter itself: " + "; ".join(f"{k} {min(v):.2f}-{max(v):.2f}" for k, v in own.items()))


def main():
    p = argparse.ArgumentParser()
    p.add_argument("rows")
    p.add_argument("feeders", nargs="+")
    p.add_argument("--k", default="1")
    p.add_argument("--days", type=int, default=6, help="the case's days when the rung does not hold its hours")
    a = p.parse_args()
    rows = {r["feeder"]: r for r in map(json.loads, open(a.rows))}
    for name in a.feeders:
        S = rows[name]["splits"][a.k]
        pool, layout, draw, _, seed = name.replace("main_edp_", "").split("_")
        f = replace(mc.make_main(layout, int(seed[1:]), int(draw), pool), hours=S.get("hours") or 24*a.days)
        for pf in ((), mc.PF_RANGE):
            print(f"\n{name}, {'every load at 0.95' if not pf else f'a power factor per meter and hour, {pf}'}:")
            check(replace(f, pf=pf), S["start"]["tree"], f.hours-24*int(a.k))


if __name__ == "__main__":
    main()
