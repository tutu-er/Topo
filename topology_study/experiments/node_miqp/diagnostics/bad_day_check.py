"""Why does a probing day end below its start? (2026-12-02: M0_0_s83 at 7 + 1 goes from 52 to 23 right paths in both
the combined and the stakes replays, with one spurious line.) For each named day: rebuild the day's data from the
logged orders (as end_rule_check.py), then score on all 8 days the day's start tree, its end tree and the true tree,
and the end tree without each of its extra lines. If H(end) < H(true) - m, the data prefer the wrong tree by a decided
margin (an evidence limit). If H(true) < H(end), the search missed a better tree (a search failure). Run from
topology_study:
    python -B experiments/node_miqp/diagnostics/bad_day_check.py ROWS FEEDER [ROWS FEEDER ...]
"""
import json
import sys

import numpy as np

from ptid.runs import probe_cert as P
from ptid.runs.node_study import BASE_KW, M, Simulator, join, model_of, score, truth

sys.path.insert(0, "experiments/node_miqp/diagnostics")
from ladder_accuracy import feeder_of, score as acc  # noqa: E402


def day_data(f, d):
    sim = Simulator(f)
    start = f.hours-24
    data = sim.hours(0, start)
    for e in d["hourly"]:
        u = None
        if e.get("order"):
            u = np.zeros(f.n)
            for i, kw in e["order"].items():
                u[int(i)] = kw/BASE_KW
        data = join(data, sim.hours(start+e["hour"], 1, u, None if u is None else P.ORDER_TAN*u))
    return data


args = sys.argv[1:]
for rows, name in zip(args[::2], args[1::2]):
    r = next(json.loads(l) for l in open(rows, encoding="utf-8") if json.loads(l)["feeder"] == name)
    f = feeder_of(name)
    S = r["splits"]["1"]
    d = S["days"][-1]
    model, _ = model_of(day_data(f, d))
    T = [tuple(sorted(C)) for C in truth(f)[0]]
    t0, t1 = [tuple(sorted(C)) for C in S["start"]["tree"]], [tuple(sorted(C)) for C in d["tree"]]
    h = {k: score(model, t) for k, t in (("start", t0), ("end", t1), ("true", T))}
    a0, a1 = acc(f, S["start"]), acc(f, d)
    print(f"{rows.split('/')[-1]} {name[13:]}: right start {a0['right']}, end {a1['right']} of {f.n}; "
          f"orders in {sum(bool(e.get('order')) for e in d['hourly'])} of {len(d['hourly'])} hours, {d['cost']:.0f} CNY")
    print(f"  on all 8 days: H(start) - H(true) {h['start']-h['true']:+.2f}, H(end) - H(true) {h['end']-h['true']:+.2f} "
          f"(m = {M})")
    extra, missing = set(t1)-set(T), set(T)-set(t1)
    for C in sorted(extra, key=len):
        print(f"  extra line {list(C)} ({len(C)} meters): removing it changes H by "
              f"{score(model, [x for x in t1 if x != C])-h['end']:+.2f}")
    for C in sorted(missing, key=len):
        print(f"  missing line {list(C)} ({len(C)} meters): adding it changes H by "
              f"{score(model, t1+[C])-h['end']:+.2f}")
    # the same on the 7 passive days alone, to see whether the probing day's data made the difference
    model7, _ = model_of(Simulator(f).hours(0, f.hours-24))
    h7 = {k: score(model7, t) for k, t in (("start", t0), ("end", t1), ("true", T))}
    print(f"  on the 7 passive days: H(start) - H(true) {h7['start']-h7['true']:+.2f}, "
          f"H(end) - H(true) {h7['end']-h7['true']:+.2f}", flush=True)
