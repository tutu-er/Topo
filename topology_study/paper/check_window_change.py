"""Cross the recorded six/eight-day first trees and readings on M2p_1, seed 81.

From topology_study, after check_insertion_envelopes.py:
  python -B paper/check_window_change.py --data-root ROOT --earlier INSERTIONS --output new.json

One node on each specified tree. Each score uses the original boxes. No
iteration, alteration of estimates, or selection based on agreement.
"""

from __future__ import annotations

import argparse
import hashlib
import json
import math
from pathlib import Path
import time

import numpy as np

from check_cabinet_derivations import (
    cabinets, children, completion, initialise_inputs, kept, ordered, tree, valid,
)
import check_fixed_scores as fs
import check_insertion_envelopes as ins
from check_stopped_pairs import records


def squared(x):
    return .5 * float(np.sum(x*x))


def decomposition(inputs, support):
    """Loss at six days, change of weights, last two days, drift and full refit."""
    rows = [fs.fit(*inp, support) for inp in inputs]
    (q6, s6), (q8, s8) = rows
    assert s6.family == s8.family
    # Full-sample centring vanishes in each within-block sum of squares
    # and in the difference of the two means.
    v = (inputs[1][1][0]-s8.x @ s6.theta).reshape(192, 74)
    x, y = v[:144], v[144:]
    w = squared(x-x.mean(0))
    late = squared(y-y.mean(0))
    drift = squared(x.mean(0)-y.mean(0))*144*48/192
    trial = w + late + drift
    assert abs(trial-squared(v)) < 1.e-7
    start, end = squared(s6.r), squared(s8.r)
    vals = [start, w-start, late, drift, end-trial, end]
    assert vals[4] < 1.e-5 and abs(sum(vals[:-1])-end) < 1.e-7
    for rec, obj in [(q6, start), (q8, end)]:
        assert abs(rec["score"]-rec["parts"]["charge"]-obj) < 1.e-7
    return np.array(vals), [q6, q8]


def candidate(inputs, fixed, additions, base, v):
    y = inputs[0][3]
    assert len(additions) == len(additions-fixed) and valid(fixed|additions)
    trial, fits = decomposition(inputs, fixed|additions)
    raw = base - trial
    assert completion(fixed | additions, y, v) is not None
    keep = kept(fixed | additions, y, v)
    ceiling = len(completion(fixed | additions, y, v)[0])
    return dict(gain=raw.tolist(), groups=list(map(sorted, ordered(additions))),
                k=keep, ceiling=ceiling, fit=fits)


def scan(inp, fixed, v):
    kids = children(fixed, v)[v]
    _, frame = fs.fit(*inp, fixed)
    lead, _, info = ins.screen(inp[0], frame, kids)
    result, near, _ = ins.tighten_top(inp, fixed, frame, kids, lead, info["count"], margin=0.)
    assert result["winner"] == sorted(near[0])
    return dict(top=result, check=info)


def comparison(inputs, fixed, v, proposed, prior=None):
    base, _ = decomposition(inputs, fixed)
    winners = []
    options = dict(proposed)
    for j, inp in enumerate(inputs):
        ranking = prior if prior and j else scan(inp, fixed, v)
        top = ranking["top"]
        winners.append(ranking)
        for key, code in [("winner","W"), ("runner_up","R")]:
            g = frozenset(top[key])
            options[code+str(6+2*j)] = {g}
        print("first", len(fixed), j, len(top["winner"]), top["lower"], flush=True)
    scores = {}
    for code, add in options.items():
        if add & fixed or not valid(fixed|add):
            continue
        scores[code] = candidate(inputs, fixed, add, base, v)
    for j, r in enumerate(winners):
        for code, key in [("W", "lower"), ("R", "next_lower")]:
            name = code+str(6+2*j)
            assert abs(scores[name]["gain"][-j] - r["top"][key]) < ins.GUARD
    return dict(old=list(map(sorted, ordered(fixed))), base=base.tolist(),
                singles=winners, candidates=scores)


def main():
    if not __debug__:
        raise RuntimeError("Run with assertions enabled")
    args = argparse.ArgumentParser()
    args.add_argument("--data-root", type=Path, required=True)
    args.add_argument("--earlier", type=Path, required=True)
    args.add_argument("--output", type=Path, required=True)
    options = args.parse_args()
    if options.output.exists():
        raise FileExistsError(options.output)
    initialise_inputs(options.data_root)
    start = time.perf_counter()
    earlier = json.loads(options.earlier.read_bytes())
    samples = [(f,xd,xdg,t) for f,xd,xdg,t in records() if "M2p_1" in f.name and f.seed == 81]
    assert [f.hours for f, *_ in samples] == [144,192]
    v = frozenset(range(74))
    frames = [fs.measured(f, None, "passive", None) for f, *_ in samples]
    obs = [row[3] for row in frames]
    for column in ("P","Q","Y","V0sq","Ppcc","Qpcc"):
        assert np.array_equal(obs[0][column],obs[1][column][:144])
    inputs = [x[0] for x in frames]
    y = inputs[0][3]
    assert y == inputs[1][3]
    a, b = ordered(cabinets(y))
    fixed = [tree(xd["trace"]["first"]["tree"]) for _,xd,_,_ in samples]
    assert fixed == [tree(xdg["trace"]["first"]["tree"]) for _,_,xdg,_ in samples]
    assert [len(children(g,v)[v]) for g in fixed] == [27,25]
    assert [kept(g,y,v) for g in fixed] == [31,31]
    suggestions = dict(A={a}, B={b}, both={a,b}, union={a|b},
                       split={a-{48},b|{48}}, B48={b|{48}}, A48={a-{48}})
    for j,(_,xd,_,_) in enumerate(samples):
        for i, group in enumerate(xd["passes"][0]["added"]):
            suggestions["p"+str(6+2*j)+"_"+str(i)] = {frozenset(group)}
    for k in ("winner", "runner_up"):
        suggestions["last_"+k] = {frozenset(earlier["adverse"]["best"][k])}
    short = earlier["twenty"]["varying"]
    prior = earlier["adverse"]
    assert prior["digest"] == short["digest"] == frames[1][1]["obs_sha256"]
    questions = {
        "laterals": (y-{a,b},dict(top=short["best"],check=short["screen"])),
        "eight": (fixed[1],dict(top=prior["best"],check=prior["proof"])),
        "six": (fixed[0],None),
    }
    cases = {}
    for code, (old, recent) in questions.items():
        cases[code] = comparison(inputs, old, v, suggestions, recent)
        print(code, round(time.perf_counter()-start,3), flush=True)
    for code, j, m in [("six",0,"p6_0"),("eight",1,"p8_0")]:
        gain = cases[code]["candidates"][m]["gain"][-j]
        beta = math.log(inputs[j][0].N)-1.96
        assert abs(gain - samples[j][1]["wide_nodes"][0]["gain"]-beta) < .00051
        assert gain <= cases[code]["singles"][j]["top"]["upper"]+ins.GUARD
    data = dict(script_sha256=hashlib.sha256(Path(__file__).read_bytes()).hexdigest(),
                earlier_sha256=hashlib.sha256(options.earlier.read_bytes()).hexdigest(),
                readings=[x[1] for x in frames], cases=cases, seconds=time.perf_counter()-start)
    with options.output.open("x", encoding="utf8") as stream:
        json.dump(data, stream, allow_nan=False, default=lambda x:x.item())


if __name__ == "__main__":
    main()
