"""Open question 1 and the accuracy weights (the user, 2026-12-03: "when trapped like M2p_0, is the meter move, like the
wrongly considered sub-line of the root line, more likely than the right case?"). On the trap test's start of M2p_0 s83
(8 passive days, the tree the probing day starts from), with the first hour's questions as probe_cert.ask builds them:
  1. H (lower is better) of the trap, of the truth and of every open question's rival, against the trap; p_R, the
     chance the trap is wrong on that question (1/(1 + e^(H_R - H_lead))); and how many meters each tree has away from
     the truth (probe_cert.moved);
  2. for the cabinet-scale questions, where they lead: Algorithm 1's passes and end steps (S, 60 s per node MIQP)
     started from the rival, scored the same way. A single step can look unlikely while the tree it leads to is not.
Run from topology_study:
    python -B experiments/node_miqp/diagnostics/trap_values_check.py
Runs at commit 71769df or earlier: it reads probe_cert.moved, CABINET_SCALE and ask's passive rates, removed from the
probing day at OF (2026-12-19).
"""
from concurrent.futures import ProcessPoolExecutor
from dataclasses import replace
import json
import math

from ptid.method.identify import passes
from ptid.method.sets import canonical, lines_of
from ptid.runs import main_cases as mc, node_probe, node_probe2, probe_cert as P
from ptid.runs.node_study import Simulator, model_of, score

NAME = "main_edp_dev_M2p_0_n74_s83"


def setup():
    r = next(json.loads(x) for x in open("experiments/node_miqp/trap_ladder9.jsonl") if json.loads(x)["feeder"] == NAME)
    _, _, _, layout, draw, _, seed = NAME.split("_")
    f = replace(mc.make_main(layout, int(seed[1:]), int(draw), "dev"), hours=216)
    mc.probe_settings((12, 2000, 30000, 20000), (), "X240")
    data = Simulator(f).hours(0, f.hours-24)
    model = model_of(data)[0]
    start = node_probe2.on_leaves(canonical(tuple(C) for C in r["splits"]["1"]["start"]["tree"]), model)
    return f, data, model, start


def descend(T):
    """Where a tree leads: S's passes from it, then the end steps (root swap and polish, prune, the decided step)."""
    f, data, model, _ = setup()
    st = mc.arm_settings(mc.limits("mid"))["S"]
    lines, _, _, _ = passes(model, lines_of(T, model.leaves), lines_of(T, model.leaves), st)
    lines = node_probe2.finish(model, lines, 60.)[0]
    lines, _ = mc.prune(model, lines)
    lines, _ = node_probe2.decided(model, lines)
    return canonical(lines)


if __name__ == "__main__":
    f, data, model, lead = setup()
    true = canonical(f.truth()[0])
    up, _ = node_probe.participants(f)
    trees, _, rate = P.ask(model, lead, data, f.hours-24, 24, P.SECONDS, up=up)
    lead = trees["T"]
    H = {k: score(model, T) for k, T in trees.items()}
    h0, ht = H["T"], score(model, true)
    away = lambda T: P.moved(T, true, f.n)
    right = lambda T: mc.right_paths(T, f)[0]
    big = lambda T: {C for C in canonical(T) if len(C) >= P.CABINET_SCALE}
    print(f"M2p_0 s83, 8 passive days, the probing day's start (the trap): {right(lead)}/74 right, "
          f"{away(lead):.0f} meters away from the truth")
    print(f"the truth: H - H(trap) {ht-h0:+.2f}, so the chance the trap is wrong against the truth alone is "
          f"{1/(1+math.exp(ht-h0)):.2f}")
    print("\n| question | H - H(trap) | p_R | meters away from the truth: rival (trap) | kind |")
    print("| --- | ---: | ---: | ---: | --- |")
    open_q = sorted((k for k in trees if k != "T"), key=lambda k: H[k])
    for k in open_q:
        kind = "cabinet scale" if big(trees[k]) != big(lead) else "small"
        print(f"| {k} | {H[k]-h0:+.2f} | {1/(1+math.exp(min(50, H[k]-h0))):.2f} | {away(trees[k]):.0f} ({away(lead):.0f}) | {kind} |")
    cab = [k for k in open_q if big(trees[k]) != big(lead)]
    print(f"\nwhere the {len(cab)} cabinet-scale questions lead (S's passes and end steps from the rival):")
    with ProcessPoolExecutor(min(4, len(cab) or 1)) as pool:
        for k, T in zip(cab, pool.map(descend, [trees[k] for k in cab])):
            h = score(model, T)
            print(f"  {k}: the rival {H[k]-h0:+.2f} -> leads to H - H(trap) {h-h0:+.2f} (p {1/(1+math.exp(min(50, h-h0))):.2f}), "
                  f"{right(T)}/74 right, {away(T):.0f} meters away from the truth", flush=True)


def line_suspicion(model, trees, n, scale=None):
    """Which root lines are probably wrong (the user, 2026-12-03: "can our flip, meter or other questions identify a
    probable root line problem? then lay more emphasis on it and wash the wrong lines line by line"): for each line L of
    the leader of cabinet scale, the open questions whose rival does not hold L (a meter moved across it, a child
    flipped, L removed or replaced, a line added inside it), and P_L = 1 - prod (1 - p_R) over them, the chance that
    at least one of them finds L wrong. Returns [(P_L, L, [(question, p_R)])], most suspect first."""
    scale = P.CABINET_SCALE if scale is None else scale
    H = {k: score(model, T) for k, T in trees.items()}
    lead = canonical(trees["T"])
    out = []
    for L in lead:
        if len([i for i in L if i < n]) < scale:
            continue
        qs = [(k, 1/(1+math.exp(min(50, H[k]-H["T"])))) for k, T in trees.items()
              if k != "T" and (L not in set(canonical(T)) or any(set(C) < set(L) and C not in set(lead) for C in canonical(T)))]
        P_L = 1-math.prod(1-p for _, p in qs)
        out.append((P_L, L, sorted(qs, key=lambda x: -x[1])))
    return sorted(out, key=lambda x: -x[0])
