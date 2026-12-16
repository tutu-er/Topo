"""Phase R's R6 (EXPERIMENTS.md, phase R second part, pre-registered 2026-12-16): the unmetered load's place criterion.
For a tree with the load (leaf n), every candidate place of the load is scored, places with the same path (the same
lines carry the load) are merged into one place (its H the lowest of its trees), the chosen place is the lowest, and
four criteria decide it from the gaps g_j = H_j - H_chosen of the J other places (J counted before any score filter):
  (i)   g_min >= m;
  (ii)  g_min >= m + ln 50 (node_probe2.PLACE_MARGIN, the method now);
  (iii) g_min >= m + ln J;
  (iv)  -ln sum_j exp(-g_j) >= m.
Two candidate sets, each read apart:
  S1  Algorithm 1's single-leaf relocations: the tree itself and the load moved to the root or directly under any line
      of the tree (node_probe2.meter_options for the load's leaf, as node_probe2.load_place);
  S2  the expanded set with the copy structures: the plain places of the tree's meter lines (identify.load_options:
      under any line, under the trunk, at the PCC) and the copy of every line, the load between M + s and M
      (load_copy_calibration.py), with the tree itself.
A place's path is the set of meter groupings of the lines that hold the load: the copy of a line has its line's own
path, and the PCC the trunk's (the empty path). A decision is right when the chosen path is the true one
(f.truth_leaves()), wrong when it is not.
Part 1 (`part1`): on the TRUE tree with the load of E5's twins (seeds 81-82, A1, M1, A2p, two draws each; the load at
the cabinet's bus, a lateral's end or the board; 5% and 10%), the meters' noise drawn DRAWS times as
load_copy_calibration.py draws it (draw 0 as simulated).
Part 2 (`part2`): on the trees of a main_cases --hidden run's arm (VAL0's 8 + 0 trees of the same twins): the arm's
lines rebuilt from its tree (meter groupings) and its source path; a twin whose gate left the load out has no place.
Read only. Run from topology_study:
    python -B experiments/node_miqp/diagnostics/place_criteria.py part1 OUT.jsonl [--seeds 81,82] [--draws 4]
        [--workers W]
    python -B experiments/node_miqp/diagnostics/place_criteria.py part2 OUT.jsonl ROWS.jsonl [--arm VAL0] [--workers W]
One row per twin (and draw) with both sets' places and each criterion's decision; place_report.py-style tallies are
printed at the end (`summary`)."""
import argparse
import json
import math
import sys
from collections import Counter
from concurrent.futures import ProcessPoolExecutor, as_completed
from pathlib import Path

import numpy as np

sys.path.insert(0, str(Path(__file__).resolve().parent))

SHIFT = 10**6                # load_copy_calibration.py: each draw reads the meters' noise streams this far apart
LAYOUTS = ("A1", "M1", "A2p")
CRITERIA = ("i", "ii", "iii", "iv")


def path_of(tree, n):
    """The load's path: the meter groupings of the lines that hold leaf n (a frozenset of tuples)."""
    return frozenset(tuple(i for i in C if i != n) for C in tree if n in C)


def meter_tree_of(tree, n):
    """The tree's meter lines (two meters or more), canonical."""
    from ptid.method.sets import canonical
    return canonical(g for g in (tuple(i for i in C if i != n) for C in tree) if len(g) >= 2)


def s1(tree, n, leaves):
    """S1: {name: tree}: the tree and the load moved to the root or directly under any line (node_probe2.meter_options)."""
    from ptid.method.sets import canonical
    from ptid.runs.node_probe2 import meter_options
    tree = canonical(tree)
    out = {"tree": tree}
    for dest, T in meter_options(tree, n, leaves):
        out[f"to {'root' if dest is None else list(dest)}"] = canonical(T)
    return out


def s2(tree, n):
    """S2: {name: tree}: the tree, the plain places of its meter lines (identify.load_options) and every line's copy."""
    from ptid.method.identify import load_options
    from ptid.method.sets import canonical
    mt = meter_tree_of(tree, n)
    out = {"tree": canonical(tree)}
    for D, o in load_options(mt, n):
        out[f"plain {D if D in (None, 'pcc') else list(D)}"] = canonical(o)
    for M in mt:                        # the load between M + s and M: M keeps its line, s joins every line above M
        out[f"copy {list(M)}"] = canonical([(*C, n) if set(M) < set(C) else C for C in mt]+[(*M, n), M])
    return out


def places(H, trees, n):
    """Merge candidates by path: {path: (H, names)}, each place's H the lowest of its trees."""
    out = {}
    for k, T in trees.items():
        p = path_of(T, n)
        h, names = out.get(p, (math.inf, []))
        out[p] = (min(h, H[k]), names+[k])
    return out


def decide(gaps, m):
    """Each criterion's decision from the other places' gaps (all >= 0; J = their count)."""
    J = len(gaps)
    if J == 0:
        return {c: True for c in CRITERIA}, dict(J=0, g_min=None, agg=None)
    g = np.asarray(gaps, float)
    g_min = float(g.min())
    agg = float(-(np.log(np.sum(np.exp(-(g-g_min))))-g_min))      # -ln sum exp(-g_j), stable
    return ({"i": g_min >= m, "ii": g_min >= m+math.log(50), "iii": g_min >= m+math.log(J), "iv": agg >= m},
            dict(J=J, g_min=round(g_min, 3), agg=round(agg, 3)))


def evaluate(model, tree, n, true_path, m):
    """Both sets on one tree: the chosen place, right or wrong, J, g_min, the aggregate and each criterion's decision."""
    from ptid.method.model import Fitter
    cands = {"S1": s1(tree, n, model.leaves), "S2": s2(tree, n)}
    fit = Fitter(model, [C for d in cands.values() for T in d.values() for C in T])
    H = {(s, k): fit.crit(T)*model.N/2 for s, d in cands.items() for k, T in d.items()}
    out = {}
    for s, d in cands.items():
        P = places({k: H[(s, k)] for k in d}, d, n)
        chosen = min(P, key=lambda p: P[p][0])
        gaps = sorted(P[p][0]-P[chosen][0] for p in P if p != chosen)
        dec, stats = decide(gaps, m)
        right = chosen == true_path
        true_gap = None if true_path not in P or right else round(P[true_path][0]-P[chosen][0], 3)
        out[s] = dict(stats, right=right, chosen=sorted(map(list, chosen)), names=P[chosen][1][:4],
                      true_in=true_path in P, true_gap=true_gap, candidates=len(d),
                      gaps=[round(x, 3) for x in gaps[:5]], decided=dec)
    return out


def twins(seeds, layouts=LAYOUTS):
    from ptid.runs import main_cases as mc
    return list(mc.hidden_instances(tuple(seeds), layouts, 2, "dev", controls=False))


def describe(f):
    place, share, kind = f.hidden
    return dict(case=f.name, n=f.n, layout=f.name.split("_")[3] if f.name.startswith("main_edp_") else None,
                place=place, share=share, kind=kind)


def job1(args):
    """Part 1: one twin and noise draw, on the true tree with the load."""
    from ptid.method.sets import canonical
    from ptid.runs.node_study import M, Simulator, model_of
    f, draw = args
    sim = Simulator(f)
    if draw:
        read = sim.meters.read
        sim.meters.read = lambda hour0, *a, _r=read, _s=draw*SHIFT: _r(hour0+_s, *a)
    model, gate = model_of(sim.hours(0, f.hours), load=True)
    true = canonical(f.truth_leaves())
    tp = path_of(true, f.n)
    return dict(describe(f), part=1, draw=draw, gate=bool(gate), m=M, true_path=sorted(map(list, tp)),
                **evaluate(model, true, f.n, tp, M))


def lines_of_arm(arm, n):
    """An arm's lines with the load, from its tree (meter groupings) and its source path; None without the load."""
    src = arm.get("source")
    if not src:
        return None
    path = {tuple(g) for g in src["path"]}
    tree = [tuple(C) for C in arm["tree"]]
    lines = [(*C, n) if C in path else C for C in tree]
    lines += [(*g, n) for g in path if g not in set(tree)]      # a one-meter line or a copy's lower half
    return lines


def job2(args):
    """Part 2: one twin's arm tree (VAL0's 8 + 0), its own data."""
    from ptid.method.sets import canonical
    from ptid.runs import main_cases as mc
    from ptid.runs.node_study import M, Simulator, model_of
    row, arm_name = args
    f = mc.case_of(row["feeder"])
    arm = row["arms"][arm_name]
    lines = lines_of_arm(arm, f.n)
    base = describe(f)
    if lines is None:
        return dict(base, part=2, arm=arm_name, modelled=False, gate=arm.get("gate"))
    model, gate = model_of(Simulator(f).hours(0, f.hours), load=True)
    tp = path_of(canonical(f.truth_leaves()), f.n)
    return dict(base, part=2, arm=arm_name, modelled=True, gate=arm.get("gate"), m=M,
                true_path=sorted(map(list, tp)), logged_path=arm["source"]["path"],
                logged_gap=arm["source"].get("gap"), **evaluate(model, canonical(lines), f.n, tp, M))


def summary(rows):
    """Per set and criterion: decided right, decided wrong, undecided (and how many were not modelled)."""
    out = {}
    done = [r for r in rows if r.get("modelled", True) and "S1" in r]
    for s in ("S1", "S2"):
        for c in CRITERIA:
            t = Counter("right" if r[s]["decided"][c] and r[s]["right"] else "wrong" if r[s]["decided"][c]
                        else "undecided" for r in done)
            out[f"{s} ({c})"] = dict(right=t["right"], wrong=t["wrong"], undecided=t["undecided"])
        out[f"{s} chosen right"] = sum(r[s]["right"] for r in done)
    out["evaluations"] = len(done)
    out["not modelled"] = sum(not r.get("modelled", True) for r in rows)
    return out


def main(argv):
    ap = argparse.ArgumentParser()
    ap.add_argument("part", choices=("part1", "part2"))
    ap.add_argument("out")
    ap.add_argument("rows", nargs="?")
    ap.add_argument("--seeds", default="81,82")
    ap.add_argument("--draws", type=int, default=4)
    ap.add_argument("--arm", default="VAL0")
    ap.add_argument("--workers", type=int, default=1)
    ap.add_argument("--only", default="", help="cases to run (comma-separated substrings; smoke tests)")
    a = ap.parse_args(argv)
    if a.part == "part1":
        fs = twins([int(s) for s in a.seeds.split(",")])
        if a.only:
            fs = [f for f in fs if any(s in f.name for s in a.only.split(","))]
        jobs, fn = [(f, d) for d in range(a.draws) for f in fs], job1
    else:
        rows = [json.loads(line) for line in open(a.rows, encoding="utf-8") if line.strip()]
        rows = [r for r in rows if r.get("feeder", {}).get("hidden") and a.arm in r.get("arms", {})]
        if a.only:
            rows = [r for r in rows if any(s in r["feeder"]["name"] for s in a.only.split(","))]
        jobs, fn = [(r, a.arm) for r in rows], job2
    out = []
    Path(a.out).unlink(missing_ok=True)
    with ProcessPoolExecutor(a.workers) as pool, open(a.out, "a", encoding="utf-8") as fh:
        for fut in as_completed([pool.submit(fn, j) for j in jobs]):
            try:
                row = fut.result()
            except Exception as e:                  # every job is reported: a failed one is written as failed
                row = dict(failed=repr(e))
            out.append(row)
            fh.write(json.dumps(row, default=lambda x: x.item() if hasattr(x, "item") else str(x))+"\n")
            fh.flush()
            print({k: row.get(k) for k in ("case", "draw", "failed")},
                  {s: (row[s]["right"], row[s]["J"], row[s]["g_min"], row[s]["agg"]) for s in ("S1", "S2")
                   if s in row}, flush=True)
    print(json.dumps(summary(out), indent=1), flush=True)
    print("failed", sum("failed" in r for r in out), "of", len(out), flush=True)


if __name__ == "__main__":
    main(sys.argv[1:])
