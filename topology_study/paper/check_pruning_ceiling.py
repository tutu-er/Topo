"""Sharp agreement ceilings under terminal pruning and fixed local score tests.

Run after check_agreement_one.py from topology_study:
  python -B paper/check_pruning_ceiling.py --data-root ROOT --pruning FILE --one FILE --output new.json

Four explicit witnesses prove attainment after excluding the one-meter
agreement set. These are reference-dependent statements, not an estimator.
For the residual six-day case, also price the entire one-meter neighbourhood
of the estimate and compare edge subdivision to direct reattachment.
"""

from __future__ import annotations

import argparse
from collections import Counter
from itertools import combinations
import json
from pathlib import Path

import check_agreement_one as one
from check_cabinet_derivations import initialise_inputs, kept, ordered, tree, valid
import check_fixed_scores as scores
from check_local_gaps import score_moves
import check_reference_pruning as pruning
from check_stopped_pairs import records


def two_meter_witness(case, y):
    """Witnesses found by trying attachments to lines marked by the pruning test."""
    if case == "M1_1 s82":
        return y-{frozenset([20, 21, 22])}
    instructions = {
        "M2p_1 s81": ((19, 20), ([49, 50, 51, 52],)*2),
        "M2p_1 s83": ((26, 27), ([19, 20, 21], [71, 72, 73])),
        "eight M2p_1 s81": ((21, 60), ([49, 50, 51, 52],)*2),
    }
    meters, destinations = instructions[case]
    assert all(frozenset(d) in y for d in destinations)
    moves = list(zip(meters, map(frozenset, destinations), strict=True))
    groups = ((s-set(meters)) | {i for i, d in moves if d <= s} for s in y)
    return frozenset(g for g in groups if len(g)>1)


def endpoint(y, result):
    return (y-tree(result["missing"])) | tree(result["added"])


def verify(inp, y, v, t):
    """Directly fit the proposed tree, every one-line deletion, and the reference."""
    assert valid(t) and all(g < v and len(g) >= 2 for g in t)
    base = scores.fit(*inp, y)[0]
    ref = scores.fit(*inp, t)[0]
    margins = []
    for g in ordered(t):
        cost = scores.fit(*inp, t-{g})[0]
        price = pruning.price(t, g, v)[1]
        margin = cost["score"]-ref["score"]-price
        assert margin > ref["gap"]+cost["gap"]+one.GUARD
        margins.append(margin)
    return dict(added=pruning.supports(t-y), removed=pruning.supports(y-t), kept=kept(t, y, v),
                lines=len(t), least=min(margins), delta=ref["score"]-base["score"])


def polish(t, v, i):
    """Direct placements specified by node_probe2.move at 49e9c13."""
    masks = [s-{i} for s in t]
    for dest in [None, *masks]:
        changed = (s | {i} if dest is not None and dest <= s else s for s in masks)
        yield frozenset(g for g in changed if 2 <= len(g) < len(v))


def around_x(inp, y, v, x):
    """Compare every direct reattachment with all inverse one-label restrictions."""
    base, frame = scores.fit(*inp, x)
    values = {x:(base["score"], base["gap"])}
    direct, owners = set(), {}
    for i in sorted(v):
        neighborhood = one.lifts(x, v, i)
        moves = set(polish(x, v, i))
        assert moves <= set(neighborhood)
        direct.update(moves)
        for t in neighborhood:
            owners.setdefault(t, []).append(i)
        todo = [t for t in neighborhood if t not in values]
        if todo:
            batch = score_moves(inp, x, frame, todo)
            values.update({t:(a, g) for t, (a,g,_) in batch.items()})
    direct.discard(x)
    assert y not in direct and owners[y] == [70]
    assert set(owners) == set(values)
    ranked = sorted(values, key=lambda t: values[t][0])
    assert ranked[0] == y and ranked[1] == x
    assert min(values[t][0]-values[t][1] for t in ranked[2:]) > values[x][0]+one.GUARD

    def describe(t):
        value, error = values[t]
        assert abs(scores.fit(*inp, t)[0]["score"]-value) < 1.e-5
        return dict(removed=pruning.supports(x-t), added=pruning.supports(t-x), owners=owners[t],
                    gap=error+base["gap"], delta=value-base["score"], kept=kept(t, y, v))

    # Price all valid support families using just the common lines and the differences.
    a, = y-x-{frozenset([67, 68, 69, 70])}
    u = frozenset([67, 68, 69, 70])
    b = a | {70}
    common = x & y
    assert x == common | {b} and y == common | {a,u}
    assert frozenset([67,68,69]) in common
    assert common | {a} in direct
    table = []
    for size in range(4):
        for flags in combinations("AXU", size):
            t = common | {dict(A=a, X=b, U=u)[k] for k in flags}
            if not valid(t):
                continue
            fit = scores.fit(*inp, t)[0]
            table.append(dict(subset="".join(flags), kept=kept(t, y, v),
                              gap=fit["gap"]+base["gap"], delta=fit["score"]-base["score"]))
    assert len(table) == 6
    return dict(supports=table, moves=len(direct), lifts=len(values)-1, reference=describe(y),
                alternative=describe(ranked[2]), best_move=describe(min(direct, key=lambda t:values[t][0])),
                via=describe(common | {a}), max_error=max(g for h,g in values.values()))


def main():
    if not __debug__:
        raise RuntimeError("Run with assertions enabled")
    parser = argparse.ArgumentParser(description=__doc__)
    for key in ("pruning","one","data-root","output"):
        parser.add_argument("--"+key, type=Path, required=True)
    args = parser.parse_args()
    if args.output.exists():
        raise FileExistsError(args.output)
    prev = json.loads(args.pruning.read_bytes())
    near = json.loads(args.one.read_bytes())
    assert near["pruning_sha256"] == pruning.sha(args.pruning)
    assert near["script_sha256"] == pruning.sha(one.__file__)
    assert prev["script_sha256"] == pruning.sha(pruning.__file__)
    alternatives = {r["case"]:r for r in near["cases"]}
    assert len(alternatives) == len(near["cases"]) == len(prev["cases"]) == 96
    initialise_inputs(args.data_root)
    results = []
    for (f, xd, xdg, ts), row in zip(records(), prev["cases"], strict=True):
        case = row["case"]
        local = alternatives[case]
        assert local["digest"] == row["digest"]
        n = row["n"]
        v = frozenset(range(n))
        y = ts["Y"]
        endpoints = row["estimates"]
        estimates = {t:a["assessed"]["kept"] for t, a in endpoints.items()}
        assert (n == estimates["XD"]) == (n == estimates["XDG"])
        bad = [z for z in row["certificate"] if z["margin"] < 0.]
        assert bool(row["pruned"]["steps"]) == bool(bad)
        child = sum(a["wrong"] for a in row["matching"])
        cause = ("prune" if bad else "meter" if local["lower"] else "child" if child
                 else "exact" if estimates["XD"] == n else "residual")
        item = dict(case=case, n=n, hours=row["hours"], accepted=not bad, estimates=estimates,
                    cheaper_meter=local["lower"], cheaper_child=child, first=cause)
        if bad or cause == "residual":
            inp, scale, *_ = scores.measured(f, None, "passive", None)
            assert scale["obs_sha256"] == row["digest"] and y == inp[3]
            if cause == "residual":
                assert case == "M2p_0 s81"
                x = tree(xd["tree"])
                assert x == endpoint(y, endpoints["XD"]["assessed"])
                assert local["best"]["meters"] == [70]
                assert x == (y-tree(local["best"]["removed"])) | tree(local["best"]["added"])
                item.update(neighborhood=around_x(inp, y, v, x))
            else:
                if "stable" in local:
                    info = local["stable"]
                    t = (y-tree(info["removed"])) | tree(info["added"])
                    deficit = 1
                else:
                    assert local["rejected"] == local["candidates"] and local["exclusion"] < 0.
                    t = two_meter_witness(case, y)
                    deficit = 2
                proof = verify(inp, y, v, t)
                assert proof["kept"] == n-deficit
                if deficit == 1:
                    assert abs(proof["delta"]-info["delta"]) < 1.e-5
                    assert abs(proof["least"]-local["least"]) < 1.e-5
                item.update(witness=proof)
                print(case, deficit, round(proof["least"],5),round(proof["delta"],5), flush=True)
        item["ceiling"] = item["witness"]["kept"] if bad else n
        assert max(estimates.values()) <= item["ceiling"]
        results.append(item)
    print(Counter((r["hours"], r["first"], r["n"]-r["ceiling"]) for r in results))
    print(sum(r["ceiling"] for r in results))
    output = dict(cases=results, script_sha256=pruning.sha(__file__),
                  pruning_sha256=pruning.sha(args.pruning), one_sha256=pruning.sha(args.one))
    with args.output.open("x", encoding="utf8") as file:
        json.dump(output, file, default=lambda a:a.item(), allow_nan=False)


if __name__ == "__main__":
    main()
