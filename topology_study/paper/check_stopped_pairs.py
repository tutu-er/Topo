"""Verify the one-versus-two-line comparisons at the unchanged final passes.

From topology_study, using the score and insertion audit summaries as input:
  python -B paper/check_stopped_pairs.py --data-root ROOT --scores SCORES \
      --insertions INSERTIONS --output new.json

All 96 matched development inputs, each with the XD and XDG stopping trees.
Checks only sibling insertions at one original junction. The price is
the wide-node charge plus beta per line, without a numerical tolerance.
"""
from __future__ import annotations

import argparse
import hashlib
import json
import math
from pathlib import Path
import platform
import time

import numpy as np

import check_fixed_scores as scores
import check_insertion_envelopes as insert
import check_sibling_bounds as joint
from check_cabinet_derivations import cabinets, completion, initialise_inputs, kept, ordered, valid


def all_small(m, h):
    """At most nine children. Compute the joint upper bound for every pair."""
    masks = np.arange(1 << m.d)
    sizes = np.bitwise_count(masks)
    masks = masks[(sizes >= 2) & (sizes <= m.d-2)]
    i, j = np.nonzero((masks[:, None] > masks[None, :]) & ((masks[:, None] & masks) == 0))
    s, t = masks[i], masks[j]
    c, k = joint.joint_matrices(m, s, t)
    upper = joint.four_box(c, k)
    hits = upper > h-insert.GUARD
    return dict(d=m.d, pairs=len(s), best_bound=float(upper.max())), list(zip(s[hits], t[hits], upper[hits]))


def detailed(inp, fixed, pair):
    """Compare the two fitted lines with the two true cabinets, when compatible."""
    model, _, _, y, _ = inp
    v = frozenset(range(model.n))
    cabs = cabinets(y)
    fit, value = scores.fit(*inp, fixed | pair)
    keep, _ = completion(fixed | pair, y, v)
    d = dict(ceiling=len(keep), kept=kept(fixed | pair, y, v), true=len(pair & cabs))
    if len(cabs) == 2 and not cabs & fixed and valid(fixed | cabs):
        compare, _ = scores.fit(*inp, fixed | cabs)
        diffs = scores.diff(compare, fit)
        d.update(truth=list(map(sorted, ordered(cabs))), versus_true=diffs,
                 true_kept=kept(fixed | cabs, y, v), true_is_reference=fixed | cabs == y)
    return d


def test_node(inp, fixed, base, frame, kids, single):
    m = joint.moments(inp[0], frame, kids)
    d = m.d
    beta = math.log(inp[0].N)-1.96
    p = scores.entry_cost(inp[0], d) - 5e-8*inp[0].N
    # Strictly below either two prices or the best single plus a price.
    raw_cut = 2*p-.01
    if single:
        assert single["best"]["lower"] > p
        raw_cut = single["best"]["lower"] + p - .05
        # A known second paid sibling gives a much tighter lower bound.
        bs = frozenset(single["best"]["winner"])
        b2 = frozenset(single["second"]["selected"] or [])
        if b2 and not b2 & bs and b2 == frozenset().union(*(k for k in kids if k <= b2)):
            pair = frozenset([bs, b2])
            rec = scores.fit(*inp, fixed | pair)[0]
            witness = base["score"] - base["gap"] + 2*beta-rec["score"]
            raw_cut = max(raw_cut, witness-insert.MARGIN-.1)
    if d <= 9:
        proof, remain = all_small(m, raw_cut)
    else:
        proof, remain = joint.prove(m, raw_cut, 6)
    total = (3**d - 2*(2**d+d*2**(d-1))+1+d+d*d)//2
    assert proof["pairs"] == total
    finalists = []
    for a, b, upper in remain:
        pair = frozenset(insert.sets_of(kids, [a, b]))
        assert len(pair) == 2 and valid(fixed | pair)
        rec = scores.fit(*inp, fixed | pair)[0]
        gain = base["score"] + 2*beta-rec["score"]
        assert gain <= upper + frame.gap + insert.GUARD
        finalists.append(dict(groups=list(map(sorted, ordered(pair))), lower=gain-base["gap"], upper=gain+rec["gap"]))
    finalists.sort(key=lambda x: -x["lower"])
    upper = max([raw_cut+frame.gap]+[q["upper"] for q in finalists])
    target = single["best"]["lower"]+p if single else 2*p
    result = dict(d=d, pairs=total, refits=len(remain), upper=upper, price=p, cut=raw_cut, switch=target)
    if d > 9:
        result["proof"] = proof
    if upper < target-insert.GUARD:
        return result
    assert finalists and finalists[0]["lower"] > target + insert.GUARD
    if single:
        assert finalists[0]["lower"] > single["best"]["upper"]+p+insert.GUARD
    assert finalists[0]["lower"] > max([raw_cut+frame.gap]+[q["upper"] for q in finalists[1:]])+insert.GUARD
    x, y = (frozenset(g) for g in finalists[0]["groups"])
    report = detailed(inp, fixed, frozenset([x,y]))
    report["interaction"] = joint.contrast(inp, fixed, x, y)
    if single:
        report["retains_single"] = single["best"]["winner"] in finalists[0]["groups"]
        report["two_steps"] = single["second"]["kept"]
    if finalists[0]["lower"]-raw_cut > insert.MARGIN+frame.gap+insert.GUARD:
        near = []
        for f in finalists:
            if f["lower"] > finalists[0]["upper"]-insert.MARGIN+insert.GUARD:
                z = frozenset(frozenset(g) for g in f["groups"])
                f["kept"] = kept(fixed|z, inp[3], frozenset(range(inp[0].n)))
                near.append(f)
            else:
                assert f["upper"] < finalists[0]["lower"]-insert.MARGIN-insert.GUARD
        report.update(near=len(near), least=min(t["kept"] for t in near), most=max(t["kept"] for t in near))
    result.update(leader=report, surviving=finalists)
    return result


def records():
    for f, _, row, xdg, trees, *_ in scores.instances():
        yield f, row["arms"]["XD"], xdg, trees
    for f, row, xdg, trees in scores.eight_day_cases():
        yield f, row["arms"]["XD"], xdg, trees


def one_record(f, xd, xdg, trees, data, positive):
    rec = data[f.hours, f.name]
    key = ("eight " if f.hours == 192 else "") + rec["case"]
    v = frozenset(range(f.n))
    inp, scale, *_ = scores.measured(f, None, "passive", None)
    digest = rec["scale"] if f.hours == 192 else rec["passive"]["scale"]
    assert digest["obs_sha256"] == scale["obs_sha256"]
    if key in positive:
        assert positive[key]["digest"] == scale["obs_sha256"]
    seen = {}
    checks = {}
    for tag, arm in [("XDG", xdg), ("XD", xd)]:
        fixed, _, nodes = scores.check_last(arm, v)
        single = positive.get(key) if tag == "XDG" else None
        old = rec["stop" if tag == "XDG" else "xd_stop"]
        assert bool(single) == bool(old["wide"] and old["wide"]["first"])
        if tag == "XD":
            assert bool(rec["xd_stop"]["same"]) == (fixed in seen)
        if fixed in seen:
            checks[tag] = seen[fixed]
            continue
        base, frame = scores.fit(*inp, fixed)
        if tag == "XDG":
            assert fixed == trees["F"]
        tests = []
        for parent, kids in nodes.items():
            if len(kids) >= 4:
                node = test_node(inp, fixed, base, frame, kids, single if len(kids) > 9 else None)
                tests.append(dict(parent=sorted(parent), **node))
        seen[fixed] = dict(nodes=tests, kept=kept(fixed, trees["Y"], v))
        checks[tag] = seen[fixed]
    return dict(case=key, hours=f.hours, name=f.name, digest=scale["obs_sha256"],
                same=len(seen) == 1, tests=checks)


def main():
    if not __debug__:
        raise RuntimeError("Run with assertions enabled")
    ap = argparse.ArgumentParser(description=__doc__)
    for k in ("scores", "insertions", "data-root"):
        ap.add_argument("--"+k, type=Path, required=True)
    ap.add_argument("--output", type=Path)
    args = ap.parse_args()
    if args.output and args.output.exists():
        ap.error("choose a new path for --output")
    initialise_inputs(args.data_root)
    old, comp = [json.loads(p.read_bytes()) for p in (args.scores, args.insertions)]
    data = {(d, r["name"]): r for d, array in [(144, old["cases"]), (192, old["eight"])] for r in array}
    positive = {r["case"]: r for r in comp["cases"]}
    assert len(positive) == 7 and len(data) == 96
    for src, obj in [(scores, old), (insert, comp)]:
        assert obj["script_sha256"] == hashlib.sha256(Path(src.__file__).read_bytes()).hexdigest()
    rows = []
    start = time.perf_counter()
    for f, xd, xdg, ts in records():
        print(len(rows)+1, f.hours, f.name, end=" ", flush=True)
        rec = one_record(f, xd, xdg, ts, data, positive)
        rows.append(rec)
        wins = [(tag, n["d"], n["leader"]["kept"])
                for tag, r in rec["tests"].items() for n in r["nodes"] if "leader" in n]
        print(wins, round(time.perf_counter()-start, 2), flush=True)
    assert len(rows) == 96 and sum(x["same"] for x in rows) == 82
    for group in ("XD", "XDG"):
        tests = [n for r in rows for n in r["tests"][group]["nodes"]]
        print(group, len(tests), sum(n["pairs"] for n in tests), sum("leader" in n for n in tests))
    if args.output:
        result = dict(python=platform.python_version(), numpy=np.__version__, cases=rows,
                      script_sha256=hashlib.sha256(Path(__file__).read_bytes()).hexdigest(),
                      sibling_sha256=hashlib.sha256(Path(joint.__file__).read_bytes()).hexdigest())
        with args.output.open("x", encoding="utf8") as stream:
            json.dump(result, stream, indent=1, allow_nan=False, default=lambda x: x.item())
            stream.write("\n")


if __name__ == "__main__":
    main()
