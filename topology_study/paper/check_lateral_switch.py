"""Check all four differences in the two M2p_1 s81 starting supports.

From topology_study, after check_window_change.py:
  python -B paper/check_lateral_switch.py --data-root ROOT --windows WINDOWS --output new.json

Vary only those four recorded differences. At the root of each fixed tree
we score one union. Do not continue a search, refit an entry price or change
an estimate. The reference tree enters agreement checks after scoring.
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
    children, completion, initialise_inputs, kept, ordered, tree, valid,
)
from check_fixed_scores import fit, measured, interval
from check_insertion_envelopes import dual_terms, sets_of, GUARD
from check_local_gaps import score_moves
from check_stopped_pairs import records


def admissible(a, threshold):
    """Only discard if K - g_+ g_+^T/(2h) is copositive with a guard."""
    u, v, x, b, z = a
    u = np.maximum(u, 0.)/math.sqrt(2*threshold)
    v = np.maximum(v, 0.)/math.sqrt(2*threshold)
    p = x*(1.-1.e-7)-u*u
    q = b-u*v
    r = z*(1.-1.e-7)-v*v
    return (p <= 0.) | (r <= 0.) | ((q < 0.) & (q*q >= p*r))


def exclude(model, frame, kids, threshold, width=15):
    """Use a blocked sum over all subsets, including all unions of 2 to d-1 children."""
    masks, coeff, slack = dual_terms(model, frame, kids)
    assert np.isfinite(coeff).all() and threshold > frame.gap+GUARD
    d = len(kids)
    assert d >= width >= 10
    size = 1 << width
    low = masks & (size-1)
    high = masks-low
    tail = np.arange(size, dtype=np.int64)
    # Repeated low masks have to be added before the subset transform.
    saved = []
    count = 0
    for prefix in range(0, 1 << d, size):
        used = (high & prefix) == high
        local = low[used]
        v = np.stack([np.bincount(local, weights=col, minlength=size) for col in coeff[used].T])
        for j in range(width):
            w = v.reshape(5, -1, 2, 1 << j)
            w[:, :, 1] += w[:, :, 0]
        take = admissible(v, threshold-frame.gap-GUARD)
        # For nonzero prefixes with at least two set bits no singletons occur.
        if prefix == 0:
            take[(tail & (tail-1)) == 0] = False
            count += size-width-1
            check = np.arange(1 << 10)
            check = check[np.bitwise_count(check) > 1]
            proposals = sets_of(kids, check)
            lo, _, _ = interval(model, frame, proposals, refine=False)
            assert np.all((lo < threshold) | take[check])
        elif prefix & (prefix-1) == 0:
            take[0] = False
            count += size-1
        else:
            count += size
        if prefix+size == 1 << d:
            take[-1] = False
            count -= 1
        if np.any(take):
            saved.append(prefix+tail[take])
    assert count == (1 << d)-d-2
    indices = np.concatenate(saved)
    assert np.all(np.bitwise_count(indices)>=2) and indices.max() < (1 << d)-1
    return indices, dict(d=d, count=count, threshold=threshold, passing=len(indices), slack=slack.tolist())


def compare(inp, fixed, base, frame, kids, masks):
    beta = math.log(inp[0].N)-1.96
    answer = []
    # Start with feasible values for the open supports. Only refit those
    # whose separate upper bound can still enter the 4.6 band.
    bound = []
    for j in range(0, len(masks), 512):
        groups = sets_of(kids, masks[j:j+512])
        lo, hi, _ = interval(inp[0], frame, groups, refine=False)
        bound.extend(zip(groups, lo, hi))
    cutoff = max(x[1] for x in bound)-4.6-5*GUARD
    left = [x for x in bound if x[2] >= cutoff]
    for j in range(0, len(left), 128):
        chunk = left[j:j+128]
        values = score_moves(inp, fixed, frame, [fixed|{x[0]} for x in chunk])
        for g, lower, upper in chunk:
            assert valid(fixed|{g})
            obj, gap, _ = values[fixed|{g}]
            raw = base["score"]-obj+beta
            assert lower-GUARD < raw < upper+GUARD
            answer.append((g, raw-frame.gap, raw+gap))
    answer.sort(key=lambda x: -x[1])
    assert all(a[2]+GUARD < answer[0][1] for a in answer[1:])
    band = [a for a in answer if a[1] > answer[0][2]-4.6+GUARD]
    assert len(band) and all(a[2]+GUARD < answer[0][1]-4.6 for a in answer[len(band):])
    screened = [u for _, _, u in bound if u < cutoff]
    return band, len(left), max([0.]+screened+[a[2] for a in answer[len(band):]])


def subset(code, old):
    changes = [
        ({frozenset([0,1,2])}, {frozenset([0,1])}),
        ({frozenset([46,47])}, {frozenset([45,46,47])}),
        (set(), {frozenset([48,53,54,55,56,57])}),
        (set(), {frozenset([58,59])}),
    ]
    groups = old
    for j, (remove, add) in enumerate(changes):
        if code & (1 << j):
            assert remove <= groups and not add & groups
            groups = groups - remove | add
    assert valid(groups)
    return groups


def case(inp, fixed, s, x):
    v, y = frozenset(range(inp[0].n)), inp[3]
    kids = children(fixed, v)[v]
    base, frame = fit(*inp, fixed)
    beta = math.log(inp[0].N)-1.96
    assert x > s and valid(fixed|{x,s}) and not {x,s} & fixed
    for g in (x, s):
        assert g == frozenset.union(*(u for u in kids if u <= g))
    values = {}
    for key, g in {"small":s, "merged":x}.items():
        record, _ = fit(*inp, fixed|{g})
        values[key] = dict(h=record["score"], gap=record["gap"], parts=record["parts"],
                           raw=base["score"]-record["score"]+beta)
    threshold = max(z["raw"] for z in values.values())-frame.gap-4.7
    masks, stats = exclude(inp[0], frame, kids, threshold)
    near, number, cap = compare(inp, fixed, base, frame, kids, masks)
    stats.update(refits=number, discarded=max(cap, threshold))
    assert stats["discarded"]+GUARD < near[0][1]-4.6
    leader = fit(*inp, fixed|{near[0][0]})[0]
    assert abs(base["score"]-leader["score"]+beta-near[0][1]) < GUARD
    outcomes = []
    for line, lower, upper in near:
        added = fixed|{line}
        good = completion(added, y, v)
        assert good is not None
        outcomes.append(dict(group=sorted(line), raw=lower, upper=upper, k=kept(added,y,v),
                             ceiling=len(good[0])))
    return dict(fixed=list(map(sorted,ordered(fixed))), k=kept(fixed,y,v), h=base["score"],
                gap=base["gap"], proof=stats, near=outcomes, **values)


def main():
    if not __debug__:
        raise RuntimeError("Run with assertions enabled")
    ap = argparse.ArgumentParser(description=__doc__)
    ap.add_argument("--data-root", required=True, type=Path)
    ap.add_argument("--windows", required=True, type=Path)
    ap.add_argument("--output", required=True, type=Path)
    ap.add_argument("--progress", type=Path)
    opt = ap.parse_args()
    for p in (opt.output, opt.progress):
        if p and p.exists():
            raise FileExistsError(p)
    initialise_inputs(opt.data_root)
    windows = json.loads(opt.windows.read_bytes())
    old = tree(windows["cases"]["six"]["old"])
    assert subset(15, old) == tree(windows["cases"]["eight"]["old"])
    start = time.perf_counter()
    short = frozenset([58,59,60])
    long = frozenset(windows["cases"]["eight"]["candidates"]["p8_0"]["groups"][0])
    samples = [f for f, *_ in records() if "M2p_1" in f.name and f.seed == 81]
    assert len(long) == 51 and [f.hours for f in samples] == [144,192]
    rows = []
    for i, f in enumerate(samples):
        inp, info, *_ = measured(f, None, "passive", None)
        assert info["obs_sha256"] == windows["readings"][i]["obs_sha256"]
        for code in (15, 7, 8, 0, 14, 6, 13, 5, 12, 4, 11, 3, 10, 2, 9, 1):
            result = case(inp, subset(code, old), short, long)
            top = result["near"][0]
            if code in (0,15):
                other = windows["cases"]["six" if code == 0 else "eight"]["singles"][i]["top"]
                assert top["group"] == other["winner"]
                assert abs(top["raw"]-other["lower"]) < GUARD
            result.update(hours=f.hours, code=code)
            rows.append(result)
            if opt.progress:
                with opt.progress.open("a", encoding="utf8") as out:
                    print(json.dumps(result, allow_nan=False, default=lambda x:x.item()), file=out)
            print(f.hours, code, result["proof"]["d"], len(top["group"]), round(top["raw"], 5),
                  top["ceiling"], len(result["near"]), round(time.perf_counter()-start, 2), flush=True)
    assert len(rows)==32
    summary = dict(script_sha256=hashlib.sha256(Path(__file__).read_bytes()).hexdigest(),
                   windows_sha256=hashlib.sha256(opt.windows.read_bytes()).hexdigest(),
                   cases=rows, seconds=time.perf_counter()-start)
    with opt.output.open("x", encoding="utf8") as out:
        json.dump(summary, out, allow_nan=False, default=lambda x:x.item())


if __name__ == "__main__":
    main()
