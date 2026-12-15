"""Verify the one-line score and agreement bounds in procedure.tex.

From topology_study in the study environment:
  python -B paper/check_insertion_envelopes.py --data-root ROOT --output new.json

The seven positive last-pass tests from check_fixed_scores.py and the adverse
25-child example are fixed in advance. A separate check reconstructs the older
20-child diagnostic with its original power factor. No identification or MIQP.
The largest proof covers 2**25 - 27 unions, streamed in blocks.
"""

from __future__ import annotations

import argparse
import hashlib
import json
import math
import platform
from dataclasses import replace
from pathlib import Path

import numpy as np

from check_cabinet_derivations import (
    cabinets, children, completion, initialise_inputs, kept, ordered, scans, valid,
)
from check_fixed_scores import (
    BOUND, PATHS, check_last, eight_day_cases, entry_cost, fit, instances, interval, measured, rectangle,
)

MARGIN = 4.6
# Allow numerical slack well beyond the direct and reconstructed score differences.
GUARD = 1e-5


def sets_of(kids, masks):
    return [frozenset.union(*(k for j, k in enumerate(kids) if int(m) >> j & 1)) for m in masks]


def dual_terms(model, fr, kids):
    d = len(kids)
    assert all(a in fr.family for a in kids) and BOUND == 1.
    z = np.zeros((d, model.n))
    for j, k in enumerate(kids):
        z[j, list(k)] = 1.
    w = z - model.gamma * z.mean(1, keepdims=True)
    f = np.stack([p @ z.T for p in (model.Pt, model.Qt)], axis=2) * (2. / math.sqrt(model.sigma2))
    diag = np.einsum("ti,tij->ij", fr.r.reshape(model.Yt.shape) @ w.T, f)
    i, j = np.triu_indices(d, 1)
    # Columns of the cross terms for each unordered pair.
    sizes = 1 << np.arange(d)
    edges = sizes[i] + sizes[j]
    b = np.empty((len(fr.r), 2 * len(i)))
    for k in range(0, len(i), 16):
        q = slice(k, k + 16)
        u = (np.einsum("tij,ih->thij", f[:, i[q]], w[j[q]])
             + np.einsum("tij,ih->thij", f[:, j[q]], w[i[q]]))
        b[:, 2*k:2*(k+16)] = u.reshape(len(fr.r), -1)
    # The dual inequality is valid for any q. Economy QR just makes it tight.
    basis, _ = np.linalg.qr(fr.x[:, fr.live] / fr.l, mode="reduced")
    dual = b - basis @ (basis.T @ b)
    cross = fr.x.T @ dual
    # A selected old child receives another copy of the new impedance.
    # Hence h + E_s b lies in [-theta, 2 * BOUND - theta].
    slack = fr.theta @ cross - 2. * BOUND * np.minimum(cross, 0.).sum(axis=0)
    g = (fr.r @ b + np.maximum(slack, 0.)).reshape(-1, 2)
    gram = dual.T @ b
    gram = gram + gram.T - dual.T @ dual
    # A pair of pairs has at most four distinct indices.
    joint = (edges[:, None] | edges[None, :]).ravel()
    masks, which = np.unique(joint, return_inverse=True)
    ix = np.searchsorted(masks, edges)
    assert np.array_equal(masks[ix], edges)
    vals = np.zeros((len(masks), 5))
    vals[ix, :2] = g
    for h, (a, c) in enumerate(((0, 0), (0, 1), (1, 1)), 2):
        vals[:, h] = np.bincount(which, weights=gram[a::2, c::2].ravel(), minlength=len(masks))
    terms = np.concatenate([sizes, masks])
    coeff = np.vstack([np.pad(diag, ((0, 0), (0, 3))), vals])
    assert len(terms) == sum(math.comb(d, j) for j in range(1, 5))
    return terms, coeff, np.maximum(slack, 0.).reshape(-1, 2).sum(0)


def upper_blocks(model, fr, kids, width=17):
    d = len(kids)
    terms, coeff, slack = dual_terms(model, fr, kids)
    bits = min(width, d)
    size = 1 << bits
    for prefix in range(0, 1 << d, size):
        keep = (terms & ~(prefix | (size - 1))) == 0
        y = np.zeros((size, 5))
        np.add.at(y, terms[keep] & (size - 1), coeff[keep])
        for j in range(bits):
            t = y.reshape(-1, 2, 1 << j, 5)
            t[:, 1] += t[:, 0]
        mask = np.arange(prefix, prefix+size)
        eligible = ((mask & (mask-1)) != 0) & (mask != (1 << d)-1)
        mask, y = mask[eligible], y[eligible]
        g = y[:, :2]
        a, b, c = y[:, 2:].T
        # Replace a negative eigenvalue by a uniform lower-curvature correction.
        floor = 0.5 * (a + c - np.hypot(a - c, 2.*b))
        shift = np.maximum(0., -floor)
        k = y[:, [2, 3, 3, 4]].reshape(len(mask), 2, 2)
        k[:, 0, 0] += shift
        k[:, 1, 1] += shift
        _, value, gap = rectangle(k, g)
        # Original objective <= corrected objective + shift * ||b||^2 / 2.
        bound = value + gap + shift * BOUND**2 + fr.gap
        assert np.isfinite(bound).all()
        yield mask, bound, float(shift.max()), slack


def cost_tables(kids, y):
    # C(S) = min(|S|-1, min_H |S xor H|). Separable on disjoint children.
    terms = [frozenset()] + ordered(y)
    base = np.array([-1] + [len(q) for q in terms[1:]], dtype=np.int16)
    weights = np.array([[len(a) - 2*len(a&q) for q in terms] for a in kids], dtype=np.int16)

    def subtotal(w):
        tab = np.zeros((1 << len(w), len(terms)), dtype=np.int16)
        for j, val in enumerate(w):
            tab[1<<j:1<<(j+1)] = tab[:1<<j] + val
        return tab
    d0 = len(kids)//2
    low, high = base+subtotal(weights[:d0]), subtotal(weights[d0:])

    def cost(mask):
        return (low[mask & ((1<<d0)-1)] + high[mask >> d0]).min(axis=1)
    return cost


def add_block(old, masks, upper, limit):
    if old is not None:
        ix, u = old
        masks = np.concatenate([ix, masks])
        upper = np.concatenate([u, upper])
    if len(masks) > limit:
        top = np.argpartition(upper, -limit)[-limit:]
        masks, upper = masks[top], upper[top]
    return masks, upper


def screen(model, fr, kids, target=None):
    """Retain the highest bounds plus a separate list for the structural exclusion."""
    cost = cost_tables(kids, target) if target is not None else None
    leader = feasible = None
    count = 0
    shifted = 0.
    for m, bound, shift, slack in upper_blocks(model, fr, kids):
        shifted = max(shifted, shift)
        leader = add_block(leader, m, bound, 128)
        count += len(m)
        if cost:
            ok = cost(m) <= 9
            feasible = add_block(feasible, m[ok], bound[ok], 64)
    assert count == 2**len(kids) - len(kids) - 2 and shifted < GUARD
    info = dict(d=len(kids), count=count, shift=shifted, slack=slack.tolist())
    return leader, feasible, info


def tighten_top(inp, fixed, fr, kids, lead, count, margin=MARGIN):
    """No discarded support can match the runner-up or enter the stated margin."""
    model = inp[0]
    masks, u = lead
    if count > len(u):
        discarded = float(u.min())
    else:
        discarded = None
    groups = sets_of(kids, masks)
    assert len(set(groups)) == len(groups)
    lo, hi, _ = interval(model, fr, groups, refine=True)
    assert np.max(lo - u) < GUARD
    assert np.min(hi - lo) >= -1e-6
    # Use a direct fit where three face projections were insufficient.
    check = np.flatnonzero((hi >= lo.max() - max(margin, 10.)) & (hi - lo > 1e-6))
    direct = {}
    base = fit(*inp, fixed)[0]
    for j in check:
        rec = fit(*inp, fixed | {groups[j]})[0]
        beta = math.log(model.N) - 1.96
        gain = base["score"] - rec["score"] + beta
        assert lo[j] - GUARD <= gain <= hi[j] + GUARD
        lo[j], hi[j] = gain - base["gap"], gain + rec["gap"]
        direct[j] = gain
    ranking = np.argsort(-lo)
    ordered_groups = [groups[j] for j in ranking]
    lo, hi = lo[ranking], hi[ranking]
    assert hi[0] - lo[0] < 1e-6
    assert lo[0] > max(hi[1:]) + GUARD
    if discarded is not None:
        assert discarded + GUARD < min(lo[0] - margin, lo[1])
    assert np.all(hi[2:] + GUARD < lo[1])
    assert hi[1] - lo[1] < GUARD
    if margin:
        inside = np.flatnonzero(lo > hi[0] - margin + GUARD)
        outside = np.flatnonzero(hi < lo[0] - margin - GUARD)
        assert len(inside) + len(outside) == len(groups)
        width = len(inside)
    else:
        width = 1
    price = entry_cost(model, len(kids))
    result = dict(winner=sorted(ordered_groups[0]), runner_up=sorted(ordered_groups[1]),
                  lower=lo[0], upper=hi[0], next_lower=lo[1], next_upper=hi[1],
                  third_upper=hi[2:].max(), price=price, discarded_upper=discarded,
                  direct_fits=len(direct), near=width)
    return result, ordered_groups[:width], list(zip(lo[:width], hi[:width]))


def report_caps(y, fixed, v, near, gains):
    out = []
    assert gains is None or len(near) == len(gains)
    for index, s in enumerate(near):
        assert valid(fixed | {s})
        post = fixed | {s}
        cert = completion(post, y, v)
        assert cert is not None
        keep, witness = cert
        out.append(dict(group=sorted(s), kept=kept(post, y, v), ceiling=len(keep),
                        dropped=sorted(v-keep), witness=list(map(sorted, ordered(witness)))))
        if gains is not None:
            out[-1]["gain"] = list(gains[index])
    return out


def all_next(inp, fixed, y):
    """Bounds for every next insertion after a specified first group."""
    model = inp[0]
    v = frozenset(range(model.n))
    record, fr = fit(*inp, fixed)
    tests = []
    for p, kids in children(fixed, v).items():
        if len(kids) < 3:
            continue
        leader, _, info = screen(model, fr, kids)
        price = entry_cost(model, len(kids))
        upper = max(leader[1])
        info.update(price=price, upper=upper, parent=sorted(p))
        if upper >= price - GUARD:
            win = tighten_top(inp, fixed, fr, kids, leader, info["count"], margin=0.)[0]
            info.update(win)
        tests.append(info)
    best = max(tests, key=lambda t: t["upper"] - t["price"])
    paid = best["upper"] - best["price"] > 0.
    if paid:
        other = max([z["upper"]-z["price"] for z in tests if z is not best] + [0.])
        assert best["lower"] - best["price"] > other + GUARD
        support = fixed | {frozenset(best["winner"])}
        selected = best["winner"]
        rec = fit(*inp, support)[0]
        direct = record["score"] - rec["score"] + math.log(model.N) - 1.96
        assert best["lower"]-GUARD <= direct <= best["upper"]+GUARD
    else:
        assert best["upper"] < best["price"] - GUARD
        support = fixed
        selected = None
    return dict(tests=tests, selected=selected, kept=kept(support, y, v),
                raw_upper=max(t["upper"] for t in tests))


def last_cases():
    for f, split, row, xdg, trees, *_ in instances():
        key = f.name.split("_dev_")[1].split("_n")[0] + f" s{f.seed}"
        if key in PATHS:
            yield key, f, xdg, trees
    for f, row, xdg, trees in eight_day_cases():
        key = "eight " + f.name.split("_dev_")[1].split("_n")[0] + f" s{f.seed}"
        if key in PATHS:
            yield key, f, xdg, trees


def positive(key, f, xdg, t):
    inp, stats, *_ = measured(f, None, "passive", None)
    model = inp[0]
    v = frozenset(range(f.n))
    fixed, _, nodes = check_last(xdg, v)
    assert t["F"] == fixed
    kids, = [a for a in nodes.values() if len(a) > 9]
    old, fr = fit(*inp, fixed)
    lead, _, info = screen(model, fr, kids)
    top, near, gains = tighten_top(inp, fixed, fr, kids, lead, info["count"])
    assert gains[-1][0] > top["price"] + GUARD
    direct = fit(*inp, fixed | {near[0]})[0]
    benefit = old["score"] - direct["score"] + math.log(model.N) - 1.96
    assert top["lower"]-GUARD < benefit < top["upper"]+GUARD
    cap = report_caps(t["Y"], fixed, v, near, gains)
    before = kept(fixed, t["Y"], v)
    after = all_next(inp, fixed | {near[0]}, t["Y"])
    result = dict(case=key, hours=f.hours, digest=stats["obs_sha256"], before=before, screen=info,
                  best=top, all_near=cap, true=near[0] in t["Y"], second=after)
    span = [e["kept"] for e in cap]
    assert min(span) > before
    print(key, top["lower"], top["near"], before, min(span), cap[0]["kept"], max(span), after["kept"])
    return result


def regret(inp, fixed, fr, kids, lane, info, t):
    # A line must cost at most 74 - 65 = 9 even on its own for this target.
    y, model = t["Y"], inp[0]
    v = frozenset(range(model.n))
    assert len(v) == 74 and kept(t["G"], y, v) == 65
    top, first_only, gains = tighten_top(inp, fixed, fr, kids, lane, info["count"], margin=0.)
    next_line = frozenset(top["runner_up"])
    assert top["lower"] > top["next_upper"] + GUARD
    assert top["next_lower"] > top["discarded_upper"] + GUARD
    assert top["next_lower"] > top["third_upper"] + GUARD
    allowed = report_caps(y, fixed, v, first_only + [next_line], gains + [(top["next_lower"], top["next_upper"])])
    assert allowed[0]["ceiling"] == 64 and allowed[1]["ceiling"] == 66
    return dict(best_two=top, lifts=allowed)


def adverse_input():
    cases = [(f, row, xdg, t) for f, row, xdg, t in eight_day_cases()
             if "M2p_1" in f.name and f.seed == 81]
    assert len(cases) == 1
    return cases[0]


def conflict():
    f, row, xdg, t = adverse_input()
    inp, stats, *_ = measured(f, None, "passive", None)
    model = inp[0]
    v, y = frozenset(range(f.n)), t["Y"]
    fixed, recorded, logs, _ = next(scans(row["arms"]["XD"], v))
    rset = frozenset(recorded)
    assert logs[0]["status"] == 9
    base, fr = fit(*inp, fixed)
    kids = children(fixed, v)[v]
    assert len(kids) == 25
    all_sets, lane, info = screen(model, fr, kids, y)
    top, near, gains = tighten_top(inp, fixed, fr, kids, all_sets, info["count"])
    beta = math.log(model.N) - 1.96
    assert len(near) == 49 and near[1] == rset and near[0] == rset - {28}
    assert abs(logs[0]["gain"] + beta - top["next_upper"]) < 0.00051
    costs = [min([len(s)-1]+[len(s ^ g) for g in y]) for s in near]
    assert costs[:2] == [23, 24] and sum(k <= 9 for k in costs) == 1
    cert = regret(inp, fixed, fr, kids, lane, info, t)
    split = cert["best_two"]
    assert top["lower"] - split["next_upper"] > MARGIN
    assert top["upper"] - split["lower"] < MARGIN
    loss = [top["lower"]-split["next_upper"], top["upper"]-split["next_lower"]]
    extremes = report_caps(y, fixed, v, near[:2], gains[:2])
    lone = near[:2] + [frozenset(g["group"]) for g in cert["lifts"]]
    solo = report_caps(y, frozenset(), v, lone, None)
    assert [r["ceiling"] for r in extremes] == [50, 49]
    assert [r["ceiling"] for r in solo] == [51, 50, 67, 66]

    # The last two recorded greedy additions were siblings even before the first.
    start, _, _, _ = next(scans(xdg, v))
    assert start == fixed
    gs = [frozenset(s) for _, s, _, _ in scans(xdg, v) if s]
    assert len(gs) == 3 and list(map(len, gs)) == [3, 32, 18]
    a, b = gs[1:]
    assert not a & b and valid(fixed | {a,b})
    assert all(g == frozenset.union(*(c for c in kids if c <= g)) for g in (a,b))

    def gain(*s):
        rec = fit(*inp, fixed | set(s))[0]
        val = base["score"] - rec["score"] + beta * len(s)
        return [val-base["gap"], val+rec["gap"]]

    other = dict(groups=list(map(sorted, gs)), single=[gain(a), gain(b)], pair=gain(a,b),
                 kept=kept(fixed | {a,b}, y, v), three=gain(*gs))
    tests = []
    for s, (l, u) in zip(near[:2], gains[:2]):
        bound = all_next(inp, fixed | {s}, y)
        assert frozenset(bound["selected"]) == gs[0]
        assert max(abs(gain(s)[0]-l), abs(gain(s)[1]-u)) < GUARD
        assert u + bound["raw_upper"] < other["pair"][0] - 9.08
        assert max(p["upper"] for p in bound["tests"] if p.get("winner") != sorted(gs[0])) < 7.
        tests.append(bound)
    old = completion(fixed, y, v)
    assert old is not None and len(old[0]) == 71
    reverse = dict(start_ceiling=len(old[0]), first=base["score"], costs=costs, gap=loss, width=info["d"], best=top, proof=info,
                   digest=stats["obs_sha256"], forced=extremes, alone=solo, limit=cert,
                   neighbours=tests, sibling=other)
    print("25 children", top["lower"], top["next_upper"], top["near"], loss, other["pair"])
    return reverse


def twenty():
    """Separate the old fixed-power-factor diagnostic from the later phase O data."""
    f, _, _, t = adverse_input()
    y, v = t["Y"], frozenset(range(f.n))
    small, large = ordered(cabinets(y))
    fixed = y - {small, large}
    kids = children(fixed, v)[v]
    assert len(kids) == 20 and len(small) == 22 and len(large) == 31
    out = {}
    for name, case in [("constant", replace(f, pf=())), ("varying", f)]:
        inp, stats, *_ = measured(case, None, "passive", None)
        model = inp[0]
        base, fr = fit(*inp, fixed)
        chosen, _, info = screen(model, fr, kids)
        top, near, gains = tighten_top(inp, fixed, fr, kids, chosen, info["count"])
        truth = fit(*inp, y)[0]["score"]
        rel = [fit(*inp, fixed | {g})[0]["score"]-truth for g in (large, small, near[0])]
        beta = math.log(model.N)-1.96
        all_h = [base["score"]-truth] + rel
        if name == "constant":
            assert len(near[0]) == 51 and max(abs(np.array(all_h)-[48.81,30.35,33.78,26.47])) < .0051
        else:
            assert len(near[0]) == 52
        assert abs(base["score"]-truth-rel[-1]+beta - top["lower"]) < GUARD
        out[name] = dict(best=top, relative=all_h, screen=info, digest=stats["obs_sha256"])
        print("20 children", name, all_h, top["lower"], top["next_upper"], top["near"])
    return out


def total(all_cases):
    six = [r for r in all_cases if r["hours"] == 144]
    assert len(six) == 6 and len(all_cases) == 7
    counts = [sum(r["before"] for r in six), sum(r["best"]["near"] for r in six),
              sum(min(q["kept"] for q in r["all_near"]) for r in six),
              sum(r["all_near"][0]["kept"] for r in six),
              sum(max(q["kept"] for q in r["all_near"]) for r in six),
              sum(r["second"]["kept"] for r in six)]
    assert counts == [183, 50, 310, 320, 332, 372], counts
    assert sum(r["true"] for r in all_cases) == 1
    print("Six days. Start, near count, minimum, top, maximum, second", counts)
    return counts


def main():
    if not __debug__:
        raise RuntimeError("Run with assertions enabled")
    ap = argparse.ArgumentParser(description=__doc__)
    ap.add_argument("--data-root", type=Path, required=True)
    ap.add_argument("--output", type=Path)
    args = ap.parse_args()
    if args.output and args.output.exists():
        ap.error("choose a new path for --output")
    initialise_inputs(args.data_root)
    old = twenty()
    reverse = conflict()
    cases = [positive(*a) for a in last_cases()]
    counts = total(cases)
    if args.output:
        result = dict(python=platform.python_version(), numpy=np.__version__, cases=cases, totals=counts,
                      twenty=old, adverse=reverse, script_sha256=hashlib.sha256(Path(__file__).read_bytes()).hexdigest())
        with args.output.open("x", encoding="utf8") as stream:
            json.dump(result, stream, indent=1, allow_nan=False, default=lambda x: x.item())
            stream.write("\n")


if __name__ == "__main__":
    main()
