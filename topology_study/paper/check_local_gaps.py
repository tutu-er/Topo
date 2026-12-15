"""Check the two local cabinet gaps on the fixed day-end alternatives of procedure.tex.

Run from topology_study. The Phase P JSON is read at its archived commit, or
pass --rules PATH for an identical local copy. Only development seeds 81--83.
  python -B paper/check_local_gaps.py --data-root ROOT --output new.json
"""

from __future__ import annotations

import argparse
from collections import Counter, defaultdict
import hashlib
import json
import math
from pathlib import Path
import platform
import subprocess

import numpy as np
from scipy.linalg import cho_factor, cho_solve

from check_cabinet_derivations import (
    STUDY, cabinets, children, initialise_inputs, meter_options, ordered, singles, tree, valid,
)
from check_fixed_scores import BOUND, Model, fit, instances, interval, measured
from check_insertion_envelopes import GUARD, MARGIN, screen, sets_of
from ptid.method.sets import canonical

REVISION = "1302e23b25bc0d44c973682d4551a8c541cbb701"
RULES = "topology_study/experiments/node_miqp/phaseP/rules_s8183.json"
DIGEST = "baca1bc025d709258f648cc6a42ffbe3c17d8fcee221a343158d82b4ae2ce9cd"


def rules(path=None):
    data = (path.read_bytes() if path else
            subprocess.check_output(["git", "-C", str(STUDY), "show", REVISION+":"+RULES]))
    assert hashlib.sha256(data).hexdigest() == DIGEST
    pp = json.loads(data)
    assert len(pp) == 48
    return pp


def move_options(groups, line, n):
    plans = {}
    base = canonical(groups)
    cross = tuple(sorted(line))
    for i in range(n):
        for dest, moved in meter_options(base, i, n, cross):
            other = tree(moved)
            assert line not in other and valid(other)
            plans.setdefault(other, (i, dest))
    return plans


def score_moves(inp, fixed, frame, plans):
    """Use the common Gram matrix and verify a box first-order gap in the original units."""
    model = inp[0]
    n, N = model.n, model.N
    full = frozenset(range(n))
    must = singles(full) | {full}
    union = ordered(must | fixed | frozenset.union(*plans))
    mat, b0 = Model.gram(model, union)
    index = {g: j for j, g in enumerate(union)}
    d = len(index)
    charge = math.log(N)-1.96
    norm = np.sqrt(mat.diagonal())
    active = norm > 0.
    nz = np.where(active, norm, 1.)
    old = np.zeros(2*d)
    q = np.array([index[g] for g in frame.family])
    old[np.r_[q, q+d]] = frame.theta
    h = mat / nz[None, :] / nz[:, None]
    b = b0 / nz
    alive = np.concatenate([active[:d, None], active[d:, None]], axis=1)
    assert BOUND == 1.
    results = {}
    for groups in plans:
        ix = np.fromiter((index[g] for g in groups | must), int)
        mask = alive[ix]
        j = np.concatenate([ix[mask[:, 0]], ix[mask[:, 1]]+d])
        k = h[np.ix_(j, j)]
        rhs = b[j]
        s = nz[j]
        a = old[j]*s
        use = (a > 0.) & (a < s)
        for step in range(15):
            trial = a.copy()
            if use.any():
                corr = rhs - k @ a
                gram = k[use][:, use]
                try:
                    delta = cho_solve(cho_factor(gram, check_finite=False), corr[use], check_finite=False)
                except np.linalg.LinAlgError:
                    break
                trial[use] += delta
            # Enter violated bounds. Release an old bound whose face gradient points inwards.
            r = rhs - k @ trial
            use = ((trial > 0.) & (trial < s)) | (~use & (((trial==0.) & (r>0.)) | ((trial==s) & (r<0.))))
            a = np.clip(trial, 0., s)
            increase = s * (rhs - k @ a)
            gap = float(np.maximum(increase, 0.).sum() - increase @ (a/s))
            if gap < 2e-7:
                assert gap >= -1e-7
                value = 0.5*(model.yy + a @ (k @ a - 2*rhs)) + charge*len(groups)
                results[groups] = (value, max(0., gap), step+1)
                break
        if groups not in results:
            direct = fit(*inp, groups)[0]
            results[groups] = (direct["score"], direct["gap"], 0)
    return results


def meter_check(inp, base, fixed, groups, results):
    winner = min(groups, key=lambda t: results[t][0])
    score, _, _ = results[winner]
    lower = min(results[t][0]-results[t][1] for t in groups) - base["score"]
    upper = score - base["score"] + base["gap"]
    rival = fit(*inp, winner)[0]
    assert abs(rival["score"] - score) < GUARD
    assert -GUARD < upper - lower < GUARD
    i, dest = groups[winner]
    return dict(total=len(groups), lower=lower, upper=upper, meter=i, destination=dest,
                lost=list(map(sorted, ordered(fixed-winner))), added=list(map(sorted, ordered(winner-fixed))))


def node_check(inp, base, fixed, line):
    model = inp[0]
    v = frozenset(range(model.n))
    reduced = fixed - {line}
    nodes = children(reduced, v)
    parent = min((p for p in nodes if line < p), key=len)
    kids = nodes[parent]
    value, fr = fit(*inp, reduced)
    lead, _, proof = screen(model, fr, kids)
    groups = sets_of(kids, lead[0])
    choices = [s for s in groups if s != line]
    lo, hi, _ = interval(model, fr, choices, refine=True)
    # Directly resolve any loose interval still able to determine the maximum.
    beta = math.log(model.N)-1.96
    for j in np.flatnonzero((hi-lo > 1e-6) & (hi > lo.max()-GUARD)):
        rec = fit(*inp, reduced | {choices[j]})[0]
        x = value["score"] - rec["score"] + beta
        lo[j], hi[j] = x-value["gap"], x+rec["gap"]
    if len(groups) < proof["count"]:
        assert min(lead[1]) + GUARD < lo.max()
    w = int(np.argmax(lo))
    other = fit(*inp, reduced | {choices[w]})[0]
    assert abs(value["score"]-other["score"]+beta-lo[w]) < GUARD
    assert hi.max()-lo[w] < GUARD
    assert lo[w] > max(np.delete(hi, w)) + GUARD or hi.max() < beta - GUARD
    delete = value["score"]-base["score"]
    rep = delete+beta
    lower = delete-value["gap"] - max(0., hi.max()-beta)
    upper = delete+base["gap"] - max(0., lo[w]-beta)
    assert -GUARD < upper-lower < GUARD
    return dict(children=len(kids), checked=proof["count"], delete=delete,
                lower=lower, upper=upper, replacement=rep-lo[w],
                best=sorted(choices[w]), change=sorted(choices[w]^line))


def tree_check(inp, fixed, truth):
    lines = ordered(cabinets(fixed))
    if not lines:
        return dict(checks=[], distinct_moves=0)
    base, frame = fit(*inp, fixed)
    plans = {g: move_options(fixed, g, inp[0].n) for g in lines}
    moves = set().union(*(p.keys() for p in plans.values()))
    values = score_moves(inp, fixed, frame, moves)
    verified = []
    for line in lines:
        meter = meter_check(inp, base, fixed, plans[line], values)
        node = node_check(inp, base, fixed, line)
        assert all(x["lower"]>MARGIN+GUARD or x["upper"]<MARGIN-GUARD for x in (meter,node))
        node_winner = (fixed - {line}) if node["delete"] < node["replacement"] else (fixed - {line}) | {frozenset(node["best"])}
        verified.append(dict(line=sorted(line), true=line in truth, meter=meter, node=node,
                             node_rival_is_meter=node_winner in plans[line],
                             passes=min(meter["lower"],node["lower"])>MARGIN))
    return dict(checks=verified, distinct_moves=len(values),
                fallback=sum(step==0 for _,_,step in values.values()), largest_gap=max(x[1] for x in values.values()))


def record(inst, row):
    f, split, _, _, ts, *_ = inst
    inp, stats, *_ = measured(f, split, "ordered", None)
    current = split["days"][0]
    roots = [frozenset(g) for g in f.root_lines()]
    assert frozenset(roots) == cabinets(ts["Y"])
    archive = row["trees"]
    final = row["final"]
    assert all(tree(archive[name]) == ts[name] for name in ("L","R","N"))
    assert tree(archive[final["VAS"]]) == ts["A"]
    outputs = defaultdict(list)
    for rule, key in final.items():
        if rule != "VAL":
            outputs[tree(archive[key])].append(rule)
    results = []
    for output, assigned in outputs.items():
        old_records = []
        if ts["A"] == output:
            old_records.append(("logged", current))
        for name, outcome in row["outcomes"].items():
            if tree(archive[name]) == output:
                old_records.append((name, outcome[0]))
        assert old_records
        checked = tree_check(inp, output, ts["Y"])
        assert all(any(g["line"]==sorted(c) for g in checked["checks"]) for c in roots if c in output)
        for g in checked["checks"]:
            if g["true"]:
                j = roots.index(frozenset(g["line"]))
                records = []
                for name, old in old_records:
                    root_gap = old["meter_gap"][j]
                    assert old["found"][j] and abs(root_gap-g["meter"]["upper"]) < 1e-5
                    records.append(dict(which=name, meter=root_gap, node=old["node_certified"][j],
                                        passed=old["certified"][j]))
                g["logged"] = records
        results.append(dict(rules=sorted(assigned), **checked))
    return dict(case=f.name, sha=stats["obs_sha256"], fits=results)


def totals(records):
    by_rule = {}
    for rule in ("A", "B", "C", "D", "VAS", "VAS-M"):
        all_lines = []
        for rec in records:
            entry, = [t for t in rec["fits"] if rule in t["rules"]]
            all_lines.extend(entry["checks"])
        use = [g for g in all_lines if g["true"]]
        scores = dict(lines=len(all_lines), found=len(use), delete=sum(x["node"]["delete"]>=MARGIN for x in use),
                      node=sum(x["node"]["lower"]>=MARGIN for x in use),
                      meter=sum(x["meter"]["lower"]>=MARGIN for x in use),
                      both=sum(x["passes"] for x in use),
                      false=sum(x["passes"] for x in all_lines if not x["true"]))
        by_rule[rule] = scores
    trees = [out for rec in records for out in rec["fits"]]
    unique = [g for t in trees for g in t["checks"]]
    overall = dict(inputs=len(records), trees=len(trees), line_tests=len(unique),
                   alternatives=sum(g["node"]["checked"] for g in unique),
                   meter_comparisons=sum(g["meter"]["total"] for g in unique),
                   distinct_moves=sum(t["distinct_moves"] for t in trees),
                   max_gap=max(t.get("largest_gap", 0.) for t in trees))
    return dict(rules=by_rule, overall=overall)


def main():
    if not __debug__:
        raise RuntimeError("Run with assertions enabled")
    ap = argparse.ArgumentParser(description=__doc__)
    ap.add_argument("--data-root", type=Path, required=True)
    ap.add_argument("--rules", type=Path)
    ap.add_argument("--output", type=Path)
    args = ap.parse_args()
    if args.output and args.output.exists():
        ap.error("choose a new path for --output")
    initialise_inputs(args.data_root)
    original = rules(args.rules)
    records = []
    for inst in instances():
        name = inst[0].name
        item = record(inst, original[name])
        records.append(item)
        print(len(records), name, [sum(g["passes"] for g in r["checks"]) for r in item["fits"]], flush=True)
    report = totals(records)
    assert len(records) == 48 and report["overall"]["trees"] == 58
    print("Checks", report)
    if args.output:
        result = dict(python=platform.python_version(), numpy=np.__version__, cases=records,
                      totals=report, script_sha256=hashlib.sha256(Path(__file__).read_bytes()).hexdigest())
        with args.output.open("x", encoding="utf8") as stream:
            json.dump(result, stream, indent=1, allow_nan=False, default=lambda x: x.item())
            stream.write("\n")


if __name__ == "__main__":
    main()
