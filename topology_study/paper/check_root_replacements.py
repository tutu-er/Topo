"""Verify one- and two-line alternatives at the recorded root questions.

From topology_study, after check_stopped_pairs.py:
  python -B paper/check_root_replacements.py --data-root ROOT --stops STOPS --output new.json

Read the archived question and support first. Scores are conditional on
that question. This does not invoke a topology search or a new end rule.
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
from check_local_gaps import score_moves
import check_insertion_envelopes as insert
import check_sibling_bounds as joint
import check_stopped_pairs as stop
from check_cabinet_derivations import (
    cabinets, children, completion, initialise_inputs, kept, ordered, tree, valid,
)

GUARD = insert.GUARD


def inp_digest(path):
    return hashlib.sha256(Path(path).read_bytes()).hexdigest()


def support(rec):
    return frozenset(frozenset(line) for line in rec["groups"])


def score_one(inp, fixed, frame, kids):
    lead, _, info = insert.screen(inp[0], frame, kids)
    if len(kids) <= 11:
        # The second and third intervals can overlap even when the top
        # interval is isolated. Refit the leading supports directly.
        base = scores.fit(*inp, fixed)[0]
        beta = math.log(inp[0].N)-1.96
        groups = insert.sets_of(kids, lead[0])
        values = score_moves(inp, fixed, frame, [fixed|{g} for g in groups])
        out = []
        for h, (obj, gap, _) in values.items():
            val = base["score"]-obj+beta
            out.append((val-frame.gap, val+gap, sorted(next(iter(h-fixed)))))
        out.sort(reverse=True)
        unused = float(min(lead[1])) if info["count"]>len(out) else 0.
        third = max([unused]+[r[1] for r in out[2:]])
        assert out[0][0] > out[1][1]+GUARD and out[1][0] > third+GUARD
        return dict(winner=out[0][2], runner_up=out[1][2],
                    lower=out[0][0], upper=out[0][1],
                    next_lower=out[1][0], next_upper=out[1][1],
                    third_upper=third, discarded_upper=unused, direct_fits=len(out))
    return insert.tighten_top(inp, fixed, frame, kids, lead, info["count"], margin=0.)[0]


def known_pair(q):
    paid = [n for n in q["nodes"] if "leader" in n]
    if not paid:
        return None
    node, = paid
    return support(node["surviving"][0])


def score_two(inp, fixed, base, frame, kids, h):
    m = joint.moments(inp[0], frame, kids)
    proof, left = joint.prove(m, h, 6)
    beta = math.log(inp[0].N)-1.96
    rivals, discarded = [], h+frame.gap
    ordered_left = sorted(left, key=lambda x: -x[2])
    record = -np.inf
    for j in range(0, len(left), 128):
        part = ordered_left[j:j+128]
        if part[0][2]+frame.gap < record-4.61:
            discarded = max(discarded, part[0][2]+frame.gap)
            break
        plans = {}
        for s, t, upper in part:
            pair = frozenset(insert.sets_of(kids, [s, t]))
            assert valid(fixed | pair) and len(pair) == 2
            plans[fixed | pair] = upper
        assert len(part) == len(plans)
        values = score_moves(inp, fixed, frame, list(plans))
        for groups, (obj, gap, _) in values.items():
            value = base["score"] - obj + 2*beta
            assert value-frame.gap < plans[groups]+frame.gap+GUARD
            rivals.append(dict(groups=list(map(sorted, ordered(groups-fixed))), lower=value-frame.gap, upper=value+gap))
            record = max(record, value-frame.gap)
    rivals.sort(key=lambda x: -x["lower"])
    if rivals:
        rec = scores.fit(*inp, fixed | support(rivals[0]))[0]
        assert abs(record - (base["score"] - rec["score"] + 2*beta)) < GUARD
    return dict(proof=proof, refits=len(rivals), rivals=rivals, discarded=discarded,
                upper=max([discarded]+[r["upper"] for r in rivals]))


def detailed_split(inp, arm, stop_row, before, x, one, two):
    v = frozenset(range(inp[0].n))
    y = inp[3]
    beta = math.log(inp[0].N)-1.96
    parents = [n for n in stop_row["nodes"] if "leader" in n]
    node, = parents
    q = support(node["surviving"][0])
    assert x == frozenset(node["parent"]) == frozenset.union(*q)
    r = before-{x}
    internal = children(before, v)[x]
    _, fr = scores.fit(*inp, before)
    inside_one = score_one(inp, before, fr, internal)
    joint_pair = support(two["rivals"][0])
    assert joint_pair == cabinets(y) and frozenset(one["winner"]) == x
    assert joint_pair != q and len(x) == 51 and len(r) == 25
    stages = {"stopped": before, "remove": r, "inside": before|q, "split": r|q,
              "exposed": r|joint_pair, "truth": y, "final": tree(arm["tree"])}
    for p in ordered(q):
        stages["one_"+str(len(p))] = r|{p}
    out = {}
    for name, g in stages.items():
        t = scores.fit(*inp, g)[0]
        q0, _ = completion(g, y, v)
        out[name] = dict(k=len(g), kept=kept(g, y, v), ceiling=len(q0), h=t["score"], gap=t["gap"],
                         missed=list(map(sorted, ordered(y-g))), wrong=list(map(sorted, ordered(g-y))))
    records = {k: a["h"] for k, a in out.items()}
    for a in out.values():
        a["net"] = records["stopped"]-a["h"]
        a["raw"] = a["net"]+beta*(a["k"]-len(before))
    assert abs(out["inside"]["raw"] - node["surviving"][0]["lower"]) < GUARD
    assert abs(inside_one["lower"]-beta-scores.check_last(arm, v)[1][0]["gain"]) < .00051
    assert abs(out["exposed"]["raw"]-two["rivals"][0]["lower"]+one["lower"]) < GUARD
    assert 0. < beta - (records["inside"]-records["split"]) < .1
    assert out["final"]["missed"] and before-tree(arm["tree"]) == {frozenset([0, 1, 2])}
    assert abs(arm["trace"]["prune"][0]["rise"] + out["final"]["net"]) < .000051
    checks = insert.all_next(inp, r|joint_pair, y)
    return dict(inside_one=inside_one, stages=out, after=checks,
                record=dict(scan=scores.check_last(arm, v)[1], prune=arm["trace"]["prune"],
                            root=arm["trace"]["root_swap"], polish=arm["trace"]["polish"]))


def root_case(inp, f, arm, question, before, old, stop_row, known):
    model, _, _, y, _ = inp
    v = frozenset(range(f.n))
    beta = math.log(model.N)-1.96
    fixed = before-{old}
    assert old in children(before, v)[v]
    kids = children(fixed, v)[v]
    d = len(kids)
    p = scores.entry_cost(model, d)-5e-8*model.N
    assert d == question["children"] and question["need"] == 0.
    baseline, frame = scores.fit(*inp, fixed)
    one = score_one(inp, fixed, frame, kids)
    q = frozenset(one["winner"])
    first = scores.fit(*inp, fixed | {q})[0]
    assert abs(baseline["score"]-first["score"]+beta-one["lower"]) < GUARD
    assert one["lower"] > beta+GUARD
    # This threshold excludes an improvement even at the ordinary H price.
    h = one["lower"]+beta-.05
    split = False
    if known is not None:
        assert valid(fixed | known) and not fixed & known
        gain = baseline["score"]-frame.gap+2*beta-scores.fit(*inp, fixed|known)[0]["score"]
        h = max(h, gain-4.7)
        split = old == frozenset.union(*known)
    two = score_two(inp, fixed, baseline, frame, kids, h)
    rival = two.pop("rivals")
    extra = two["upper"]-one["lower"]-beta
    pair = None
    if extra >= -GUARD:
        assert rival and rival[0]["lower"] > one["upper"]+beta+GUARD
        z = max([two["discarded"]]+[g["upper"] for g in rival[1:]])
        assert rival[0]["lower"] > z + GUARD
        winner = support(rival[0])
        selected = fixed | winner
        v1 = rival[0]["lower"]-one["upper"]
        v2 = rival[0]["upper"]-one["lower"]
        assert v1 > p+GUARD or v2 < p-GUARD
        pair = dict(best=rival[0], runner_upper=z, extra=[v1-beta, v2-beta],
                    charged=v1>p, contains_first=q in winner,
                    kept=kept(selected, y, v), truth=len(winner & y))
        if rival[0]["lower"] > two["discarded"]+4.6+GUARD:
            choices = [r for r in rival if r["lower"] > rival[0]["upper"]-4.6+GUARD]
            assert all(r["upper"] < rival[0]["lower"]-4.6-GUARD for r in rival[len(choices):])
            match = [kept(fixed|support(r), y, v) for r in choices]
            pair.update(n=len(match), least=min(match), most=max(match))
        if split:
            two["rivals"] = rival
            pair["split"] = detailed_split(inp, arm, stop_row, before, old, one, two)
    return dict(d=d, p=p, beta=beta, one=one, match=kept(fixed|{q}, y, v), before=kept(before, y, v),
                first_changed=q != old, old=sorted(old), one_true=q in y,
                children=list(map(sorted, kids)), trace_status=int(question["status"]),
                proof=two, h_gap_upper=extra, pair=pair)


def calculate(f, xd, xdg, ts, record):
    v = frozenset(range(f.n))
    inp, scale, *_ = scores.measured(f, None, "passive", None)
    assert scale["obs_sha256"] == record["digest"]
    assert record["name"] == f.name and record["hours"] == f.hours
    seen, results = {}, {}
    for tag, arm in [("XD", xd), ("XDG", xdg)]:
        before = scores.check_last(arm, v)[0]
        tr = arm["trace"]
        assert before == tree(tr["before_end"])
        question = tr["root_swap"]
        old = frozenset(question["taken_out"])
        key = (before, old)
        if key not in seen:
            data = record["tests"][tag]
            seen[key] = root_case(inp, f, arm, question, before, old, data, known_pair(data))
        row = seen[key]
        # The time-limited trial can lose to the reinstated old support.
        proposed = frozenset(question["line"])
        selected = old if question.get("kept_old") else proposed
        assert row["first_changed"] == question["changed"] == (selected != old)
        assert row["one"]["winner"] == sorted(selected)
        net = row["one"]["lower"]-row["beta"]
        assert net < question["max_gain"]+1.e-4
        if proposed != selected:
            reduced = before-{old}
            net = scores.fit(*inp, reduced)[0]["score"]-scores.fit(*inp, reduced|{proposed})[0]["score"]
            assert row["one"]["lower"] > net+row["beta"]+GUARD
        assert abs(question["gain"]-net) < 1.e-4
        results[tag] = dict(row, trace_status=int(question["status"]), trial=sorted(proposed),
                            trial_shortfall=row["one"]["lower"]-row["beta"]-net)
    return dict(name=f.name, hours=f.hours, case=record["case"], digest=record["digest"],
                same=len(seen) == 1, tests=results)


def main():
    if not __debug__:
        raise RuntimeError("Run with assertions enabled")
    ap = argparse.ArgumentParser(description=__doc__)
    ap.add_argument("--data-root", type=Path, required=True)
    ap.add_argument("--stops", type=Path, required=True)
    ap.add_argument("--output", type=Path)
    ap.add_argument("--progress", type=Path, help="new JSON lines file for intermediate results")
    args = ap.parse_args()
    for target in [args.output, args.progress]:
        if target and target.exists():
            ap.error("choose a new output path")
    initialise_inputs(args.data_root)
    stops = json.loads(args.stops.read_bytes())
    assert stops["script_sha256"] == inp_digest(stop.__file__)
    assert stops["sibling_sha256"] == inp_digest(joint.__file__)
    data = {(r["hours"], r["name"]): r for r in stops["cases"]}
    rows = []
    started = time.perf_counter()
    failures = []
    if args.progress:
        args.progress.touch(exist_ok=False)
    for i, (f, xd, xdg, ts) in enumerate(stop.records(), 1):
        print(i, f.hours, f.name, end=" ", flush=True)
        try:
            record = calculate(f, xd, xdg, ts, data[f.hours, f.name])
            rows.append(record)
            if args.progress:
                with args.progress.open("a", encoding="utf8") as stream:
                    stream.write(json.dumps(record, default=lambda x: x.item(), allow_nan=False)+"\n")
            hits = [(t, r["d"], r["pair"]["charged"], r["pair"]["kept"]-r["match"])
                    for t, r in record["tests"].items() if r["pair"]]
            print(hits, round(time.perf_counter()-started, 2), flush=True)
        except (AssertionError, ValueError, np.linalg.LinAlgError) as exc:
            import traceback
            print("FAILED", flush=True)
            failures.append([f.hours, f.name, type(exc).__name__, traceback.format_exc()])
    if failures:
        for item in failures:
            print(*item)
        raise RuntimeError(f"{len(failures)} records failed, final output not written")
    assert len(rows) == len(data) == 96
    for group in ("XD", "XDG"):
        tests = [r["tests"][group] for r in rows]
        wins = [t for t in tests if t["pair"]]
        print(group, "root differences", sum(t["first_changed"] for t in tests),
              "net H wins", len(wins), "also charged", sum(t["pair"]["charged"] for t in wins))
    if args.output:
        result = dict(python=platform.python_version(), numpy=np.__version__, cases=rows,
                      script_sha256=inp_digest(__file__), stopped_pairs_sha256=inp_digest(args.stops))
        with args.output.open("x", encoding="utf8") as stream:
            json.dump(result, stream, indent=1, allow_nan=False, default=lambda x: x.item())
            stream.write("\n")


if __name__ == "__main__":
    main()
