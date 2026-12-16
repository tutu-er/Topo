"""Verify the smallest scaled-response change that can open a closed stop.

From topology_study after check_fixed_scores.py and check_stop_contrasts.py:
  python -B paper/check_stop_radius.py --data-root ROOT --scores FILE --contrasts FILE --output new.json

Only the response varies. The old trees, columns, scale and costs are fixed.
All arithmetic uses double precision. The score bounds use original-space
residuals and box gradients, not solver success alone.
"""

from __future__ import annotations

import argparse
import hashlib
import json
import math
from pathlib import Path

import numpy as np
from scipy.optimize import lsq_linear

from check_cabinet_derivations import initialise_inputs
import check_fixed_scores as scores
import check_stop_contrasts as contrasts
from check_stopped_pairs import records


def sha(path):
    return hashlib.sha256(Path(path).read_bytes()).hexdigest()


def screen(data, old, tol):
    """Use the root gain on all comparisons. Isolate a single critical rival."""
    prior = {(d, w["case"]): w for d, rows in ((144, old["cases"]), (192, old["eight"]))
             for w in rows}
    negative = []
    positive = []
    for rec in data["cases"]:
        key = rec["case"]
        hrs = 192 if key.startswith("eight ") else 144
        saved = prior[hrs, key.removeprefix("eight ")]
        eps = 5.e-8*saved["n"]*hrs
        for arm, name in (("XD", "xd_stop"), ("XDG", "stop")):
            state = rec["tests"][rec["arms"][arm]["before"]]
            comparisons = []
            for j, node in enumerate(state["nodes"]):
                p = node["price"]
                for label, k in (("single", 1), ("pair", 2)):
                    if label not in node:
                        continue
                    sub = node[label]
                    bound = sub["upper"]*k
                    if k == 1 and node["d"] > 9 and not state["flag"]:
                        # The wide single-line comparison has an independent
                        # upper bound from the earlier tier-by-tier calculation.
                        w = saved[name]["wide"]
                        assert w["d"] == node["d"] and not w["first"]
                        assert abs(p+eps-w["price"]) < 1.e-9
                        bound = min(bound, max(a["upper"] for a in w["tiers"]))
                    if state["flag"]:
                        if not sub["top"] or sub["top"]["lower"] <= 0.:
                            continue
                        bound = sub["top"]["lower"]
                    radius = math.sqrt(2*max(0., bound))-math.sqrt(2*k*(p+eps*tol))
                    comparisons.append((radius, key, arm, j, label, p, eps))
            if state["flag"]:
                positive.append(max(comparisons))
            else:
                negative.extend(comparisons)
    negative.sort(reverse=True)
    assert len(positive) == 8 and min(positive)[0] > .920
    first, second = negative[:2]
    assert first[1:3] == ("M0_0 s83", "XD") and first[4] == "single"
    chosen, = [r for r in data["cases"] if r["case"] == first[1]]
    tree0 = chosen["tests"][chosen["arms"]["XD"]["before"]]
    node = tree0["nodes"][first[3]]
    assert node["d"] == 4 and node["single"]["refits"] == 1
    assert node["single"]["top"]["groups"] == [[0, 1, 2, 3, 4]]
    # The other candidates at the same node were below this screening level.
    p = first[5]
    cut = p+data["threshold"]
    default = math.sqrt(2*(p+tol*first[6]))-math.sqrt(2*cut)
    rest = min(-second[0], default)
    return dict(critical=first, remaining=rest, positive=min(positive),
                digest=chosen["digest"], score=tree0["raw"])


def refitter(x):
    scale = np.linalg.norm(x, axis=0)
    live = scale > 0
    q, a = np.linalg.qr(x[:, live]/scale[live], mode="reduced")

    def solve(y):
        out = lsq_linear(a, q.T@y, bounds=(0., scale[live]), method="bvls", tol=1.e-13)
        assert out.success
        z = np.zeros(len(scale))
        z[live] = np.clip(out.x/scale[live], 0., 1.)
        r = y-x@z
        c = x.T@r
        gap = np.maximum(c, 0.).sum()-c@z
        assert -1.e-8 < gap < 1.e-6
        return .5*(r@r), r, max(0., gap)

    return solve


def ball(y, old, new, step, beta):
    """Lower bound at one feasible perturbation. Upper bound on the entire ball."""
    fo, ro, eo = old(y+step)
    fn, rn, en = new(y+step)
    grad = ro-rn
    radius = np.linalg.norm(step)
    a = np.linalg.norm(grad)/radius
    assert a > 1.
    err = np.linalg.norm(grad-a*step)+math.sqrt(2*eo)+math.sqrt(2*en)
    excess = fo-fn-beta
    upper = excess+en+err**2/(2*(a-1.))
    return dict(radius=radius, multiplier=a, point_lower=excess-eo,
                ball_upper=upper, old_gap=eo, new_gap=en, error=err)

def enclose(y, old, new, threshold, test):
    _, r0, _ = old(y)
    _, r1, _ = new(y)
    v = r0-r1
    def evaluate(radius):
        grad = v
        for _ in range(6):
            step = grad*(radius/np.linalg.norm(grad))
            grad = old(y+step)[1]-new(y+step)[1]
        return ball(y, old, new, step, threshold)
    lower, upper = evaluate(.084), evaluate(.0853)
    assert lower["ball_upper"] < -1.e-7 and upper["point_lower"] > 1.e-7
    assert upper["radius"] < test["remaining"] and upper["radius"] < test["positive"][0]
    while upper["radius"]-lower["radius"] > 2.e-6:
        mid = evaluate(.5*(lower["radius"]+upper["radius"]))
        if mid["ball_upper"] < -5.e-8:
            lower = mid
        elif mid["point_lower"] > 5.e-8:
            upper = mid
        else:
            lower = evaluate(mid["radius"]-8.e-7)
            upper = evaluate(mid["radius"]+8.e-7)
            break
    assert lower["ball_upper"] < -5.e-8 and upper["point_lower"] > 5.e-8
    return dict(screen=test, lower=lower, upper=upper, threshold=threshold)


def main():
    if not __debug__:
        raise RuntimeError("Run with assertions enabled")
    parser = argparse.ArgumentParser(description=__doc__)
    for name in ("scores", "contrasts", "output", "data-root"):
        parser.add_argument("--"+name, type=Path, required=True)
    args = parser.parse_args()
    if args.output.exists():
        raise FileExistsError(args.output)
    initialise_inputs(args.data_root)
    data = json.loads(args.contrasts.read_bytes())
    full = json.loads(args.scores.read_bytes())
    assert full["script_sha256"] == sha(scores.__file__)
    assert data["script_sha256"] == sha(contrasts.__file__)
    screens = [screen(data, full, k) for k in (0, 1)]
    assert len(data["cases"]) == 96
    (f, xd, _, _), = [r for r in records() if r[0].hours == 144 and
                      "M0_0" in r[0].name and r[0].seed == 83]
    inp, scale, *_ = scores.measured(f, None, "passive", None)
    assert scale["obs_sha256"] == screens[0]["digest"]
    y = inp[1][0]
    before = scores.check_last(xd, frozenset(range(f.n)))[0]
    base, frame = scores.fit(*inp, before)
    assert abs(base["score"]-screens[0]["score"]) < 1.e-6
    more = scores.fit(*inp, before | {frozenset(range(5))})[1]
    old, new = refitter(frame.x), refitter(more.x)
    beta, eps = math.log(inp[0].N)-1.96, 5.e-8*inp[0].N
    assert abs(beta-screens[0]["critical"][5]) < 1.e-9
    checks = [enclose(y, old, new, beta+tol*eps, test) for tol, test in enumerate(screens)]
    result = dict(bounds=checks, raw=old(y)[0]-new(y)[0], script_sha256=sha(__file__),
                  scores_sha256=sha(args.scores), contrasts_sha256=sha(args.contrasts))
    print(json.dumps(result, indent=1))
    with args.output.open("x", encoding="utf8") as out:
        json.dump(result, out, allow_nan=False, indent=1)


if __name__ == "__main__":
    main()
