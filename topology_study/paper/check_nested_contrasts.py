"""Why can a short old line reverse a comparison of two nested proposals?

From topology_study, after check_window_change.py:
  python -B paper/check_nested_contrasts.py --data-root ROOT --windows WINDOWS --output new.json

Project the three specified response directions, compare sign predictions
with full bounded fits, and separate the voltage error in the same readings.
No new observations are sampled, and no topology search is carried out.
"""

from __future__ import annotations

import argparse
from copy import copy
import hashlib
import json
import math
from pathlib import Path

import numpy as np

from check_cabinet_derivations import THETA, initialise_inputs, tree
from check_fixed_scores import fit, measured, voltage_data, obs_hash
from check_lateral_switch import subset
from check_stopped_pairs import records


def physical(m, g):
    z = np.zeros(m.n)
    z[list(g)] = 1.
    w = z-m.gamma*z.mean()
    u = sum(t*(f@z) for t, f in zip(THETA, (m.Pt, m.Qt)))
    return np.outer(2.*u, w).ravel()/math.sqrt(m.sigma2)


def projections(inp, fixed, lateral, merger, short):
    m, signal, _, _, _ = inp
    _, fr = fit(*inp, fixed)
    q = np.linalg.qr(fr.x[:,fr.live]/fr.l, mode="reduced")[0]
    rays = np.column_stack([physical(m,g) for g in (lateral, merger, short)])
    projected = rays-q@(q.T@rays)
    v = projected/np.linalg.norm(projected, axis=0)
    c = v[:, :2].T @ v[:, 2]
    assert 0. < c[1] < c[0] < 1.
    scale = np.sqrt(1.-c*c)
    after = (v[:, :2]-np.outer(v[:, 2], c))/scale
    assert np.max(abs(after.T @ v[:, 2])) < 1.e-10
    assert np.max(abs(np.linalg.norm(after, axis=0)-1)) < 1.e-10
    assert np.max(abs(q.T @ after)) < 1.e-10
    y, mu, errors, history, day = signal
    # Split the perturbation into columns that add to the observed response.
    columns = np.column_stack((mu, errors[0], errors[1], errors[2]-history-day, history, day))
    assert np.max(abs(columns.sum(1)-y)) < 1.e-10
    rows = np.column_stack((v, after)).T @ columns/math.sqrt(2.)
    before, post = rows[1]-rows[0], rows[4]-rows[3]

    def evaluate(r):
        a, b, s, l, x = r
        gap = c[0]*scale[1]-c[1]*scale[0]
        t = (a*scale[1]-b*scale[0])/gap
        assert abs(x-l-(s-t)*gap/(scale[0]*scale[1])) < 1.e-10
        assert np.max(abs((r[:2]-s*c)/scale-r[3:])) < 1.e-10
        assert np.min(r) > 0.
        return dict(signed=r.tolist(), threshold=t, before=b*b-a*a, after=x*x-l*l,
                    min_error=(x-l)/np.linalg.norm(after[:, 1]-after[:, 0]))

    measured_row = evaluate(rows.sum(1))
    ideal = evaluate(rows[:,0])
    stable = evaluate(rows[:,:4].sum(1))
    return dict(cosine=c.tolist(), contrast_before=before.tolist(), contrast_after=post.tolist(),
                observed=measured_row, linear=ideal, systematic=stable)


def new_response(inp, new):
    # Keep the measured powers, weight, variance and charge fixed.
    m, signal, pq, target, coef = inp
    old_y, mu, errors, _, _ = signal
    mod = copy(m)
    mod.Yt = new.reshape(m.Yt.shape)*math.sqrt(m.sigma2)
    mod.yy = float(new@new)
    diffs = errors.copy()
    diffs[2] += new-old_y
    assert np.max(abs(new-mu-diffs.sum(0))) < 1.e-9
    zero = np.zeros_like(new)
    return mod, (new, mu, diffs, zero, zero), pq, target, coef


def contrast(inp, fixed, lateral, merger, short):
    by = {}
    for key, g in (("small",lateral), ("merged",merger)):
        rec, _ = fit(*inp, fixed|{g})
        rec2, _ = fit(*inp, fixed|{g,short})
        beta = math.log(inp[0].N)-1.96
        by[key] = dict(initial=rec["score"], final=rec2["score"],
                       extra=rec["score"]-rec2["score"]+beta,
                       gap=rec["gap"]+rec2["gap"])
        assert by[key]["extra"] > -1.e-5
    first = by["small"]["initial"]-by["merged"]["initial"]
    last = by["small"]["final"]-by["merged"]["final"]
    assert abs(last-first-(by["merged"]["extra"]-by["small"]["extra"])) < 1.e-7
    return dict(before=first, after=last, **by)


def align(inp, f, digest):
    # Reconstruct the time-varying voltage error before centring it. Split at
    # six days rather than at the five-day probing reference.
    obs, _, _, calibration, _ = voltage_data(f, None)
    assert obs_hash(obs) == digest
    m, signal, pq, y, coef = inp
    values, mu, errors, early, late = signal
    noise = obs["Y"]-calibration

    def scaled(v):
        d = v-m.gamma*v.mean(1, keepdims=True)
        return ((d-d.mean(0))/math.sqrt(m.sigma2)).ravel()

    part = noise.copy()
    part[144:] = 0.
    first = scaled(part)
    rest = scaled(noise-part)
    assert np.max(abs(first+rest-early-late)) < 1.e-9
    return m, (values, mu, errors, first, rest), pq, y, coef


def check(inp, old, lateral, merger, short):
    y, mu, errors, h, d = inp[1]
    models = dict(observed=inp, linear=new_response(inp,mu),
                  ac=new_response(inp,y-errors[2]), systematic=new_response(inp,y-h-d))
    if len(y) > 144*74:
        models.update(early=new_response(inp,y-d), extra=new_response(inp,y-h))
    out = []
    for j in range(8):
        f = subset(j, old)
        assert f|{short} == subset(j+8, old)
        rays = projections(inp, f, lateral, merger, short)
        data = {k:contrast(v,f,lateral,merger,short) for k,v in models.items()}
        out.append(dict(hours=len(y)//74, code=j, rays=rays, fits=data))
    return out


def main():
    if not __debug__:
        raise RuntimeError("Run with assertions enabled")
    p = argparse.ArgumentParser(description=__doc__)
    p.add_argument("--data-root", type=Path, required=True)
    p.add_argument("--windows", type=Path, required=True)
    p.add_argument("--output", type=Path, required=True)
    args = p.parse_args()
    if args.output.exists():
        raise FileExistsError(args.output)
    initialise_inputs(args.data_root)
    w = json.loads(args.windows.read_bytes())
    old = tree(w["cases"]["six"]["old"])
    assert subset(15,old)==tree(w["cases"]["eight"]["old"])
    lateral = frozenset([58,59,60])
    short = frozenset([58,59])
    merger = frozenset(w["cases"]["eight"]["candidates"]["p8_0"]["groups"][0])
    rows = []
    samples = [f for f, *_ in records() if f.seed == 81 and "M2p_1" in f.name]
    assert [f.hours for f in samples] == [144,192]
    for i, f in enumerate(samples):
        inp, meta, *_ = measured(f,None,"passive",None)
        assert meta["obs_sha256"] == w["readings"][i]["obs_sha256"]
        inp = align(inp,f,meta["obs_sha256"])
        part = check(inp, old, lateral, merger, short)
        rows += part
        for tag in part[0]["fits"]:
            gaps = [r["fits"][tag]["after"] for r in part]
            print(f.hours, tag, min(gaps), max(gaps))
    assert len(rows) == 16
    summary = dict(cases=rows, script_sha256=hashlib.sha256(Path(__file__).read_bytes()).hexdigest(),
                   windows_sha256=hashlib.sha256(args.windows.read_bytes()).hexdigest())
    with args.output.open("x", encoding="utf8") as stream:
        json.dump(summary, stream, allow_nan=False, default=lambda x:x.item())


if __name__ == "__main__":
    main()
