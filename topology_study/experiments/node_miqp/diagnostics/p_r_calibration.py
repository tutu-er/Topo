"""Is p_R = 1/(1 + e^g_R) the chance the leader is wrong on R? (2026-12-06, the user: "the strategy of p_R, laying
emphasis on more probable situations, is right, but 1/(1 + exp g_R) is too huge for questions nearly dropped; can we
fix it?"). From the hourly logs of probing days (rows of probe_cert.split_rung), each question once per build (its first
hour with that rival: the key and its `toward` together), with its gap g_R = H_R - H_lead at that hour (`open`) and
whether R's tree is closer to the truth than the tree the questions were built from (`toward`[0] > 0, MAST meters;
probe_cert.truth_direction; log only, the day never reads it). Per gap bin: the questions, the share with R closer to
the truth (R right), the same (tie), farther; and the mean p_R. Then the logistic fit P(R closer | g) = 1/(1 + e^(a +
b g)) by maximum likelihood (b = 1, a = 0 is today's p_R), on all questions and on the decisive ones (no tie).
Negative gaps (the user, 2026-12-06: "do we have negative g? ... did it happen?"): per hour, the question-hours and
days with g_R < 0, and what became of each such question (closed, left at a rebuild, open at the day's end).
Run from topology_study:
    python -B experiments/node_miqp/diagnostics/p_r_calibration.py ROWS [ROWS ...]
"""
import json
import math
import sys

import numpy as np
from scipy.optimize import minimize

M = 4.6
BINS = [-M, -2, -1, 0, .5, 1, 1.5, 2, 2.5, 3, 3.5, 4, 4.3, M+1e-9]   # g < 0: a rival scored above the leader (the
                                                                     # leader changes only by m, D9)


def questions(paths):
    out = []                                                # (g, toward MAST, feeder, rung)
    for p in paths:
        for line in open(p):
            r = json.loads(line)
            for rung, S in r.get("splits", {}).items():
                for d in S.get("days", []):
                    seen = {}
                    for h in d.get("hourly", []):
                        for k, g in (h.get("open") or {}).items():
                            t = (h.get("toward") or {}).get(k)
                            if t is None or g is None:
                                continue
                            if seen.get(k) == t:              # the same rival as at its build
                                continue
                            seen[k] = t
                            out.append((float(g), int(t[0]), r["feeder"], rung))
    return out


def fit(g, y):
    def nll(ab):
        z = ab[0]+ab[1]*g                                   # P(y = 1) = 1 / (1 + e^z)
        return float(np.sum(np.logaddexp(0, z) - (1-y)*z))
    res = minimize(nll, [0., 1.], method="Nelder-Mead", options=dict(xatol=1e-6, fatol=1e-8, maxiter=4000))
    return res.x, res.fun, nll([0., 1.])


if __name__ == "__main__":
    Q = questions(sys.argv[1:])
    g = np.array([q[0] for q in Q])
    t = np.array([q[1] for q in Q])
    print(f"{len(Q)} questions (each at its build) from {len({q[2] for q in Q})} feeders")
    print("| gap g_R | questions | R closer to the truth | tie | R farther | R closer among decisive | mean p_R today |")
    print("| --- | ---: | ---: | ---: | ---: | ---: | ---: |")
    for lo, hi in zip(BINS, BINS[1:]):
        s = (g >= lo) & (g < hi)
        if not s.any():
            continue
        up, tie, down = (t[s] > 0).sum(), (t[s] == 0).sum(), (t[s] < 0).sum()
        dec = up/(up+down) if up+down else float("nan")
        p = np.mean(1/(1+np.exp(g[s])))
        print(f"| {lo:.1f} to {min(hi, M):.1f} | {s.sum()} | {up} ({up/s.sum():.1%}) | {tie} ({tie/s.sum():.1%}) | "
              f"{down} ({down/s.sum():.1%}) | {dec:.1%} | {p:.1%} |")
    for name, sel in (("all questions", np.ones(len(g), bool)), ("decisive (no tie)", t != 0)):
        (a, b), nll1, nll0 = fit(g[sel], (t[sel] > 0).astype(float))
        at = lambda x: 1/(1+math.exp(a+b*x))
        print(f"{name}: P(R closer | g) = 1/(1 + e^({a:.2f} + {b:.2f} g)); at g = 0, 2, 4, 4.5: "
              f"{at(0):.3f}, {at(2):.3f}, {at(4):.3f}, {at(4.5):.3f} (today 0.5, {1/(1+math.exp(2)):.3f}, "
              f"{1/(1+math.exp(4)):.3f}, {1/(1+math.exp(4.5)):.3f}); log-likelihood gain over today's "
              f"{nll0-nll1:.1f} on {sel.sum()} questions")
    # robustness: each seed alone, and a bootstrap over feeder-rungs (a day's questions share its trees and data)
    dec = t != 0
    for seed in sorted({q[2].split("_s")[-1] for q in Q}):
        s = dec & np.array([q[2].endswith("_s"+seed) for q in Q])
        (a, b), _, _ = fit(g[s], (t[s] > 0).astype(float))
        print(f"seed {seed}, decisive: a = {a:.2f}, b = {b:.2f} ({s.sum()} questions)")
    days = sorted({q[2] for q in Q})                    # a feeder's 5 + 1 and 7 + 1 days share a split key
    of = np.array([days.index(q[2]) for q in Q])
    rng, bs = np.random.default_rng(0), []
    for _ in range(300):
        pick = rng.integers(0, len(days), len(days))
        idx = np.concatenate([np.flatnonzero((of == j) & dec) for j in pick])
        bs.append(fit(g[idx], (t[idx] > 0).astype(float))[0])
    bs = np.array(bs)
    print(f"bootstrap over {len(days)} feeders (their rungs together), decisive: a in [{np.percentile(bs[:, 0], 2.5):.2f}, "
          f"{np.percentile(bs[:, 0], 97.5):.2f}], b in [{np.percentile(bs[:, 1], 2.5):.2f}, "
          f"{np.percentile(bs[:, 1], 97.5):.2f}] (95%)")
    (b1,), nll_b, _ = (lambda r: (r.x, r.fun, 0))(minimize(lambda v: float(np.sum(np.logaddexp(0, v[0]*g[dec]) - (1-(t[dec] > 0))*v[0]*g[dec])), [1.], method="Nelder-Mead"))
    print(f"one parameter (a = 0, P = 1/(1 + e^(b g))), decisive: b = {b1:.3f}")

    # negative gaps hour by hour, and what became of each question that had one
    hours = neg = days = days_neg = 0
    fate = {"closed for the leader": 0, "left at a rebuild": 0, "open at the day's end": 0, "open at the end, g < 0": 0}
    for path in sys.argv[1:]:
        for line in open(path):
            r = json.loads(line)
            for S in r.get("splits", {}).values():
                for d in S.get("days", []):
                    Hs = d.get("hourly", [])
                    byh = {h["hour"]: h for h in Hs}
                    days += 1
                    gaps = [(h["hour"], k, x) for h in Hs for k, x in (h.get("open") or {}).items() if x is not None]
                    hours += len(gaps)
                    neg += sum(x < 0 for _, _, x in gaps)
                    days_neg += any(x < 0 for _, _, x in gaps)
                    for k in {k for _, k, x in gaps if x < 0}:
                        last = max(h for h, kk, _ in gaps if kk == k)
                        nxt = byh.get(last+1)
                        if nxt is None:
                            fate["open at the day's end"] += 1
                            fate["open at the end, g < 0"] += byh[last]["open"][k] < 0
                        elif (nxt.get("closed") or {}).get(k) is not None:
                            fate["closed for the leader"] += 1
                        else:
                            fate["left at a rebuild"] += bool(nxt.get("asked"))
    print(f"negative gaps: {(g < 0).sum()} of {len(g)} questions at their build (lowest {g.min():.2f}); {neg} of {hours} "
          f"question-hours, on {days_neg} of {days} days; what became of them: {fate}")
