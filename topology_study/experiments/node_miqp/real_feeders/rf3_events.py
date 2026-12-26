"""RF3: why PROP's tree differs from the true one, error by error (PLAN_RF.md, section 3). No search and no MIQP.

  run ROWS.jsonl OUT.json [KEYS]   every PROP row of a rows file (keys F34|0|8|PROP, ...); KEYS a comma list of feeders
  table OUT.json ...               the counts by cause

For one run: the events (missing and false lines that belong together); the best combination of corrected events (is there a better AND more
correct tree?); every event scored with the rest of the tree true on the run's readings, on error-free readings, with the fixed gain errors
only, on 20 other noise draws, and on 20 draws at half the noise. The noise variance, gamma and beta stay the run's."""

from __future__ import annotations

import itertools
import json
import sys
from pathlib import Path

import numpy as np

import rf_cases as C
import rf_model as M

EQUAL, SMALL, MISFIT, STREAMS = .01, 3., .5, range(9000, 9020)


def series(S):
    """The hourly true values that the meters read (Simulator.hours without the meters)."""
    from ptid.cases import physics
    v, s = S.f.flow(S.p[:4*S.f.hours], S.q[:4*S.f.hours], S.v0[:4*S.f.hours], None)
    h = physics.hourly
    return tuple(h(a) for a in (S.p[:4*S.f.hours], S.q[:4*S.f.hours], v, S.v0[:4*S.f.hours], s))


def readings(f, true=None, **how):
    from ptid.runs.node_study import Simulator
    S = C.meter_noise(Simulator(f), **how)
    p, q, v, v0, s = true or series(S)
    return S.meters.read(0, p, q, v, v0, s)


def crosses(a, b):
    a, b = set(a), set(b)
    return bool(a & b) and not a <= b and not b <= a


def like(a, b):
    a, b = set(a), set(b)
    return len(a & b)/len(a | b)


def events(truth, found):
    """[(missing lines, false lines)] that belong together: lines that cross, or a missing line and the false line most like it (at
    least half of their joint meters shared)."""
    miss, false = [x for x in truth if x not in found], [x for x in found if x not in truth]
    node = [("m", x) for x in miss]+[("f", x) for x in false]
    at = {x: i for i, x in enumerate(node)}
    root = list(range(len(node)))

    def top(i):
        while root[i] != i:
            i = root[i]
        return i
    links = [(("m", a), ("f", b)) for a in miss for b in false if crosses(a, b)]
    for a in miss:
        near = max(false, key=lambda b: like(a, b), default=None)
        if near is not None and like(a, near) >= .5:
            links.append((("m", a), ("f", near)))
    for a, b in links:
        root[top(at[a])] = top(at[b])
    out = {}
    for x, i in at.items():
        out.setdefault(top(i), ([], []))[x[0] == "f"].append(x[1])
    return sorted(out.values(), key=lambda e: (-sum(map(len, e[0])), e))


def swapped(tree, out, new):
    return sorted((set(tree)-set(out)) | set(new), key=lambda c: (len(c), c))


def _kept(tree, truth, n):
    from ptid.method.mast import metrics
    return metrics(tree, truth, n)["mast_size"]


def cause(e, small=SMALL):
    """PLAN_RF.md, section 3: one cause for an event that the best combination does not correct."""
    price, S = e["price"], e["S"]                          # price = beta (false - missing): below 0 the error saves lines
    if S < -MISFIT:                                        # the error fits error-free readings better than the truth
        return "model mismatch"
    if price <= 0 and S < small:
        return "limited excitation"
    if S+price < 0:
        return "structural price"
    return "random noise" if e["fixed"] >= 0 else "fixed meter errors"


def shape(e):
    m, f = len(e[0]), len(e[1])
    if not f:
        return "line missing"
    if not m:
        return "line added"
    return "customers" if m == f == 1 else "several lines"


def diagnose(row):
    from ptid.method.model import Fitter
    from ptid.method.sets import canonical
    from ptid.runs.node_study import Simulator
    f, data, m = M.of_row(row)
    true = series(Simulator(f))
    again = readings(f, true, stream=row.get("stream"))
    # to 1e-12 pu, not to the bit: with the screened feeders' kept meters the head's hourly power is summed in another order (3e-17 pu)
    assert all(np.abs(np.asarray(again[k], float)-np.asarray(data[k], float)).max() < 1e-12 for k in C.KEYS), "the readings are not the run's"
    truth, found = canonical(f.truth()[0]), canonical(tuple(c) for c in row["arms"]["WGT"]["tree"])
    ev = events(truth, found)
    every = canonical([*truth, *found])
    fit = Fitter(m, every)
    H = lambda T, F=fit: F.rss(T)[0]/2+m.beta*len(T)
    out = dict(key=row["key"], n=f.n, beta=m.beta, start=f.start, kept=_kept(found, truth, f.n), H_found=H(found), H_true=H(truth),
               true=len(truth), found=len(found), right=len(set(truth) & set(found)), events=[], lines=[])
    assert abs(out["H_found"]-row["H"]["found"]) < 1e-3 and abs(out["H_true"]-row["H"]["true"]) < 1e-3, "H differs from the run's"
    # the best combination of corrected events
    best = (out["H_found"], ())
    for r in range(1, len(ev)+1):
        for ks in itertools.combinations(range(len(ev)), r):
            T = swapped(found, [x for k in ks for x in ev[k][1]], [x for k in ks for x in ev[k][0]])
            best = min(best, (H(T), ks))
    T = swapped(found, [x for k in best[1] for x in ev[k][1]], [x for k in best[1] for x in ev[k][0]])
    gain = out["H_found"]-best[0]
    corrected = best[1] if gain > EQUAL else ()
    out.update(best_gain=gain, best_events=list(corrected), best_kept=_kept(T, truth, f.n) if corrected else out["kept"])
    # the readings' versions
    versions = dict(clean=dict(random=0., fixed=False), fixed=dict(random=0.))
    versions.update({f"n{s}": dict(stream=s) for s in STREAMS})
    versions.update({f"h{s}": dict(stream=s, random=.5) for s in STREAMS})
    fits = {"seen": fit}
    fits.update({v: Fitter(M.on(m, readings(f, true, **how)), every) for v, how in versions.items()})
    for k, e in enumerate(ev):
        W = swapped(truth, e[0], e[1])                     # the true tree with this one error
        lead = {v: (F.rss(W)[0]-F.rss(truth)[0])/2 for v, F in fits.items()}
        price = m.beta*(len(e[1])-len(e[0]))
        back = H(swapped(found, e[1], e[0]))-out["H_found"]                 # PROP's tree with only this error corrected
        q = dict(missing=[list(x) for x in e[0]], false=[list(x) for x in e[1]], shape=shape(e), price=price, S=lead["clean"], fixed=lead["fixed"]+price,
                 seen=lead["seen"]+price, alone=back, lost=f.n-_kept(W, truth, f.n), search=k in corrected,
                 wins=sum(lead[f"n{s}"]+price > 0 for s in STREAMS), wins_half=sum(lead[f"h{s}"]+price > 0 for s in STREAMS),
                 mean=float(np.mean([lead[f"n{s}"] for s in STREAMS]))+price)
        q["cause"] = "search" if q["search"] else cause(q)
        q["causes"] = {str(s): "search" if q["search"] else cause(q, s) for s in (1., 3., 4.6)}
        out["events"].append(q)
    # every true line
    rss, clean = fit.rss(truth)[0], fits["clean"].rss(truth)[0]
    for x in truth:
        near = max(found, key=lambda b: like(x, b), default=())
        rest = [t for t in truth if t != x]
        out["lines"].append(dict(line=list(x), found=x in found, D=(fit.rss(rest)[0]-rss)/2, D_clean=(fits["clean"].rss(rest)[0]-clean)/2,
                                 like=like(x, near) if near else 0., near=len(near), left_out=len(set(x)-set(near)), put_in=len(set(near)-set(x))))
    return out


def run(rows, out, only=None):
    R = [json.loads(x) for x in open(rows, encoding="utf-8")]
    res = []
    for r in R:
        if r["key"].startswith("same") or r["arm"] != "PROP" or r["layout"] not in (only or C.FEEDERS) or r["key"].endswith("|1"):   # F36 at 1 milliohm apart
            continue
        q = diagnose(r)
        res.append(q)
        print(q["key"], f"kept {q['kept']}/{q['n']}, H found less true {q['H_found']-q['H_true']:+.2f}; best combination gains {q['best_gain']:.2f};",
              "; ".join(f"{e['shape']} {[len(x) for x in e['missing']]}->{[len(x) for x in e['false']]} {e['cause']} (S {e['S']:.1f}, seen {e['seen']:+.1f}, wins {e['wins']}/20, lost {e['lost']})"
                        for e in q["events"]), flush=True)
    Path(out).write_text(json.dumps(res, indent=0))


if __name__ == "__main__":
    if sys.argv[1] == "run":
        run(sys.argv[2], sys.argv[3], sys.argv[4].split(",") if len(sys.argv) > 4 else None)
