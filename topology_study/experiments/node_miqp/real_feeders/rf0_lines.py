"""RF0.2: customers' loads and what every true line does to the voltages (PLAN_RF.md, section 2). No search, no solver beyond the bounded fits.

For a line C with impedance r, x and downstream flow P_C, Q_C the meters below it see dU = 2 (r P_C + x Q_C) (in U = V^2). Reported per line:
  sd kW        standard deviation of P_C over the hours (loads as simulated: the record times 3, fuse cap)
  sd dV / noise  standard deviation of the voltage drop over the line against the random error of one hourly reading of V0 - V
  alone        the rise of RSS/2 if nothing else could explain the line's effect: its whole variance, over all hours and meters
  D            the rise of RSS/2 when the line is deleted from the true tree and every other line is fitted again, on error-free readings
  D / alone    the part of the effect that no other line can take over
  parent, sibling  correlation of P_C with the rest of its parent line's flow, and the largest one with a sister branch
beta is the price of one line; the line pays on error-free readings when D > beta. Writes RFX/lines.json."""

from __future__ import annotations

import json
import sys

import numpy as np

import rf_cases as C
import rf_model as M


def corr(a, b):
    a, b = a-a.mean(), b-b.mean()
    s = np.sqrt((a*a).sum()*(b*b).sum())
    return float((a*b).sum()/s) if s > 0 else float("nan")


def clean(f):
    from ptid.runs.node_study import Simulator
    return C.meter_noise(Simulator(f), random=0., fixed=False).history()


def lines_of(x, draw, days, ohm=C.NEW, sigma2=None):
    from ptid.method.model import Fitter
    from ptid.method.sets import canonical
    from ptid.runs.node_study import BASE_KW
    f = C.make(x, draw, days, 0, ohm)
    data, pure = C.history(f), clean(f)
    m = M.model(data, sigma2)
    c = M.on(m, pure)
    truth = canonical(f.truth()[0])
    fit, fitc = Fitter(m, truth), Fitter(c, truth)
    rss, theta = fitc.rss(truth)
    noisy = fit.rss(truth)[0]
    fam = canonical([*truth, *fitc.base])
    P, Q, W = pure["P"], pure["Q"], np.zeros(f.n)
    sd_v = np.sqrt(m.sigma2)/2                              # of V0 - V, as sigma2 is that of V0^2 - V^2 (V near 1)
    out = []
    for q in truth:
        k = fam.index(q)
        r, xx = theta[k], theta[k+len(fam)]
        p, qq = P[:, list(q)].sum(1), Q[:, list(q)].sum(1)
        du = 2*(r*p+xx*qq)
        W[:] = 0.
        W[list(q)] = 1.
        W -= m.gamma*W.mean()
        alone = float((W@W)*((du-du.mean())**2).sum()/m.sigma2/2)
        up = [t for t in truth if set(q) < set(t)]
        parent = min(up, key=len) if up else tuple(range(f.n))
        inside = [t for t in truth if set(t) < set(parent)]
        sisters = [t for t in inside if not any(set(t) < set(s) for s in inside) and t != q]
        rest = [i for i in parent if i not in q]
        out.append(dict(customers=len(q), meters=list(q), r_true_fit=.8e3*r, x_true_fit=.8e3*xx, mean_kw=float(p.mean()*BASE_KW),
                        sd_kw=float(p.std()*BASE_KW), peak_kw=float(p.max()*BASE_KW), sd_kvar=float(qq.std()*BASE_KW),
                        sd_dv_pct=float(100*du.std()/2), ratio=float(du.std()/2/sd_v), alone=alone,
                        D=(fitc.rss([t for t in truth if t != q])[0]-rss)/2, D_seen=(fit.rss([t for t in truth if t != q])[0]-noisy)/2,
                        rest=corr(p, P[:, rest].sum(1)) if rest else None, sister=max((corr(p, P[:, list(s)].sum(1)) for s in sisters), default=None)))
    return dict(feeder=x, draw=draw, days=days, ohm=ohm, n=f.n, beta=m.beta, sigma_v=float(sd_v), rss_true_clean=float(rss), lines=out)


def main(feeders, days):
    out = []
    for x in feeders:
        for d in days:
            for k in C.DRAWS:
                v = lines_of(x, k, d)
                out.append(v)
        for d in days:
            a, b = [v for v in out if v["feeder"] == x and v["days"] == d]
            print(f"\n{x}, {d} days, beta {a['beta']:.1f}, error-free misfit of the truth {a['rss_true_clean']:.2f}")
            print("  customers  r mOhm  mean kW  sd kW  peak kW  sd dV %  sd dV/noise   alone      D (draws)     D/alone  D seen (draws)   rest  sister")
            for p, q in sorted(zip(a["lines"], b["lines"]), key=lambda t: (-t[0]["customers"], t[0]["meters"])):
                s = lambda v: "   -" if v is None else f"{v:5.2f}"
                print(f"  {p['customers']:9d} {p['r_true_fit']:7.2f} {p['mean_kw']:8.1f} {p['sd_kw']:6.1f} {p['peak_kw']:8.1f} {p['sd_dv_pct']:8.4f} {p['ratio']:11.3f} "
                      f"{p['alone']:8.1f} {p['D']:8.1f} {q['D']:7.1f} {p['D']/p['alone']:8.2f} {p['D_seen']:9.1f} {q['D_seen']:7.1f}  {s(p['rest'])}  {s(p['sister'])}")
        (M.MIRROR/"RFX"/f"lines_{x}_{'_'.join(map(str, days))}.json").write_text(json.dumps([v for v in out if v["feeder"] == x], indent=0))


if __name__ == "__main__":
    main(sys.argv[1].split(","), [int(d) for d in sys.argv[2].split(",")])
