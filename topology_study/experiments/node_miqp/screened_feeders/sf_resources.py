"""P1.3 (PLAN_SF.md): the assumed resources of the 28 EDP-M cases (seven feeders, four scenarios), before any identification run. No fits.

  python sf_resources.py OUT.json OUT.md
  python sf_resources.py OUT.json OUT.md S3M F101,F34,F95        another kind and fewer feeders (PLAN_X3M.md, PLAN_X2M.md: the same scenarios at load x 3, x 2)

Passive use: the 20 passive days. Flexibility: what the participants would offer in each hour of day 6 (hours 120-143, the probing day), with the
charge that the passive history left and no order earlier in the day. The true lines are used for the coverage table only."""

import json
import sys
from dataclasses import replace

import numpy as np

ORDER, DAYS, START = ("F83", "F101", "F100", "F397", "F34", "F95", "F36"), 20, 120
PANEL, SMALL = .4, 1.                      # kWp of one panel; kWh of a very small battery: sizes to be looked at below these


def case(x, k, kind="SM"):
    from ptid.runs import households as hh, main_cases as mc, probe_cert as P
    from ptid.runs.node_study import BASE_KW, Simulator
    from ptid.cases import edp_feeder as E
    f = replace(mc.make_main(x+kind, 81, k, "feeder"), hours=24*DAYS)
    is_mg, kwp, orient, bat, kwh, _ = f.mg()
    gross = f.demand(0)[0]*BASE_KW
    B = hh.Batteries(f, 0)
    net, soc, _ = B.run(0, B.T, B.kwh/2)
    pv = gross-B.pre
    day = gross.sum(0)*.25/DAYS
    hourly = gross.reshape(-1, 4, f.n).mean(1)
    m = np.flatnonzero(is_mg)
    house = gross[:, m]
    # day 6: offers without any order
    g = replace(f, hours=START+24)
    sim = Simulator(g)
    w = hh.world(g, sim, START, "battery")
    data = sim.hours(0, START)
    cap = P.order_cap(data, replace(g, hours=START))*BASE_KW
    up, down, offers = [], [], []
    for h in range(24):
        menu = w.menu(h)
        up.append(w.last[1].copy())
        down.append(w.last[2].copy())
        offers.append(len(menu))
        w.deliver(h, None)
    up, down = np.array(up), np.array(down)
    phases = np.array([len(c[2]) for c in E.customers(f.feeder)])
    lines = []
    for t in f.truth()[0]:
        t = np.array(t)
        inside = [set(s) for s in f.truth()[0] if set(s) < set(t)]
        own = np.array([i for i in t if not any(i in s for s in inside)], int)
        lines.append(dict(n=len(t), mg=int(is_mg[t].sum()), own=len(own), own_mg=int(is_mg[own].sum()) if len(own) else 0, demand=float(day[t].sum()/day.sum()),
                          up=float(up[:, t].sum(1).mean()), down=float(down[:, t].sum(1).mean()), least=float(np.maximum(up, down)[:, t].sum(1).min())))
    q = lambda v: np.quantile(v, (0, .25, .5, .75, 1)).round(3).tolist()
    return dict(case=f.name, n=f.n, mg=len(m), kwp=q(kwp[m]), kw=q(bat[m]), kwh=q(kwh[m]), scale=q(f.resource_scale()[m]), total=[float(kwp.sum()), float(bat.sum()), float(kwh.sum())],
                gross=float(gross.sum()*.25), pv=float(pv.sum()*.25), pv_share=q(pv[:, m].sum(0)*.25/DAYS/day[m]), days=q(kwh[m]/day[m]), peak=q(bat[m]/hourly[:, m].max(0)),
                near=[float((np.abs(house) < .05).mean()), float((np.abs(net[:, m]) < .05).mean())], reverse=float((net[:, m] < -.01).mean()), feeder_reverse=float((net.sum(1) < 0).mean()),
                least=[float(gross.sum(1).min()), float(net.sum(1).min())], spread=[float(np.diff(house.reshape(-1, 4, len(m)).mean(1), axis=0).std()), float(np.diff(net[:, m].reshape(-1, 4, len(m)).mean(1), axis=0).std())],
                soc=q((soc[:, m]/kwh[m]).ravel()), empty=float((soc[:, m] < .01*kwh[m]).mean()), full=float((soc[:, m] > .99*kwh[m]).mean()), soc_hour=(soc[:, m]/kwh[m]).mean(1).reshape(DAYS, 24, 4).mean((0, 2)).round(3).tolist(),
                cap=cap, up=up.sum(1).round(3).tolist(), down=down.sum(1).round(3).tolist(), offers=offers, lines=lines, small_pv=int((kwp[m] < PANEL).sum()), small_battery=int((kwh[m] < SMALL).sum()),
                import_peak=float(net.max()), above=int((net[:, m] > 14.5+1e-9).sum()), above_gross=int((house > 14.5+1e-9).sum()), three=int((phases[m] == 3).sum()), biggest=float(hourly.max()),
                place=[[int(is_mg[list(k)].sum()), len(k)] for k in f.kid_meters()])


def main_sets():
    """The same quantities for the 48 M cases of the main experiments (seeds 81-86, 8 days), means over the cases."""
    from ptid.runs import households as hh, main_cases as mc
    from ptid.runs.node_study import BASE_KW
    out = []
    for s in range(81, 87):
        for x in ("M1", "M2s", "M2p", "M0"):
            for k in (0, 1):
                f = replace(mc.make_main(x, s, k, "dev"), hours=192)
                m, _, _, bat, kwh, _ = f.mg()
                g, B = f.demand(0)[0]*BASE_KW, hh.Batteries(f, 0)
                net, soc, _ = B.run(0, B.T, B.kwh/2)
                pv, day, step = g-B.pre, g.sum(0)*.25/8, lambda z: np.diff(z.reshape(-1, 4, z.shape[1]).mean(1), axis=0).std()
                out.append([pv.sum()/g.sum(), np.median(pv[:, m].sum(0)*.25/8/day[m]), np.median(kwh[m]/day[m]), np.median(bat[m]/g.reshape(-1, 4, f.n).mean(1)[:, m].max(0)), (np.abs(g[:, m]) < .05).mean(), (np.abs(net[:, m]) < .05).mean(),
                            (net[:, m] < -.01).mean(), (net.sum(1) < 0).mean(), step(g[:, m]), step(net[:, m]), *np.quantile(soc[:, m]/kwh[m], (.25, .5, .75)), (soc[:, m] < .01*kwh[m]).mean(), (soc[:, m] > .99*kwh[m]).mean()])
    a = np.mean(out, 0)
    p = lambda i: f"{100*a[i]:.0f}%"
    return (f"| *main M sets, 8 days* | {p(0)} | {a[1]:.2g} (median) | {a[2]:.2g} (median) | {a[3]:.2g} (median) | {p(4)} -> {p(5)} | {p(6)} | {p(7)} | {a[8]:.2f} -> {a[9]:.2f} "
            f"| {p(10)} / {p(11)} / {p(12)} | {p(13)} / {p(14)} |")


def main(js, md, kind="SM", feeders=",".join(("F83", "F101", "F100", "F397", "F34", "F95", "F36"))):
    import edp_wg
    edp_wg.install()
    ORDER = tuple(feeders.split(","))
    R = {x: [case(x, k, kind) for k in range(4)] for x in ORDER}
    json.dump(R, open(js, "w"))
    avg = lambda x, g: float(np.mean([g(c) for c in R[x]]))
    each = lambda x, g: " / ".join(g(c) for c in R[x])
    both = lambda x, k: each(x, lambda c: f"{min(c[k]):.0f}, {np.mean(c[k]):.0f}")
    charge = lambda x: " / ".join(f"{100*avg(x, lambda c: c['soc'][i]):.0f}%" for i in (1, 2, 3))
    qq = lambda x, k, u="{:.2g}": " / ".join(u.format(np.mean([c[k][i] for c in R[x]])) for i in (0, 2, 4))
    L = ["# P1.3: the assumed resources, before any identification run" if kind == "SM" else f"# The assumed resources at load x {kind[1]}, before any identification run", "", f"Written by `sf_resources.py`. {len(ORDER)} feeders, four fixed scenarios each (physical draws 0, 1, 0, 1; resource configurations 0, 0, 1, 1). M-Adaptive is a scenario assumption, not a survey of installed equipment.", "",
         "## Who and how large", "", "Smallest / median / largest participant, mean of the four scenarios.", "",
         "| feeder | customers | participants, by scenario | scale s | PV, kWp | battery, kW | battery, kWh | all PV, kWp | all batteries, kW / kWh | PV below one panel (0.4 kWp) | batteries below 1 kWh |", "|---|---:|---|---|---|---|---|---:|---|---|---|"]
    for x in ORDER:
        L.append(f"| {x} | {R[x][0]['n']} | {each(x, lambda c: str(c['mg']))} | {qq(x, 'scale')} | {qq(x, 'kwp')} | {qq(x, 'kw')} | {qq(x, 'kwh')} | {avg(x, lambda c: c['total'][0]):.0f} "
                 f"| {avg(x, lambda c: c['total'][1]):.0f} / {avg(x, lambda c: c['total'][2]):.0f} | {each(x, lambda c: str(c['small_pv']))} | {each(x, lambda c: str(c['small_battery']))} |")
    L += ["", "## Against demand, 20 passive days", "", "PV / demand, battery / day and battery / peak: smallest / median / largest participant. Near zero: quarter-hours with less than 0.05 kW at a participant's meter, without and with the resources. Hourly step: standard deviation of the change from one hour to the next.", "",
          "| feeder | PV energy / feeder demand | PV / own demand | battery kWh / own day | battery kW / own peak hour | near zero, without -> with | sending power out | feeder sending out | hourly step, kW, without -> with | charge: 25% / median / 75% | empty / full |", "|---|---:|---|---|---|---|---:|---:|---|---|---|"]
    for x in ORDER:
        L.append(f"| {x} | {100*avg(x, lambda c: c['pv']/c['gross']):.0f}% | {qq(x, 'pv_share')} | {qq(x, 'days')} | {qq(x, 'peak')} | {100*avg(x, lambda c: c['near'][0]):.0f}% -> {100*avg(x, lambda c: c['near'][1]):.0f}% | {100*avg(x, lambda c: c['reverse']):.0f}% "
                 f"| {100*avg(x, lambda c: c['feeder_reverse']):.0f}% | {avg(x, lambda c: c['spread'][0]):.2f} -> {avg(x, lambda c: c['spread'][1]):.2f} | {charge(x)} | {100*avg(x, lambda c: c['empty']):.0f}% / {100*avg(x, lambda c: c['full']):.0f}% |")
    L += [main_sets(), "", "## Flexibility on day 6 against the hour's cap", "", "Sum over the participants of the largest change each can hold for the hour. By scenario where separated by /; hours: smallest and mean of the 24.", "",
          "| feeder | cap, kW | up (more consumption): smallest, mean hour | down: smallest, mean hour | hours with less than the cap, up / down | customers with an offer: smallest, mean hour |", "|---|---:|---|---|---|---|"]
    for x in ORDER:
        L.append(f"| {x} | {avg(x, lambda c: c['cap']):.1f} | {both(x, 'up')} | {both(x, 'down')} "
                 f"| {each(x, lambda c: str(sum(v < c['cap'] for v in c['up'])))} ; {each(x, lambda c: str(sum(v < c['cap'] for v in c['down'])))} | {both(x, 'offers')} |")
    L += ["", "## Where: participants behind every true line (offline)", "", "Customers @ participants by scenario; in brackets the participants among the customers of the line that no smaller line holds.", "", "| feeder | lines | lines without any participant |", "|---|---|---:|"]
    for x in ORDER:
        s = "; ".join(f"{R[x][0]['lines'][i]['n']} @ "+"/".join(str(c["lines"][i]["mg"]) for c in R[x])+" ("+"/".join(str(c["lines"][i]["own_mg"]) for c in R[x])+")" for i in range(len(R[x][0]["lines"])))
        L.append(f"| {x} | {s} | {sum(l['mg'] == 0 for c in R[x] for l in c['lines'])} |")
    L += ["", "## Limits", "", "| feeder | largest hourly demand of a customer, kW | largest quarter-hour import at a meter with resources, kW | participants on three phases | quarter-hours above 14.5 kW at participants: demand alone / net |", "|---|---:|---:|---|---|"]
    for x in ORDER:
        L.append(f"| {x} | {max(c['biggest'] for c in R[x]):.1f} | {max(c['import_peak'] for c in R[x]):.1f} | {each(x, lambda c: str(c['three']))} | {each(x, lambda c: str(c['above_gross']))} ; {each(x, lambda c: str(c['above']))} |")
    open(md, "w", encoding="utf-8", newline="\n").write("\n".join(L)+"\n")
    print("\n".join(L))


if __name__ == "__main__":
    main(*sys.argv[1:])
