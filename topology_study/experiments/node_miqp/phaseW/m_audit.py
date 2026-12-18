"""Audit A1 (EXPERIMENTS.md, "Decisions on the consolidated plan and phase P0", registered 2026-12-18 08:40 UTC; kept, not
a gate): the logged M-set orders of old-world probing days replayed through F1's battery physics.

The old world (households.Rooms, 2026-12-06 to 2026-12-18): each microgrid's battery power is its room every hour, the
order is added to the precomputed PCC net power (the battery's own dispatch untouched, no state of charge), up orders
cut only by the contracted import. The corrected physics (F1, diagnostics/battery_replay.py; the D20 world):
  - the charge is carried from the passive history (Batteries.run from half full; the passive series equals mg_net's
    to 1e-12, asserted), quarter-hour by quarter-hour through the probing day;
  - an order hour has two tracks from the hour's starting charge (Batteries.order_step): the counterfactual (the
    controller's dispatch b0) and the executed (b0 + the order, limited to +-P, the charge in [0, E] and the import
    rule net + b <= max(limit, net + b0)); delivered = executed - counterfactual net power; the executed charge goes on;
  - an hour without an order runs the controller on the executed charge (the rebound of earlier orders);
  - F1's hourly range (StateSimulator.ranges: the largest change each microgrid can hold in all four quarter-hours under
    its own forecast from its exact charge, at most its battery power), from the charge at the hour's start.
Per day and pooled: ordered kWh, kWh deliverable, the share not deliverable (and over- and reverse delivery), meter-
orders above the corrected hourly range (and the kWh above it), orders at meters without a battery, the old world's
shadow charge (the untouched charge plus the accepted energy) outside [0, kWh] (meter-hours, meters, largest excursion),
PCC import above the limit caused by the corrected execution where the no-probing world is within it (at ordered meters
and at other meters, kWh), and the energy by which the corrected metered power differs from what the old world fed the
method (ordered meter-hours; other meter-hours: the rebound). Checks per day: the passive history equals mg_net's
(1e-12 pu); the day with every order removed equals the no-probing series (1e-9 kW); the old world rebuilt from the
logged orders gives the logged delivered kWh (0.01 kWh) and the logged committed CNY.

Offline, read only; the rows are not changed. Run from a topology_study at ea6c5b7 (the battery physics as F1 built
it; PYTHONPATH=.), one process:
    python -B m_audit.py LABEL=X5_ROWS [LABEL=X5_ROWS ...] [--out DAYS.json] [--seeds 81-86] > audit.md
Only M-set days (layouts M*) are replayed. Seeds above 92 are refused before any case is built."""
import argparse
import json
import sys
from collections import defaultdict
from pathlib import Path

import numpy as np

from ptid.runs import households, main_cases as mc
from ptid.runs.node_study import BASE_KW, loads

sys.path.insert(0, str(Path(mc.__file__).resolve().parents[2]/"experiments"/"node_miqp"/"diagnostics"))
import battery_replay as br                 # noqa: E402  (F1: Batteries, StateSimulator.ranges, row_case)

DT = br.DT
EPS = 1e-6                  # kW: an order above its range by more than this counts
MAX_SEED = 92


def seeds_of(spec):
    out = set()
    for part in filter(None, spec.split(",")):
        a, _, b = part.partition("-")
        out |= set(range(int(a), int(b or a)+1))
    return out


def seed(name):
    return int(name.rsplit("_s", 1)[1])


def short(name):
    p = name.split("_")
    return f"{p[3]}_{p[4]}_s{p[6][1:]}"


def ranges(B, room, soc, hour):
    """F1's hourly range (StateSimulator.ranges, its own code) from the charge `soc` at the hour's start."""
    sim = br.StateSimulator.__new__(br.StateSimulator)       # only B, room and soc are read by ranges/holds/forecast
    sim.B, sim.room, sim.soc = B, room, soc.copy()
    return sim.ranges(hour)


def audit_day(row):
    name = row["feeder"]
    if seed(name) > MAX_SEED:
        raise SystemExit(f"refused: {name} is a confirmation seed (> {MAX_SEED})")
    S = row["splits"]["1"]
    d = S["days"][0]
    f = br.row_case(row)                                 # the rung's hours and power factors
    start = f.hours-24
    B = br.Batteries(f)
    n = f.n
    room = f.mg_room()                                   # kW: the old world's room (mg_rating), the range's cap
    kwh = B.kwh
    lim = B.imp if B.imp is not None else mc.FUSE_KW
    up_price, down_price = households.prices()
    pas_all = loads(f)[0]*BASE_KW                        # kW: the no-probing world (mg_net's passive series)
    nets, _, soc = B.run(0, 4*start, kwh/2)
    v1 = float(np.abs(nets-pas_all[:4*start]).max())/BASE_KW
    assert v1 <= 1e-12, f"{name}: passive history differs from mg_net by {v1} pu"
    base_nets, base_socs, base_last = B.run(4*start, 4*(start+24), soc)
    base_soc = np.vstack([base_socs, base_last[None, :]])  # the untouched charge at the day's quarter-hour bounds
    v2 = float(np.abs(base_nets-pas_all[4*start:4*start+96]).max())
    assert v2 <= 1e-9, f"{name}: the day without orders differs from the passive series by {v2} kW"
    hourly = d["hourly"]
    assert [int(e["hour"]) for e in hourly] == list(range(24)), f"{name}: hours {[e['hour'] for e in hourly]}"
    sa = soc.copy()
    shadow = np.zeros(n)
    T = defaultdict(float)
    T["meter_orders"] = T["above"] = 0
    shadow_meters, hours_out = set(), []
    for h, e in enumerate(hourly):
        acc = np.zeros(n)
        for i, v in (e.get("order") or {}).items():
            acc[int(i)] = float(v)
        t0 = 4*(start+h)
        pas = pas_all[t0:t0+4]
        ordered = acc != 0
        if ordered.any():
            r_up, r_down = ranges(B, room, sa, start+h)
            ex = np.where(acc > 0, np.clip(acc-r_up, 0., None), np.clip(-acc-r_down, 0., None))*ordered
            above = ex > EPS
            T["meter_orders"] += int(ordered.sum())
            T["above"] += int(above.sum())
            T["above_kwh"] += float(ex[above].sum())                    # kW over the hour = kWh
            T["no_battery"] += int((ordered & (room <= 0)).sum())
            T["above_room"] += int((np.abs(acc) > room+EPS).sum())
            T["range_zero"] += int((ordered & (np.where(acc > 0, r_up, r_down) <= EPS)).sum())
            sb, pa, nb = sa.copy(), [], []
            for k in range(4):
                na, sa, nbk, sb = B.order_step(t0+k, sa, sb, acc)
                pa.append(na)
                nb.append(nbk)
            pa, nb = np.array(pa), np.array(nb)
            deliv = pa-nb
            sign = np.sign(acc)
            e_acc = np.abs(acc)
            e_del = DT*np.clip(sign*deliv, 0., None).sum(axis=0)
            got = np.minimum(e_del, e_acc)
            T["ordered_kwh"] += float(e_acc.sum())
            T["ordered_up_kwh"] += float(e_acc[acc > 0].sum())
            T["deliverable_kwh"] += float(got.sum())
            T["deliverable_up_kwh"] += float(got[acc > 0].sum())
            T["over_kwh"] += float(np.clip(e_del-e_acc, 0., None).sum())
            T["reverse_kwh"] += float((DT*np.clip(-sign*deliv, 0., None).sum(axis=0)*ordered).sum())
            price = np.where(acc > 0, up_price, down_price)
            T["committed_cny"] += float((price*e_acc).sum())
            T["settled_cny"] += float((price*got).sum())
            if (e_acc-got > 1e-6).any():
                hours_out.append(h)
        else:
            pa = []
            for k in range(4):
                na, sa = B.step(t0+k, sa)
                pa.append(na)
            pa = np.array(pa)
        # the old world: the order on top of the passive net power (room, then the contracted import for up orders)
        held = np.clip(acc, -room, room)
        acc4 = np.tile(held, (4, 1))
        d_old = np.where(acc4 > 0, np.minimum(acc4, np.clip(lim-pas, 0., None)), acc4)
        T["old_delivered_kwh"] += float(DT*np.abs(d_old).sum())
        p_old = pas+d_old
        off = DT*np.abs(pa-p_old).sum(axis=0)
        T["off_ordered_kwh"] += float(off[ordered].sum())
        T["off_other_kwh"] += float(off[~ordered].sum())
        # the old world's shadow charge: the untouched charge plus the accepted energy, at the quarter-hours' ends
        k0 = 4*h
        ends = base_soc[k0+1:k0+5]+shadow+DT*np.arange(1, 5)[:, None]*acc
        bad = B.is_mg & ((ends.min(0) < -1e-9) | (ends.max(0) > kwh+1e-9))
        if bad.any():
            T["shadow_meter_hours"] += int(bad.sum())
            shadow_meters |= set(np.flatnonzero(bad).tolist())
            exc = np.maximum(-ends.min(0), ends.max(0)-kwh)[bad]
            T["shadow_max_kwh"] = max(T["shadow_max_kwh"], float(exc.max()))
        shadow = shadow+acc
        # import above the limit under the corrected execution, against the no-probing world
        op, oe = pas > lim+1e-9, pa > lim+1e-9
        caused, worse = oe & ~op, oe & op & (pa > pas+1e-9)
        om = np.broadcast_to(ordered[None, :], op.shape)
        T["imp_caused_ordered_q"] += int((caused & om).sum())
        T["imp_caused_other_q"] += int((caused & ~om).sum())
        T["imp_caused_kwh"] += float(DT*np.where(caused, pa-lim, 0.).sum())
        T["imp_caused_max_kw"] = max(T["imp_caused_max_kw"], float(np.where(caused, pa-lim, 0.).max(initial=0.)))
        T["imp_worsened_q"] += int(worse.sum())
        T["imp_pre_q"] += int(op.sum())
    T["shadow_meters"] = len(shadow_meters)
    T["soc_end_diff_kwh"] = float(np.abs(sa-base_soc[-1]).sum())
    logged = dict(kwh=float(d.get("kwh") or 0.), delivered=float(d.get("kwh_delivered") or 0.),
                  cost=float(d.get("cost") or 0.), settled=float(d.get("settled") or 0.),
                  fuse_cut=float(d.get("fuse_cut") or 0.))
    checks = dict(passive_pu=v1, noorder_kw=v2,
                  old_delivered_ok=abs(T["old_delivered_kwh"]-logged["delivered"]) <= .01,
                  ordered_ok=abs(T["ordered_kwh"]-logged["kwh"]) <= .01,
                  committed_ok=abs(T["committed_cny"]-logged["cost"]) <= .05)
    frac = soc[B.is_mg]/kwh[B.is_mg]
    return dict(feeder=name, n=n, microgrids=int(B.is_mg.sum()),
                start_soc=dict(min=round(float(frac.min()), 3), median=round(float(np.median(frac)), 3),
                               max=round(float(frac.max()), 3)),
                totals={k: (round(v, 4) if isinstance(v, float) else v) for k, v in T.items()},
                logged=logged, checks=checks, short_hours=hours_out,
                world=((S.get("switches") or {}).get("world") or {}).get("kind"))


def pct(a, b):
    return f"{100*a/b:.1f}%" if b else "-"


def line(lab, name, t, lg, ck):
    ok = all(v for k, v in ck.items() if k.endswith("_ok")) if ck else True
    return (f"| {lab} | {name} | {t['ordered_kwh']:.1f} | {t['deliverable_kwh']:.1f} | "
            f"{t['ordered_kwh']-t['deliverable_kwh']:.1f} ({pct(t['ordered_kwh']-t['deliverable_kwh'], t['ordered_kwh'])}) | "
            f"{t['over_kwh']:.1f} / {t['reverse_kwh']:.1f} | {t['meter_orders']:.0f} | {t['above']:.0f} "
            f"({pct(t['above'], t['meter_orders'])}) | {t['above_kwh']:.1f} | {t['range_zero']:.0f} | "
            f"{t['no_battery']:.0f} | {t['shadow_meter_hours']:.0f} / {t['shadow_meters']:.0f} / {t['shadow_max_kwh']:.2f} | "
            f"{t['imp_caused_ordered_q']:.0f} / {t['imp_caused_other_q']:.0f} / {t['imp_caused_kwh']:.2f} | "
            f"{t['off_ordered_kwh']:.1f} / {t['off_other_kwh']:.1f} | {t['committed_cny']:.0f} / {t['settled_cny']:.0f} | "
            f"{lg['delivered']:.1f} | {'ok' if ok else 'CHECK'} |")


HEAD = ("| arm | day | ordered kWh | deliverable kWh | not deliverable kWh (share) | over / reverse kWh | meter-orders "
        "| above the corrected range (share) | kWh above the range | range 0 in the ordered direction | at meters "
        "without a battery | old shadow charge outside [0, E]: meter-hours / meters (summed over days) / largest kWh | import over the "
        "limit caused: quarter-hours at ordered / other meters / kWh | metered kWh off the old world: ordered / other "
        "meter-hours | CNY committed / settled as deliverable | old world's logged delivered kWh | checks |")
SEP = "| --- | --- |" + " ---: |"*15 + " --- |"


def main():
    ap = argparse.ArgumentParser(description=__doc__, formatter_class=argparse.RawDescriptionHelpFormatter)
    ap.add_argument("rows", nargs="+", help="LABEL=X5_ROWS")
    ap.add_argument("--out", default=None, help="the per-day records as JSON")
    ap.add_argument("--seeds", default="81-86")
    a = ap.parse_args()
    seeds = seeds_of(a.seeds)
    if any(s > MAX_SEED for s in seeds):
        raise SystemExit(f"refused: seeds above {MAX_SEED} are confirmation seeds")
    recs = defaultdict(list)
    for spec in a.rows:
        lab, _, path = spec.partition("=")
        for x in open(path, encoding="utf-8"):
            if not x.strip():
                continue
            r = json.loads(x)
            if seed(r["feeder"]) not in seeds or not r["feeder"].split("_")[3].startswith("M"):
                continue
            if not (r.get("splits") or {}).get("1", {}).get("days"):
                continue
            rec = audit_day(r)
            rec["label"] = lab
            recs[lab].append(rec)
            print(f"- {lab} {short(r['feeder'])}: done", file=sys.stderr, flush=True)
    print("# Audit A1: old-world M orders replayed through F1's battery physics\n")
    print(f"Rows: {', '.join(a.rows)}; seeds {a.seeds}; M days per arm: "
          + ", ".join(f"{lab} {len(v)}" for lab, v in recs.items()) + ".\n")
    print("Prices as the rows (flat, up / down CNY per kWh): " + " / ".join(map(str, households.prices())) + ". "
          "'Above the corrected range': the order exceeds F1's hourly range from the executed charge at the hour's "
          "start. Shadow charge: the old world's implied charge (the untouched controller's charge plus the accepted "
          "energy), counted per meter-hour with any quarter-hour end outside [0, E]. Import caused: the corrected "
          "metered power above the contracted limit where the no-probing world is within it. Metered kWh off: the "
          "corrected metered power against the old world's (the order on the passive series, cut at the import "
          "limit), summed |difference| x 0.25 h; 'other' meter-hours carry the rebound of earlier orders.\n")
    print(HEAD)
    print(SEP)
    pooled = defaultdict(float)
    pooled_lg = defaultdict(float)
    for lab, rs in recs.items():
        tot, tlg = defaultdict(float), defaultdict(float)
        for r in sorted(rs, key=lambda r: r["feeder"]):
            print(line(lab, short(r["feeder"]), defaultdict(float, r["totals"]), r["logged"], r["checks"]))
            for k, v in r["totals"].items():
                if k.endswith("_max_kwh") or k.endswith("_max_kw"):
                    tot[k] = max(tot[k], v)
                    pooled[k] = max(pooled[k], v)
                else:
                    tot[k] += v
                    pooled[k] += v
            for k, v in r["logged"].items():
                tlg[k] += v
                pooled_lg[k] += v
        print(line(lab, f"**all {len(rs)} days**", tot, tlg, None))
    if len(recs) > 1:
        print(line("pooled", f"**all {sum(map(len, recs.values()))} days**", pooled, pooled_lg, None))
    print("\nChecks per day (all must hold): the passive history equals mg_net's to 1e-12 pu; the day with no order "
          "equals the passive series to 1e-9 kW; the old world rebuilt from the logged orders gives the logged ordered "
          "and delivered kWh (0.01) and the logged committed CNY (0.05).\n")
    bad = [(r["label"], short(r["feeder"]), r["checks"]) for rs in recs.values() for r in rs
           if not all(v for k, v in r["checks"].items() if k.endswith("_ok"))]
    print(f"Days failing a check: {len(bad)}" + "".join(f"\n- {lab} {c}: {ck}" for lab, c, ck in bad))
    worst = sorted((r for rs in recs.values() for r in rs),
                   key=lambda r: -(r["totals"]["ordered_kwh"]-r["totals"]["deliverable_kwh"]))[:5]
    print("\nLargest undeliverable days: " + "; ".join(
        f"{r['label']} {short(r['feeder'])} {r['totals']['ordered_kwh']-r['totals']['deliverable_kwh']:.1f} of "
        f"{r['totals']['ordered_kwh']:.1f} kWh (hours short: {r['short_hours']})" for r in worst))
    if a.out:
        json.dump({lab: rs for lab, rs in recs.items()}, open(a.out, "w", encoding="utf-8"), indent=1)


if __name__ == "__main__":
    main()
