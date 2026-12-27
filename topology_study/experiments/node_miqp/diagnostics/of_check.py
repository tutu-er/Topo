"""OF's procurement check (EXPERIMENTS.md, "OF paired seed-81 check", recorded 2026-12-19 14:38 UTC before any row).
For every probing day of ROWS (day_replay rows: PROP's days and the baselines' RAND-H, RAND-F and EXC; one-day splits),
hour by hour, with the participants rebuilt as the day ran them (households.world from the passive history in the
row's world, each hour's menu, then the hour's order delivered, as probe_cert.rebuild_day replays a day):
  offers    each ordered u_i is one of meter i's own offers of that hour (Households.offers_at; since OF the M set's
            microgrids too, Microgrids.menu), never resized. The A orders as the rows log them (kW to 1e-6, so within
            5e-7 kW of the offer; the offers of a meter lie at least MIN_KW / SIZES apart, so the match is unique), the
            M orders from the delivery log's unrounded accepted kW (within 1e-9 pu). A day of the battery world's
            version 1 (before OF: code a6f837c, whose probing day is 71769df's) had no M menu: its M orders are
            counted, not failed: own-range blocks (k / SIZES of the meter's own range that hour and way, k = 1..SIZES,
            within 1e-9 pu) or resized (cut by the voltage band, the budget or the transformer, probe.feasible_blocks);
  budget    the hour's committed CNY (the matched offers' CNY; version-1 M: the flat cost) within min(cap_hour, cap_day
            - the day's committed before the hour), the day's within cap_day (1e-6 CNY); sum |u| within the power cap
            as the row's code computed it (cap_of by the row's cap version: probe_cert.order_cap on the passive
            history since CAP; before CAP the M set's from the demand over the case's hours, the probing day's own
            included; 1e-6 pu: the order MIQP's feasibility tolerance; a baseline hour's logged cap_kw must be it); at
            most HOMES participants (the row's budget); the logged costs are the
            offers' (the hour's to its 0.1 CNY rounding in rows before OF's point 7, unrounded since; the M delivery
            log's committed, which rows before point 7 hold, to 0.001; the day's to 1e-6);
  delivery  each hour delivered again from the world's state (an A order snapped to its offer, an M order at its
            accepted kW): delivered kWh, accepted kWh and settled CNY equal the logged ones exactly (settled: rows
            before OF's point 7 hold it to 0.001 CNY, equal to the recomputed one so rounded) (the world's rules:
            an M microgrid is paid the flat price on the energy delivered in the accepted direction, at most the
            accepted; an A home at its offer's unit price, as delivered); delivered at most accepted, settled at most
            committed;
  plan      a baseline day (the split's "baseline"): with --plan PLAN.jsonl, its plan's total is the plan file's day of
            the same case (settled CNY: P0's D6 basis); the record gives r_S = settled / the plan (D6's settled ratio,
            as baseline_ratio.py);
  participants  participants_check's counters on each file must be 0 (no room, over room, room_cut, over range,
            violations);
  precision (a record, OF's point 7) the day's settled CNY at full precision (recomputed) less the logged; on a
            baseline day also its plan hours' targets and carry again with the full-precision settled (from the
            logged plan, the day's own hourly budget, its basis): the largest |change| of a target and of a carry,
            and the change of the unspent CNY: by how much a day logged with settled to 0.001 CNY moves.
It prints a line per day and per file, then "OF CHECK PASSED" or "OF CHECK FAILED: {violation: count}" (exit 1).
--expect N: the files hold N rows in all. --json OUT: the per-day records (orders, offers, own-range and resized
blocks, committed and settled CNY, accepted and delivered kWh, the power cap, r_S) for the readout. Runs on rows of
OF's code and of a6f837c alike, from a checkout of OF's code (the A worlds, the M ranges and every delivery are the
same in both versions; only the M menu differs).

Run from topology_study:
    python -B experiments/node_miqp/diagnostics/of_check.py ROWS.jsonl [...] [--expect N] [--plan PLAN.jsonl]
        [--json OUT]
"""
import json
import sys
from collections import Counter

import numpy as np

sys.path.insert(0, "experiments/node_miqp/diagnostics")
import participants_check as pc                       # noqa: E402
from probed_baselines import case                     # noqa: E402

KW_TOL = 5e-7+1e-9          # kW: an A order as logged (to 1e-6 kW) against its offer
PU_TOL = 1e-9               # pu: an M order (the delivery log's unrounded accepted kW) against its offer
CAP_TOL = 1e-6              # pu: sum |u| against the power cap
CNY_TOL = 1e-6              # CNY: budgets and sums of unrounded costs
HOUR_COST_TOL = .05+1e-9    # CNY: the hour's logged cost (to 0.1)
MG_COST_TOL = 5e-4+1e-9     # CNY: the M delivery log's committed (to 0.001)
COUNTERS = ("no room", "over room", "room_cut", "over range", "violations")      # participants_check's, per set


def name_of(r):
    return r["feeder"] if isinstance(r["feeder"], str) else r["feeder"]["name"]


def version_of(S):
    """The battery world's version a rung ran in (households.battery_world; None outside the battery world)."""
    return (((S.get("switches") or {}).get("world") or {}).get("battery_world") or {}).get("version")


def cap_version_of(S):
    """The power cap's revision a rung ran (probe_cert.CAP_VERSION, run_switches "cap"; rows without it ran 1)."""
    return ((S.get("switches") or {}).get("cap") or {}).get("version", 1)


def cap_of(f, passive, version):
    """The hour's power cap (pu) as a row of cap version `version` computed it: 2 (CAP, 2026-12-19)
    probe_cert.order_cap on the passive history; 1 (before CAP) the same, but the M set's from the demand over the
    case's hours, the probing day's own realised demand included (the A set's was the passive data's in both)."""
    from ptid.runs import probe_cert as P
    if version >= 3:                                    # the cleanup of 2026-12-27: kW per customer
        return P.order_cap(passive, f)
    if getattr(f, "der", ""):                           # 1 and 2: 25% of the demand before PV and battery
        hours = f.hours if version == 1 else len(passive["P"])
        return .25*float(f.demand(0)[0][:4*hours].sum(axis=1).mean())
    return .25*float(np.abs(passive["P"]).mean(axis=0).sum())


def matched(offers, i, x, tol):
    """Meter i's offer nearest x (signed, pu) as (pu, CNY), or None when none lies within tol."""
    opts = offers.get(int(i)) or []
    if not opts:
        return None
    a, c = min(opts, key=lambda o: abs(o[0]-x))
    return (a, c) if abs(a-x) <= tol else None


def own_block(up, down, a, sizes, tol=PU_TOL):
    """Whether the signed order a (pu) is k / sizes of the meter's own range that way (up, down: pu), k = 1..sizes."""
    top = up if a > 0 else down
    return top > 0 and any(abs(abs(a)-top*k/sizes) <= tol for k in range(1, sizes+1))


def hour_orders(order_kw, accepted_kw, offers, m_set, version, ranges, base_kw, sizes):
    """One hour's orders against the hour's offers (pure: the tests run it on toy logs). order_kw: the row's {meter:
    kW} (to 1e-6); accepted_kw: the M delivery log's unrounded {meter: kW} (None for the A set); offers: {meter: [(pu,
    CNY), ...]}; ranges: (up, down) pu per meter (version-1 M days). Returns dict(u={meter: pu}: the order (an A order
    matched: its offer), cny: the matched offers' CNY (None when an order is no offer or on a version-1 M day),
    not_offer, own, resized: [meters])."""
    out = dict(u={}, cny=0., not_offer=[], own=[], resized=[])
    for i in sorted(int(k) for k in (order_kw or {})):
        if m_set:
            x, tol = float(accepted_kw[str(i)] if str(i) in accepted_kw else accepted_kw[i])/base_kw, PU_TOL
        else:
            x, tol = float(order_kw[str(i)] if str(i) in order_kw else order_kw[i])/base_kw, KW_TOL/base_kw
        out["u"][i] = x
        if m_set and version == 1:              # no M menu before OF: own-range blocks or resized
            out["cny"] = None
            (out["own"] if own_block(ranges[0][i], ranges[1][i], x, sizes) else out["resized"]).append(i)
            continue
        hit = matched(offers, i, x, tol)
        if hit is None:
            out["not_offer"].append(i)
            out["cny"] = None
            continue
        if not m_set:
            out["u"][i] = hit[0]                # the A order is its offer (the log rounds it)
        if out["cny"] is not None:
            out["cny"] += hit[1]
    return out


def check_day(f, S, r, d, plan_rows=None):
    """The one probing day d of split S of row r on case f: (record, Counter of violations, [notes])."""
    from ptid.runs import households as hh, probe_cert as P
    from ptid.runs.node_study import BASE_KW, Simulator
    name, bad, notes = name_of(r), Counter(), []
    kind, version = hh.kind_of(S.get("switches")), version_of(S)
    m_set = bool(getattr(f, "der", ""))
    if kind != "battery":
        bad["world not battery"] += 1
    first = f.hours-24
    sim = Simulator(f)
    cap_version = cap_version_of(S)
    cap = cap_of(f, sim.hours(0, first), cap_version)  # pu: probe_day's, as the row's code computed it
    world = hh.world(f, sim, first, kind)
    world.hold_room = False                             # deliver the hours as the day did (rebuild_day)
    homes, cap_hour, cap_day = (np.inf if r["budget"][x] is None else float(r["budget"][x])
                                for x in ("homes", "cap_hour", "cap_day"))
    rec, spent = Counter(), 0.
    basis = ((d.get("targets") or {}).get("baseline") or {}).get("basis", "settled")
    carry, drift = 0., dict(target=0., carry=0.)        # precision: the carry again at full precision
    for e in d["hourly"]:
        h = int(e["hour"])
        budget = min(cap_hour, cap_day-spent)
        offers = world.menu(h) or {}
        ranges = (world.last[1]/BASE_KW, world.last[2]/BASE_KW) if m_set and kind == "battery" else None
        dl, o = e.get("delivery") or {}, e.get("order") or {}
        x = hour_orders(o, dl.get("accepted") if m_set else None, offers, m_set, version, ranges, BASE_KW, hh.SIZES)
        u = ud = None
        c = 0.
        if o:
            u = np.zeros(f.n)
            for i, a in x["u"].items():
                u[i] = a
            ud = u.copy()                               # delivered: an A order off its menu at its nearest offer
            for i in ([] if m_set else x["not_offer"]):
                near = matched(offers, i, u[i], np.inf)
                ud[i] = near[0] if near else 0.
            c = x["cny"] if x["cny"] is not None else hh.flat_cost(u) if m_set else float(e["cost"])
            bad["hour over its budget"] += c > budget+CNY_TOL
            bad["over the power cap"] += float(np.abs(u).sum()) > cap+CAP_TOL
            bad["over HOMES"] += len(o) > homes
            bad["hour cost not the offers'"] += abs(c-float(e["cost"])) > HOUR_COST_TOL
            if m_set and "committed" in dl:             # (rows before OF's point 7: the log's rounded copy)
                bad["M committed not the offers'"] += abs(c-float(dl["committed"])) > MG_COST_TOL
            spent += c
        if x["not_offer"]:
            bad["order not one of its participant's offers"] += len(x["not_offer"])
            notes.append(f"{name} hour {h}: meters {x['not_offer']} ordered off their menus")
        if "baseline" in e and abs(float(e["baseline"].get("cap_kw", cap*BASE_KW))-cap*BASE_KW) > 1e-9:
            bad["power cap not the day's"] += 1
        _, _, again = world.deliver(h, ud)
        for key in ("kwh_accepted", "kwh_delivered", "settled"):
            same = dl.get(key) == again.get(key) or (key == "settled" and again.get(key) is not None and
                                                     dl.get(key) == round(again[key], 3))     # before point 7
            if not same:
                bad[f"{key} not reproduced"] += 1
                notes.append(f"{name} hour {h}: {key} logged {dl.get(key)}, again {again.get(key)}")
        bad["delivered above accepted"] += float(again.get("kwh_delivered", 0.)) > float(
            again.get("kwh_accepted", 0.))+1e-4
        bad["settled above committed"] += float(again.get("settled", 0.)) > c+1e-3
        b = e.get("baseline") or {}
        if "plan" in b:                                 # a plan hour of a baseline day: its target and carry again
            goal = float(b["plan"])+carry
            drift["target"] = max(drift["target"], abs(min(budget, goal)-float(b["target"])))
            carry = max(0., goal-(c if basis == "committed" else float(again.get("settled", c))))
            drift["carry"] = max(drift["carry"], abs(carry-float(b["carry_out"])))
        rec["hours"] += 1
        rec["order hours"] += bool(o)
        rec["orders"] += len(o)
        rec["offers"] += sum(len(v) for v in offers.values())
        rec["own"] += len(x["own"])
        rec["resized"] += len(x["resized"])
        rec["committed"] += c
        rec["settled"] += float(again.get("settled", 0.))
        rec["kwh_accepted"] += float(again.get("kwh_accepted", 0.))
        rec["kwh_delivered"] += float(again.get("kwh_delivered", 0.))
    bad["day over its budget"] += spent > cap_day+CNY_TOL
    bad["day cost not the offers'"] += abs(spent-float(d["cost"])) > CNY_TOL
    base = S.get("baseline")
    out = dict(feeder=name, set="M" if m_set else "A", version=version, cap_version=cap_version,
               rule=(base or {}).get("rule", "PROP"),
               rep=(base or {}).get("rep"), cap_kw=cap*BASE_KW, committed_logged=float(d["cost"]),
               settled_logged=float(d.get("settled", 0.)), **{a: (round(v, 6) if isinstance(v, float) else v)
                                                              for a, v in rec.items()})
    for a in ("orders", "order hours", "offers", "own", "resized", "committed", "settled", "kwh_accepted",
              "kwh_delivered"):
        out.setdefault(a, 0)
    out["drift"] = dict(settled=rec["settled"]-out["settled_logged"], **(dict(
        drift, unspent=carry-float((d.get("targets") or {}).get("baseline", {}).get("unspent", 0.))) if base else {}))
    if base:
        out["plan_cny"] = float(base["plan_cny"])
        out["r_S"] = rec["settled"]/out["plan_cny"] if out["plan_cny"] > 0 else None
        if plan_rows is not None:
            p = plan_rows.get(name)
            if p is None:
                bad["baseline without its plan row"] += 1
            else:
                pd = next(iter(p["splits"].values()))["days"][0]
                want = sum(float((e.get("delivery") or {}).get("settled", e["cost"])) for e in pd["hourly"]
                           if e.get("order"))
                if abs(want-out["plan_cny"]) > 1e-6:
                    bad["plan not the plan file's day"] += 1
                    notes.append(f"{name}: plan {out['plan_cny']} CNY, the plan file's day settled {want}")
    return out, bad, notes


def check_file(path, plan_rows=None):
    """(records, Counter of violations, [notes], rows) of one file."""
    from ptid.runs import main_cases as mc, probe_cert as P
    recs, bad, notes, n = [], Counter(), [], 0
    for line in open(path, encoding="utf-8"):
        if not line.strip():
            continue
        r, n = json.loads(line), n+1
        for key, S in sorted((r.get("splits") or {}).items()):
            if not S.get("days"):
                continue
            if len(S["days"]) != 1:
                bad["a split of several days (not checked)"] += 1
                continue
            b = r["budget"]                     # the row's prices and world, as day_replay's settings_of
            mc.probe_settings((b["homes"], b["cap_hour"], b["cap_day"], b["value"]), r.get("switches") or (),
                              r.get("refit_arm", "D"))
            f = case(name_of(r), S["hours"]//24, mc.pf_of(S))
            P.battery_days(f, 1, "battery")
            rec, b_, nt = check_day(f, S, r, S["days"][0], plan_rows)
            rec["split"] = key
            recs.append(rec)
            bad.update(b_)
            notes += nt
            rs = "" if "r_S" not in rec else f", r_S {'-' if rec['r_S'] is None else round(rec['r_S'], 4)}"
            print(f"  {rec['feeder']} {rec['rule']}{'' if rec['rep'] is None else ' ' + str(rec['rep'])} "
                  f"v{rec['version']}: {rec['orders']} orders in {rec['order hours']} hours ({rec['offers']} offers), "
                  f"own-range {rec['own']}, resized {rec['resized']}; committed {rec['committed']:.2f}, settled "
                  f"{rec['settled']:.2f} CNY; {rec['kwh_delivered']:.3f} of {rec['kwh_accepted']:.3f} kWh delivered"
                  f"{rs}; precision {' '.join(f'{k} {v:.2g}' for k, v in rec['drift'].items())}"
                  f"{'; ' + str(dict(+b_)) if sum(b_.values()) else ''}")
    c = pc.check(path)
    for key in COUNTERS:
        for x in ("A", "M"):
            bad[f"participants: {x} {key}"] += c.get(f"{x} {key}", 0)
    return recs, bad, notes, n


def take(argv, flag, cast=str):
    """(the value after flag or None, argv without both)."""
    if flag not in argv:
        return None, argv
    i = argv.index(flag)
    return cast(argv[i+1]), argv[:i]+argv[i+2:]


def main(argv):
    expect, argv = take(argv, "--expect", int)
    plan, argv = take(argv, "--plan")
    out, argv = take(argv, "--json")
    plan_rows = None
    if plan is not None:
        plan_rows = {name_of(p): p for p in (json.loads(x) for x in open(plan, encoding="utf-8") if x.strip())}
    recs, bad, notes, rows = [], Counter(), [], 0
    for path in argv:
        print(path)
        rc, b, nt, n = check_file(path, plan_rows)
        recs += rc
        bad.update(b)
        notes += nt
        rows += n
        print(f"{path}: {n} rows, {len(rc)} days; {dict(+b) or 'no violation'}")
    if expect is not None and rows != expect:
        bad[f"rows {rows}, not {expect}"] += 1
    if not recs:
        bad["no probing day"] += 1
    for x in notes[:20]:
        print("  note:", x)
    if out is not None:
        with open(out, "w", encoding="utf-8") as fh:
            json.dump(recs, fh, indent=1)
    v1 = [x for x in recs if x["set"] == "M" and x["version"] == 1]
    if v1:
        print(f"version-1 M days ({len(v1)}): {sum(x['orders'] for x in v1)} orders, {sum(x['own'] for x in v1)} "
              f"own-range blocks, {sum(x['resized'] for x in v1)} resized (by the band, the budget or the transformer)")
    viol = dict(+bad)
    print("OF CHECK PASSED" if not viol else f"OF CHECK FAILED: {viol}")
    return 0 if not viol else 1


if __name__ == "__main__":
    sys.exit(main(sys.argv[1:]))
