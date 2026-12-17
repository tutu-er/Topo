"""The two gates of the registered chain, on opt rows (DESIGN.md 9.4 "Gates"), run after every 5 + k group:

    participants(rows, expect)  a port of participants_check.py (:26-52 at 8190842): every hourly order (kW, as the rows
                                log them) is on a participant of the world the row ran in (households.kind_of of the
                                row's `world`; flat_rating for "flat" or a flat-only feeder, else rating), within its
                                room (rating x BASE_KW, + 1e-6 kW), and no delivery cut an order at the room
                                (room_cut); and the rows number `expect`. Fails when nothing was ordered at all, as
                                the study's check does.
    switches(rows)              a port of phaseOPT.sh:61-71 (the switch check): every day row ran the climbs and the
                                price its options claim: switches.start_climb / switch_climb = options.climbs(o),
                                switches.penalty kind and eta_hours = options.price(o, 24 x), and the hour-24 Model's
                                and the day end's price records carry the same kind and eta hours
    run(directory, expect)      both on the rows of a directory; (ok, lines)

The case of a row is rebuilt from its id (opt.cases.case), so main cases need the data (setup_data.py).
"""
from __future__ import annotations

from collections import Counter

TOL = 1e-6                                              # kW (participants_check.TOL)


def _case(row):
    from opt import cases
    return cases.case(cases.parse(row["key"]["case"]), days=row["x"]+row["k"])


def participants(rows, expect=None):
    """The participants check on opt rows: (ok, Counter)."""
    from opt import core
    c = Counter()
    for r in rows:
        c["rows"] += 1
        if not r.get("days"):
            continue
        f = _case(r)
        kind = core.kind_of(dict(world=r.get("world")))
        rated = core.flat_rating(f) if kind == "flat" or core.flat_only(f) else core.rating(f)
        room = rated[0]*core.BASE_KW
        x = "M" if getattr(f, "der", "") else "A"
        for d in r["days"]:
            c["days"] += 1
            c[f"{x} days"] += 1
            c["world "+kind] += 1
            for e in d.get("hourly", []):
                c[f"{x} room_cut"] += "room_cut" in (e.get("delivery") or {})
                for i, u in (e.get("order") or {}).items():
                    i, kw = int(i), abs(float(u))
                    c["orders"] += 1
                    c[f"{x} orders"] += 1
                    c[f"{x} no room"] += int(room[i] <= 0.)
                    c[f"{x} over room"] += int(kw > room[i]+TOL)
    bad = sum(v for k, v in c.items() if k.endswith(("no room", "over room", "room_cut")))
    ok = not bad and bool(c["orders"]) and (expect is None or c["rows"] == expect)
    return ok, c


def switches(rows):
    """The switch check on opt rows: (ok, problems)."""
    from opt import options
    bad = []
    for r in rows:
        o = options.from_key(r["options"]["key"])
        sc, wc = options.climbs(o)
        price = list(options.price(o, 24*r["x"] if r["k"] else None))
        for d in r.get("days", []):
            s = d.get("switches") or {}
            name = f"{r['key']['case']} {r['point']} day {d['day']}"
            if (s.get("start_climb"), s.get("switch_climb")) != (sc, wc):
                bad.append(f"{name}: climbs {s.get('start_climb')}, {s.get('switch_climb')}, not {sc}, {wc}")
            pen = s.get("penalty") or {}
            if [pen.get("kind"), pen.get("eta_hours")] != price:
                bad.append(f"{name}: penalty {pen.get('kind')}, {pen.get('eta_hours')}, not {price}")
            for where, rec in (("hours", d.get("price")), ("end", (d.get("end") or {}).get("price"))):
                if not rec or [rec.get("kind"), rec.get("eta_hours")] != price:
                    bad.append(f"{name}: the {where} Model's price {rec and [rec.get('kind'), rec.get('eta_hours')]},"
                               f" not {price}")
    return not bad, bad


def run(directory, expect=None):
    """Both gates on the rows of a directory: (ok, printed lines)."""
    from opt import records
    rows = [r for r in records.read_rows(directory) if r.get("k")]
    ok1, c = participants(rows, expect)
    ok2, bad = switches(rows)
    lines = [f"participants: {dict(c)}", "PARTICIPANTS CHECK PASSED" if ok1 else "PARTICIPANTS CHECK FAILED"]
    lines += bad[:20]
    lines.append(f"switch check passed: {len(rows)} rows ran the climbs and the price their options claim" if ok2 else
                 f"SWITCH CHECK FAILED: {len(bad)} problems")
    return ok1 and ok2, lines
