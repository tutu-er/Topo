"""The exact settings that every stored run must have recorded, group by group, and the check of one record against them. Plain Python; nothing is taken from the case code, so a wrong setting there cannot hide here.

A probing day (day.jsonl, one row) is accepted only if every recorded setting equals the expected one: world and battery model, aggregate power cap, offers, question weights, kappa, order limits, hourly Leader update, penalty,
customer and money limits, the benchmark rule, the code commit. A missing field, an unknown field, a second value or another commit is refused (`Refused`). Nothing is guessed from a part of the text.

TWO VERSIONS of PROP's probing settings exist and are never mixed:
  adopted   2026-12-28, code d10a7409: cap version 3 = max(1, round(0.2 N)) kW for N customers; no limit on customers or money; no floor under kappa
  earlier   code fbe496d0 and its side lines: cap version 2 = a quarter of the mean passive demand; 12 customers and 2,000 CNY an hour, 30,000 CNY a day; kappa not below 0.25 (fixed in that code, so not recorded)
Other known differences, each written down in `GROUPS`: the value of the evidence (PSI, PSN), the hours behind the penalty's eta (LONG10: ten ordinary days), the day's length.

REUSE of older rows, and why it is right (`REUSE`): the days without orders (NOORD) and PROP's days with homes only."""

import json
import re
from pathlib import Path

from .values import DEFAULT, VALUES, Unregistered, experiment, value as value_of

A6, E9, FB, D1, EB, S7, S6, X8 = ("a6f837cc0ec5335808efc87e2ed652c96e728444", "90e65e090c3f11abc7c3a21330c907a7d347cff9", "fbe496d0fef33a2b5684904307fad48b3c538ddb", "d10a7409cd5679c260c2fcd639d175fdad5a73ac",
                                  "eb22a6aceee341a31f6636486c6f219cc11bdff9", "725ba0a013b2b6eb6c5b1a19be2b7813c240bc3c", "b679d1ca18eccc477aad1a126440c907fd219297", "8bdf20d6b17f74363803cfdeee7663bc5765d661")
REUSE = {
    "NOORD": "The 96 days without orders ran once, with code a6f837cc (battery world version 1, no cap record). Their money limit is 0 CNY, so no order is possible, and no setting that only shapes an order (cap, customer and money limits, kappa, "
             "value of the evidence, offers) can act. What is left is the same in both versions: the record, the noise, the batteries' own control, the hourly questions, the DUAL day end. PROP's and every benchmark's day of the same case has the same "
             "world (same_world.py compared every reading, draw and state that no order can change). Checked with deterministic solver limits on the 8 microgrid cases of seed 81: a6f837cc and 90e65e09 (battery world 2, cap version 2) gave the same day "
             "and the same day end (../EXPERIMENTS.md, 'P1.2M gate checks', 2026-12-20).",
    "P13 homes": "PROP's 48 days with homes only ran with a6f837cc. Battery world 2 and cap version 2 changed only the microgrids' offers and the microgrids' part of the cap; for homes the cap is the same function of the same data in both codes. "
                 "Its orders stay within the cap that the benchmarks of the same case logged with fbe496d0 in all 1,123 hours with an order.",
    "start": "A start is made from ordinary days by Algorithm 1 alone. It has no orders, so its own record of the probing switches does not matter; it must only be PROP's search (3600 s a problem)."}


class Refused(Exception):
    """A record whose settings are missing, ambiguous or not those of its group."""


# ------------------------------------------------------------------ the pieces
BATTERY = dict(hold_tol=1e-07, bisect=40, limit_tol=1e-09, forecast="the same quarter-hour's mean over every earlier day of the net power before the battery",
               start="the passive history's charge (one probing day per passive history)")
BATTERY = {1: dict(BATTERY, version=1), 2: dict(BATTERY, version=2, offers="k/4 of each way's holdable range, k = 1..4, at the flat prices, none below 0.01 kW (the operator drops, never resizes)")}
WORLD = dict(kind="battery", share=.4, battery_share=.25, battery=[3., 6., .5], export_auth=1., load=[2., 2.], defer=.25, rebound=.5, sizes=4, prices=[1.2, 4.])
CAP = dict(adopted=dict(version=3, kw_per_customer=.2), earlier=dict(version=2, share=.25))
LIMITS = dict(adopted=dict(homes=None, cap_hour=None, cap_day=None), earlier=dict(homes=12., cap_hour=2000., cap_day=30000.))
REFIT = dict(labels=False, first_votes=3, first_seconds=900., rounds=8, until_stable=True, select_loop=True, loop_prune=False, node_seconds=240., node_swap=True, select=True, root_swap=False, end_prune=False, prev_root_swap=False,
             prev_prune=False, prev_margin=False)
SWITCHES = dict(steady=True, lead_margin=4.6, new_lines=True, end_climb=True, stakes=True, kappa="usefulness", rb_max=.1, p_s=2, attach=True, order_seconds=20., order_gap=.01)
OLD_WEIGHTS = dict(weights="accuracy", a_r="one", root=2., pi="decided", kappa_half=True, phi=True, half_gap=True, passive_hours=168, devices=0)       # the names of code a6f837cc; half_gap with "accuracy" is the rule HG-W
DUAL = dict(arm="WGT", node_seconds=3600., first_seconds=3600.)                                                                                       # the two last searches of a day: PROP's own limits
LOOP = dict(node_gamma=.5, node_price_from=3, K=9, select_price="gen")
BASE = {"RAND-H": dict(rule="RAND-H", basis="settled", fill="repair", mode=1, seed=20261218, exc=None), "RAND-F": dict(rule="RAND-F", basis="settled", fill="repair", mode=2, seed=20261218, exc=None),
        "EXC": dict(rule="EXC", basis="settled", mode=None, seed=20261218, exc=dict(tol_kw=.001, gap_cny=.01, solver_tol=1e-09, cuts=50, seconds=20.))}


def switches(commit, settings, start=False):
    """The switches a run of `commit` records. start: those of the row that made the start tree (PROP's search limits in `refit`)."""
    old = commit == A6
    s = dict(SWITCHES, code=dict(commit=commit, dirty=False), world=dict(WORLD, battery_world=BATTERY[1 if old else 2]), refit=dict(REFIT, **(dict(first_seconds=3600., node_seconds=3600.) if start else {})),
             **(OLD_WEIGHTS if old else dict(weights="HG-W")))
    if not old:
        s["cap"] = CAP[settings]
    if settings == "adopted":
        s["kappa_min"] = None
    return s


# ------------------------------------------------------------------ the groups: which settings, which commits, which days
def _g(study, settings, commit, start, methods, **kw):
    return dict(dict(study=study, settings=settings, commit=commit, start=start, methods=methods, eta=120, value=20000., hours=(144,)), **kw)


_p13 = lambda method, case: [A6] if case.split("_")[3][0] != "M" and method == "PROP" else [E9, FB] if case.endswith("_s81") else [FB]
GROUPS = {"P13S81": _g("P13", "earlier", _p13, [A6], ("PROP", "RAND-H", "RAND-F", "EXC")), "P13S82to86": _g("P13", "earlier", _p13, [A6], ("PROP", "RAND-H", "RAND-F", "EXC")), "P1_closedR": _g("P13", "earlier", [A6], [A6], ("NOORD",)),
          **{g: _g("CLN", "adopted", [D1], [A6], ("PROP",)) for g in ("CLN81", "CLN8286")}, **{g: _g("BMK", "adopted", [D1], [A6], ("RAND-H", "RAND-F", "EXC")) for g in ("BMK81", "BMK8286")},
          **{g: _g("PSN", "adopted", [D1], [A6], ("PROP",), value=dict(psi5000=5000., psi80000=80000.)) for g in ("PSN81", "PSN8286")}, **{g: _g("LYN", "adopted", [D1], [FB], ("PROP",)) for g in ("LYN81", "LYN8286")},
          "CLO81": _g("CLO", "earlier", [EB], [A6], ("PROP",)), **{g: _g("PSI", "earlier", [FB], [A6], ("PROP",), value=dict(psi5000=5000., psi80000=80000.)) for g in ("PSI81", "PSI8286")},
          **{g: _g("LAY", "earlier", [FB], [FB], ("NOORD", "PROP")) for g in ("LAY81", "LAY8286b")}, **{g: _g("EDP", "earlier", [FB], [FB], ("NOORD", "PROP")) for g in ("EDP1", "EDP2", "EDP3")},
          **{g: _g("EDM", "earlier", [FB], [FB], ("NOORD", "PROP"), hours=(168, 192)) for g in ("EDM1", "EDM2")}, **{g: _g("SFM", "earlier", [S7], [S7], ("NOORD", "PROP")) for g in ("SFM1", "SFM2")},
          "SFM2b": _g("SFM", "earlier", [S6], [S7], ("NOORD", "PROP")), "X2M": _g("X2M", "earlier", [X8], [X8], ("NOORD", "PROP")), **{g: _g("X3M", "earlier", [EB], [EB], ("NOORD", "PROP")) for g in ("X3MA", "X3MB")},
          "LONG5": _g("LONG", "earlier", [EB], [EB], ("NOORD", "PROP"), hours=(168, 192, 216, 240)), "LONG10": _g("LONG", "earlier", [EB], [EB], ("NOORD", "PROP"), hours=(264, 288, 312), eta=240),
          "LONGS2": _g("LONGS", "earlier", [EB], [EB], ("NOORD", "PROP"), hours=(168,)), "LONGS3": _g("LONGS", "earlier", [EB], [EB], ("NOORD", "PROP"), hours=(192,))}
STUDY = {g: x["study"] for g, x in GROUPS.items()}
# The study of probing effectiveness and spending (EXPERIMENTS.md, 2027-01-01): the adopted settings in everything but V, which stands in each job's name and is checked exactly. Apart from `GROUPS`, so that the evidence package and the paper, which
# read GROUPS, never take a day with another V for the method's own. Its 4 + 1 starts are made by code d10a7409 itself and therefore record its cap and kappa (`start_settings`); their eta is that of 96 hours.
_v = lambda *tags: {t: VALUES[t] for t in tags}
_RULES = ("RAND-H", "EXC")
EFFECT = {k+p: x for p in ("81", "8286") for k, x in {
    "EFV": _g("EFV", "adopted", [D1], [A6], ("PROP",), value=_v("psi312", "psi625", "psi1250", "psi2500")), "EFVb": _g("EFV", "adopted", [D1], [A6], ("PROP",), value=_v("psi19", "psi78")),
    "EFMa": _g("EFM", "adopted", [D1], [A6], _RULES, value=_v("psi5000")), "EFMb": _g("EFM", "adopted", [D1], [A6], _RULES, value=_v("psi1250")),
    "EFMc": _g("EFM", "adopted", [D1], [A6], _RULES, value=_v("psi312")),
    "EFDa": _g("EFD", "adopted", [D1], [D1], ("NOORD", "PROP", *_RULES), value=_v("psi20000"), eta=96, hours=(120,), start_settings="adopted"),
    "EFDb": _g("EFD", "adopted", [D1], [D1], ("PROP", *_RULES), value=_v("psi5000"), eta=96, hours=(120,), start_settings="adopted")}.items()}


def registered(name):
    """The name of every job that a group of the study of V must hold, from the protocol alone (never from the plan file or from what is there): four layouts, two draws, one seed or five; RAND-H five times, EXC once; the 4 + 0 starts
    in EFDa only."""
    if name not in EFFECT:
        raise Refused(f"{name}: no registered list of jobs")
    g, out = EFFECT[name], []
    for c in (f"{x}_{k}_s{s}" for s in ((81,) if name.endswith("81") else range(82, 87)) for x in ("M2p", "M2s", "M0", "M1") for k in (0, 1)):
        for m in g["methods"]:
            out += [f"NOORD_{c}"] if m == "NOORD" else [f"{m}{r}_{t}_{c}" for t in g["value"] for r in {"PROP": ("",), "RAND-H": (1, 2, 3, 4, 5), "EXC": (1,)}[m]]
        out += [f"start_{c}"]*(name[:-len("81" if name.endswith("81") else "8286")] == "EFDa")
    return sorted(out)


def group_of(name):
    """A group's settings, from either list."""
    if name not in GROUPS and name not in EFFECT:
        raise Refused(f"unknown group {name}")
    return GROUPS[name] if name in GROUPS else EFFECT[name]


def value_in(group_name, method, psi):
    """The V that a day of this group must record. In a group with more than one value, or of the study of V, a day with orders must name its value; the name must be registered and one of the group's. Without orders V cannot act:
    such a day keeps the default in its record."""
    v = group_of(group_name)["value"]
    if not isinstance(v, dict):
        if psi is not None:
            raise Refused(f"{group_name} {method}: the name holds {psi}, but this group has one value, {v:g}")
        return v
    if method == "NOORD":
        if psi is not None:
            raise Refused(f"{group_name} NOORD: a day without orders has no value ({psi})")
        return DEFAULT
    if psi not in v:
        raise Refused(f"{group_name} {method}: value {psi!r}, must be one of {list(v)}")
    return v[psi]


def expected(group, method, case, psi=None):
    """What a probing day of this group must record, apart from its commits (several can be right, see `GROUPS`)."""
    g = group_of(group)
    if method not in g["methods"]:
        raise Refused(f"{group} has no {method}")
    value = value_in(group, method, psi)
    budget = dict(LIMITS[g["settings"]], value=value)
    if method == "NOORD":
        budget["cap_day"] = 0.
    row = dict(refit_arm="VAL0", start_arm="WGT", switches=[], budget=budget)
    if method == "NOORD":
        row["noord"] = True
    return g, row


# ------------------------------------------------------------------ comparing
def differences(want, got, at=""):
    """Every difference of two nested records, in words. A number and a text are never the same; 1 and True are not the same."""
    if isinstance(want, dict) and isinstance(got, dict):
        out = []
        for k in [*want, *(k for k in got if k not in want)]:
            p = f"{at}.{k}" if at else str(k)
            out += [f"{p} is missing (must be {want[k]!r})"] if k not in got else [f"{p} = {got[k]!r} is not expected"] if k not in want else differences(want[k], got[k], p)
        return out
    same = want == got and isinstance(want, bool) == isinstance(got, bool) and (want is None) == (got is None)
    return [] if same else [f"{at} = {got!r}, must be {want!r}"]


def once(pairs):
    """For json.loads: a key that stands twice in one object is ambiguous."""
    out = {}
    for k, v in pairs:
        if k in out:
            raise Refused(f"{k} stands twice in one record")
        out[k] = v
    return out


def read(text):
    """The rows of a .jsonl text; an ambiguous record is refused."""
    return [json.loads(z, object_pairs_hook=once) for z in text.splitlines() if z.strip()]


def check_day(row, group, method, case, rep=1, psi=None):
    """Refuses a probing day whose recorded settings are not exactly those of its group. Returns what the day is: study, settings, commit, cap version."""
    g, want = expected(group, method, case, psi)
    bad = [] if row.get("feeder") == case else [f"feeder = {row.get('feeder')!r}, must be {case!r}"]
    if list(row.get("splits", {})) != ["1"] or len(row["splits"]["1"].get("days", ())) != 1:
        raise Refused(f"{group} {method} {case}: not one probing day")
    S = row["splits"]["1"]
    bad += differences(want, {k: v for k, v in row.items() if k not in ("feeder", "splits", "replay")})
    if not row.get("replay", "").startswith("probing day of split 1 "):
        bad.append(f"replay = {row.get('replay')!r}")
    for k, commits, start in (("switches", g["commit"](method, case) if callable(g["commit"]) else g["commit"], False), ("start_switches", g["start"], True)):
        got = S.get(k)
        c = ((got or {}).get("code") or {}).get("commit")
        if c not in commits:
            bad.append(f"{k}.code.commit = {c!r}, must be one of {commits}")
            continue
        s = g["settings"] if not start else g.get("start_settings", "earlier")          # a start has no orders, so its probing switches do not act (REUSE["start"]); all but the 4 + 1 study's were made by older codes
        bad += differences(switches(c, s, start), got, k)
    bad += differences(dict(START_CLIMB=0., SWITCH_CLIMB=0., added=[]), S.get("overrides"), "overrides")
    p = S.get("penalty") or {}
    bad += differences(dict(kind="p2", eta_hours=g["eta"]), {k: p.get(k) for k in ("kind", "eta_hours")}, "penalty")
    if S.get("hours") not in g["hours"]:
        bad.append(f"hours = {S.get('hours')!r}, must be one of {g['hours']}")
    b = S.get("baseline")
    if method in BASE:
        if b is None:
            bad.append("baseline is missing")
        else:
            bad += differences(dict(BASE[method], rep=rep), {k: v for k, v in b.items() if k not in ("source", "plan", "plan_hours", "plan_cny", "proposed")}, "baseline")
            bad += [f"baseline.{k} is missing" for k in ("source", "plan", "plan_hours", "plan_cny", "proposed") if k not in b]
    elif b is not None:
        bad.append(f"baseline = {b.get('rule')!r} is not expected")
    if method == "NOORD" and any(h.get("order") for h in S["days"][0]["hourly"]):
        bad.append("a day without orders has an order")
    if bad:
        raise Refused(f"{group} {method} {case}: "+"; ".join(bad))
    return dict(study=g["study"], settings=g["settings"], commit=S["switches"]["code"]["commit"], cap=(S["switches"].get("cap") or {}).get("version", 1))


EXAMINED = {("EFVb8286", "PROP_psi78_M1_1_s84", 18): "'unbounded' by the solver's second solve in the same model; no order is worth its price in that hour, and none was placed (effectiveness/ORDER_SOLVER_NOTE.md)"}


def check_solver(row, group, job):
    """Refuses a day in which an order problem (PROP's, or one of EXC's) ended otherwise than proved or at its time limit, unless that hour was examined (EXAMINED). Returns the examined ones of this day."""
    known = []
    for d in row["splits"]["1"]["days"]:
        for h in d.get("hourly") or []:
            for s in [(h.get("solver") or {}).get("status"), *((h.get("baseline") or {}).get("status") or [])]:
                if s in (None, "optimal", "time limit"):
                    continue
                if (group, job, h["hour"]) not in EXAMINED:
                    raise Refused(f"{group} {job}: hour {h['hour']}: an order problem ended with the solver's status {s!r}; examine the hour first")
                known.append((group, job, h["hour"]))
    return known


def check_end(e, row, where):
    """Refuses a day end that is not a complete DUAL end with PROP's limits on this day's readings."""
    bad = differences(DUAL, {k: e.get("dual_limits", {}).get(k) for k in DUAL}, "dual_limits")+differences(dict(LOOP), e.get("loop_rule"), "loop_rule")
    bad += differences(dict(kind="p2"), {"kind": (e.get("penalty") or {}).get("kind")}, "penalty")
    p, q = e.get("penalty") or {}, row["splits"]["1"].get("penalty") or {}
    bad += [f"penalty.{k}: {p.get(k)!r} in the day end, {q.get(k)!r} in the day" for k in ("eta", "beta") if k in q and p.get(k) != q.get(k)]
    bad += [f"{k} = {e.get(k)!r}, must be {v!r}" for k, v in (("feeder", row["feeder"]), ("loop_arm", "WG"), ("same_search", True), ("ok_a", True), ("load", False)) if e.get(k) != v]
    bad += [f"no tree {k}" for k in ("D", "N:every", "L:every", "N0", "L0", "logged") if (e.get("trees") or {}).get(k) is None]
    if bad:
        raise Refused(f"{where}: "+"; ".join(bad))


# ------------------------------------------------------------------ runs without a probing day
_f = lambda study, commit, arms, days, budget, **kw: dict(dict(study=study, commit=commit, arms=arms, days=days, budget=budget, noise=(1.,), load=False), **kw)
STEPS = [[7200., 3600.], [10800., 240.]]                                      # the registered run budget: 3600 s a problem until a run is 2 h old, 240 s until 3 h, then 60 s
ARM = {"PROP": "WGT", "SB": "SB", "PROP-votes": "WGT1", "PROP-swaps": "WGTW", "PROP-greedy": "WGTG"}
PASSIVE = {**{g: _f("ABL", FB, ("PROP-votes", "PROP-swaps"), (6, 8), True) for g in ("ABL81", "ABL8286")}, **{g: _f("GRD", FB, ("PROP-greedy",), (5, 6, 8), False) for g in ("GRD81", "GRD8286")},
           **{g: _f("LAY", FB, ("PROP", "SB"), (6, 8), False) for g in ("LAY81", "LAY8286b")}, **{g: _f("NOI", FB, ("PROP", "SB"), (8, 12, 18), True, noise=(1., 1.5)) for g in ("NOI81b", "NOI8286")},
           "UNM81": _f("UNM", FB, ("PROP", "SB"), (8,), True, load=True), **{g: _f("EDP", FB, ("PROP", "SB"), (6,), True) for g in ("EDP1", "EDP2", "EDP3")}, "EDM1": _f("EDM", FB, ("PROP", "SB"), (7,), True),
           "RF2": _f("RF", FB, ("PROP", "SB"), (8, 12, 16, 20), STEPS), "RFR": _f("RF", FB, ("PROP", "SB"), (8, 12, 16), STEPS), "SFH6": _f("SF", S7, ("PROP", "SB"), (6,), STEPS), "SFM1": _f("SFM", S7, ("PROP", "SB"), (6,), STEPS),
           "SFM2": _f("SFM", S7, ("PROP", "SB"), (6,), STEPS), "SFML": _f("SF", S7, ("PROP",), (8, 20), STEPS), **{f"SF{k}{d}": _f("SF", S7, ("PROP", "SB"), (d,), STEPS) for k in "PX" for d in (8, 20)},
           "LONGP": _f("LONG", EB, ("PROP", "SB"), tuple(range(5, 21)), STEPS)}
TRANSFER = {"TRA81": ("P13S81", FB), "TRA8286": ("P13S82to86", FB), "TRN81": ("81", D1), "TRN8286": ("8286", D1)}


def check_passive(row, group):
    """Refuses a run on ordinary days whose record is not that of its group. Returns how many problems the run budget shortened."""
    g = PASSIVE[group]
    bad = differences(dict(code=dict(commit=g["commit"], dirty=False), p_s=dict(setting=2, used=2), limits="mid", load_modelled=row.get("load_modelled") if g["load"] else False), {k: row.get(k) for k in ("code", "p_s", "limits", "load_modelled")})
    bad += differences(dict(kind="p2", eta_hours=None), {k: (row.get("penalty") or {}).get(k) for k in ("kind", "eta_hours")}, "penalty")
    if row.get("arm") not in g["arms"] or list(row.get("arms", {})) != [ARM.get(row.get("arm"))]:
        bad.append(f"arm {row.get('arm')!r} {list(row.get('arms', {}))}, must be one of {g['arms']}")
    bad += [f"{k} = {row.get(k)!r}, must be one of {v}" for k, v in (("days", g["days"]), *((("noise", g["noise"]),) if "noise" in row else ())) if row.get(k) not in v]
    if bool(row.get("hidden")) != bool(g["load"]):
        bad.append(f"hidden = {row.get('hidden')!r}")
    b = row.get("budget") or {}
    if g["budget"] is STEPS:
        bad += differences(STEPS, b.get("steps"), "budget.steps")
    elif b.get("used") is not g["budget"]:
        bad.append(f"budget.used = {b.get('used')!r}, must be {g['budget']!r}")
    if bad:
        raise Refused(f"{group} {row.get('case') or row.get('key')}: "+"; ".join(bad))
    return sum((b.get("shortened") or {}).values())


def check_transfer(row, group, job):
    """Refuses a row of every method on a probing day's readings unless it was read from the day of its own study (adopted: CLN, BMK; earlier: P13) with its own rule, and searched with its own code."""
    part, commit = TRANSFER[group]
    tag, case = job.split("_", 1)
    m = re.fullmatch(r"(RAND-H|RAND-F|EXC)(\d)", tag)
    src, bad = str(row.get("source")), []
    if commit == D1:
        want = f"/PIPE/BMK{part}/jobs/{job}/day.jsonl" if m else f"/PIPE/CLN{part}/jobs/new_{case}/day.jsonl" if tag == "PROP" else None
        ok = want is not None and src.endswith(want)
    else:
        ok = src.endswith(f"/{part}/jobs/{job}/day.jsonl") if m else bool(re.search({"PROP": r"/x5_WGT_[AM]_s8186\.jsonl$", "NOORD": r"/x5_WGTnoord_s8186\.jsonl$"}.get(tag, "^$"), src))
    if not ok:
        bad.append(f"source = {src!r}")
    bad += differences(dict(rule=m[1], rep=int(m[2])) if m else None, row.get("baseline"), "baseline")
    if row.get("sb"):
        bad += differences(dict(commit=commit, dirty=False), row.get("code"), "code")+differences(dict(kind="p2", eta_hours=120), {k: (row.get("penalty") or {}).get(k) for k in ("kind", "eta_hours")}, "penalty")
    if bad:
        raise Refused(f"{group} {job}: "+"; ".join(bad))


# ------------------------------------------------------------------ the archive
NAMES = dict(noord="NOORD", proposed="PROP", new="PROP", old="PROP", psi="PROP")


def of_job(job):
    """(method, repetition, tag of V or None) from a job's name. A tag must be registered (values.py). The study of V names PROP, NOORD and the value: PROP_psi312_M1_0_s81, RAND-H3_psi1250_M1_0_s81, NOORD_M1_0_s81."""
    m = re.match(r"(RAND-H|RAND-F|EXC)(\d+)_(?:(psi\w*?)_)?|(PROP|NOORD)_(?:(psi\w*?)_)?", job)
    if m:
        tag = m[3] or m[5]
        try:
            return m[1] or m[4], int(m[2] or 1), tag and (value_of(tag), tag)[1]
        except Unregistered as x:
            raise Refused(f"{job}: {x}") from None
    m = re.match(r"(noord|proposed|new|old|psi)(\d*)_", job)
    if not m:
        raise Refused(f"unknown job {job}")
    return NAMES[m[1]], 1, "psi"+m[2] if m[1] == "psi" else None


def days(runs, groups=None):
    """Every stored probing day: (group, job, method, repetition, psi, case, row, day end). A finished group only; a job without done.json failed and ran again in another group (SFM2, SFM2b)."""
    runs = Path(runs)
    for g in groups or GROUPS:
        if g[:3] == "P13":
            D, E = runs/"P13"/g, json.loads((runs/"P13"/g/"prop_end.json").read_text(encoding="utf-8"))
            for r in read((D/"plan.jsonl").read_text(encoding="utf-8")):
                yield g, "plan", "PROP", 1, None, r["feeder"], r, E.pop(r["feeder"])
            if E:
                raise Refused(f"{g}: day ends without a day: {sorted(E)}")
        elif g == "P1_closedR":
            D, E = runs/g, json.loads((runs/g/"end_WGTnoord_s8186.json").read_text(encoding="utf-8"))
            for r in read((D/"x5_WGTnoord_s8186.jsonl").read_text(encoding="utf-8")):
                yield g, "noord", "NOORD", 1, None, r["feeder"], r, E.pop(r["feeder"])
            if E:
                raise Refused(f"{g}: day ends without a day: {sorted(E)}")
            continue
        else:
            D = runs/"PIPE"/g
            if not (D/"PASSED").exists():
                continue
        for p in sorted((D/"jobs").glob("*/end.json")):
            if g[:3] != "P13" and not (p.parent/"done.json").exists():
                continue
            (c, e), = json.loads(p.read_text(encoding="utf-8")).items()
            r, = read((p.parent/"day.jsonl").read_text(encoding="utf-8"))
            yield (g, p.parent.name, *of_job(p.parent.name), c, r, e)


def main(runs, *groups):
    """Every stored run of the archive against its group; prints one line a group. groups: only these days (the study of V: `EFFECT`)."""
    from collections import Counter, defaultdict
    N, bad, short, seen, there, examined = defaultdict(Counter), [], Counter(), set(), defaultdict(set), []
    for g, job, method, rep, psi, case, r, e in days(runs, groups):
        there[g].add(job)
        try:
            V = value_in(g, method, psi)
            k = (group_of(g)["settings"], g if g not in EFFECT else "study of V", *experiment(r["splits"]["1"]["hours"]//24-1, method, rep, V, case))
            if k in seen:
                raise Refused(f"{g} {job}, {k}: twice")
            seen.add(k)
            w = check_day(r, g, method, case, rep, psi)
            check_end(e, r, f"{g} {job} {case}")
            examined += check_solver(r, g, job)
            N[g][(w["settings"], w["commit"][:8], f"cap {w['cap']}", f"V = {V:.10g}" if g in EFFECT and method != "NOORD" else "")] += 1
        except Refused as x:
            bad.append(str(x))
    for g in groups:                                                                                     # nothing missing, and nothing that was not planned
        want = {j for j in registered(g) if not j.startswith("start")} if g in EFFECT else there[g]
        bad += [f"{g}: {j} is missing" for j in sorted(want-there[g])]+[f"{g}: {j} is not registered" for j in sorted(there[g]-want)]
    for g in [*PASSIVE, *TRANSFER] if not groups else ():
        D = Path(runs)/"PIPE"/g
        for p in sorted((D/"jobs").glob("*/row.json")) if (D/"PASSED").exists() else ():
            r, = read(json.dumps(json.loads(p.read_text(encoding="utf-8"), object_pairs_hook=once)))
            try:
                if g in TRANSFER:
                    check_transfer(r, g, p.parent.name)
                    N[g]["on its own study's days", TRANSFER[g][1][:8], ""] += 1
                else:
                    c = check_passive(r, g)
                    short[g] += c > 0
                    N[g]["ordinary days", PASSIVE[g]["commit"][:8], ""] += 1
            except Refused as x:
                bad.append(str(x))
    print("| group | records | settings, commit, cap | runs with problems shortened by the run budget |\n|---|---:|---|---:|")
    for g, c in N.items():
        print(f"| {g} | {sum(c.values())} | {'; '.join(' '.join(z for z in k if z)+f' ({n})' for k, n in sorted(c.items()))} | {short[g] if g in PASSIVE and PASSIVE[g]['budget'] else ''} |")
    for x in examined:
        print("examined before:", *x, "-", EXAMINED[x])
    print("SETTINGS PASSED" if not bad else f"{len(bad)} REFUSED", sum(sum(c.values()) for c in N.values()), "records")
    print("\n".join(bad[:20]))
    return bool(bad)


if __name__ == "__main__":
    import sys
    sys.exit(main(*sys.argv[1:]))
