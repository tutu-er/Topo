"""The rows of the production package (ptid/prop or its standalone copy: `python -m ptid.prop ... --out FILE.jsonl`), and what each must record before a table may use it. Plain Python; nothing is taken from the
package, so a wrong setting there cannot make itself right here. The reader that turns accepted rows into the tables' records is ../evidence/rows.py.

A row is one evaluated tree: `ordinary days` (Algorithm 1 alone) or the day end of one probing day (PROP, NOORD, RAND-H, RAND-F, EXC). It must have exactly the adopted settings, a development case, a name for the code that
made it, DUAL's choice by the full scores, and sums that agree with its 24 hours (`check`). Rows are read together only if one code made them, none stands twice, the methods of a case began from the same tree, and every
spending rule followed the money of PROP's own day on that case (`check_set`)."""

import hashlib
import json
import re
from pathlib import Path

from . import dual, economics
from .settings import Refused, differences, once
from .tolerances import CNY, KWH

SEEDS = range(81, 87)                                                                           # the development seeds. Seeds 93 and 94 wait for the registered confirmation: they are refused here until it is registered
ORDINARY, RULES = "ordinary days", ("RAND-H", "RAND-F", "EXC")
METHODS = ("PROP", "NOORD", *RULES)
SETTINGS = dict(                                                                                # every name that ptid/prop/config.py records, written out (adopted 2026-12-28; None: no limit)
    # Algorithm 1
    GATE=.01, FIRST_VOTES=3, MAX_PASSES=8, ENUMERATE_UP_TO=9, MAX_NEW_LINES=10, NODE_GAMMA=.5, PRICED_FROM=3, SWAP_SWEEPS=3,
    # Algorithm 2
    NEW_LINE_CHILDREN=5, VALUE_CNY=20000., CAP_KW_PER_CUSTOMER=.2, CAP_VERSION=3, HOURLY_BUDGET_CNY=None, DAILY_BUDGET_CNY=None, SHORTLIST=6, MAX_RESPONSE_PU=.1, PRICE_UP=1.2, PRICE_DOWN=4.,
    VOLTAGE_BAND_PU=[.96, 1.035], BAND_Z=2.33, TRANSFORMER_PU=1., KAPPA_MEAN=1., KAPPA_SD=1., KAPPA_MOST=2., KAPPA_RIVAL=.5, KAPPA_GRID=401,
    # the market and the devices
    OFFER_SIZES=4, MIN_OFFER_KW=.01, HOMES_TAKE_PART=.4, HOMES_WITH_BATTERY=.25, HOME_BATTERY_KW=3., HOME_BATTERY_KWH=6., HOME_BATTERY_START=.5, HOME_LOAD_KW=2., HOME_LOAD_KWH=2., HOME_LOAD_SHARE=.25, HOME_LOAD_PF=.95,
    HOME_LOAD_RETURN=.5, HOLD_BISECTIONS=40,
    # decision margins (H)
    M=4.6, PLACE_MARGIN=8.512023005428146, POLISH_MARGIN=1e-3,
    # solver limits
    FIRST_SECONDS=3600., NODE_SECONDS=3600., RESELECT_SECONDS=60., START_SECONDS=5., LARGE_N=35, TEST_SECONDS=60., TREE_GAP=1e-4, TREE_GAP_ABS=1e-7, ORDER_SECONDS=20., ORDER_GAP=.01, ORDER_CUTS=40, ORDER_ROUNDS=12,
    SOLVER_SEED=7, SOLVER_THREADS=1,
    # numerical tolerances
    BOUND_SLACK=1.05, PRICING_TOL=1e-7, SEARCH_TOL=1e-12, DUAL_TIE=1e-9, CLAIM_TOL=1e-5, BOX_TOL=1e-6, RHAT_TOL=1e-4, COST_TOL=1e-9, POWER_TOL=1e-12, SPEND_TOL=1e-6, EXC_POWER_TOL_KW=1e-3, EXC_COST_TOL_CNY=1e-2,
    EXC_SOLVER_TOL=1e-9, EXC_CUTS=50, HOLD_TOL_KW=1e-7, LIMIT_TOL=1e-9, AT_CAP_KW=1e-3)
STATUS = {2: "optimal", 9: "time limit"}                                                         # of an hour's order problem: Gurobi's number in the new rows, the word in the older runs
BASE_KW = 200.                                                                                  # an order is stored in pu of 200 kVA
TREE = ("case", "days", "method", "code", "settings", "units", "tree", "unmetered_load", "accuracy", "certificates", "certificate_count", "certificate_solver")      # what every row holds
MORE = {ORDINARY: ("search",), **{m: ("repetition", "eta_hours", "economics", "day", "end") for m in METHODS}}


def read(paths):
    """([row], {file name: dict(rows, sha256)}): every row of the files, in order. A key that stands twice in a row, an empty file and the same file name twice are refused; so is a file of refused rows."""
    rows, files = [], {}
    for p in map(Path, paths):
        if p.name.endswith(".refused") or p.name in files:
            raise Refused(f"{p.name}: {'a file of refused rows' if p.name.endswith('.refused') else 'twice'}")
        raw = p.read_bytes()
        try:
            got = [json.loads(z, object_pairs_hook=once) for z in raw.decode("utf-8").splitlines() if z.strip()]
        except json.JSONDecodeError as x:
            raise Refused(f"{p.name}: an unfinished or broken row ({x})") from None
        if not got:
            raise Refused(f"{p.name}: no row")
        rows += got
        files[p.name] = dict(rows=len(got), sha256=hashlib.sha256(raw).hexdigest())
    return rows, files


def key(row):
    return row["case"], row["days"], row["method"], row.get("repetition", 1)


def where(row):
    return " ".join(map(str, key(row)))


def as_stored(row):
    """A probing day in the form of the older runs (day.jsonl), so that the same functions read both: orders in kW, the hour's leader change (`asked`), its open questions, its solve or its rule's log."""
    day, e, out = row["day"], row["economics"], []
    for h in day["hours"]:
        b, kw = h.get("buyer") or {}, {i: u*BASE_KW for i, u in h["order"].items()}
        x = dict(hour=h["hour"], order=kw, cost=h["cost"], delivery=h["delivery"] if kw else None, asked=h["rebuilt"], open=h["gaps"])
        if row["method"] == "PROP" and b:
            x["solver"] = dict(J=b["J"], bound=b["bound"], status=STATUS.get(b["status"], str(b["status"])))
        elif b:
            x["baseline"] = dict(stop=b["stop"], status=b.get("status") or [], cap_kw=day["cap_kw"])
        out.append(x)
    return dict(splits={"1": dict(seconds=day["seconds"], days=[dict(hourly=out, cost=e["committed"], settled=e["settled"], kwh=e["kwh_accepted"], kwh_delivered=e["kwh_delivered"], hours=e["hours"], homes=e["orders"])])})


def check(row):
    """Refuses a row that is not an evaluated tree with the adopted settings, or whose day does not agree with itself."""
    bad, method = [], row.get("method")
    if method not in MORE:
        raise Refused(f"method {method!r}, must be one of {list(MORE)}")
    lack = [k for k in (*TREE, *MORE[method]) if k not in row]
    if lack:
        raise Refused(f"{row.get('case')} {method}: {', '.join(lack)} missing")
    extra = [k for k in row if k not in (*TREE, *MORE[method], "start", *(("repetition",) if method == ORDINARY else ()))]
    bad += [f"{k} is not expected" for k in extra]
    m = re.fullmatch(r"main_edp_dev_([A-Z]\d?\w*)_(\d+)_n(\d+)_s(\d+)", row["case"])
    if not m or int(m[4]) not in SEEDS:
        bad.append("not a development case (seeds 81 to 86)")
    if not (isinstance(row["days"], int) and row["days"] >= 2):
        bad.append(f"days = {row['days']!r}")
    bad += differences(SETTINGS, row["settings"], "settings")+differences(dict(bound_pu=1.), row["units"], "units")
    c = row["code"]
    if not (isinstance(c, dict) and set(c) == {"package", "sha256"} and c["package"] in ("ptid.prop", "prop") and re.fullmatch(r"[0-9a-f]{16}", str(c["sha256"]))):
        bad.append(f"code = {c!r}")
    if method != ORDINARY and not bad:
        bad += of_day(row, int(m[3]))
    if bad:
        raise Refused(f"{where(row)}: "+"; ".join(bad))


def of_day(row, n):
    """What is wrong with a probing day and its end."""
    bad, day, end, e, k = [], row["day"], row["end"], row["economics"], row["repetition"]
    if not (isinstance(k, int) and k >= 1 and (k == 1 or row["method"] in ("RAND-H", "RAND-F"))):
        bad.append(f"repetition = {k!r}")
    if row["eta_hours"] != 24*(row["days"]-1):
        bad.append(f"eta_hours = {row['eta_hours']!r}, must be {24*(row['days']-1)}")
    rule = day["rule"]["rule"] if isinstance(day["rule"], dict) else day["rule"]
    if rule != row["method"] or (isinstance(day["rule"], dict) and day["rule"]["repetition"] != k):
        bad.append(f"the day's rule is {day['rule']!r}")
    if day["cap_kw"] != economics.adopted_cap(n):
        bad.append(f"cap {day['cap_kw']} kW, must be {economics.adopted_cap(n)}")
    path = {"N": "new", "L": "leader"}[dual.choose(end["H_new"], end["H_leader"])]
    lines = lambda T: dual.lines(T)
    if end["path"] != path or end["H"] != end["runs"][path]["H"] or lines(row["tree"]) != lines(end["runs"][path]["tree"]):
        bad.append(f"the tree is not DUAL's: {path} has the lower score (H_new {end['H_new']!r}, H_leader {end['H_leader']!r})")
    bad += [f"H_{q} is not the score of its search" for q in ("new", "leader") if end[f"H_{q}"] != end["runs"][q]["H"]]
    if lines(end["runs"]["leader"]["start"]) != lines(day["leader"]):
        bad.append("DUAL's second search did not start from the day's leader")
    D = as_stored(row)["splits"]["1"]["days"][0]
    bad += economics.problems(D, day["cap_kw"])
    total = lambda f: sum(f(h) for h in day["hours"] if h["order"])
    for name, a, b, tol in (("committed", e["committed"], total(lambda h: h["cost"]), CNY), ("settled", e["settled"], total(lambda h: h["delivery"]["settled"]), CNY),
                            ("kwh_delivered", e["kwh_delivered"], total(lambda h: h["delivery"]["kwh_delivered"]), KWH), ("kwh_accepted", e["kwh_accepted"], total(lambda h: BASE_KW*sum(map(abs, h["order"].values()))), KWH)):
        if abs(a-b) > tol:
            bad.append(f"{name} = {a}, the hours give {b}")
    if e["customers"] != economics.participants(D) or e["hours_at_cap"] != sum(economics.at_cap(economics.hour_kw(h), day["cap_kw"]) for h in D["hourly"] if h["order"]):
        bad.append("the counts of customers or of hours at the cap differ")
    if row["method"] == "NOORD" and (e["orders"] or e["committed"]):
        bad.append("a day without orders has an order")
    return bad


def check_set(rows):
    """Refuses rows that must not be read together. Returns the code that made them all."""
    bad, seen = [], {}
    codes = sorted({(r["code"]["package"], r["code"]["sha256"]) for r in rows})
    if len(codes) != 1:
        raise Refused(f"rows of {len(codes)} codes: {codes}")
    for r in rows:
        if key(r) in seen:
            bad.append(f"{where(r)}: twice")
        seen[key(r)] = r
    days = {}
    for (case, d, method, k), r in seen.items():
        if method != ORDINARY:
            days.setdefault((case, d), []).append(r)
    for (case, d), rs in days.items():
        starts = {json.dumps(dual.lines(r["start"]["tree"])) for r in rs if r.get("start")}
        if len(starts) > 1:
            bad.append(f"{case} {d}: the methods began from {len(starts)} trees")
        own = next((r for r in rs if r["method"] == "PROP"), None)
        for r in rs:
            if r["method"] not in RULES:
                continue
            if own is None:
                bad.append(f"{where(r)}: without PROP's day")
                continue
            paid, plan = ({h["hour"]: h["delivery"]["settled"] for h in own["day"]["hours"] if h["order"]}, {int(h): c for h, c in r["day"]["rule"]["plan"].items()})
            same = sorted(plan.values()) == sorted(paid.values()) if r["method"] == "RAND-F" else plan == paid                  # RAND-F: PROP's amounts at hours drawn by chance
            if not same:
                bad.append(f"{where(r)}: its plan is not the money of PROP's day")
        for m in ("RAND-H", "RAND-F"):
            ks = sorted(r["repetition"] for r in rs if r["method"] == m)
            if ks != list(range(1, len(ks)+1)):
                bad.append(f"{case} {d} {m}: repetitions {ks}")
    if bad:
        raise Refused("; ".join(bad))
    return dict(package=codes[0][0], sha256=codes[0][1])


def accepted(paths):
    """(rows, files, code) of the files, every check passed; else `Refused` with the first 20 faults."""
    rows, files = read(paths)
    bad = []
    for r in rows:
        try:
            check(r)
        except Refused as x:
            bad.append(str(x))
    if bad:
        raise Refused(f"{len(bad)} of {len(rows)} rows: "+"\n".join(bad[:20]))
    return rows, files, check_set(rows)
