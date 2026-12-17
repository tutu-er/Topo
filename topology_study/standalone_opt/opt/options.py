"""The options (DESIGN.md section 4): six switches, the presets, the Settings they map to, and the registered rows.

    Options                   node_price, reselect, polish, day_end, climb, penalty (+ the development hook `settings`)
    PRESETS                   OPT (the default), OPT-W0, D, D3, P2, VAL0 (4.4)
    BASE                      VLPE's identify.Settings fields that differ from Settings() at 8190842, as a literal
    settings(o)               Settings(**BASE) with the option-owned fields, then o.settings (the loop and the start)
    first_settings(o)         settings(o) with reselect_every False (job_dual's st[False] for first_tree)
    climbs(o)                 (start_climb, switch_climb)
    price(o, eta_hours)       (o.penalty, eta_hours under p2 else None): the Model's price argument
    key(o), from_key(s)       the options as one stable string and back
    digest(x)                 sha256 of the sorted JSON of an Options (or of an effective dict), first 12 hex digits
    effective(o, point)       asdict(o) with climb and day_end None at x + 0 (they are not used there)
    registration(o, point)    {registered, study, files, rev, machine, reading, dev} from REGISTERED (4.6)
    DEV_REFUSED               {Settings field: why the development hook refuses it}: the option-owned fields and K, the
                              21 folded keys, node_threads, the fields the kernel never reads, and root_gamma, lam and
                              p_s, which would act on part of a run only (DEVIATIONS.md 32)

The kernel is reached only through opt.core. Nothing here runs a solver.
"""
from __future__ import annotations

import hashlib
import json
from dataclasses import asdict, dataclass, fields, replace

from . import core

ENUMS = dict(node_price=("general", "wide", "none"), reselect=("every", "conditional"), polish=("loop", "after"),
             day_end=("dual", "single", "val0"), climb=("D3", "D1", "D0"), penalty=("p2", "orig", "bic"))
NAMES = tuple(ENUMS)                    # the six options, in the order of the dataclass

# VLPE's identify.Settings fields that differ from Settings() at 8190842 (main_cases.arm_settings(limits("mid"))["VLPE"],
# main_cases.py:1063-1069 on top of VAL0); the literal keeps the study's types (60, not 60.0). Check 3 compares the full
# asdict of every preset's Settings with the study's arms in a subprocess on the pinned tree.
BASE = dict(rounds=8, short_seconds=60, long_seconds=60, flip_seconds=30, start_seconds=5, node_seconds=240.,
            evidence=False, node_gamma=.5, node_swap=True, labels=False, first_votes=3, first_seconds=900.,
            until_stable=True, select_loop=True, node_warm=True, decided_step=False, root_swap=False, end_prune=False,
            prev_root_swap=False, prev_prune=False, prev_margin=False, loop_polish=True, end_polish=False,
            reselect_every=True)

K = 9                                   # the enumeration / node-MIQP cutoff (identify.py:45): a constant (4.5)
NODE_PRICE = {                          # node_price -> its Settings fields (4.2)
    "general": dict(node_gamma=.5, node_price_from=3, K=K),     # W2 (main_cases.py:1075)
    "wide": dict(node_gamma=.5, node_price_from=0, K=K),        # W1 = VLPE = D (main_cases.py:1073)
    "none": dict(node_gamma=0., node_price_from=0, K=K),        # W0 (main_cases.py:1074)
}
RESELECT = {"every": dict(reselect_every=True), "conditional": dict(reselect_every=False)}
POLISH = {"loop": dict(loop_polish=True, end_polish=False), "after": dict(loop_polish=False, end_polish=True)}
CLIMBS = {"D3": (False, False), "D1": (True, False), "D0": (True, True)}     # (start_climb, switch_climb)
OWNED = ("node_gamma", "node_price_from", "K", "reselect_every", "loop_polish", "end_polish")

# The keys of the KERNEL profile's SETTINGS fold (gen/profiles.py KERNEL_SETTINGS, section 8.1): replaced by their
# values inside the kernel's tests, so a development value would be recorded but not run. Check 3 compares this tuple
# with the profile.
FOLDED = ("tighten", "evidence", "node_refinement", "wide_node_miqp", "node_swap", "labels", "until_stable",
          "select_loop", "loop_prune", "wide_node_greedy", "node_warm", "pair_swap", "select", "end_steps",
          "node_pairs", "decided_step", "root_swap", "end_prune", "prev_root_swap", "prev_prune", "prev_margin")


def _refused() -> dict:
    read = set(core.kernel_info()["settings_read"])
    out = {}
    for f in fields(core.Settings):
        if f.name in OWNED:
            out[f.name] = "owned by the options node_price, reselect and polish, or the constant K"
        elif f.name in FOLDED:
            out[f.name] = ("folded in the kernel (KERNEL SETTINGS, DESIGN.md 8.1): a value would be recorded but not "
                           "run in the folded tests")
        elif f.name == "node_threads":
            out[f.name] = "sets the process global search.THREADS; every registered arm uses 1"
        elif f.name == "root_gamma":
            out[f.name] = ("acts only with root_swap, which is folded off: refit's finish(..., gamma=st.root_gamma, "
                           "root_swap=False) returns its polish before it reads gamma")
        elif f.name in ("lam", "p_s"):
            out[f.name] = ("a constant (DESIGN.md 4.5): a value would reach only identify's search Model (Model(..., "
                           "st.lam, p_s=st.p_s)), not refit's model_of Model, which gives H, the certificate and the "
                           "price record (lam 1.96, p_s 2)")
        elif f.name not in read:
            out[f.name] = "the generated kernel never reads it (KERNEL.json settings_read)"
    return out


DEV_REFUSED = _refused()
ANNOTATIONS = {f.name: f.type for f in fields(core.Settings)}   # strings: identify.py has `from __future__ import
                                                                 # annotations`


def cast(annotation: str, value):
    """A development value cast by the Settings field's annotation: bool (from 0/1/true/false), int, float, and
    int | None (also from "none")."""
    text = value.strip().lower() if isinstance(value, str) else None
    if annotation == "bool":
        if isinstance(value, bool):
            return value
        if text in ("1", "true") or (not isinstance(value, str) and value == 1):
            return True
        if text in ("0", "false") or (not isinstance(value, str) and value == 0):
            return False
        raise ValueError(f"not a bool: {value!r}")
    if annotation == "int | None":
        if value is None or text == "none":
            return None
        return cast("int", value)
    if isinstance(value, bool):
        raise ValueError(f"not a number: {value!r}")
    if annotation == "int":
        x = float(value) if isinstance(value, (str, float)) else value
        if isinstance(x, float):
            if not x.is_integer():
                raise ValueError(f"not an int: {value!r}")
            x = int(x)
        return int(x)
    if annotation == "float":
        return float(value)
    raise ValueError(f"no cast for the annotation {annotation!r}")


def dev_settings(pairs) -> tuple:
    """The development hook's (field, value) pairs, checked and cast, sorted by field (so the order never matters)."""
    items = pairs.items() if isinstance(pairs, dict) else pairs
    out = {}
    for item in items:
        name, value = item
        if name not in ANNOTATIONS:
            raise ValueError(f"{name!r} is not an identify.Settings field")
        if name in DEV_REFUSED:
            raise ValueError(f"the development hook refuses {name!r}: {DEV_REFUSED[name]}")
        if name in out:
            raise ValueError(f"{name!r} given twice")
        out[name] = cast(ANNOTATIONS[name], value)
    return tuple(sorted(out.items()))


@dataclass(frozen=True)
class Options:
    node_price: str = "general"     # "general" | "wide" | "none"
    reselect: str = "every"         # "every" | "conditional"
    polish: str = "loop"            # "loop" | "after"
    day_end: str = "dual"           # "dual" | "single" | "val0"
    climb: str = "D3"               # "D3" | "D1" | "D0"
    penalty: str = "p2"             # "p2" | "orig" | "bic"
    settings: tuple = ()            # development only: (("field", value), ...) on identify.Settings

    def __post_init__(self):
        for name, allowed in ENUMS.items():
            value = getattr(self, name)
            if name == "climb" and value == "D2":
                raise ValueError("climb='D2' (start Climb off, switch Climb on) was never registered: S8's arms are "
                                 "D0, D1 and D3")
            if value not in allowed:
                raise ValueError(f"{name} must be one of {', '.join(allowed)}, not {value!r}")
        object.__setattr__(self, "settings", dev_settings(self.settings))


PRESETS = {
    "OPT": Options(),
    "OPT-W0": Options(node_price="none"),
    "D": Options(node_price="wide", climb="D0", penalty="orig"),
    "D3": Options(node_price="wide", climb="D3", penalty="orig"),
    "P2": Options(node_price="wide", climb="D0", penalty="p2"),
    "VAL0": Options(node_price="wide", reselect="conditional", polish="after", day_end="val0", climb="D0",
                    penalty="orig"),
}


def name(o: Options):
    """The preset whose options equal o, else None."""
    return next((k for k, v in PRESETS.items() if v == o), None)


def resolve(preset="OPT", sets=(), dev=()) -> Options:
    """A preset with option changes ("node_price=none", ...) and development settings ("field=value", ...)."""
    o = PRESETS[preset]
    changes = {}
    for s in sets:
        k, _, v = s.partition("=")
        if k not in ENUMS:
            raise ValueError(f"no option {k!r} (options: {', '.join(ENUMS)})")
        changes[k] = v
    pairs = [tuple(s.partition("=")[::2]) for s in dev]
    return replace(o, **changes, settings=(*o.settings, *pairs) if pairs else o.settings)


# ------------------------------------------------------------------ Settings, climbs and the price
def settings(o: Options):
    """identify.Settings of the loop and the start: BASE, the option-owned fields, then the development values."""
    st = replace(core.Settings(**BASE), **NODE_PRICE[o.node_price], **RESELECT[o.reselect], **POLISH[o.polish])
    return replace(st, **dict(o.settings)) if o.settings else st


def first_settings(o: Options):
    """first_tree's Settings at a dual or single day end (leader_fixed.py:664, 670-671: job_dual's st[False])."""
    return replace(settings(o), reselect_every=False)


def climbs(o: Options) -> tuple:
    return CLIMBS[o.climb]


def price(o: Options, eta_hours):
    """The Model's price argument: eta_hours passes only under p2 (the Model ignores it under orig and bic)."""
    return (o.penalty, eta_hours if o.penalty == "p2" else None)


# ------------------------------------------------------------------ keys, digests, points
def key(o: Options) -> str:
    """The options as one string, e.g. "node_price=general,reselect=every,...;settings=rounds=4"."""
    s = ",".join(f"{k}={getattr(o, k)}" for k in NAMES)
    if o.settings:
        s += ";settings="+",".join(f"{k}={'none' if v is None else v}" for k, v in o.settings)
    return s


def from_key(s: str) -> Options:
    head, _, dev = s.partition(";settings=")
    kw = dict(x.split("=", 1) for x in head.split(","))
    pairs = [tuple(x.split("=", 1)) for x in dev.split(",")] if dev else []
    return Options(**kw, settings=tuple(pairs))


def _plain(x):
    return json.loads(json.dumps(asdict(x) if isinstance(x, Options) else x))


def digest(x) -> str:
    """sha256 of the sorted JSON of an Options (all fields) or of an effective dict; the first 12 hex digits."""
    text = json.dumps(_plain(x), sort_keys=True, separators=(",", ":"))
    return hashlib.sha256(text.encode("utf-8")).hexdigest()[:12]


def xk(point) -> tuple:
    """(x, k) of a point: "x+k", (x, k) or an object with x and k; 1 <= x, 0 <= k, x + k <= 8."""
    if isinstance(point, str):
        a, plus, b = point.partition("+")
        if not plus:
            raise ValueError(f"a point is x+k, not {point!r}")
        x, k = int(a), int(b)
    elif isinstance(point, tuple):
        x, k = point
    else:
        x, k = point.x, point.k
    if not (1 <= x and 0 <= k and x+k <= 8):
        raise ValueError(f"a point needs 1 <= x, 0 <= k and x + k <= 8, not {x}+{k}")
    return int(x), int(k)


def effective(o: Options, point) -> dict:
    """The resolved options with climb and day_end None at x + 0, where they are not used."""
    d = _plain(o)
    if xk(point)[1] == 0:
        d["climb"] = d["day_end"] = None
    return d


# ------------------------------------------------------------------ the registered rows (DESIGN.md 4.6)
W = "~/runs/W/"
W_REV = dict(rev="8190842", machine="server")


def _chain(T, arm, wrong_d86, wrong_x5) -> dict:
    """{point: files} of a W-pilot style chain T (rows ~/runs/W/<step>_<T>_s81.*, record key arms.<arm>); wrong_d86 and
    wrong_x5: the step logs that hold the wrong-certificate output of its d8 + d6 rows and of its x5 rows (the x5 rows'
    VAL0-end trees, not D's: DESIGN.md 9.4 8b)."""
    d86 = f"{W}{wrong_d86} (wrong-cert output: the d8 and d6 rows)"
    return {"8+0": [f"{W}d8_{T}_s81.jsonl (arms.{arm})", d86], "6+0": [f"{W}d6_{T}_s81.jsonl (arms.{arm})", d86],
            "5+0": [f"{W}starts_{T}_s81.jsonl (splits['1'].start)"],
            "5+1": [f"{W}starts_{T}_s81.jsonl (start)", f"{W}x5_{T}_s81.jsonl (days[0], hours only: its end is VAL0's)",
                    f"{W}end_{T}_s81.json (D's end)",
                    f"{W}{wrong_x5} (wrong-cert output: the x5 rows' VAL0-end trees, not D's)"]}


def _val0_day(T, wrong_x5) -> dict:
    """{"5+1": files} of chain T's x5 rows read whole (hours and VAL0's end) and their wrong-certificate output."""
    return {"5+1": [f"{W}starts_{T}_s81.jsonl (start)",
                    f"{W}x5_{T}_s81.jsonl (the whole days[0] row: hours and VAL0's end)",
                    f"{W}{wrong_x5} (wrong-cert output: these rows' VAL0-end trees)"]}


def _entries():
    """[(options, {point: files}, study, rev, machine, reading, rows)]: the registered study rows, seed 81, the 16 dev
    cases unless said. File names "pinned at step 6" come from the queue scripts that write them (phaseOPTW0.sh at
    83b3561; P2/run_local.sh at cf9eb02); OPT's steps after 8 + 0 and its wrong-certificate logs from phaseOPT2.sh
    (9ea84af: ~/runs/W/opt2_<step>.log); the D + D3 pilot's from DD3/phaseDD3.sh (6d635d9), pinned at the step 8 fixes
    (DEVIATIONS.md 30, 33). `rows` says whether the rows existed when the names were pinned."""
    P = PRESETS
    opt, w0, d = P["OPT"], P["OPT-W0"], P["D"]
    hours = "hours: tolerant (9.3); start and end: exact where proved, tolerant on M cases"
    chain_reading = {"8+0": "exact where proved", "6+0": "exact where proved", "5+0": "exact where proved",
                     "5+1": hours}
    out = [
        (opt, _chain("OPT", "W2", "opt2_wrong_d86.log", "opt2_wrong_x5.log"), "OPT (phaseOPT.sh, phaseOPT2.sh)",
         *W_REV.values(), chain_reading, "exist"),
        (replace(opt, day_end="val0"), _val0_day("OPT", "opt2_wrong_x5.log"), "OPT with VAL0's day end (the x5 rows)",
         *W_REV.values(), hours, "exist"),
        (w0, _chain("OPTW0", "W0", "chain_OPTW0_s81.log", "chain_OPTW0_s81.log"),
         "OPT-W0 (registered 83b3561; phaseOPTW0.sh)", *W_REV.values(), chain_reading,
         "queued (phaseOPTW0.sh); not verified at step 6"),
        (replace(w0, day_end="val0"), _val0_day("OPTW0", "chain_OPTW0_s81.log"),
         "OPT-W0 with VAL0's day end (the x5 rows)", *W_REV.values(), hours,
         "queued (phaseOPTW0.sh); not verified at step 6"),
        (d, _chain("W1", "W1", "chain_W1_s81.log", "chain_W1_s81.log"), "D: the W pilot's W1 chain (phaseW.sh)",
         *W_REV.values(), chain_reading, "exist"),
        (replace(d, day_end="val0"), _val0_day("W1", "chain_W1_s81.log"),
         "D with VAL0's day end (the W1 chain's x5 rows)", *W_REV.values(), hours, "exist"),
        (replace(d, node_price="none"), {"8+0": [f"{W}d8_W0_s81.jsonl (16 rows, arms.W0; orig)"]},
         "the W pilot's W0 8 + 0 rows (orig)", *W_REV.values(), "exact where proved", "exist"),
        (replace(d, node_price="general"), {"8+0": [f"{W}d8_W2_s81.jsonl (14 of 16 rows, arms.W2; orig)"]},
         "the W pilot's W2 8 + 0 rows (orig)", *W_REV.values(), "exact where proved", "exist"),
        (P["VAL0"], {p: [f"VA's phase O rows (seed 81; starts starts_o_VA_*), point {p}"] for p in ("8+0", "6+0",
                                                                                                   "5+0")},
         "VAL0 = VA (phase O): the same search and end steps", "phase O code", "server",
         "tolerant (cross-revision)", "exist"),
        (P["VAL0"], {"5+1": ["~/runs/R/r3_K100_s81.jsonl (A half only; repo copy "
                             "experiments/node_miqp/phaseR/r3_K100_s81.jsonl)",
                             "~/runs/P0/m_VAL0_s81.jsonl (M days, d4dcee6; repo copy "
                             "experiments/node_miqp/P0/m_VAL0_s81.jsonl)"]},
         "VAL0's day (R3's arm K100, P0's M days)", "before 8190842", "server", "tolerant (cross-revision)", "exist"),
        (replace(P["VAL0"], climb="D3"), {"5+1": ["~/runs/S2/d3_s81.jsonl (from VAL0's starts, --arm VAL0; repo copy "
                                                  "experiments/node_miqp/phaseS/d3_s81.jsonl)"]},
         "S8 arm D3", "dc8faa7", "server", "tolerant (cross-revision)", "exist"),
        (replace(P["VAL0"], climb="D1"), {"5+1": ["~/runs/S2/d1_s81.jsonl (from VAL0's starts, --arm VAL0; repo copy "
                                                  "experiments/node_miqp/phaseS/d1_s81.jsonl)"]},
         "S8 arm D1", "dc8faa7", "server", "tolerant (cross-revision)", "exist"),
        (P["D3"], {"5+1": [f"{W}starts_W1_s81.jsonl (start: the W1 chain's, D's 5 + 0)",
                           f"{W}x5_DD3_s81.jsonl (days[0], hours only: its end is VAL0's)",
                           f"{W}end_DD3_s81.json (D's end, --loop-arm W1)",
                           f"{W}phaseDD3.log (wrong-cert output: the x5 rows' VAL0-end trees, not D's)"]},
         "the D + D3 pilot on the server (branch exp/dd3_pilot_20261217, DD3/phaseDD3.sh at 6d635d9), paired with D's "
         "W1 chain", *W_REV.values(), hours,
         "running at the step 8 fixes (launched 2026-12-17 17:24 UTC); not verified"),
        (P["P2"], {"8+0": ["experiments/node_miqp/P2/s81/d8_p2.jsonl"],
                   "6+0": ["experiments/node_miqp/P2/s81/d6_p2.jsonl"],
                   "5+0": ["experiments/node_miqp/P2/s81/starts_p2.jsonl"],
                   "5+1": ["experiments/node_miqp/P2/s81/starts_p2.jsonl (start)",
                           "experiments/node_miqp/P2/s81/x5_p2.jsonl (hours)",
                           "experiments/node_miqp/P2/s81/end_p2.json (D's end)"]},
         "the P2 study's arm p2 (P2/run_local.sh, branch exp/p2_penalty_20261217)", "cf9eb02", "PC",
         "tolerant (cross-machine)", "running at step 6 (starts_p2 only)"),
    ]
    return out


def _table() -> dict:
    table = {}
    for o, files, study, rev, machine, reading, rows in _entries():
        for p, fs in files.items():
            k = (digest(effective(o, p)), p)
            if k in table:
                raise ValueError(f"REGISTERED: ({key(o)}, {p}) registered twice")
            table[k] = dict(study=study, files=list(fs), rev=rev, machine=machine,
                            reading=reading[p] if isinstance(reading, dict) else reading, rows=rows)
    return table


REGISTERED = _table()


def never(o: Options, k: int):
    """Why (o, k) is never registered (DESIGN.md 4.6, "Not registered at any point"), else None."""
    if o.settings:
        return "a development setting"
    if o.day_end == "single":
        return "day_end='single' (S0's end rule on given data only)"
    if o.polish == "after" and o.day_end in ("dual", "single"):
        return "polish='after' with the dual or single day end"
    if o.climb == "D1" and replace(o, climb="D0") != PRESETS["VAL0"]:
        return "climb='D1' outside the VAL0 preset"
    if k >= 2 and o.day_end in ("dual", "single"):
        return "k >= 2 with D's in-day end (the study never ran D for k >= 2)"
    return None


def registration(o: Options, point) -> dict:
    """{registered, study, files, rev, machine, reading, rows, dev, why}: the study rows the (effective options,
    point) reproduce; why: the reason when there are none."""
    x, k = xk(point)
    why = never(o, k)
    hit = None if why else REGISTERED.get((digest(effective(o, (x, k))), f"{x}+{k}"))
    if hit is None:
        return dict(registered=False, study=None, files=[], rev=None, machine=None, reading=None, rows=None,
                    dev=bool(o.settings), why=why or "no registered study rows for these options at this point")
    return dict(registered=True, **hit, dev=False, why=None)
