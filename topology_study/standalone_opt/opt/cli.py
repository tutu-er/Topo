"""The command line (DESIGN.md 5.3): `python -m opt <command>` with cwd standalone_opt/.

    run          one job per process: --case, --point, [--preset OPT] [--set option=value ...]
                 [--set-setting field=value ...] [--out DIR] [--force]; writes DIR/<case>__<point>__<digest>.json
                 atomically; an existing file with the same key is skipped unless --force; exit 0 done or skipped,
                 1 on an error (its traceback in <file>.err)
    plan         one `run` command per line for a server queue: --preset, --seeds, --layouts, --draws, --pool (or
                 --cases), --points, [--ablate option,...] (each named option's every other value, one at a time,
                 all else at the preset), [--out DIR]
    show-config  the resolved options, Settings (diff to Settings()), the end_val0 Settings, the price per stage, the
                 climbs, the end rule, the constants, the registration and the kernel, as JSON; --all: every option
                 and value with the Settings fields it sets (the README's table)
    table        the rows of a directory, MAST first (5.3): per options form, point and case, then x + k against
                 (x + k) + 0 of the same options; --against DIR2: case by case, the same options first
    check        checks/check_opt.py: --quick | --pc | --server --study-rows DIR [--rows DIR] | --gates DIR --expect N

set_threads() is the only statement that touches the environment: OMP, MKL and OpenBLAS threads 1, before numpy is
imported (check 2 (c)'s allow-list). The kernel and numpy are imported only after it, inside the commands.
"""
from __future__ import annotations

import argparse
import json
import sys
import traceback
from pathlib import Path

HERE = Path(__file__).resolve().parents[1]          # standalone_opt/
DEFAULT_OUT = "results/OPT"


def set_threads():
    """One thread for OpenMP, MKL and OpenBLAS, set before numpy is imported (as standalone/run_case.py)."""
    import os
    for k in ("OMP_NUM_THREADS", "MKL_NUM_THREADS", "OPENBLAS_NUM_THREADS"):
        os.environ[k] = "1"


def _options(a):
    from . import options
    return options.resolve(a.preset, a.set or (), a.set_setting or ())


# ------------------------------------------------------------------ run
def cmd_run(a) -> int:
    from . import cases, records, run
    o = _options(a)
    cid = cases.parse(a.case)
    point = run.Point.of(a.point)
    out = Path(a.out)
    path = out/records.file_name(cid, point, o)
    key = records.key_of(cid, point, o)
    if path.exists() and not a.force:
        try:
            old = json.loads(path.read_text(encoding="utf-8"))
        except (OSError, ValueError):
            old = None
        if old is not None and old.get("key") == key:
            print(f"skipped {path} (same key; --force reruns it)")
            return 0
    err = path.with_name(path.name+".err")
    try:
        row = run.run_point(cid, point, o)
        records.write_row(path, row)
    except Exception:                            # noqa: BLE001 (one job per process: report and exit 1)
        out.mkdir(parents=True, exist_ok=True)
        err.write_text(traceback.format_exc(), encoding="utf-8")
        print(f"error: {a.case} {a.point}: traceback in {err}", file=sys.stderr)
        return 1
    if err.exists():
        err.unlink()
    print(f"written {path}: {row['final']['accuracy']['mast']} MAST, {row['seconds']:.0f} s")
    return 0


# ------------------------------------------------------------------ plan
def plan_lines(preset, case_ids, points, ablate=(), out=DEFAULT_OUT, sets=(), python="python") -> list:
    """The run commands: the preset (with `sets`) at each point and case, then for each option in `ablate` its every
    other value, one at a time. climb and day_end are not ablated at x + 0, where they do not run (their rows would
    repeat the preset's)."""
    from . import options
    base = options.resolve(preset, sets)
    forms = [(base, ())]
    for name in ablate:
        if name not in options.ENUMS:
            raise ValueError(f"--ablate: no option {name!r} (options: {', '.join(options.ENUMS)})")
        for v in options.ENUMS[name]:
            if v != getattr(base, name):
                forms.append((options.resolve(preset, (*sets, f"{name}={v}")), (name, v)))
    lines, seen = [], set()
    for o, change in forms:
        for p in points:
            k = options.xk(p)[1]
            if change and change[0] in ("climb", "day_end") and k == 0:
                continue
            for cid in case_ids:
                key = (str(cid), p, options.digest(o))
                if key in seen:
                    continue
                seen.add(key)
                parts = [python, "-B", "-m", "opt", "run", "--case", str(cid), "--point", p, "--preset", preset]
                parts += [x for s in (*sets, *([f"{change[0]}={change[1]}"] if change else [])) for x in ("--set", s)]
                parts += ["--out", out]
                lines.append(" ".join(parts))
    return lines


def cmd_plan(a) -> int:
    from . import cases
    if a.cases:
        ids = [cases.parse(x) for x in a.cases.split(",")]
    else:
        ids = cases.case_set(layouts=tuple(a.layouts.split(",")), seeds=tuple(int(s) for s in a.seeds.split(",")),
                             draws=tuple(int(d) for d in a.draws.split(",")), pool=a.pool)
    ablate = tuple(x for x in (a.ablate or "").split(",") if x)
    for line in plan_lines(a.preset, ids, a.points.split(","), ablate, a.out, tuple(a.set or ())):
        print(line)
    return 0


# ------------------------------------------------------------------ show-config
def config(o, point=None) -> dict:
    """The resolved configuration of options o (at a point when given)."""
    from dataclasses import asdict, fields
    from . import core, day, options, records
    loop, first = options.settings(o), options.first_settings(o)
    default = core.Settings()
    diff = lambda st: {f.name: getattr(st, f.name) for f in fields(st) if getattr(st, f.name) != getattr(default, f.name)}
    out = dict(options=dict(asdict(o), settings=[list(x) for x in o.settings]), preset=options.name(o),
               key=options.key(o), digest=options.digest(o), settings=dict(loop=diff(loop), first=diff(first)),
               end_val0=diff(options.settings(options.PRESETS["VAL0"])) if o.day_end == "val0" else None,
               climbs=dict(zip(("start_climb", "switch_climb"), options.climbs(o))),
               end_rule=dict(day_end=o.day_end, dual_tie=day.DUAL_TIE,
                             rule={"dual": "T_N^0 and T_L^0 through the loop, the lower raw H kept, a tie to N",
                                   "single": "T_N^0 alone through the loop",
                                   "val0": "probe_cert.day_end with VAL0's Settings: End Climb, refit, rule B (margin "
                                           "0)"}[o.day_end]),
               constants=records.constants(), kernel={k: core.kernel_info()[k] for k in ("study_rev", "profile_sha256")})
    if point is not None:
        from . import run
        p = run.Point.of(point)
        price = options.price(o, p.eta_hours)
        out.update(point=str(p), case_days=p.days, price=dict(
            start=list(price), hours=list(price) if p.k else None, day_end=list(price) if p.k else None,
            rule=("eta from the first 24 x hours at every stage of the rung" if p.k and o.penalty == "p2" else
                  "eta from all the Model's hours" if o.penalty == "p2" else f"{o.penalty}: no eta")),
                   effective_digest=options.digest(options.effective(o, p)), registered=options.registration(o, p))
    return records.plain(out)


def config_all() -> dict:
    """Every option, its values and the Settings fields / climbs / price each sets (the README's options table)."""
    from dataclasses import asdict
    from . import options
    base = asdict(options.settings(options.PRESETS["OPT"]))
    table = {}
    for name, values in options.ENUMS.items():
        table[name] = {}
        for v in values:
            o = options.resolve("OPT", (f"{name}={v}",))
            st = asdict(options.settings(o))
            table[name][v] = dict(settings={k: x for k, x in st.items() if x != base[k]} or "as OPT",
                                  climbs=list(options.climbs(o)), day_end=o.day_end, penalty=o.penalty,
                                  default=v == getattr(options.PRESETS["OPT"], name))
    return dict(options=table, presets={k: {n: getattr(o, n) for n in options.NAMES}
                                        for k, o in options.PRESETS.items()})


def cmd_show_config(a) -> int:
    print(json.dumps(config_all() if a.all else config(_options(a), a.point), indent=1))
    return 0


# ------------------------------------------------------------------ table
def label(o) -> str:
    """Options o in a few words: its preset's name, else the nearest preset (fewest changed options; OPT first) with
    the changed options, and any development settings."""
    from . import options
    n = options.name(o)
    if n is not None:
        return n
    near, changed = min(((k, [f"{f}={getattr(o, f)}" for f in options.NAMES if getattr(o, f) != getattr(v, f)])
                         for k, v in options.PRESETS.items()), key=lambda x: len(x[1]))
    out = near+(" + "+", ".join(changed) if changed else "")
    if o.settings:
        out += " + settings "+",".join(f"{k}={v}" for k, v in o.settings)
    return out


def _options_of(r):
    from . import options
    return options.from_key(r["options"]["key"])


def index_rows(rows) -> dict:
    """{(case, point, options digest): row}. The file name holds the full options' digest (5.3), so distinct forms of
    one (case, point) never share a key; two rows with one key (copied or renamed files) raise ValueError."""
    out = {}
    for r in rows:
        k = (r["key"]["case"], r["point"], r["key"]["options_digest"])
        if k in out:
            raise ValueError(f"two rows with the key {k}")
        out[k] = r
    return out


def _verdict(r1, r0) -> str:
    m1, m0 = r1["final"]["accuracy"], r0["final"]["accuracy"]
    net = m1["mast_kept"]-m0["mast_kept"]
    return f"{m1['mast']} vs {m0['mast']}: {'better' if net > 0 else 'worse' if net < 0 else 'equal'} ({net:+d} meters)"


def x0_partner(by, key, r):
    """The (x + k) + 0 row of the same case for an x + k row r: the rows at (x + k) + 0 whose effective options there
    equal r's (climb and day_end do not run at x + 0, so OPT + climb=D0 at 5 + 1 pairs with OPT at 6 + 0, and OPT +
    node_price=wide at 5 + 1 with OPT + node_price=wide at 6 + 0); the one with r's own options digest when it is
    among them, else the first. Returns (row or None, the number of such rows)."""
    from . import options
    p0 = f"{r['x']+r['k']}+0"
    want = options.digest(options.effective(_options_of(r), p0))
    found = [b for (c, q, _), b in sorted(by.items()) if c == key[0] and q == p0
             and options.digest(options.effective(_options_of(b), p0)) == want]
    if not found:
        return None, 0
    return next((b for b in found if b["key"]["options_digest"] == key[2]), found[0]), len(found)


def cmd_table(a) -> int:
    """Per options form (preset or preset + changes, with its digest), point and case: MAST, right paths, behind
    cabinets, F1, extra lines, then certified, wrong and full-check wrong; the solver table; x + k against (x + k) + 0
    case by case (MAST and net meters) within one form (x0_partner); with --against, case by case against another
    directory: the same options first, else the one row of that case and point on each side (both forms named)."""
    from . import records
    rows = records.read_rows(a.dir)
    points = a.points.split(",") if a.points else sorted({r["point"] for r in rows})
    by = index_rows(rows)
    names = {}
    for (_, _, d), r in by.items():
        names.setdefault(d, label(_options_of(r)))
    forms = sorted(names, key=lambda d: (names[d] != "OPT", names[d], d))
    for d in forms:
        print(f"options: {names[d]} [{d}]")
        print("point  case                 MAST    right   behind  F1      extra  cert  wrong  full_wrong")
        for p in points:
            for (c, q, dd), r in sorted(by.items()):
                if q != p or dd != d:
                    continue
                acc, cert = r["final"]["accuracy"], r["final"]["certificate"] or {}
                print(f"{p:6s} {c:20s} {acc['mast']:<7} {acc['right']:<7} {str(acc['behind']):7s} {acc['f1']:<7} "
                      f"{acc['extra']:<6} {cert.get('certified', '-'):<5} {cert.get('wrong', '-'):<6} "
                      f"{cert.get('full_wrong', '-')}")
        print()
    print("solver: options  point  case  capture proved/stopped (log)  node proved/stopped  max stopped gap H; orders "
          "optimal/time limit")
    for d in forms:
        for (c, q, dd), r in sorted(by.items()):
            if dd != d:
                continue
            s = r["solver"]
            parts = [f"{n} {v['proved']}/{v['stopped']} {v['node_proved']}/{v['node_stopped']} {v['max_gap_H']}"
                     for n, v in s["by_stage"].items()]
            print(f"{names[d]} | {q:6s} {c:20s} " + "; ".join(parts) +
                  f"; orders {s['orders']['optimal']}/{s['orders']['time_limit']}" + ("; LOG FULL" if s["log_full"]
                                                                                       else ""))
    print("\nx + k against (x + k) + 0 (MAST, net meters kept; the same options, climb and day_end apart)")
    for key, r in sorted(by.items(), key=lambda kv: (names[kv[0][2]] != "OPT", names[kv[0][2]], kv[0])):
        if not r["k"]:
            continue
        b, n = x0_partner(by, key, r)
        p0 = f"{r['x']+r['k']}+0"
        if b is None:
            print(f"{names[key[2]]} | {key[1]} vs {p0} {key[0]:20s} no {p0} row with these options")
            continue
        other = names[b["key"]["options_digest"]]
        note = "" if other == names[key[2]] else f" (against {other}" + (f", 1 of {n} rows" if n > 1 else "") + ")"
        print(f"{names[key[2]]} | {key[1]} vs {p0} {key[0]:20s} {_verdict(r, b)}{note}")
    if a.against:
        other = index_rows(records.read_rows(a.against))
        onames = {d: label(_options_of(r)) for (_, _, d), r in other.items()}
        print(f"\nagainst {a.against} (MAST, net meters kept; same case and point: the same options, else the one row "
              f"on each side)")
        pairs = [(k, k) for k in sorted(set(by) & set(other))]
        left = {k for k in by if k not in other}
        right = {k for k in other if k not in by}
        for cp in sorted({k[:2] for k in left} & {k[:2] for k in right}):
            ls, rs = [k for k in left if k[:2] == cp], [k for k in right if k[:2] == cp]
            if len(ls) == 1 and len(rs) == 1:
                pairs.append((ls[0], rs[0]))
                left.discard(ls[0])
                right.discard(rs[0])
        for k1, k0 in pairs:
            if k1[1] not in points:
                continue
            print(f"{k1[1]:6s} {k1[0]:20s} {names[k1[2]]} vs {onames[k0[2]]}: {_verdict(by[k1], other[k0])}")
        if left or right:
            print(f"not paired: {len(left)} rows here, {len(right)} there (several forms of one case and point with no "
                  f"same-options partner, or a case and point on one side only)")
    return 0


# ------------------------------------------------------------------ check
def cmd_check(a) -> int:
    sys.path.insert(0, str(HERE))
    from checks import check_opt
    argv = []
    for flag in ("quick", "pc", "server"):
        if getattr(a, flag):
            argv.append(f"--{flag}")
    if a.study_rows:
        argv += ["--study-rows", a.study_rows]
    if a.rows:
        argv += ["--rows", a.rows]
    if a.gates:
        argv += ["--gates", a.gates]
    if a.expect is not None:
        argv += ["--expect", str(a.expect)]
    return check_opt.main(argv)


def parser():
    ap = argparse.ArgumentParser(prog="python -m opt", description=__doc__.split("\n\n")[0])
    sub = ap.add_subparsers(dest="command", required=True)

    def options_args(p):
        p.add_argument("--preset", default="OPT")
        p.add_argument("--set", action="append", help="option=value (node_price, reselect, polish, day_end, climb, "
                                                      "penalty)")
        p.add_argument("--set-setting", action="append", help="development only: identify.Settings field=value")

    p = sub.add_parser("run")
    p.add_argument("--case", required=True)
    p.add_argument("--point", required=True)
    options_args(p)
    p.add_argument("--out", default=DEFAULT_OUT)
    p.add_argument("--force", action="store_true")
    p = sub.add_parser("plan")
    p.add_argument("--preset", default="OPT")
    p.add_argument("--set", action="append")
    p.add_argument("--seeds", default="81")
    p.add_argument("--layouts", default="A1,A2s2,A2p,N0,M1,M2s,M2p,M0")
    p.add_argument("--draws", default="0,1")
    p.add_argument("--pool", default="dev")
    p.add_argument("--cases", default=None, help="explicit case ids (comma-separated), in place of the case set")
    p.add_argument("--points", default="8+0,6+0,5+1")
    p.add_argument("--ablate", default=None)
    p.add_argument("--out", default=DEFAULT_OUT)
    p = sub.add_parser("show-config")
    options_args(p)
    p.add_argument("--point", default=None)
    p.add_argument("--all", action="store_true")
    p = sub.add_parser("table")
    p.add_argument("dir")
    p.add_argument("--against", default=None)
    p.add_argument("--points", default=None)
    p = sub.add_parser("check")
    p.add_argument("--quick", action="store_true")
    p.add_argument("--pc", action="store_true")
    p.add_argument("--server", action="store_true")
    p.add_argument("--study-rows", default=None)
    p.add_argument("--rows", default=None)
    p.add_argument("--gates", default=None)
    p.add_argument("--expect", type=int, default=None)
    return ap


COMMANDS = {"run": cmd_run, "plan": cmd_plan, "show-config": cmd_show_config, "table": cmd_table, "check": cmd_check}


def main(argv=None) -> int:
    set_threads()
    a = parser().parse_args(argv)
    return COMMANDS[a.command](a)
