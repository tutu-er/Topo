"""E13: the baselines on the probed data (EXPERIMENTS.md section 6, phase E; the user, 2026-12-05: "baselines under the
probed data"). For each probing rung of E4 (main_cases full --probe-out rows), SB and the nine builders run on exactly
the days the proposed x + k tree was made from: the x passive days and the k probing days rebuilt from their logged
orders (kW to 0.01 kW, as diagnostics/wrong_cert_check.py rebuilds them; its --verify gives the rows' one-meter gaps to
0.01). SB is main_cases.one's SB arm and the builders its builder_trees, unchanged: `one` reads the case's data from
node_study.Simulator.history, which this script points at the rebuilt data for that case only. The frozen method is
not touched; evaluation only. Self-contained (imports only ptid), so it runs from a checkout at the tag.

run: one row per rung case, main_cases.one's row (SB and the builders' trees on the x + k days) with `rung` (k), `x`
     and `probe_file`. Resumes: cases already in --out are skipped.
read: per set (A, M), MAST accuracy pooled over the meters (each tree scored as ladder_accuracy.py scores it), the
     same cases throughout: proposed x + k (the rung's end tree), SB x + k and the builders x + k (this script's rows),
     SB, the builders and proposed at (x + k) + 0 (the --base rows: E1's or E6's rows on the same days, all passive);
     then case by case (better / worse / equal, one-sided sign test): proposed x + k against SB x + k and against the
     best builder x + k; SB x + k against SB (x + k) + 0; the best builder x + k against the best builder (x + k) + 0.
Run from topology_study:
    python -B experiments/node_miqp/diagnostics/probed_baselines.py run PROBE_ROWS [...] --days D --out OUT
        [--split K] [--workers W] [--limit N]
    python -B experiments/node_miqp/diagnostics/probed_baselines.py read --probe P [...] --rows R [...] --base B [...]
        [--split K]
"""
import argparse
import json
import statistics
from concurrent.futures import ProcessPoolExecutor, as_completed
from pathlib import Path


def rows_of(paths):
    out = []
    for p in paths:
        if Path(p).exists():
            out += [json.loads(line) for line in open(p) if line.strip()]
    return out


def name_of(r):
    return r["feeder"]["name"] if isinstance(r["feeder"], dict) else r["feeder"]


def case(name, days=None, pf=None):
    """The case of a row's name (main_cases.make_main), with `days` of data (None: the case's own) and its data's
    power factors (main_cases.pf_of; None: make_main's)."""
    from dataclasses import replace
    from ptid.runs import main_cases as mc
    pool, layout, draw, _, seed = name.replace("main_edp_", "").split("_")
    f = mc.make_main(layout, int(seed[1:]), int(draw), pool)
    f = f if pf is None else replace(f, pf=pf)
    return f if days is None or 24*days == f.hours else replace(f, hours=24*days)


def probed_data(f, S):
    """The data of rung S (a probe row's splits[k]): the passive hours before the rung's k days, then each probing
    hour with its logged order delivered as the rung's world delivered it (probe_cert.rebuild_day; rows before
    2026-12-06: held over the hour, Q at probe_cert.ORDER_TAN), as wrong_cert_check.rung_job rebuilds it."""
    from ptid.runs import households, probe_cert as P
    from ptid.runs.node_study import Simulator
    sim, k = Simulator(f), len(S["days"])
    kind = households.kind_of(S.get("switches"))
    P.battery_days(f, k, kind)                  # the battery world's M days: one per passive history (D20 review, F1)
    start = f.hours-24*k
    data = sim.hours(0, start)
    for d, day in enumerate(S["days"]):
        data = P.rebuild_day(f, sim, data, start+24*d, day["hourly"], kind)
    assert len(data["P"]) == f.hours, (len(data["P"]), f.hours)
    return data


def job(r, days, split, probe_file, limits):
    from ptid.runs import main_cases as mc
    from ptid.runs import node_study as ns
    S = r["splits"][str(split)]
    days = S["hours"]//24 if S.get("hours") else days      # the rung's own length (rows since 2026-12-06; before: --days)
    f = case(name_of(r), days, mc.pf_of(S))                  # and its data's power factors (before: every load at 0.95)
    data = probed_data(f, S)
    orig = ns.Simulator.history
    ns.Simulator.history = lambda self: data      # main_cases.one reads the case's data here; this process only
    try:
        row = mc.one(f, limits, 60., ("SB",))
    finally:
        ns.Simulator.history = orig
    row.update(rung=split, x=days-split, probe_file=probe_file, probe_hours=sum(len(d["hourly"]) for d in S["days"]))
    return row


def run(args):
    out = Path(args.out)
    done = {name_of(r) for r in rows_of([out])}
    todo = [(r, p) for p in args.probe for r in rows_of([p])
            if name_of(r) not in done and (r.get("splits") or {}).get(str(args.split), {}).get("days")]
    todo = todo[:args.limit or None]
    print(f"{len(todo)} rungs to run ({len(done)} done), {args.days} days, split {args.split} -> {out}", flush=True)
    with ProcessPoolExecutor(args.workers) as pool:
        jobs = {pool.submit(job, r, args.days, args.split, Path(p).name, args.limits): name_of(r) for r, p in todo}
        for j in as_completed(jobs):
            try:
                row = j.result()
            except Exception as e:                  # one failed case must not end the others
                print(f"{jobs[j]}: failed: {type(e).__name__}: {e}", flush=True)
                continue
            with open(out, "a") as fh:
                fh.write(json.dumps(row, default=str)+"\n")
            sb = row["arms"]["SB"]
            print(f"{jobs[j]}: SB {sum(sb['found'])}/{len(sb['found'])} cabinet lines, "
                  f"{row['seconds']/60:.0f} min", flush=True)


def mast_acc(f, tree):
    """(meters kept in the MAST, n): ladder_accuracy.score's MAST over the meters' lines of 2..n-1 meters."""
    from ptid.method import mast
    from ptid.runs.node_study import truth
    T = [tuple(sorted(C)) for C in truth(f)[0]]
    on = {tuple(i for i in sorted(C) if i < f.n) for C in tree}
    return f.n-mast.agreement([C for C in on if 2 <= len(C) < f.n], T, f.n)[0], f.n


def sign_p(better, worse):
    """One-sided sign test, as the tables and the registered predictions read it: P(at least `better` of the
    better + worse untied cases go one way, if each way had probability 1/2). (node_probe2.sign_p is two-sided.)"""
    from math import comb
    n = better+worse
    return sum(comb(n, i) for i in range(better, n+1))/2**n if n else 1.


def read(args):
    k = str(args.split)
    probe = {name_of(r): r for r in rows_of(args.probe) if (r.get("splits") or {}).get(k, {}).get("days")}
    mine = {name_of(r): r for r in rows_of(args.rows)}
    base = {name_of(r): r for r in rows_of(args.base)}
    names = sorted(set(probe) & set(mine) & set(base))
    print(f"{len(names)} cases with all three ({len(probe)} rungs, {len(mine)} rows here, {len(base)} base rows)")
    from ptid.runs.main_cases import is_microgrid
    for title, keep in (("A", lambda n: not is_microgrid(n)), ("M", is_microgrid)):
        sel = [n for n in names if keep(n)]
        if not sel:
            continue
        acc = {}
        for n in sel:
            f = case(n)
            b = lambda t: mast_acc(f, t)
            bt_x = {m: b(t) for m, t in mine[n]["builder_trees"].items()}
            bt_0 = {m: b(t) for m, t in base[n]["builder_trees"].items()}
            acc[n] = dict(n=f.n, prop=b(probe[n]["splits"][k]["days"][-1]["tree"])[0],
                          sb=b(mine[n]["arms"]["SB"]["tree"])[0], best=max(v[0] for v in bt_x.values()),
                          med=statistics.median(v[0] for v in bt_x.values()),
                          sb0=b(base[n]["arms"]["SB"]["tree"])[0], best0=max(v[0] for v in bt_0.values()),
                          med0=statistics.median(v[0] for v in bt_0.values()),
                          prop0=b(base[n]["arms"]["X240"]["tree"])[0] if "X240" in base[n]["arms"] else None)
        N = sum(a["n"] for a in acc.values())
        pct = lambda key: (f"{100*sum(a[key] for a in acc.values())/N:.1f}%"
                           if all(a[key] is not None for a in acc.values()) else "-")
        x = int(next(iter(mine[n]["x"] for n in sel)))
        print(f"\nset {title}: {len(sel)} cases, {N} meters, x + {k} = {x} + {k} against ({x} + {k}) + 0")
        print("| tree | on the x + k days (probed) | on the (x + k) + 0 days (passive) |")
        print("| --- | ---: | ---: |")
        print(f"| proposed | {pct('prop')} | {pct('prop0')} |")
        print(f"| basic (SB) | {pct('sb')} | {pct('sb0')} |")
        print(f"| builders: best per case | {pct('best')} | {pct('best0')} |")
        print(f"| builders: median | {pct('med')} | {pct('med0')} |")
        for label, u, v in (("proposed x + k against SB x + k", "prop", "sb"),
                            ("proposed x + k against the best builder x + k", "prop", "best"),
                            ("SB x + k against SB (x + k) + 0", "sb", "sb0"),
                            ("best builder x + k against best builder (x + k) + 0", "best", "best0")):
            a = [acc[n][u] for n in sel]
            c = [acc[n][v] for n in sel]
            better = sum(p > q for p, q in zip(a, c))
            worse = sum(p < q for p, q in zip(a, c))
            print(f"{label}: {better} better / {worse} worse / {len(sel)-better-worse} equal "
                  f"(p = {sign_p(better, worse):.2g})")


def main():
    p = argparse.ArgumentParser()
    p.add_argument("command", choices=("run", "read"))
    p.add_argument("probe_rows", nargs="*", help="run: the probe rows (main_cases full --probe-out)")
    p.add_argument("--probe", nargs="*", default=[], help="read: the probe rows")
    p.add_argument("--rows", nargs="*", default=[], help="read: this script's rows")
    p.add_argument("--base", nargs="*", default=[], help="read: the (x + k) + 0 rows (main_cases run / full --out)")
    p.add_argument("--days", type=int, default=8, help="run: the rung's days of data, x + k (8, 6 or 4 in phase B)")
    p.add_argument("--split", type=int, default=1, help="the rung's probing days, k")
    p.add_argument("--limits", default="mid")
    p.add_argument("--out")
    p.add_argument("--workers", type=int, default=4)
    p.add_argument("--limit", type=int, default=0)
    args = p.parse_args()
    if args.command == "run":
        args.probe = args.probe_rows
        run(args)
    else:
        read(args)


if __name__ == "__main__":
    main()
