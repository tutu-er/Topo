"""WGT's pilot readout (2026-12-19, the user: "Just use WG, but give solver more time"): WGT (WG with 3600 s per node
MIQP and for the first tree's MIQP; leader_fixed --dual-limits WGT for the DUAL) against WG's stored rows, case by
case, at the points the pilot ran:
  8 + 0, 6 + 0  main_cases run rows (one arm per row);   5 + 0  day_replay starts rows (the start tree);
  5 + 1         DUAL's tree (leader_fixed --dual --arms D: end_*.json trees.D) on the same day rows.
Per case: MAST accuracy first (meters kept by the root-preserving MAST), then right paths, behind cabinets, cabinet
lines found, false lines; whether the tree is identical (the whole tree as stored: x + 0 the meter groupings and the
load decision, a start or DUAL tree with its unmetered-load leaf; and on the meters alone); the topology solves
(solvelog steps first_tree, generation, reselect, swap, pair_swap, root_swap; status != 2 = stopped) stopped before
(WG) and after (WGT) with the largest gap in H (half-BIC units, m = 4.6); for every solve stopped under WG, WGT's solve
in the same place (the same step, pass, kind and size, the same occurrence; "same path" when it is also at the same
position and every topology solve before it has the same key in both logs): proved and its seconds, or stopped and its
gap; the wall time per case (x + 0: the arm's seconds, its certificate included; 5 + 0: the start's split seconds, its
certificate and questions included; 5 + 1: DUAL's record seconds, its certificates included) and the job-h of each side.
Read only. Development seeds only (a case above seed 92 is refused before it is built). Run from topology_study
(PYTHONPATH=., PTID_PENALTY=p2), one process:
    python -B experiments/node_miqp/diagnostics/wgt_readout.py --ref d8=F d6=F starts=F end=J \
        --new d8=F d6=F starts=F end=J [--json OUT.json] > WGT_pilot_s81.md
Every key is optional; several files per key are joined by commas (a case's last row wins). The cases are the new
side's; a case without a reference row is listed as such."""
import argparse
import json
import sys
from collections import Counter, defaultdict

from ptid.method.labels import grouping
from ptid.method.sets import canonical
from ptid.runs import main_cases as mc

TOPO = ("first_tree", "generation", "reselect", "swap", "pair_swap", "root_swap")
POINTS = (("d8", "8 + 0"), ("d6", "6 + 0"), ("starts", "5 + 0"), ("end", "5 + 1"))
MAX_SEED = 92
M = 4.6


def seed(name):
    return int(name.rsplit("_s", 1)[1])


def short(name):
    p = name.split("_")
    return f"{p[3]}_{p[4]}"


CASES = {}


def case(name):
    if seed(name) > MAX_SEED:
        raise SystemExit(f"refused: {name} is a confirmation seed (> {MAX_SEED})")
    if name not in CASES:
        _, _, pool, layout, draw, _, s = name.split("_")
        CASES[name] = mc.make_main(layout, int(s[1:]), int(draw), pool)
    return CASES[name]


def read_rows(paths):
    return [json.loads(x) for p in paths for x in open(p, encoding="utf-8") if x.strip()]


def topo(log):
    """The topology solves of a solve log (a list, or DUAL's {step group: list}: the first tree and the loops)."""
    if isinstance(log, dict):
        log = [x for k, v in log.items() if k != "certificate" for x in v]
    return [x for x in log or [] if x.get("step") in TOPO and x.get("kind") in ("node", "tree")]


def entries(key, paths):
    """{case: entry} of one point: tree (as stored), load, solve log (topology solves), seconds."""
    out = {}
    if key in ("d8", "d6"):
        for r in read_rows(paths):
            (arm, x), = r["arms"].items()
            out[r["feeder"]["name"]] = dict(arm=arm, tree=x["tree"], load=r.get("load_modelled"),
                                            log=topo(x.get("solve_log")), seconds=x.get("seconds"),
                                            row_seconds=r.get("seconds"), whole=[x["tree"], r.get("load_modelled")])
    elif key == "starts":
        for r in read_rows(paths):
            S = r["splits"]["1"]
            s = S["start"]
            out[r["feeder"]] = dict(arm=r.get("refit_arm"), tree=s["tree"], load=s.get("load"),
                                    log=topo(s.get("solve_log")), seconds=S.get("seconds"),
                                    whole=[canonical(tuple(C) for C in s["tree"]), s.get("load")])
    else:
        for p in paths:
            for name, rec in json.load(open(p, encoding="utf-8")).items():
                out[name] = dict(arm=f"DUAL loop {rec.get('loop_arm')}", tree=rec["trees"]["D"], load=rec.get("load"),
                                 log=topo(rec.get("solve_log")), seconds=rec.get("seconds"),
                                 whole=[canonical(tuple(C) for C in rec["trees"]["D"]), rec.get("load")],
                                 path=(rec.get("why") or {}).get("D", {}).get("path"),
                                 limits=rec.get("dual_limits"), audit=bool((rec.get("p0") or {}).get("audit")))
    return out


def measures(name, tree):
    f = case(name)
    T = canonical(g for g in (grouping(tuple(C), f.n) for C in tree) if g)
    behind = sorted({i for rl in f.root_lines() for i in rl})
    right, n = mc.right_paths(T, f)
    rb, nb = mc.right_paths(T, f, behind)
    truth = set(canonical(f.truth()[0]))
    got = set(T)
    return dict(n=n, kept=n-mc.mast_metrics(T, f)["mast_distance"], right=right, rb=rb, nb=nb,
                cab=sum(tuple(rl) in got for rl in f.root_lines()), cabs=len(f.root_lines()), false=len(got-truth),
                meters=T)


def stopped(log):
    st = [x for x in log if x.get("status") != 2]
    gaps = [x["gap"] for x in st if x.get("gap") is not None]
    return dict(n=len(st), solves=len(log), max_gap=max(gaps) if gaps else None,
                by_step=dict(Counter(x["step"] for x in st)))


def key(x):
    return x.get("step"), x.get("pass"), x.get("kind"), x.get("size")


def matched(old, new):
    """For every solve stopped in `old`, the solve of `new` in the same place (key and occurrence)."""
    seen, where = Counter(), {}
    for j, x in enumerate(new):
        k = key(x)
        where[(k, seen[k])] = (j, x)
        seen[k] += 1
    out, seen = [], Counter()
    keys_old, keys_new = [key(x) for x in old], [key(x) for x in new]
    for j, x in enumerate(old):
        k = key(x)
        i = seen[k]
        seen[k] += 1
        if x.get("status") == 2:
            continue
        hit = where.get((k, i))
        y = None if hit is None else hit[1]
        out.append(dict(step=x.get("step"), pass_=x.get("pass"), kind=x.get("kind"), size=x.get("size"),
                        old_seconds=x.get("seconds"), old_gap=x.get("gap"),
                        same_path=hit is not None and hit[0] == j and keys_old[:j] == keys_new[:j],
                        new_status=None if y is None else y.get("status"),
                        new_seconds=None if y is None else y.get("seconds"),
                        new_gap=None if y is None else y.get("gap")))
    return out


def fmt_gap(g):
    return "-" if g is None else f"{g:.2f}"


def fmt_stop(s):
    return f"{s['n']}/{s['solves']}" + (f" (max {fmt_gap(s['max_gap'])} H)" if s["n"] else "")


def point_table(label, ref, new, out_json):
    names = sorted(new, key=lambda c: (c.split("_")[3][0], c))
    print(f"\n## {label}\n")
    print("| case | MAST WG | MAST WGT | right paths WG / WGT | behind cabinets WG / WGT | cabinet lines WG / WGT | "
          "false lines WG / WGT | tree identical (whole / meters) | stopped WG (n/all, max gap) | stopped WGT | "
          "wall WG s | wall WGT s |")
    print("| --- | ---: | ---: | --- | --- | --- | --- | --- | --- | --- | ---: | ---: |")
    tot = defaultdict(float)
    solves = []
    for c in names:
        e1, e0 = new[c], ref.get(c)
        m1 = measures(c, e1["tree"])
        s1 = stopped(e1["log"])
        rec = dict(case=c, point=label, new=dict(m1, meters=None, stopped=s1, seconds=e1["seconds"]))
        if e0 is None:
            print(f"| {short(c)} | (no WG row) | {m1['kept']}/{m1['n']} | - / {m1['right']} | - / {m1['rb']}/{m1['nb']} | "
                  f"- / {m1['cab']}/{m1['cabs']} | - / {m1['false']} | - | - | {fmt_stop(s1)} | - | "
                  f"{e1['seconds'] or 0:.0f} |")
            out_json.append(rec)
            continue
        m0 = measures(c, e0["tree"])
        s0 = stopped(e0["log"])
        whole = json.dumps(e0["whole"], default=list) == json.dumps(e1["whole"], default=list)
        same_m = m0["meters"] == m1["meters"]
        print(f"| {short(c)} | {m0['kept']}/{m0['n']} | {m1['kept']}/{m1['n']} | {m0['right']} / {m1['right']} | "
              f"{m0['rb']} / {m1['rb']} of {m1['nb']} | {m0['cab']} / {m1['cab']} of {m1['cabs']} | "
              f"{m0['false']} / {m1['false']} | {'yes' if whole else 'no'} / {'yes' if same_m else 'no'} | "
              f"{fmt_stop(s0)} | {fmt_stop(s1)} | {e0['seconds'] or 0:.0f} | {e1['seconds'] or 0:.0f} |")
        for k in ("kept", "n", "right", "rb", "nb", "cab", "cabs"):
            tot[k+"0"] += m0[k]
            tot[k+"1"] += m1[k]
        tot["false0"] += m0["false"]
        tot["false1"] += m1["false"]
        tot["better"] += m1["kept"] > m0["kept"]
        tot["worse"] += m1["kept"] < m0["kept"]
        tot["identical"] += whole
        tot["same_meters"] += same_m
        tot["stop0"] += s0["n"]
        tot["stop1"] += s1["n"]
        tot["cases_stop0"] += s0["n"] > 0
        tot["cases_stop1"] += s1["n"] > 0
        tot["sec0"] += e0["seconds"] or 0.
        tot["sec1"] += e1["seconds"] or 0.
        tot["cases"] += 1
        mm = matched(e0["log"], e1["log"])
        solves += [dict(x, case=c) for x in mm]
        rec.update(ref=dict(m0, meters=None, stopped=s0, seconds=e0["seconds"]), identical=whole, same_meters=same_m,
                   previously_stopped=mm)
        out_json.append(rec)
    if tot["cases"]:
        n = tot["n1"]
        print(f"\n{label}, {int(tot['cases'])} paired cases: MAST WG {int(tot['kept0'])}/{int(tot['n0'])} "
              f"({100*tot['kept0']/max(tot['n0'], 1):.1f}%), WGT {int(tot['kept1'])}/{int(n)} "
              f"({100*tot['kept1']/max(n, 1):.1f}%), net {int(tot['kept1']-tot['kept0']):+d} meters; WGT better on "
              f"{int(tot['better'])}, worse on {int(tot['worse'])}; right paths {int(tot['right0'])} / "
              f"{int(tot['right1'])}; behind cabinets {int(tot['rb0'])} / {int(tot['rb1'])} of {int(tot['nb1'])}; "
              f"cabinet lines {int(tot['cab0'])} / {int(tot['cab1'])} of {int(tot['cabs1'])}; false lines "
              f"{int(tot['false0'])} / {int(tot['false1'])}; trees identical {int(tot['identical'])} (on the meters "
              f"{int(tot['same_meters'])}); topology solves stopped {int(tot['stop0'])} in {int(tot['cases_stop0'])} "
              f"cases (WG) / {int(tot['stop1'])} in {int(tot['cases_stop1'])} cases (WGT); wall {tot['sec0']/3600:.2f} / "
              f"{tot['sec1']/3600:.2f} job-h.")
    if solves:
        print(f"\n{label}: every topology solve stopped under WG, and WGT's solve in the same place (step, pass, kind, "
              f"size, occurrence)\n")
        print("| case | step | pass | kind | size | WG: seconds, gap H | WGT | same path to it |")
        print("| --- | --- | ---: | --- | ---: | --- | --- | --- |")
        for x in solves:
            if x["new_status"] is None:
                got = "no such solve"
            elif x["new_status"] == 2:
                got = f"proved in {x['new_seconds']:.0f} s"
            else:
                got = f"stopped at {x['new_seconds']:.0f} s, gap {fmt_gap(x['new_gap'])} H (status {x['new_status']})"
            print(f"| {short(x['case'])} | {x['step']} | {x['pass_'] if x['pass_'] is not None else '-'} | {x['kind']} | "
                  f"{x['size']} | {x['old_seconds']:.0f} s, {fmt_gap(x['old_gap'])} | {got} | "
                  f"{'yes' if x['same_path'] else 'no'} |")
    return tot


def parse(specs):
    files = defaultdict(list)
    for spec in specs or ():
        k, _, v = spec.partition("=")
        if k not in dict(POINTS):
            raise SystemExit(f"unknown key {k!r} (keys {', '.join(dict(POINTS))})")
        files[k] += [p for p in v.split(",") if p]
    return files


def main(argv=None):
    ap = argparse.ArgumentParser(description=__doc__, formatter_class=argparse.RawDescriptionHelpFormatter)
    ap.add_argument("--ref", nargs="+", required=True, help="WG's stored rows: d8=F d6=F starts=F end=J")
    ap.add_argument("--new", nargs="+", required=True, help="WGT's rows: d8=F d6=F starts=F end=J")
    ap.add_argument("--json", default="", help="per-case records (measures, stopped solves, seconds)")
    a = ap.parse_args(argv)
    ref, new = parse(a.ref), parse(a.new)
    out_json = []
    print("# WGT pilot readout: WGT against WG's stored rows, case by case\n")
    print("MAST accuracy first (meters kept / meters), then right paths, behind cabinets, cabinet lines, false lines; "
          "topology solves stopped = status != 2 among first_tree, generation, reselect, swap, pair_swap and root_swap "
          f"(gap in H, m = {M}); wall = seconds per case (x + 0: the arm's; 5 + 0: the start's split; 5 + 1: DUAL's).")
    for k, label in POINTS:
        if not new.get(k):
            continue
        en = entries(k, new[k])
        er = entries(k, ref[k]) if ref.get(k) else {}
        for name in list(en)+list(er):
            if seed(name) > MAX_SEED:
                raise SystemExit(f"refused: {name} is a confirmation seed (> {MAX_SEED})")
        if k == "end":
            lims = lambda E: ", ".join(sorted({json.dumps(e.get("limits"), sort_keys=True) for e in E.values()})) or "-"
            paths = ", ".join(f"{short(c)} {er.get(c, {}).get('path')}/{en[c].get('path')}" for c in sorted(en))
            print(f"\n5 + 1 DUAL records: search limits {lims(en)} (WGT side), {lims(er)} (WG side); audit logs "
                  f"{sum(e['audit'] for e in en.values())}/{len(en)} (WGT), {sum(e['audit'] for e in er.values())}/"
                  f"{len(er)} (WG); DUAL paths (N: the new tree's, L: the leader's) WG/WGT: {paths}")
        point_table(label, er, en, out_json)
    if a.json:
        json.dump(out_json, open(a.json, "w", encoding="utf-8"), indent=1, default=str)
    return 0


if __name__ == "__main__":
    sys.exit(main())
