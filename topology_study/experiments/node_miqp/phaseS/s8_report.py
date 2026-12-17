"""S8's report, the intraday Climb ablation (scratchpad; the reading registered in EXPERIMENTS.md, "S8", notes ce4d553,
before any S8 row). D1 (SWITCH_CLIMB=0) and D3 (START_CLIMB=0,SWITCH_CLIMB=0) against D0 = VAL0's own days (K100's A
days, P0's corrected M days), closed loop 5 + 1 from VAL0's starts. MAST first; then cabinet lines, false lines,
certificates, probing cost, runtime; then what the Climb does in the hourly logs. Run from topology_study (PYTHONPATH=.):
    python -B s8_report.py --d0 K100_A.jsonl[,...] P0_M.jsonl[,...] --d1 D1.jsonl[,...] --d3 D3.jsonl[,...]
        [--seeds 81] [--wrong LOG ...] > report.md
D0's A rows are taken from the K100 files only for A cases, its M rows from the P0 files only for M cases."""
import argparse
import json
import math
import re
from collections import Counter, defaultdict
from pathlib import Path

from ptid.method.sets import laminar
from ptid.runs import main_cases as mc

M = 4.6
TOPO = ("first_tree", "generation", "reselect", "swap", "pair_swap", "root_swap")
ap = argparse.ArgumentParser()
ap.add_argument("--d0a", required=True, help="K100's day rows (A cases taken)")
ap.add_argument("--d0m", required=True, help="P0's corrected M day rows (M cases taken)")
ap.add_argument("--d1", required=True)
ap.add_argument("--d3", required=True)
ap.add_argument("--seeds", default="81")
ap.add_argument("--wrong", nargs="*", default=[], help="wrong_cert_check.py logs (the full check), if any")
A = ap.parse_args()
SEEDS = tuple(int(s) for s in A.seeds.split(","))
NCASE = 16*len(SEEDS)


def rows(path):
    out = []
    for p in path.split(","):
        if Path(p).exists():
            for line in open(p, encoding="utf-8"):
                try:
                    out.append(json.loads(line))
                except json.JSONDecodeError:
                    pass
    return out


def seed_of(name):
    return int(name.rsplit("_s", 1)[1])


def is_m(name):
    return name.split("_")[3].startswith("M")


def load_days(path, keep=lambda name: True):
    d = {}
    for r in rows(path):
        name = r["feeder"]
        if seed_of(name) in SEEDS and keep(name) and r["splits"]["1"].get("days"):
            S = r["splits"]["1"]
            d[name] = dict(S["days"][0], seconds=S["seconds"], start=S["start"], overrides=S.get("overrides"))
    return d


CASES = {}


def case(name):
    if name not in CASES:
        _, _, _, layout, draw, _, seed = name.split("_")
        CASES[name] = mc.make_main(layout, int(seed[1:]), int(draw), "dev")
    return CASES[name]


def log_of(x):
    return (x.get("end_trace") or {}).get("solve_log") or x.get("solve_log") or []


def stopped(x):
    return any(e["status"] == 9 and e["step"] in TOPO and e["kind"] in ("tree", "node") for e in log_of(x))


def tset(T):
    return {tuple(C) for C in T}


def measures(name, x):
    f = case(name)
    tree = x["tree"]
    if not laminar(tree):
        return None
    behind = sorted({i for rl in f.root_lines() for i in rl})
    right, n = mc.right_paths(tree, f)
    rb, nb = mc.right_paths(tree, f, behind)
    mast = mc.mast_metrics(tree, f)["mast_distance"]
    true = tset(f.truth()[0])
    cert = x.get("certified")
    hourly = x.get("hourly") or []
    t = x.get("targets") or {}
    cl = t.get("climbs")
    lead, climbed = t.get("lead_tree"), t.get("climbed")
    return dict(group="M" if f.der else "A", right=right, n=n, rb=rb, nb=nb, kept=n-mast, found=sum(x["found"]),
                cabs=len(x["found"]), cert=None if cert is None else sum(map(bool, cert)),
                extra=len(tset(tree)-true), exact=int(tset(tree) == true), minutes=x.get("seconds", 0)/60,
                wrong=x.get("wrong") or 0, stopped=stopped(x), tree=tset(tree),
                cny=float(x.get("cost") or 0.), kwh=float(x.get("kwh_delivered", x.get("kwh")) or 0.),
                homes=int(x.get("homes") or 0), ohours=sum(1 for e in hourly if e.get("order")),
                switches=sum(1 for e in hourly if e.get("asked")), asks=int(t.get("asks") or 0),
                questions=int(t.get("questions") or 0),
                climbs=None if cl is None else cl["n"], climb_passes=None if cl is None else cl["passes"],
                climb_limit=None if cl is None else cl["limit_hit"],
                end_moved=None if lead is None or climbed is None else int(tset(lead) != tset(climbed)),
                orders=[e.get("order") for e in hourly])


SUMK = ("right", "n", "rb", "nb", "kept", "found", "cabs", "extra", "exact", "cny", "kwh", "homes", "ohours",
        "switches", "asks", "questions")


def summary(ms):
    t = defaultdict(float)
    for m in ms.values():
        for k in SUMK:
            t[k] += m[k]
            t[m["group"]+k] += m[k]
    certs = [m["cert"] for m in ms.values() if m["cert"] is not None]
    t["cert"] = sum(certs) if certs else None
    t["wrong"] = sum(m["wrong"] for m in ms.values())
    t["stopped"] = sum(m["stopped"] for m in ms.values())
    mins = [m["minutes"] for m in ms.values()]
    t["mmean"], t["mmax"] = (sum(mins)/len(mins), max(mins)) if mins else (0, 0)
    t["cases"] = len(ms)
    return t


def sign_p(k, n):
    return sum(math.comb(n, j) for j in range(k, n+1))/2**n if n else 1.


def pct(a, b):
    return f"{100*a/b:.1f}" if b else "-"


def short(c):
    p = c.split("_")
    return f"{p[3]}_{p[4]} {p[6]}"


def paired(A_, R_):
    both = [c for c in R_ if c in A_]
    w = sum(A_[c]["kept"] > R_[c]["kept"] for c in both)
    l = sum(A_[c]["kept"] < R_[c]["kept"] for c in both)
    return w, l, len(both)-w-l, sum(A_[c]["kept"]-R_[c]["kept"] for c in both), both


def criteria(A_, R_, ncase):
    """R1's comparability criteria, A_ against R_ over the cases both have (rows' wrong certificates)."""
    w, l, e, net, both = paired(A_, R_)
    ta, tr = summary({c: A_[c] for c in both}), summary({c: R_[c] for c in both})
    n = sum(R_[c]["n"] for c in both)
    d = lambda k: 100*(ta[k[0]]/ta[k[1]]-tr[k[0]]/tr[k[1]]) if ta[k[1]] and tr[k[1]] else 0.
    out = [("MAST", net >= -0.005*n and l <= w+2, f"{net:+d} of {n}, better {w} / worse {l}"),
           ("right paths", d(("right", "n")) >= -1.0, f"{d(('right', 'n')):+.1f} pt"),
           ("behind cabinets", d(("rb", "nb")) >= -1.0, f"{d(('rb', 'nb')):+.1f} pt"),
           ("exact trees", ta["exact"] >= tr["exact"]-2, f"{int(ta['exact']-tr['exact']):+d}"),
           ("false lines", ta["extra"] <= tr["extra"]+3, f"{int(ta['extra']-tr['extra']):+d}"),
           ("cabinet lines", ta["found"] >= tr["found"]-1, f"{int(ta['found']-tr['found']):+d}"),
           ("certified", (ta["cert"] or 0) >= (tr["cert"] or 0)-1, f"{int((ta['cert'] or 0)-(tr['cert'] or 0)):+d}"),
           ("wrong cert. (rows)", ta["wrong"] <= tr["wrong"], f"{int(ta['wrong'])} against {int(tr['wrong'])}"),
           ("search-stopped", ta["stopped"] <= tr["stopped"]+2, f"{int(ta['stopped'])} against {int(tr['stopped'])}"),
           ("complete", len(A_) == len(R_) == ncase, f"{len(A_)} and {len(R_)} of {ncase}")]
    better = all(p for _, p, _ in out) and net > 0 and w > l
    return out, better


# ------------------------------------------------------------------ the rows
D0 = {**load_days(A.d0a, lambda c: not is_m(c)), **load_days(A.d0m, is_m)}
D1, D3 = load_days(A.d1), load_days(A.d3)
for lab, d, want in (("D1", D1, {"SWITCH_CLIMB": 0.0}), ("D3", D3, {"START_CLIMB": 0.0, "SWITCH_CLIMB": 0.0})):
    bad = [c for c, x in d.items() if {k: v for k, v in (x["overrides"] or {}).items() if k != "added"} != want]
    assert not bad, (lab, bad[:3])
starts = {c: json.dumps(x["start"].get("tree"), sort_keys=True) for c, x in D0.items()}
same_start = {lab: sum(json.dumps(x["start"].get("tree"), sort_keys=True) == starts.get(c) for c, x in d.items())
              for lab, d in (("D1", D1), ("D3", D3))}
MS = {lab: {c: m for c, x in d.items() if (m := measures(c, x))} for lab, d in (("D0", D0), ("D1", D1), ("D3", D3))}
ref = MS["D0"]

print(f"# S8, the intraday Climb ablation: seeds {', '.join(map(str, SEEDS))} ({NCASE} cases)\n")
print(f"- Rows: D0 {len(D0)} (A from K100, M from P0), D1 {len(D1)}, D3 {len(D3)}; the same 5 + 0 start as D0's: "
      f"D1 {same_start['D1']}, D3 {same_start['D3']}; overrides checked (D1: SWITCH_CLIMB=0; D3: both 0).")
ab = {lab: sorted(c for c, x in d.items() if c not in MS[lab]) for lab, d in (("D0", D0), ("D1", D1), ("D3", D3))}
if any(ab.values()):
    print(f"- Crossing (abandoned) trees: {ab}")

print("\n## The arms (MAST first)\n")
print("| arm | cases | MAST A / M / all % | net kept meters vs D0 | better / worse / equal | p (worse) | exact trees "
      "| right paths % | behind cabinets % | cabinet lines found / all | false lines | certified | wrong cert. (rows) "
      "| search-stopped days |")
print("| --- | ---: | --- | ---: | --- | ---: | ---: | ---: | ---: | --- | ---: | ---: | ---: | ---: |")
for lab, ms in MS.items():
    t = summary(ms)
    w, l, e, net, _ = paired(ms, ref)
    isr = lab == "D0"
    print(f"| {lab} | {t['cases']} | {pct(t['Akept'], t['An'])} / {pct(t['Mkept'], t['Mn'])} / "
          f"{pct(t['kept'], t['n'])} ({int(t['kept'])}/{int(t['n'])}) | {'-' if isr else f'{net:+d}'} | "
          f"{'-' if isr else f'{w} / {l} / {e}'} | {'-' if isr else f'{sign_p(l, w+l):.3g}'} | {int(t['exact'])} | "
          f"{pct(t['right'], t['n'])} | {pct(t['rb'], t['nb'])} | {int(t['found'])} / {int(t['cabs'])} | "
          f"{int(t['extra'])} | {'N/A' if t['cert'] is None else int(t['cert'])} | {int(t['wrong'])} | "
          f"{int(t['stopped'])} |")

print("\n## R1's criteria against D0 (pooled; the rows' wrong certificates: the full check runs after seeds 82-86)\n")
res = {lab: criteria(MS[lab], ref, NCASE) for lab in ("D1", "D3")}
res["D3 vs D1"] = criteria(MS["D3"], MS["D1"], NCASE)
cols = list(res)
names = [c for c, _, _ in res["D1"][0]]
print("| criterion | " + " | ".join(cols) + " |")
print("| --- |" + " --- |"*len(cols))
for cname in names:
    cells = []
    for col in cols:
        hit = [r for r in res[col][0] if r[0] == cname]
        cells.append("pass" if hit[0][1] else "**FAIL**")
        cells[-1] += f" ({hit[0][2]})"
    print(f"| {cname} | " + " | ".join(cells) + " |")
print("| comparable | " + " | ".join("yes" if all(p for _, p, _ in res[c][0]) else "**no**" for c in cols) + " |")
print("| better | " + " | ".join("yes" if res[c][1] else "no" for c in cols) + " |")

print("\n## Probing cost and runtime\n")
print("| arm | CNY a day: mean / total | order hours | kWh delivered | homes | minutes a day: mean / max |")
print("| --- | --- | ---: | ---: | ---: | --- |")
for lab, ms in MS.items():
    t = summary(ms)
    k = t["cases"] or 1
    print(f"| {lab} | {t['cny']/k:.0f} / {t['cny']:.0f} | {int(t['ohours'])} | {t['kwh']:.0f} | {int(t['homes'])} | "
          f"{t['mmean']:.1f} / {t['mmax']:.1f} |")

print("\n## What the Climb does in the hourly logs\n")
print("(Leader switches = hours whose questions were rebuilt for a new leader, `hourly.asked`; `targets.asks` and "
      "`targets.questions` as logged. Climbs: `targets.climbs` counts every call of `climb` in the day, the day "
      "end's End Climb included (the last one); D0's rows come from code before the counter, so its climbs are "
      "1 + its rebuilds by construction. End Climb moved: the day end's climbed leader differs from the hour-24 "
      "leader.)\n")
print("| arm | leader switches: total / days with any | asks | questions | questions per ask | intraday climbs "
      "(passes: distribution) | climbs at the 10-pass limit | End Climb moved (days) |")
print("| --- | --- | ---: | ---: | ---: | --- | ---: | ---: |")
for lab, ms in MS.items():
    sw = sum(m["switches"] for m in ms.values())
    anyd = sum(m["switches"] > 0 for m in ms.values())
    asks = sum(m["asks"] for m in ms.values())
    qs = sum(m["questions"] for m in ms.values())
    if all(m["climbs"] is not None for m in ms.values()):
        intr = [p for m in ms.values() for p in m["climb_passes"][:-1]]
        cl = f"{len(intr)} ({', '.join(f'{k}: {v}' for k, v in sorted(Counter(intr).items())) or '-'})"
        lim = str(sum(m["climb_limit"] for m in ms.values()))
    else:
        cl, lim = f"{len(ms)} + rebuilds (not logged)", "not logged"
    em = [m["end_moved"] for m in ms.values() if m["end_moved"] is not None]
    print(f"| {lab} | {sw} / {anyd} | {asks} | {qs} | {qs/asks if asks else 0:.1f} | {cl} | {lim} | "
          f"{sum(em)} of {len(em)} |")

print("\n## Reproduction: days where the arm cannot differ from D0\n")
for lab in ("D1", "D3"):
    rows_ = []
    for c, m in MS[lab].items():
        r = ref.get(c)
        if r is None:
            continue
        no_switch = m["switches"] == 0 and r["switches"] == 0
        if lab == "D1" and no_switch:      # D1 differs from D0 only after a switch
            same = m["tree"] == r["tree"] and m["orders"] == r["orders"] and abs(m["cny"]-r["cny"]) < 1e-6
            rows_.append((c, same))
    if lab == "D1":
        print(f"- D1 on the days without a leader switch in either arm (D1 = D0 by construction): {len(rows_)} days, "
              f"identical tree, orders and cost in {sum(s for _, s in rows_)}"
              + (f"; NOT identical: {', '.join(short(c) for c, s in rows_ if not s)}" if not all(s for _, s in rows_)
                 else ""))
print("- D3 can differ from the first hour on (its first questions are the start tree's), so it has no such check.")

print("\n## Case by case (MAST kept meters; cost CNY; minutes; switches)\n")
print("| case | n | D0 | D1 | D3 | D0 CNY / min / sw | D1 CNY / min / sw | D3 CNY / min / sw |")
print("| --- | ---: | ---: | ---: | ---: | --- | --- | --- |")
for c in sorted(ref, key=lambda c: (ref[c]["group"], c)):
    cells = []
    for lab in ("D0", "D1", "D3"):
        m = MS[lab].get(c)
        cells.append("-" if m is None else f"{m['kept']}")
    info = []
    for lab in ("D0", "D1", "D3"):
        m = MS[lab].get(c)
        info.append("-" if m is None else f"{m['cny']:.0f} / {m['minutes']:.0f} / {m['switches']}")
    flag = " *" if len({cells[0], cells[1], cells[2]}) > 1 else ""
    print(f"| {short(c)}{flag} | {ref[c]['n']} | " + " | ".join(cells) + " | " + " | ".join(info) + " |")
print("\n(* = the arms' trees keep different numbers of meters.)")

print("\n## Solver check (the day end's and the probing day's logged solves)\n")
print("| arm | step | kind | solves | proved | stopped | stopped gap in H: max | stopped with gap >= m |")
print("| --- | --- | --- | ---: | ---: | ---: | --- | ---: |")
for lab, d in (("D0", D0), ("D1", D1), ("D3", D3)):
    agg = defaultdict(list)
    for c, x in d.items():
        for e in log_of(x):
            agg[(e["step"], e["kind"])].append(e)
    for (step, kind), es in sorted(agg.items(), key=lambda kv: (kv[0][0] not in TOPO, kv[0])):
        st = Counter(e["status"] for e in es)
        gaps = sorted(e["gap"] for e in es if e["status"] == 9 and e.get("gap") is not None)
        if step in TOPO or st[9]:
            print(f"| {lab} | {step} | {kind} | {len(es)} | {st[2]} | {st[9]} | "
                  + (f"{gaps[-1]:.2f}" if gaps else "-") + f" | {sum(g >= M for g in gaps)} |")
diff = [c for c in ref if any(MS[l].get(c) and MS[l][c]["kept"] != ref[c]["kept"] for l in ("D1", "D3"))]
print("\nDays whose MAST differs from D0 and have a stopped search solve (D0 / D1 / D3): "
      + (", ".join(f"{short(c)} ({int(ref[c]['stopped'])} / {int(MS['D1'][c]['stopped']) if c in MS['D1'] else '-'} / "
                   f"{int(MS['D3'][c]['stopped']) if c in MS['D3'] else '-'})" for c in diff
                   if ref[c]["stopped"] or any(MS[l].get(c, {}).get("stopped") for l in ("D1", "D3"))) or "none"))
