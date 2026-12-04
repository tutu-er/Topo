"""Run Algorithm 1 (and with --probe, a ladder rung with Algorithm 2: 5 + 1 by default) on one case; print the
measures and write the row to results/.

    python run_case.py --layout A1 --draw 1 --seed 81                      # Algorithm 1 on the 8 days
    python run_case.py --layout M2p --draw 0 --seed 81 --probe              # 5 + 1 against 6 + 0
    python run_case.py --layout M2p --draw 0 --seed 81 --probe --passive 7  # 7 + 1 against 8 + 0
"""
import argparse
import json
import os
import time
from pathlib import Path

for key in ("OMP_NUM_THREADS", "MKL_NUM_THREADS", "OPENBLAS_NUM_THREADS"):
    os.environ.setdefault(key, "1")          # one thread per worker; Gurobi uses Threads=1 in every solve

HERE = Path(__file__).resolve().parent
PASSIVE = 5     # the rung's passive days by default: 5 + 1 against 6 + 0 (the user, 2026-12-04: "use 5+1 as default,
                # but leave space for change"; --passive 7 gives 7 + 1 against 8 + 0, --passive 3 gives 3 + 1)


def run(layout, seed, draw, probe=False, k=1, plain=True, hidden=(), passive=PASSIVE):
    """Without probe: Algorithm 1 on the case's 8 days. With probe: the case's first passive + k days, Algorithm 1 on
    all of them ((passive + k) + 0, unless plain is False) and the rung passive + k (Algorithm 2), so both sides read
    the same days."""
    import alg1
    import alg2
    import cases
    from topo.runs.node_study import code_version
    days = passive+k if probe else 8
    f = cases.case(layout, seed, draw, hidden=hidden, days=days)
    t0 = time.perf_counter()
    row = dict(case=f.name, layout=layout, seed=seed, draw=draw, days=days, code=code_version())   # the commit (F3)
    if plain:                                                       # (passive + k) + 0, or 8 + 0: Algorithm 1 on all
        out = alg1.algorithm1(cases.readings(f, days))              # the case's days
        cert = [json.loads(L) for L, c in out["certified"].items() if c["decided"]]
        row["alg1"] = dict(out, accuracy=cases.accuracy(f, out["tree"], cert),
                           load_accuracy=cases.load_accuracy(f, out["load"]))
    if probe:                                                       # (8 - k) + k with Algorithm 2
        row["ladder"] = ladder_record(f, alg2.ladder(f, k), k)
    row["seconds"] = round(time.perf_counter()-t0)
    return row


def ladder_record(f, rung, k):
    """The rung's start (Algorithm 1 on 8 - k passive days) and end (after the probing days), each with its tree, the
    true cabinet lines it certified (in the order of f.root_lines()), wrong (large wrong lines it certified), the
    unmetered load's place when it is modelled (path, gap, decided, path_right) and the measures."""
    import cases

    def side(x, **more):
        cert = [L for L, c in zip(f.root_lines(), x["certified"]) if c]
        return dict(tree=x["tree"], certified=x["certified"], wrong=x["wrong"], load=x.get("load"),
                    accuracy=cases.accuracy(f, x["tree"], cert), **more)
    day = rung["days"][-1]
    return dict(k=k, passive=f.hours//24-k, start=side(rung["start"]),
                end=side(day, cost=day["cost"], hours=day["hours"], kept=day["kept"]),
                settings=rung["settings"], seconds=rung["seconds"])


def show(row):
    pct = lambda x: "-" if x is None else f"{100*x:.1f}%"
    if "alg1" in row:
        a = row["alg1"]["accuracy"]
        print(f"{row['case']} {row.get('days', 8)}+0: MAST accuracy {pct(a['mast'])}, right path {pct(a['right'])}, behind cabinets "
              f"{pct(a['behind'])}, cabinet lines {a['found']}/{a['cabinets']} found, {a['certified']} certified, "
              f"F1 {a['f1']:.3f}, extra {a['extra']}; passes {len(row['alg1']['passes'])} ({row['alg1']['stop']})")
    if "ladder" in row:
        L = row["ladder"]
        s, e = L["start"]["accuracy"], L["end"]["accuracy"]
        x = L.get("passive", 8-L["k"])
        print(f"{row['case']} {x} passive days: MAST accuracy {pct(s['mast'])}; after the probing day "
              f"({x}+{L['k']}): MAST accuracy {pct(e['mast'])}, right path {pct(e['right'])}, cabinet lines "
              f"{e['found']}/{e['cabinets']} found, {e['certified']} certified, {L['end']['wrong']} wrong, "
              f"{L['end']['cost']:.0f} CNY")
        if "alg1" in row:                                           # x + k against (x + k) + 0, the same Algorithm 1
            d = e["mast_kept"]-row["alg1"]["accuracy"]["mast_kept"]
            print(f"{row['case']} {x}+{L['k']} against {x+L['k']}+0: {'better' if d > 0 else 'worse' if d < 0 else 'equal'} "
                  f"({e['mast_kept']} against {row['alg1']['accuracy']['mast_kept']} of {e['n']} meters kept)")
        for name in ("start", "end"):
            if L[name]["load"] is not None and "path_right" in L[name]["load"]:
                print(f"{row['case']} the load's path at the {name}: {'right' if L[name]['load']['path_right'] else 'wrong'}"
                      f", {'decided' if L[name]['load'].get('decided') else 'open'}")


def main():
    p = argparse.ArgumentParser(description=__doc__, formatter_class=argparse.RawDescriptionHelpFormatter)
    p.add_argument("--layout", required=True)
    p.add_argument("--seed", type=int, default=81)
    p.add_argument("--draw", type=int, default=0)
    p.add_argument("--probe", action="store_true", help="the ladder rung x + k with Algorithm 2 (default 5 + 1), "
                   "against Algorithm 1 on the same x + k days")
    p.add_argument("--passive", type=int, default=PASSIVE, help="with --probe: x, the passive days (default 5)")
    p.add_argument("--k", type=int, default=1, help="with --probe: the probing days")
    p.add_argument("--only-ladder", action="store_true", help="with --probe: skip the (x + k) + 0 run")
    p.add_argument("--hidden", default="", help="an unmetered load: place,share,kind (e.g. cabinet,0.10,homes)")
    p.add_argument("--out", default=None)
    a = p.parse_args()
    hidden = () if not a.hidden else (lambda x: (x[0], float(x[1]), x[2]))(a.hidden.split(","))
    row = run(a.layout, a.seed, a.draw, a.probe, a.k, not (a.probe and a.only_ladder), hidden, a.passive)
    rung = f"_probe{a.passive}p{a.k}" if a.probe else ""
    out = Path(a.out) if a.out else HERE/"results"/f"{row['case']}{rung}.json"
    out.parent.mkdir(parents=True, exist_ok=True)
    out.write_text(json.dumps(row, default=str), encoding="utf-8")
    show(row)
    print("written", out)


if __name__ == "__main__":
    main()
