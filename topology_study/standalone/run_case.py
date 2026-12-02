"""Run Algorithm 1 (and with --probe, the 7 + 1 ladder rung with Algorithm 2) on one case; print the measures and
write the row to results/.

    python run_case.py --layout A1 --draw 1 --seed 81 --variant S
    python run_case.py --layout M2p --draw 0 --seed 81 --variant S2 --probe
"""
import argparse
import json
import os
import time
from pathlib import Path

for key in ("OMP_NUM_THREADS", "MKL_NUM_THREADS", "OPENBLAS_NUM_THREADS"):
    os.environ.setdefault(key, "1")          # one thread per worker; Gurobi uses Threads=1 in every solve

HERE = Path(__file__).resolve().parent


def run(layout, seed, draw, variant="S", probe=False, stakes=True, k=1, eight=True, hidden=()):
    import alg1
    import alg2
    import cases
    f = cases.case(layout, seed, draw, hidden=hidden)
    t0 = time.perf_counter()
    row = dict(case=f.name, layout=layout, seed=seed, draw=draw, variant=variant)
    if eight:                                                       # 8 + 0: Algorithm 1 on the 8 passive days
        out = alg1.algorithm1(cases.readings(f, 8), variant)
        cert = [json.loads(L) for L, c in out["certified"].items() if c["decided"]]
        row["alg1"] = dict(out, accuracy=cases.accuracy(f, out["tree"], cert),
                           load_accuracy=cases.load_accuracy(f, out["load"]))
    if probe:                                                       # (8 - k) + k with Algorithm 2
        rung = alg2.ladder(f, k, variant, stakes)
        day = rung["days"][-1]
        row["ladder"] = dict(k=k, stakes=stakes, start=dict(tree=rung["start"]["tree"],
                                                          accuracy=cases.accuracy(f, rung["start"]["tree"])),
                             end=dict(tree=day["tree"], certified=day["certified"], cost=day["cost"],
                                      accuracy=cases.accuracy(f, day["tree"],
                                                              [L for L, c in zip(f.root_lines(), day["certified"])
                                                               if c]),
                                      load=day.get("load")),
                             settings=rung["settings"], seconds=rung["seconds"])
    row["seconds"] = round(time.perf_counter()-t0)
    return row


def show(row):
    if "alg1" in row:
        a = row["alg1"]["accuracy"]
        behind = "-" if a["behind"] is None else f"{100*a['behind']:.1f}%"
        print(f"{row['case']} [{row['variant']}] 8+0: right {100*a['right']:.1f}%, behind cabinets {behind}, "
              f"cabinet lines {a['found']}/{a['cabinets']} found, {a['certified']} certified, F1 {a['f1']:.3f}, "
              f"extra {a['extra']}; passes {len(row['alg1']['passes'])} ({row['alg1']['stop']})")
    if "ladder" in row:
        s, e = row["ladder"]["start"]["accuracy"], row["ladder"]["end"]["accuracy"]
        print(f"{row['case']} [{row['variant']}]  {8-row['ladder']['k']} passive days: right {100*s['right']:.1f}%; after the probing day: right "
              f"{100*e['right']:.1f}%, cabinet lines {e['found']}/{e['cabinets']} found, {e['certified']} certified, "
              f"{row['ladder']['end']['cost']:.0f} CNY")


def main():
    p = argparse.ArgumentParser(description=__doc__, formatter_class=argparse.RawDescriptionHelpFormatter)
    p.add_argument("--layout", required=True)
    p.add_argument("--seed", type=int, default=81)
    p.add_argument("--draw", type=int, default=0)
    p.add_argument("--variant", default="S", choices=("S", "S2", "SL"))
    p.add_argument("--probe", action="store_true", help="also the (8-k)+k ladder rung with Algorithm 2")
    p.add_argument("--k", type=int, default=1)
    p.add_argument("--no-stakes", action="store_true")
    p.add_argument("--only-ladder", action="store_true", help="with --probe: skip the 8 + 0 run")
    p.add_argument("--hidden", default="", help="an unmetered load: place,share,kind (e.g. cabinet,0.10,homes)")
    p.add_argument("--out", default=None)
    a = p.parse_args()
    hidden = () if not a.hidden else (lambda x: (x[0], float(x[1]), x[2]))(a.hidden.split(","))
    row = run(a.layout, a.seed, a.draw, a.variant, a.probe, not a.no_stakes, a.k, not (a.probe and a.only_ladder),
              hidden)
    out = Path(a.out) if a.out else HERE/"results"/f"{row['case']}_{a.variant}{'_probe' if a.probe else ''}.json"
    out.parent.mkdir(parents=True, exist_ok=True)
    out.write_text(json.dumps(row, default=str), encoding="utf-8")
    show(row)
    print("written", out)


if __name__ == "__main__":
    main()
