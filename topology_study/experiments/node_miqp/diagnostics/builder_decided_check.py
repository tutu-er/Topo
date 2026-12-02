"""Builders with the same cleanup as the proposed method (the user, 2026-12-02: "add builder + decided rows"). The
nine builders return fully binary trees, so nearly every meter sits under invented junctions and its path is wrong even
when its grouping is close; right path would then be unfair to them. Here each builder tree gets Algorithm 1's last
step, the decided tree (node_probe2.decided: drop, one at a time, the line whose removal raises H least while that rise
is below m), on the same 8 passive days and without the truth. Rows: each builder after the step, and the builder
chosen by the lowest H after the step ("best builder + decided"). Measures as pool_best_check (F1, right path, behind
cabinet lines, cabinet lines found, extra lines, H - H(true)). Run from topology_study:
    python -B experiments/node_miqp/diagnostics/builder_decided_check.py OUT WORKERS ROWS [ROWS ...] [--only=NAME,...]
"""
from concurrent.futures import ProcessPoolExecutor, as_completed
import sys
import time
from pathlib import Path

from ptid.method.sets import canonical
from ptid.runs import main_cases as mc
from ptid.runs.node_probe2 import decided
from ptid.runs.node_study import Simulator, model_of, read_rows, score, write_row

sys.path.insert(0, str(Path(__file__).parent))
from pool_best_check import measures  # noqa: E402


def job(row):
    t0 = time.perf_counter()
    f = mc.case_of(row["feeder"])
    data = Simulator(f).history()
    model, load = model_of(data)
    assert not load, f.name
    h_true = score(model, f.truth()[0])
    out = dict(feeder=f.name, builders={}, dropped={})
    H = {}
    for name, T in row["builder_trees"].items():
        T, dropped = decided(model, canonical([tuple(C) for C in T]))
        out["builders"][name] = measures(f, model, T, h_true)
        out["dropped"][name] = len(dropped)
        H[name] = out["builders"][name]["dH"]
    out["best"] = min(H, key=H.get)
    out["seconds"] = round(time.perf_counter()-t0)
    return out


if __name__ == "__main__":
    args = [a for a in sys.argv[1:] if not a.startswith("--only")]
    only = next((a.split("=", 1)[1].split(",") for a in sys.argv[1:] if a.startswith("--only=")), None)
    out, workers = Path(args[0]), int(args[1])
    done = {r["feeder"] for r in read_rows(out)}
    rows = [r for p in args[2:] for r in read_rows(p) if r["feeder"]["name"] not in done
            and (only is None or any(x in r["feeder"]["name"] for x in only))]
    print(f"{len(rows)} rows -> {out}", flush=True)
    with ProcessPoolExecutor(workers) as pool:
        for j in as_completed([pool.submit(job, r) for r in rows]):
            r = j.result()
            write_row(out, r)
            b = r["builders"][r["best"]]
            print(f"{r['feeder'].replace('main_edp_dev_', '')}: {r['seconds']} s; best {r['best']}: right "
                  f"{100*b['right']:.0f}% behind {100*b['behind']:.0f}% cab {b['cabinets']}/{b['of']} F1 {b['f1']:.2f}; "
                  + ", ".join(f"{k} {100*v['right']:.0f}%/{v['f1']:.2f}" for k, v in r["builders"].items()), flush=True)
