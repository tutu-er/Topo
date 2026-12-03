"""Does the hour's order depend on the shortlist of six? (the user, 2026-12-02: "why is the probing MIQP strict on the
shortlist; can the solver find a good order with all flexible customers; does six have any reason?") On rebuilt hours
of seed-81 days (the first 7 days' model and the true tree's one-edit questions, as order_miqp_bench.py builds them,
current settings, no devices), per hour:
  - shortlist_exact with K = 6, 8, 10 (exact over the K customers whose best single offer is worth most): J, seconds;
  - order_miqp over the whole menu: 20 s from the K = 6 order (the method), 120 s from the best shortlist order, and
    60 s cold (no start): J, bound, status.
Run from topology_study:
    python -B experiments/node_miqp/diagnostics/order_k_check.py WORKERS [KS] [SKIP] >> experiments/node_miqp/diagnostics/order_k_check_s81.jsonl
KS is the shortlist sizes (default 6,8,10), SKIP the cases already done (e.g. A1_1).
K = 10 was dropped after the first case (2026-12-02): the enumeration has no time limit, it took 31-38 min per hour on
A1_1 and more than 9 h per hour on the larger cases. The whole-menu MIQP (120 s from the best shortlist, with Gurobi's
bound) answers the question instead. The remaining cases ran with KS = 6,8 and SKIP = A1_1.
"""
from concurrent.futures import ProcessPoolExecutor
import json
import sys
import time
from types import SimpleNamespace

from ptid.method import probe
from ptid.method.sets import canonical
from ptid.runs import main_cases as mc, node_probe, probe_cert as P
from ptid.runs.node_study import M, Simulator, model_of, score
from ptid.runs.probe_order_exact import menu, order_miqp, shortlist_exact

HOURS = (3, 13, 21)
CASES = (("A1", 1), ("A2s2", 0), ("A2p", 1), ("M1", 0), ("M2s", 0), ("M2p", 1))


def job(args):
    layout, draw, ks = args
    mc.probe_settings((12, 2000, 30000, 20000), ())
    f = mc.make_main(layout, 81, draw, "dev")
    data = Simulator(f).hours(0, f.hours-24)
    model, _ = model_of(data)
    up, down = node_probe.participants(f)
    trees, meters = P.questions(model, canonical(f.truth()[0]), 10., up=up)
    H = {k: score(model, T) for k, T in trees.items()}
    cap = P.order_cap(data, f)
    lead = min(H, key=H.get)
    delta = {k: M-(H[k]-H[lead]) for k in H if k != lead and H[k]-H[lead] < M}
    rows = []
    for h in HOURS if delta else ():
        fc = dict(probe.forecast(data, data["P"], data["Q"], f.hours-24+h), tan=P.ORDER_TAN)
        pred = {k: probe.prediction(model, trees[k], fc) for k in [lead, *delta]}
        case = SimpleNamespace(model=model, lead=pred[lead], rivals={k: pred[k] for k in delta}, forecast=fc,
                               up=up, down=down, max_total=cap, weight={},
                               now={k: dict(high=M-d, kind="inside") for k, d in delta.items()})
        row = dict(case=f"{layout}_{draw}", hour=h, questions=len(delta), customers=len(menu(case, 2000.)))
        best_u, best_j = None, -1e300
        for K in ks:
            s0 = time.time()
            j, u, _ = shortlist_exact(case, 2000., K=K)
            row[f"short{K}"], row[f"short{K}_s"] = round(float(j), 3), round(time.time()-s0, 2)
            row[f"short{K}_buys"] = int((u != 0).sum())
            if K == 6:
                u6 = u
            if j > best_j:
                best_j, best_u = j, u
        for name, secs, start in (("miqp20_from6", 20., u6), ("miqp120_from_best", 120., best_u), ("miqp60_cold", 60., None)):
            s0 = time.time()
            J, u, c, UB, status = order_miqp(case, 2000., seconds=secs, start=start, gap=P.ORDER_GAP)
            row[name] = dict(J=round(float(J), 3), bound=round(float(UB), 3), status=status, s=round(time.time()-s0, 1),
                             buys=int((u != 0).sum()))
        rows.append(row)
    return rows


if __name__ == "__main__":
    ks = tuple(int(k) for k in sys.argv[2].split(",")) if len(sys.argv) > 2 else (6, 8, 10)
    skip = set(sys.argv[3].split(",")) if len(sys.argv) > 3 else set()
    todo = [(layout, draw, ks) for layout, draw in CASES if f"{layout}_{draw}" not in skip]
    with ProcessPoolExecutor(int(sys.argv[1]) if len(sys.argv) > 1 else 2) as pool:
        for rows in pool.map(job, todo):
            for r in rows:
                print(json.dumps(r), flush=True)
