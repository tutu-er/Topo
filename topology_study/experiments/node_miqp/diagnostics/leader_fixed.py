"""The previous leader's root swap on FIXED day data (the user, 2026-12-15): for each of VAS's 48 day ends (O4,
seeds 81-83, 5 + 1), rebuild VAS's own full-day data from its logged hourly orders (probed_baselines.probed_data, as
wrong_cert_check rebuilds a rung), check the rebuild against the logged H of the new tree and of the refined leader,
then apply three day-end rules to the same data, the same previous leader (into the day end) and the same new tree:
  VAL    the leader refined by the polish at m alone (no root swap);
  VAS    as logged: the leader's root swap (kept when H falls at all), then the polish at m;
  VAS-M  the root swap's change kept only when H falls by at least m from the original leader, else VAL's.
Each then keeps the refined leader unless the new tree beats it by m (node_probe2.KEEP_MARGIN). No node MIQP is run:
VAS's swapped leader is the logged one. Read only. Run from topology_study:
    python -B experiments/node_miqp/diagnostics/leader_fixed.py OUT.json ROWS [ROWS ...]
(ROWS: O4's day rows, phaseO/o_x5_VAS_s81.jsonl and phaseO/o_x5_VAS_s8283.jsonl; written to OUT.json, read by
leader_report.py; the report phaseP/LEADER_SWAP_CHECK.md, 2026-12-15)"""
import json
import sys
import time
from pathlib import Path


sys.path.insert(0, str(Path(__file__).resolve().parent))
from day_replay import settings_of                  # noqa: E402
from probed_baselines import case, probed_data      # noqa: E402
from ptid.method.sets import canonical              # noqa: E402
from ptid.runs import main_cases as mc, node_probe2  # noqa: E402
from ptid.runs.node_study import model_of           # noqa: E402


T = lambda X: [tuple(int(i) for i in C) for C in X]


def meters(tree, n):
    return sorted(canonical(g for g in (tuple(i for i in C if i < n) for C in tree) if g))


out = {}
for path in sys.argv[2:]:
    for line in open(path, encoding="utf-8"):
        row = json.loads(line)
        t0 = time.perf_counter()
        settings_of(row)                                     # VAS's probing settings: m, the leader's polish at m
        S = row["splits"]["1"]
        d = S["days"][0]
        pv, nw = d["end_trace"]["prev"], d["end_trace"]["new"]
        f = case(row["feeder"], S["hours"]//24, mc.pf_of(S))
        data = probed_data(f, S)
        best = None
        for load in (False, True):                           # the model refit used (its gate's load is not logged)
            model, _ = model_of(data, load=load)
            if max(max(C) for C in T(nw["final"])) >= model.n:
                continue
            err = abs(float(node_probe2.score(model, T(nw["final"])))-nw["H"])
            if best is None or err < best[0]:
                best = (err, load, model)
        err_new, load, model = best
        H = lambda X: float(node_probe2.score(model, T(X)))
        L0 = node_probe2.on_leaves(T(pv["before"]), model)
        h0, hs, hn = H(L0), H(pv["final"]), H(nw["final"])
        changed = bool(pv["root_swap"].get("changed"))
        m = node_probe2.KEEP_MARGIN
        rec = dict(load=load, err_new=round(err_new, 4), err_prev=round(abs(hs-pv["H"]), 4), m=m,
                   prev_polish=node_probe2.PREV_POLISH, h_orig=round(h0, 3), h_vas=round(hs, 3), h_new=round(hn, 3),
                   changed=changed, kept_vas=pv["kept"], n=f.n)
        if changed:
            swapped = T(pv["after_finish"])                  # after the swap and the polish (0 moves when logged 0)
            rec.update(h_swapped=round(H(swapped), 3), fall=round(h0-H(swapped), 3), polish_vas=pv["polish"],
                       swapped_is_new=set(map(tuple, canonical(swapped))) == set(map(tuple, canonical(T(nw["final"])))))
            val, moves = node_probe2.polish(model, canonical(L0), model.n, node_probe2.PREV_POLISH)
            hv = H(val)
            rec.update(h_val=round(hv, 3), polish_val=len(moves), keep_val=hv <= hn+m)
            fin_val = meters(val if hv <= hn+m else T(nw["final"]), f.n)
        else:
            fin_val = meters(T(pv["final"]) if pv["kept"] else T(nw["final"]), f.n)    # VAL = VAS: no swap made
        fin_vas = meters(T(pv["final"]) if pv["kept"] else T(nw["final"]), f.n)
        rec.update(logged_final_ok=fin_vas == meters(T(d["tree"]), f.n), final_vas=fin_vas, final_val=fin_val,
                   final_vasm=fin_vas if (not changed or rec["fall"] >= m) else fin_val,
                   seconds=round(time.perf_counter()-t0, 1))
        out[row["feeder"]] = rec
        print(row["feeder"], {k: v for k, v in rec.items() if not k.startswith("final")}, flush=True)
json.dump(out, open(sys.argv[1], "w"), indent=0)


def meas(name, tree):
    from dataclasses import replace
    f = case(name)
    T_ = [tuple(C) for C in tree]
    behind = sorted({i for rl in f.root_lines() for i in rl})
    right, n = mc.right_paths(T_, f)
    rb, nb = mc.right_paths(T_, f, behind)
    true = {tuple(C) for C in f.truth()[0]}
    got = {tuple(C) for C in T_}
    return dict(n=n, kept=n-mc.mast_metrics(T_, f)["mast_distance"], right=right, rb=rb, nb=nb,
                cabs=sum(tuple(rl) in got for rl in f.root_lines()), ncab=len(f.root_lines()),
                false=len(got-true), exact=int(got == true))


for c, rec in out.items():
    rec["meas"] = {r: meas(c, rec[k]) for r, k in (("VAL", "final_val"), ("VAS", "final_vas"),
                                                   ("VAS-M", "final_vasm"))}
json.dump(out, open(sys.argv[1], "w"), indent=0)
print("written", sys.argv[1], len(out))
