"""One-hour precheck of the probing day's question weights (the user, 2026-12-03: "precheck instead of an overall run").
For a day's start tree (the trap test's 8-passive-day starts), the first hour exactly as probe_cert.probe_day builds it
(ask: climb and the one-edit questions; passive rates; needs by the answered rule; predictions), and the hour's order
(probe_cert.order: shortlist of 6, then the order MIQP) under four weight rules (probe_cert.WEIGHTS, A_R):
  - stakes: s_R / n, s_R = meters whose set of lines differs (probe_cert.stakes; the rule until 2026-12-03);
  - accuracy: w_R = a_R 2 p_R (1 - pi_R) / n * m / delta_R with a_R = probe_cert.moved (each changed line paired with the
    line it overlaps most, a meter of cabinet scale counting ROOT = 2); the current default;
  - accuracy, exact count: the same with a_R = probe_cert.corrected (the MAST distance, times ROOT at cabinet scale);
  - exact count, no ROOT: the MAST distance alone (ROOT = 1), no preference set by hand;
  - context: probe_cert.context_weights (the MAST distance, no ROOT, times the chance sigma_R that the lines above the
    question's edit are right).
Reported per case: the lines the day suspects (P_L, probe_cert.line_suspicion) and whether they are wrong in the truth;
each rule's share on questions whose rival is closer to the truth than the leader (MAST distance to the truth) of the
weight w_R (per unit of evidence) and of the value w_R delta_R (what settling R is worth; the order can collect no more,
since kappa counts evidence only up to delta_R, so a nearly answered question has a large w_R but little value), and
the share of the weight on cabinet-scale questions (the rival changes a line of 10 or more meters; a label for reading, not used by
the context rule); each order's homes, cost and expected evidence on the questions toward the truth.
Run from topology_study:
    python -B experiments/node_miqp/diagnostics/weight_precheck.py
Runs at commit 71769df or earlier: it reads probe_cert.WEIGHTS, A_R, ROOT, line_suspicion, CABINET_SCALE, the first
freeze's question_weights, margin and ask's passive rates, removed from the probing day at OF (2026-12-19).
"""
from concurrent.futures import ProcessPoolExecutor
from dataclasses import replace
import json
import math

import numpy as np

from ptid.method import mast, probe
from ptid.method.sets import canonical
from ptid.runs import main_cases as mc, node_probe, node_probe2, probe_cert as P
from ptid.runs.node_study import Simulator, model_of, score

CASES = ("main_edp_dev_A2p_1_n74_s83", "main_edp_dev_M2p_0_n74_s83", "main_edp_dev_M2p_1_n74_s81",
         "main_edp_dev_A2p_0_n74_s83")
RULES = (("stakes", "stakes", "overlap", 2.), ("accuracy", "accuracy", "overlap", 2.),
         ("accuracy, exact count", "accuracy", "mast", 2.), ("exact count, no ROOT", "accuracy", "mast", 1.),
         ("context", "context", "mast", 1.))


def job(name):
    r = next(json.loads(x) for x in open("experiments/node_miqp/trap_ladder9.jsonl") if json.loads(x)["feeder"] == name)
    _, _, _, layout, draw, _, seed = name.split("_")
    f = replace(mc.make_main(layout, int(seed[1:]), int(draw), "dev"), hours=216)
    mc.probe_settings((12, 2000, 30000, 20000), (), "X240")
    start = canonical(tuple(C) for C in r["splits"]["1"]["start"]["tree"])
    first = f.hours-24
    data = Simulator(f).hours(0, first)
    model, _ = model_of(data)
    n, true = model.n, f.truth()[0]
    up, down = node_probe.participants(f)
    trees, _, rate = P.ask(model, node_probe2.on_leaves(start, model), data, first, 24, P.SECONDS, up=up)
    lead = "T"
    H = {k: score(model, T) for k, T in trees.items()}
    need = {k: P.margin(rate[k], 24) for k in trees if k != lead}
    delta = {k: need[k]-(H[k]-H[lead]) for k in need if H[k]-H[lead] < need[k]}
    fc = dict(probe.forecast(data, *P.leaf_flows(data, model), first), tan=P.ORDER_TAN)
    pred = {k: probe.prediction(model, trees[k], fc) for k in [lead, *delta]}
    seps = {k: probe.separation(pred[lead], pred[k], model.sigma2) for k in delta}
    big = lambda k: any(len([i for i in C if i < n]) >= P.CABINET_SCALE for C in set(trees[lead]) ^ set(trees[k]))
    d0 = mast.agreement(trees[lead], true, n)[0]
    toward = {k for k in delta if mast.agreement(trees[k], true, n)[0] < d0}
    true_set = set(canonical(true))
    suspect = P.line_suspicion(trees, lead, H)
    lines = sorted(((round(v, 2), len([i for i in L if i < n]), L in true_set) for L, v in suspect.items() if v > .05),
                   reverse=True)[:6]
    cap = P.order_cap(data, f)
    cap_hour, cap_day = node_probe2.CAPS[node_probe2.ARM]
    out = dict(case=name.replace("main_edp_dev_", ""), questions=len(delta), toward=sorted(toward), d0=d0,
               right=mc.right_paths(trees[lead], f)[0], lines=lines, rules={},
               cabinet=sum(big(k) for k in delta))
    for label, weights, a_r, root in RULES:
        P.WEIGHTS, P.A_R, P.ROOT = weights, a_r, root
        w = P.question_weights(trees, lead, H, delta, n, rate)
        total = sum(w.values()) or 1.
        u, _ = P.order(model, pred, lead, delta, fc, up, down, cap, min(cap_hour, cap_day), w)
        e = P.evidence(seps, np.zeros(n) if u is None else u)
        e0 = P.evidence(seps, np.zeros(n))
        out["rules"][label] = dict(
            toward=sum(w[k] for k in toward)/total, value=sum(w[k]*delta[k] for k in toward)/max(sum(w[k]*delta[k] for k in w), 1e-12),
            cabinet=sum(w[k] for k in delta if big(k))/total,
            top=[(k, round(w[k]/total, 2)) for k in sorted(w, key=lambda k: -w[k])[:3]],
            homes=[] if u is None else sorted(int(i) for i in np.flatnonzero(u)), cost=0. if u is None else P.cost_of(u),
            ev_toward=sum(e[k]-e0[k] for k in toward), ev_all=sum(e[k]-e0[k] for k in delta))
    return out


if __name__ == "__main__":
    with ProcessPoolExecutor(4) as pool:
        for o in pool.map(job, CASES):
            print(f"\n== {o['case']}: leader {o['right']}/74 right paths, MAST distance {o['d0']} to the truth; "
                  f"{o['questions']} open questions, {o['cabinet']} of cabinet scale; toward the truth: {o['toward']}")
            print(f"   suspect lines (P_L, meters, right in the truth): {o['lines']}")
            print("| rule | weight toward the truth | value toward the truth | weight at cabinet scale | top questions (share) | order homes | CNY | "
                  "evidence bought toward the truth / all |")
            print("| --- | ---: | ---: | ---: | --- | --- | ---: | ---: |")
            for label, x in o["rules"].items():
                print(f"| {label} | {100*x['toward']:.0f}% | {100*x['value']:.0f}% | {100*x['cabinet']:.0f}% | {x['top']} | {x['homes']} | "
                      f"{x['cost']:.0f} | {x['ev_toward']:.2f} / {x['ev_all']:.2f} |")
