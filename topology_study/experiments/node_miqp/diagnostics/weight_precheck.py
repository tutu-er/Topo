"""One-hour precheck of the probing day's question weights (the user, 2026-12-03: "precheck instead of an overall run").
For a day's start tree, the first hour exactly as probe_cert.probe_day builds it (ask: climb and the one-edit questions;
passive rates; needs by the answered rule; predictions), and the hour's order (probe_cert.order: shortlist of 6, then the
order MIQP) chosen twice:
  - today's weights: w_R = s_R / n, with s_R = probe_cert.stakes (meters whose set of lines differs between the leader
    and the rival);
  - the proposed weights: w_R = V_R / delta_R with V_R = (meters moved by R) (1 - pi_R), pi_R the chance that a week of passive data
    alone settles R (its evidence about N(E, 2E), E = its passive rate x 168 h), delta_R = need_R - gap_R; rescaled
    to today's total.
  - cabinet first: meters moved / n, questions below cabinet scale at 1/100; cabinet only: those at 0.
Reported: each question's s_R, delta_R, pi_R and both weights; the expected evidence of each order by kind of question
(cabinet scale: the rival changes a line of 10 or more meters) and its cost.
Run from topology_study:
    python -B experiments/node_miqp/diagnostics/weight_precheck.py
"""
from concurrent.futures import ProcessPoolExecutor
from dataclasses import replace
import json
import math

import numpy as np

from ptid.method import probe
from ptid.method.sets import canonical
from ptid.runs import main_cases as mc, node_probe, node_probe2, probe_cert as P
from ptid.runs.node_study import M, Simulator, model_of, score

CASES = ("main_edp_dev_A2p_1_n74_s83", "main_edp_dev_M2p_0_n74_s83", "main_edp_dev_M2p_1_n74_s81",
         "main_edp_dev_A2p_0_n74_s83")
WEEK = 168


def big(T):
    return {C for C in canonical(T) if len([i for i in C if i < 74]) >= 10}


def moved(a, b, n):
    """Meters whose membership changes between trees a and b: a changed line paired with its rival line by overlap
    counts the meters in one but not the other (a one-meter move: 1; a child flip: the child's meters); a line in only
    one tree counts all its meters (added or removed). probe_cert.stakes counts every meter whose set of lines differs,
    so a meter moved across a 53-meter line gives 53."""
    A = [set(i for i in C if i < n) for C in set(canonical(a))-set(canonical(b))]
    B = [set(i for i in C if i < n) for C in set(canonical(b))-set(canonical(a))]
    out = set()
    for L in A:
        M2 = max(B, key=lambda K: len(L & K), default=None)
        if M2 is not None and L & M2:
            out |= L ^ M2
            B.remove(M2)
        else:
            out |= L
    for K in B:
        out |= K
    return len(out)


def job(name):
    r = next(json.loads(x) for x in open("experiments/node_miqp/trap_ladder9.jsonl") if json.loads(x)["feeder"] == name)
    _, _, _, layout, draw, _, seed = name.split("_")
    f = replace(mc.make_main(layout, int(seed[1:]), int(draw), "dev"), hours=216)
    mc.probe_settings((12, 2000, 30000, 20000), (), "X240")
    start = canonical(tuple(C) for C in r["splits"]["1"]["start"]["tree"])
    first = f.hours-24
    data = Simulator(f).hours(0, first)
    model, load = model_of(data)
    tree = node_probe2.on_leaves(start, model)
    up, down = node_probe.participants(f)
    trees, meters, rate = P.ask(model, tree, data, first, 24, P.SECONDS, up=up)
    H = {k: score(model, T) for k, T in trees.items()}
    lead = "T"
    need = {k: P.margin(rate[k], 24) for k in trees if k != lead}
    delta = {k: need[k]-(H[k]-H[lead]) for k in need if H[k]-H[lead] < need[k]}
    fc = dict(probe.forecast(data, *P.leaf_flows(data, model), first), tan=P.ORDER_TAN)
    pred = {k: probe.prediction(model, trees[k], fc) for k in [lead, *delta]}
    s = {k: P.stakes(trees[lead], trees[k], model.n) for k in delta}
    mv = {k: moved(trees[lead], trees[k], model.n) for k in delta}
    pi = {}
    for k in delta:
        E = rate[k]*WEEK
        pi[k] = 0. if E <= 0 else 1-.5*(1+math.erf((delta[k]-E)/math.sqrt(4*E)))
    w_now = {k: s[k]/model.n for k in delta}
    raw = {k: mv[k]*(1-pi[k])/max(delta[k], 1e-3) for k in delta}
    scale = sum(w_now.values())/max(sum(raw.values()), 1e-12)
    w_new = {k: v*scale for k, v in raw.items()}
    kind0 = {k: "cabinet scale" if big(trees[k]) != big(trees[lead]) else "small" for k in delta}
    w_first = {k: mv[k]/model.n*(1. if kind0[k] == "cabinet scale" else .01) for k in delta}   # cabinet first
    w_only = {k: mv[k]/model.n if kind0[k] == "cabinet scale" else 0. for k in delta}           # cabinet only
    cap = P.order_cap(data, f)
    cap_hour, cap_day = node_probe2.CAPS[node_probe2.ARM]
    seps = {k: probe.separation(pred[lead], pred[k], model.sigma2) for k in delta}
    kind = {k: "cabinet scale" if big(trees[k]) != big(trees[lead]) else "small" for k in delta}
    out = dict(case=name.replace("main_edp_dev_", ""), questions=len(delta),
               table=[(k, s[k], mv[k], round(delta[k], 2), round(pi[k], 2), round(w_now[k], 3), round(w_new[k], 3), kind[k])
                      for k in sorted(delta, key=lambda k: -w_new[k])])
    rules = {}
    for rule in ("stakes", "accuracy"):                   # probe_cert.WEIGHTS, as the day computes them
        P.WEIGHTS = rule
        rules[rule] = P.question_weights(trees, lead, H, delta, model.n, rate)
    p_wrong = {k: 1./(1.+math.exp(min(50., H[k]-H[lead]))) for k in delta}
    a_r = {k: P.moved(trees[lead], trees[k], model.n, P.ROOT) for k in delta}
    pi_week = {k: P.passive_settles(rate[k], delta[k]) for k in delta}
    out["accuracy_table"] = [(k, a_r[k], round(p_wrong[k], 2), round(pi_week[k], 2), round(delta[k], 2), round(rules["stakes"][k], 3),
                              round(rules["accuracy"][k], 3), kind[k]) for k in sorted(delta, key=lambda k: -rules["accuracy"][k])]
    for label, w in (("today", w_now), ("proposed", w_new), ("cabinet first", w_first), ("cabinet only", w_only),
                     ("accuracy (the day's new rule)", rules["accuracy"])):
        u, info = P.order(model, pred, lead, delta, fc, up, down, cap, min(cap_hour, cap_day), w)
        e = P.evidence(seps, np.zeros(model.n) if u is None else u)
        by = {}
        for k in delta:
            by[kind[k]] = by.get(kind[k], 0.)+e[k]
        out[label] = dict(cost=0. if u is None else P.cost_of(u), customers=0 if u is None else int(np.count_nonzero(u)),
                          evidence={k: round(v, 2) for k, v in by.items()},
                          top=sorted(((round(e[k], 2), k) for k in delta), reverse=True)[:4])
    return out


if __name__ == "__main__":
    with ProcessPoolExecutor(4) as pool:
        for o in pool.map(job, CASES):
            print(f"\n== {o['case']}: {o['questions']} open questions in hour 0")
            print("  question | s_R (stakes) | meters moved | delta_R | pi_R | weight today | weight proposed | kind")
            for row in o["table"][:12]:
                print("  " + " | ".join(map(str, row)))
            if len(o["table"]) > 12:
                print(f"  ... {len(o['table'])-12} more")
            print("  accuracy rule: question | meters corrected a_R (cabinet scale x ROOT) | p_R leader wrong | pi_R passive week | delta_R | stakes weight | accuracy weight | kind")
            for row in o["accuracy_table"][:8]:
                print("    " + " | ".join(map(str, row)))
            for label in ("today", "proposed", "cabinet first", "cabinet only", "accuracy (the day's new rule)"):
                x = o[label]
                print(f"  order with {label}'s weights: {x['customers']} customers, {x['cost']:.0f} CNY; expected evidence "
                      f"by kind {x['evidence']}; most to {x['top']}")
