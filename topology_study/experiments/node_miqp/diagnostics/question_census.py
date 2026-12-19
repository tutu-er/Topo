"""What the probing day asks in its first hour (the user, 2026-12-03: "why are there only 11 questions? give the structure
of the rough topology and the rules of generating questions"), on the trap test's 8-passive-day starts:
  1. the leader (after step 1's climb) against the truth: its lines as a tree, each line's meters and whether it is true;
  2. the census of probe_cert.questions on the leader, by kind, through each filter:
       generated   every candidate the rules make (named as the day names them),
       new tree    a tree not made earlier by another rule (the day keeps the first name),
       within      H(rival) - H(leader) < m + Z_DAY^2 / 2 = 5.94 (questions' `within`, as climb calls it),
       open        not answered: H(rival) - H(leader) < margin(passive rate, 24 h) (`ask`);
     the open set is checked against probe_cert.ask's own;
  3. every open question's terms (gap g_R, p_R, pi_R, delta_R, a_R by the overlap count and by MAST, toward the truth)
     and, under four weight rules, the share of the value w_R delta_R on the questions toward the truth and the hour's
     order (probe_cert.order): accuracy today (overlap, ROOT 2), exact count with no ROOT, no a_R (A_R = "one"), stakes.
Run from topology_study:
    python -B experiments/node_miqp/diagnostics/question_census.py
Runs at commit 71769df or earlier: it reads probe_cert.moved, WEIGHTS, A_R, ROOT, the first freeze's
question_weights, passive_rate, margin, Z_DAY and ask's passive rates, removed from the probing day at OF (2026-12-19).
"""
from collections import Counter
from concurrent.futures import ProcessPoolExecutor
from dataclasses import replace
import json
import math

import numpy as np

from ptid.method import mast, probe
from ptid.method.sets import canonical
from ptid.runs import main_cases as mc, node_probe, node_probe2, probe_cert as P
from ptid.runs.node_study import M, Simulator, model_of, score

CASES = ("main_edp_dev_M2p_0_n74_s83", "main_edp_dev_A2p_1_n74_s83", "main_edp_dev_M2p_1_n74_s81",
         "main_edp_dev_A2p_0_n74_s83")
RULES = (("accuracy today", "accuracy", "overlap", 2.), ("exact count, no ROOT", "accuracy", "mast", 1.),
         ("no a_R", "accuracy", "one", 1.), ("stakes", "stakes", "overlap", 2.))


def kind_of(name):
    if name.startswith("load"):
        return "load place"
    if name.startswith("add"):
        return "add a lateral"
    if name.startswith("new at"):
        return "new line (node MIQP)"
    return {"meter": "meter across L", "none": "L removed", "flip": "L one child more/less",
            "other": "L's best other union", "load": "load across L"}[name.split()[1]]


def drawing(tree, true, n, leaves):
    """The tree as indented lines: each line's size, its meters (listed when fewer than 10), true or not; the meters
    hanging directly on each node."""
    tree, tset = canonical(tree), set(canonical(true))
    out = []

    def show(node, depth):
        inner = [C for C in tree if set(C) < set(node) and not any(set(C) < set(D) < set(node) for D in tree)]
        loose = sorted(set(node)-{i for C in inner for i in C})
        for C in sorted(inner, key=len, reverse=True):
            m = sorted(i for i in C if i < n)
            out.append("  "*depth+f"- L{tree.index(C)}: {len(m)} meters{' + load' if n in C else ''} "
                       f"{m if len(m) < 10 else '[' + str(m[0]) + ' ... ' + str(m[-1]) + ']'} {'true' if C in tset else 'NOT TRUE'}")
            show(C, depth+1)
        if loose:
            out.append("  "*depth+f"  ({len(loose)} on this node directly: {['load' if i == n else i for i in loose]})")

    show(tuple(range(leaves)), 0)
    return out


def job(name):
    r = next(json.loads(x) for x in open("experiments/node_miqp/trap_ladder9.jsonl") if json.loads(x)["feeder"] == name)
    _, _, _, layout, draw, _, seed = name.split("_")
    f = replace(mc.make_main(layout, int(seed[1:]), int(draw), "dev"), hours=216)
    mc.probe_settings((12, 2000, 30000, 20000), (), "X240")
    start = canonical(tuple(C) for C in r["splits"]["1"]["start"]["tree"])
    first = f.hours-24
    data = Simulator(f).hours(0, first)
    model, _ = model_of(data)
    n, true = model.n, canonical(f.truth()[0])
    up, down = node_probe.participants(f)
    trees, _, rate = P.ask(model, node_probe2.on_leaves(start, model), data, first, 24, P.SECONDS, up=up)
    lead = canonical(trees["T"])
    h0 = score(model, lead)
    # the census: the rules of probe_cert.questions, in its order, on the leader
    cands = [(k, T) for k, T in P.load_places(model, lead).items()]
    cabinets = set(P.cabinet_lines(lead))
    for c, L in enumerate(lead):
        if 2 <= len(L) < model.leaves:
            cands += [(f"L{c} {k}", T) for k, T in P.alternatives(model, lead, L, P.SECONDS, other=L in cabinets).items()]
    cands += list(P.additions(model, lead, up).items())
    cands += list(P.new_lines(model, lead, P.SECONDS).items())
    seen, first_name, gen, new, within = {lead}, {}, Counter(), Counter(), Counter()
    H = {}
    for k, T in cands:
        T = canonical(T)
        gen[kind_of(k)] += 1
        if T in seen:
            continue
        seen.add(T)
        new[kind_of(k)] += 1
        H[k] = score(model, T)
        if H[k]-h0 < M+P.Z_DAY**2/2:
            within[kind_of(k)] += 1
            first_name[k] = T
    rates = P.passive_rate(model, {"T": lead, **first_name}, "T", list(first_name), data, first)
    opened = {k for k in first_name if H[k]-h0 < P.margin(rates[k], 24)}
    open_kinds = Counter(kind_of(k) for k in opened)
    # the open questions' terms, as the day's hour 0 computes them
    Hd = {k: score(model, T) for k, T in trees.items()}
    need = {k: P.margin(rate[k], 24) for k in trees if k != "T"}
    delta = {k: need[k]-(Hd[k]-Hd["T"]) for k in need if Hd[k]-Hd["T"] < need[k]}
    d0 = mast.agreement(lead, true, n)[0]
    rows = []
    for k in delta:
        g = Hd[k]-Hd["T"]
        rows.append(dict(q=k, kind=kind_of(k), g=round(g, 2), p=round(1/(1+math.exp(min(50, g))), 3),
                         pi=round(P.passive_settles(rate[k], delta[k]), 2), delta=round(delta[k], 2),
                         overlap=P.moved(lead, trees[k], n, 2.), mast=mast.agreement(lead, trees[k], n)[0],
                         toward=mast.agreement(trees[k], true, n)[0] < d0))
    fc = dict(probe.forecast(data, *P.leaf_flows(data, model), first), tan=P.ORDER_TAN)
    pred = {k: probe.prediction(model, trees[k], fc) for k in ["T", *delta]}
    seps = {k: probe.separation(pred["T"], pred[k], model.sigma2) for k in delta}
    cap = P.order_cap(data, f)
    cap_hour, cap_day = node_probe2.CAPS[node_probe2.ARM]
    toward = {x["q"] for x in rows if x["toward"]}
    rules = {}
    for label, weights, a_r, root in RULES:
        P.WEIGHTS, P.A_R, P.ROOT = weights, a_r, root
        w = P.question_weights(trees, "T", Hd, delta, n, rate)
        value = {k: w[k]*delta[k] for k in w}
        u, _ = P.order(model, pred, "T", delta, fc, up, down, cap, min(cap_hour, cap_day), w)
        e, e0 = P.evidence(seps, np.zeros(n) if u is None else u), P.evidence(seps, np.zeros(n))
        tv = sum(value.values()) or 1.
        rules[label] = dict(value_toward=sum(value[k] for k in toward)/tv,
                            top=[(k, round(value[k]/tv, 2)) for k in sorted(value, key=lambda k: -value[k])[:3]],
                            homes=[] if u is None else sorted(int(i) for i in np.flatnonzero(u)),
                            cost=0. if u is None else P.cost_of(u), ev_toward=sum(e[k]-e0[k] for k in toward),
                            ev_all=sum(e[k]-e0[k] for k in delta))
        for x in rows:
            x[label] = round(value[x["q"]]/tv, 3)
    return dict(case=name.replace("main_edp_dev_", ""), n=n, leaves=model.leaves, flexible=int(np.count_nonzero(up)),
                lines=len(lead), cabinets=len(cabinets), right=mc.right_paths(lead, f)[0], d0=d0,
                drawing=drawing(lead, true, n, model.leaves), truth=drawing(true, true, n, n+1 if any(n in C for C in true) else n),
                gen=dict(gen), new=dict(new), within=dict(within), open=dict(open_kinds), opened=len(opened),
                ask_open=len(delta), same=opened == set(delta), rows=rows, rules=rules)


if __name__ == "__main__":
    out = []
    with ProcessPoolExecutor(4) as pool:
        for o in pool.map(job, CASES):
            out.append(o)
            print(f"\n== {o['case']}: {o['n']} meters ({o['flexible']} flexible), the leader has {o['lines']} lines, "
                  f"{o['cabinets']} of them holding two or more lines; {o['right']}/74 right paths, MAST distance {o['d0']}")
            print("leader:")
            print("\n".join(o["drawing"]))
            print("truth:")
            print("\n".join(o["truth"]))
            print("| kind | generated | new tree | within 5.94 | open |")
            print("| --- | ---: | ---: | ---: | ---: |")
            for kd in sorted(o["gen"], key=lambda k: -o["gen"][k]):
                print(f"| {kd} | {o['gen'][kd]} | {o['new'].get(kd, 0)} | {o['within'].get(kd, 0)} | {o['open'].get(kd, 0)} |")
            print(f"| all | {sum(o['gen'].values())} | {sum(o['new'].values())} | {sum(o['within'].values())} | "
                  f"{o['opened']} (ask: {o['ask_open']}, same set: {o['same']}) |")
            print("| question | g_R | p_R | pi_R | delta_R | a_R overlap | a_R MAST | toward truth | " +
                  " | ".join(f"value: {label}" for label, *_ in RULES) + " |")
            for x in sorted(o["rows"], key=lambda x: x["g"]):
                print(f"| {x['q']} | {x['g']:+.2f} | {x['p']:.3f} | {x['pi']:.2f} | {x['delta']:.2f} | {x['overlap']:.0f} | "
                      f"{x['mast']} | {'yes' if x['toward'] else ''} | " + " | ".join(f"{100*x[label]:.0f}%" for label, *_ in RULES) + " |")
            for label, x in o["rules"].items():
                print(f"  {label}: value toward the truth {100*x['value_toward']:.0f}%; top {x['top']}; order {x['homes']} "
                      f"{x['cost']:.0f} CNY; evidence toward the truth {x['ev_toward']:.2f} of {x['ev_all']:.2f}")
    with open("experiments/node_miqp/diagnostics/question_census.json", "w") as fh:
        json.dump(out, fh, indent=1, default=str)
