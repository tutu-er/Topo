"""Does the probing day's passive rate predict what passive data really do? (the user, 2026-12-03: "pi_R may be related
to the passive part; or use the passive data / prior data to predict if it will be certified after the probing time;
recheck the part"). On the 8 side-by-side cases (A2p, M2p, draws 0-1, seeds 81 and 83), from the trap test's start tree
on 8 passive days (192 h), the day's step 1 (probe_cert.ask: climb, the open questions, their passive rates). Then a 9th
day with no order, and the gaps of the same trees on 7, 8 and 9 days of data (the 9-day case's first 8 days are the
8-day case, main_cases.DATA_HOURS). Per open question R (leader T):
  g7, g8, g9     H_R - H_T on 7, 8, 9 days of data;
  E24            the predicted passive evidence of the 9th day, 24 rate_R (probe_cert.passive_rate, as the day uses it);
  past, next     the realised gap changes g8 - g7 (the last passive day) and g9 - g8 (the 9th day);
  pi_week        probe_cert.passive_settles: P(a week of passive evidence >= delta_R), delta_R = need_R - g8;
  pi_day         the same over the 24 hours of the day;
  pi_cert        P(g8 + N(E24, 2 E24) >= m): the question decided (gap at least m) at the end of the day without orders;
  settled, cert  realised: g9 >= need_R, g9 >= m;
  e1             the best one-home order's evidence in one evening hour (19:00), above the passive hour's: can an order
                 answer R at all? (an invisible lateral's line has r = 0, so no order moves it);
  toward         the rival is closer to the truth than the leader (MAST distance): then the gap should shrink.
Run from topology_study:
    python -B experiments/node_miqp/diagnostics/passive_rate_check.py
Runs at commit 71769df or earlier: it reads probe_cert.passive_settles (PI "week"), passive_rate, margin and ask's
passive rates, removed from the probing day at OF (2026-12-19).
"""
from concurrent.futures import ProcessPoolExecutor
from dataclasses import replace
import json
import math

import numpy as np

from ptid.method import mast, probe
from ptid.method.sets import canonical
from ptid.runs import main_cases as mc, node_probe, node_probe2, probe_cert as P
from ptid.runs.node_study import M, Simulator, model_of, score

CASES = [f"main_edp_dev_{L}_{d}_n74_s{s}" for s in (81, 83) for L in ("A2p", "M2p") for d in (0, 1)]
Phi = lambda x: .5*(1+math.erf(x/math.sqrt(2)))


def job(name):
    r = next(json.loads(x) for x in open("experiments/node_miqp/trap_ladder9.jsonl") if json.loads(x)["feeder"] == name)
    _, _, _, layout, draw, _, seed = name.split("_")
    mc.probe_settings((12, 2000, 30000, 20000), (), "X240")
    f = replace(mc.make_main(layout, int(seed[1:]), int(draw), "dev"), hours=216)
    full = Simulator(f).hours(0, 216)
    cut = lambda h: {k: v[:h] for k, v in full.items()}
    d8 = cut(192)
    model8, load = model_of(d8)
    up, _ = node_probe.participants(f)
    start = node_probe2.on_leaves(canonical(tuple(C) for C in r["splits"]["1"]["start"]["tree"]), model8)
    trees, _, rate = P.ask(model8, start, d8, 192, 24, P.SECONDS, up=up)
    models = {h: model_of(cut(h), load=load)[0] for h in (168, 216)} | {192: model8}
    H = {h: {k: score(m, T) for k, T in trees.items()} for h, m in models.items()}
    n, true = model8.n, canonical(f.truth()[0])
    d0 = mast.agreement(trees["T"], true, n)[0]
    fc = dict(probe.forecast(d8, *P.leaf_flows(d8, model8), 192+19), tan=P.ORDER_TAN)
    pred = {k: probe.prediction(model8, T, fc) for k, T in trees.items()}
    rows = []
    for k in trees:
        if k == "T":
            continue
        g7, g8, g9 = (H[h][k]-H[h]["T"] for h in (168, 192, 216))
        E = 24*rate[k]
        need = P.margin(rate[k], 24)
        delta = need-g8
        d, G, W = probe.separation(pred["T"], pred[k], model8.sigma2)
        e0 = float(d@W@d)/2
        e1 = max((float((d+G[:, i]*up[i])@W@(d+G[:, i]*up[i]))/2-e0 for i in np.flatnonzero(up)), default=0.)
        rows.append(dict(q=k, g7=g7, g8=g8, g9=g9, E24=E, past=g8-g7, next=g9-g8, need=need,
                         pi_week=P.passive_settles(rate[k], delta),
                         pi_day=0. if E <= 0 else Phi((E-delta)/math.sqrt(2*E)),
                         pi_cert=float(g8 >= M) if E <= 0 else Phi((g8+E-M)/math.sqrt(2*E)),
                         settled=g9 >= need, cert=g9 >= M, e1=e1,
                         toward=mast.agreement(trees[k], true, n)[0] < d0))
    return dict(case=name.replace("main_edp_dev_", "").replace("_n74", ""), rows=rows)


def corr(a, b):
    return float(np.corrcoef(a, b)[0, 1]) if len(a) > 2 and np.std(a) > 0 and np.std(b) > 0 else float("nan")


if __name__ == "__main__":
    with ProcessPoolExecutor(4) as pool:
        out = list(pool.map(job, CASES))
    with open("experiments/node_miqp/diagnostics/passive_rate_check.json", "w") as fh:
        json.dump(out, fh, indent=1, default=float)
    print("| case | open | toward truth | rate 0 | rate 0 and e1 < 0.01 | mean E24 | mean next | corr(E24, next) "
          "| corr(past, next) | pi_week | pi_day | settled | pi_cert | cert |")
    print("| --- |" + " ---: |"*13)
    every = []
    for o in out + [dict(case="all", rows=[x for o in out for x in o["rows"]])]:
        R = o["rows"]
        right = [x for x in R if not x["toward"]]          # the leader right on R: its gap should grow by E24
        z = [x for x in R if x["E24"] < 1e-6]
        mean = lambda key, S=R: np.mean([x[key] for x in S]) if S else float("nan")
        print(f"| {o['case']} | {len(R)} | {sum(x['toward'] for x in R)} | {len(z)} | "
              f"{sum(x['e1'] < .01 for x in z)} | {mean('E24', right):.2f} | {mean('next', right):.2f} | "
              f"{corr([x['E24'] for x in right], [x['next'] for x in right]):.2f} | "
              f"{corr([x['past'] for x in right], [x['next'] for x in right]):.2f} | "
              f"{mean('pi_week'):.2f} | {mean('pi_day'):.2f} | {mean('settled'):.2f} | {mean('pi_cert'):.2f} | "
              f"{mean('cert'):.2f} |")
    R = [x for o in out for x in o["rows"]]
    brier = lambda key, outcome: np.mean([(x[key]-x[outcome])**2 for x in R])
    print(f"\nBrier scores (lower is better), {len(R)} questions: pi_week against settled {brier('pi_week', 'settled'):.3f}, "
          f"pi_day against settled {brier('pi_day', 'settled'):.3f}, pi_cert against cert {brier('pi_cert', 'cert'):.3f}")
    toward = [x for x in R if x["toward"]]
    if toward:
        print(f"toward the truth ({len(toward)}): mean next {np.mean([x['next'] for x in toward]):+.2f} "
              f"(the gap should shrink), mean E24 {np.mean([x['E24'] for x in toward]):.2f}")
