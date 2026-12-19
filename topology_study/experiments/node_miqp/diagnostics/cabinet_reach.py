"""Check (a), 2026-12-05 (the user: "Do the w_R's components now make the questions undecided?"; "run checks asap").
Offline, from the rows only: the frozen method is not touched.

A true cabinet line in a probing day's final tree is certified when every alternative of it (probe_cert.alternatives:
a meter moved across it, its removal, one child more or less, the node MIQP's other union; node_probe2.certify) scores
at least m worse. The day asks exactly these as the questions "L<c> ..." of the line L<c> of its working tree T. For
every true cabinet line found but not certified at the end of a day whose end leader is the last build's T
(targets.lead == "T"; targets.lead_tree is T), the blocking questions are T's "L<c> ..." questions with an end gap
(targets.end, on all of the day's data) below m. Per line: their number, the largest shortfall m - gap, the worth of
closing them at the day's last hour under w_R (VALUE 2 p_R (phi_R - pi_R) / n, eq. 15's most for the rest of the day),
and the order hours they would need at their logged order rates (order_rate: evidence per hour if the best order for
the question alone is placed; times the hour's kappa_R). Lines found whose T does not hold them, and days whose end
leader is not T, are counted apart. A line with no blocking question fails on certify's other tests, or on a
rival the day never asked (unasked_rivals.py). Run (Topo310, PYTHONPATH topology_study):
    python -B diagnostics/cabinet_reach.py phaseB/e4_x5_s81.jsonl:6 [ROWS:DAYS ...]
Runs at commit 71769df or earlier: it reads the hourly "terms" (p_R, pi_R, delta_R, phi_R) and "order_rate", removed
from the probing day at OF (2026-12-19).
"""
import json
import statistics
import sys
from collections import defaultdict
from dataclasses import replace
from pathlib import Path

M, VALUE = 4.6, 20000.


def case(name, days):
    from ptid.runs import main_cases as mc
    pool, layout, draw, _, seed = name.replace("main_edp_", "").split("_")
    f = mc.make_main(layout, int(seed[1:]), int(draw), pool)
    return f if 24*days == f.hours else replace(f, hours=24*days)


def main():
    from ptid.method.sets import canonical
    from ptid.runs.node_probe2 import meter_lines, root_lines
    groups = defaultdict(lambda: defaultdict(list))
    for spec in sys.argv[1:]:
        path, days = spec.rsplit(":", 1)
        rung = Path(path).name.split("_s")[0]
        for line in open(path):
            r = json.loads(line)
            S = (r.get("splits") or {}).get("1")
            if not S or not S.get("days"):
                continue
            name = r["feeder"]
            f = case(name, int(days))
            n = f.n
            s = "M" if "_M" in name else "A"
            G = groups[(s, rung)]
            day = S["days"][-1]
            tg, log = day["targets"], day["hourly"]
            roots = [tuple(sorted(x)) for x in root_lines(f)]
            for i, rl in enumerate(roots):
                if not day["found"][i]:
                    G["not found"].append(name)
                    continue
                if day["certified"][i]:
                    G["certified"].append(name)
                    continue
                if tg["lead"] != "T":
                    G["uncertified, end leader not T"].append(name)
                    continue
                T = canonical(tuple(C) for C in tg["lead_tree"])
                _, line_of = meter_lines(T, n)
                if rl not in line_of:
                    G["uncertified, not in T"].append(name)
                    continue
                c = T.index(line_of[rl])
                guards = {k: g for k, g in tg["end"].items() if k.startswith(f"L{c} ") and g < M}
                last = log[-1]
                worth, hours = 0., 0.
                for k, g in guards.items():
                    if k in (last.get("terms") or {}):
                        p, pi, d, phi = last["terms"][k]
                        worth += VALUE*2*p*max(0., phi-pi)/n
                    rate = next((e["order_rate"][k]*e["kappa"].get(k, 1.) for e in reversed(log)
                                 if k in (e.get("order_rate") or {})), None)
                    hours = max(hours, (M-g)/rate if rate else float("inf"))
                short = max((M-g for g in guards.values()), default=0.)
                G["uncertified"].append(dict(case=name.replace("main_edp_dev_", ""), line=len(rl), blocking=guards,
                                             short=short, worth=worth, hours=hours))
    for (s, rung), G in sorted(groups.items()):
        U = G["uncertified"]
        print(f"\n=== set {s}, {rung}: true cabinet lines certified {len(G['certified'])}, uncertified in T "
              f"{len(U)}, uncertified with another end leader {len(G['uncertified, end leader not T'])}, found but not "
              f"in T {len(G['uncertified, not in T'])}, not found {len(G['not found'])}")
        if not U:
            continue
        sh = [u["short"] for u in U]
        print(f"  blocking questions per line: median {statistics.median(len(u['blocking']) for u in U)}; the largest "
              f"shortfall: <= 0.5: {sum(0 < x <= .5 for x in sh)}, 0.5-1: {sum(.5 < x <= 1 for x in sh)}, 1-2: "
              f"{sum(1 < x <= 2 for x in sh)}, > 2: {sum(x > 2 for x in sh)}; no blocking question (certify's other "
              f"tests): {sum(not u['blocking'] for u in U)}")
        print(f"  worth of closing them at hour 23 under w_R (CNY): median {statistics.median(u['worth'] for u in U):.1f}"
              f"; order hours needed at their rates: median {statistics.median(u['hours'] for u in U):.1f}")
        for u in sorted(U, key=lambda u: u["short"]):
            print(f"    {u['case']:16s} line of {u['line']:2d}: short {u['short']:.2f}, worth {u['worth']:.1f} CNY, "
                  f"{u['hours']:.1f} order hours; " + ", ".join(f"{k} {g:.2f}" for k, g in u["blocking"].items()))


if __name__ == "__main__":
    main()
