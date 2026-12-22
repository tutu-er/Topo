"""The two tables on the hourly order problem (tables/order_quality.tex, tables/order_solver.tex), offline development
evidence: how far PROP's stopped orders are from the best ones, and PROP's formulation against the square form at 20 s.

    PYTHONPATH=<this folder>;<experiments/node_miqp/diagnostics>;<topology_study at fbe496d> python -B order_solver.py \
        QUALITY.jsonl SAMPLE.json PLAN81.jsonl PLAN8286.jsonl COMPARISON_DIR HANDED_DIR TABLES

QUALITY: the 2259 rows of order_quality.py; COMPARISON_DIR: rows.jsonl and recheck.jsonl of order_formulations.py. The
first table is made twice, from QUALITY as it was (printed) and with the best orders and bounds of all solves
(COMPARISON_DIR/quality, written by order_formulations.read; the table). HANDED_DIR: rows.jsonl of the square form's second
run, in which each round's order starts the next (section 9 of the comparison's plan). Every measure comes from those two
scripts, except the split of the proved loss (U - V)/U into the part that longer solves found, (B - V)/U, and the part that stays open, (U - B)/U (V PROP's order, B the best order found, U the least valid bound; sums over hours)."""
import json
import sys
from collections import defaultdict
from pathlib import Path

import numpy as np
import order_formulations as F
import order_quality as Q

from make_tables import write


def split(quality, sample, plans, draws=10000):
    """{(drawn or all, set): the split over PROP's stopped hours, each with its 95% interval over the 24 groups}."""
    R = {(r["feeder"], r["hour"]): r for r in Q.rows_of([quality])}
    drawn = {(h["feeder"], h["hour"]) for h in json.load(open(sample, encoding="utf-8"))["hours"]}
    frame = defaultdict(list)
    for r in Q.rows_of(plans):
        for e in Q.hourly(r):
            if e.get("solver"):
                frame[Q.stratum(r["feeder"], e)].append((r["feeder"], e["hour"]))
    groups = sorted({Q.group_of(n) for v in frame.values() for n, _ in v})
    pick = np.random.default_rng(Q.SEED).integers(0, len(groups), (draws, len(groups)))
    N = np.stack([np.bincount(p, minlength=len(groups)) for p in pick]).astype(float)
    out = {}
    for part in ("drawn", "all"):
        for s in "AM":
            X, w = [], []
            for k, v in frame.items():
                mine = [x for x in v if x in R and (part == "all" or x in drawn)]
                if k[0] == s and k[2] == "stopped":
                    X += [R[x] for x in mine]
                    w += [len(v)/len(mine)]*len(mine)
            w = np.array(w)
            V, B, U = (np.array([r[k] for r in X]) for k in ("V", "B", "U"))
            G = np.array([groups.index(Q.group_of(r["feeder"])) for r in X])
            by = lambda a: N@np.bincount(G, w*a, len(groups))
            rate = lambda a: [100*float(w@a/(w@U)), *(100*np.nanpercentile(by(a)/by(U), [2.5, 97.5]))]
            left = np.sort(w*(U-B))[::-1]
            out[part, s] = dict(hours=len(X), found=rate(B-V), open=rate(U-B), total=rate(U-V), top5=float(left[:5].sum()/left.sum()),
                                not_proved=int((U-B > .01*U+.01).sum()))
    return out


def main(quality, sample, plan81, plan8286, comparison, handed, tables):
    plans, again = [plan81, plan8286], Path(handed)/"recheck.jsonl"
    again.write_bytes((Path(comparison)/"recheck.jsonl").read_bytes())      # one best order and bound for both runs
    C = F.read(quality, sample, comparison, [Path(handed)/"rows.jsonl"])
    D = F.read(quality, sample, handed, [Path(comparison)/"rows.jsonl"])
    for x, folder in ((C, comparison), (D, handed)):
        json.dump(x, open(Path(folder)/"read.json", "w", encoding="utf-8"), indent=1)
    S, M = split(quality, sample, plans), Q.read(sample, Path(quality).parent, plans)
    for part in ("drawn", "all"):
        for s in "AM":
            print("before the recheck:", part, s, S[part, s], M[part][f"{s} stopped"])
    folder = Path(comparison)/"quality"
    S, M = split(folder/"hours.jsonl", sample, plans), Q.read(sample, folder, plans)
    rate = lambda q: f"{q[0]:.2f} ({q[1]:.2f}--{q[2]:.2f})"
    pc = lambda x, d=1: f"{100*x:.{d}f}"
    body = []
    for part, title in (("drawn", "Registered sample"), ("all", "All stopped hours")):
        for s in "AM":
            q, m = S[part, s], M[part][f"{s} stopped"]
            body.append(f"{title}, set {s} & {q['hours']} & {rate(q['found'])} & {rate(q['open'])} & {pc(m['median_loss'], 2)} & "
                        f"{pc(m['share_over_5'])} ({pc(m['share_ci'][0])}--{pc(m['share_ci'][1])}) & {pc(m['no_better'], 0)} & "
                        f"{pc(m['proved_1pct'])}\\\\")
            print("after the recheck:", part, s, q, m)
    write(tables, "order_quality.tex", "lrrrrrrr",
          ["& & Found by & Still & Median & Hours losing & No better & Best proved\\\\",
           "PROP's orders & Hours & longer solves (\\%) & open (\\%) & loss (\\%) & $>5\\%$ (\\%) & order (\\%) & within 1\\% (\\%)\\\\"], body)
    runs = [(x["product"], x["square"], y["square"]) for x, y in ((C[f"{s} all"], D[f"{s} all"]) for s in "AM")]
    cell = lambda f: " & ".join(f(x) for three in runs for x in three)
    ci = lambda q: f"{100*q[0]:.2f}--{100*q[1]:.2f}"
    rows = [("Pooled loss against the best known (\\%)", lambda x: pc(x["pooled_loss"], 2)),
            ("\\quad 95\\% interval", lambda x: ci(x["pooled_loss_ci"])),
            ("Pooled loss against the least upper bound (\\%)", lambda x: pc(x["pooled_proved_loss"], 2)),
            ("Mean loss, problems equal (\\%)", lambda x: pc(x["mean_loss"], 2)),
            ("Problems losing more than 1\\% (\\%)", lambda x: pc(x["over_1"])),
            ("Problems losing more than 5\\% (\\%)", lambda x: pc(x["over_5"])),
            ("Best known order returned (\\%)", lambda x: pc(x["best_known"])),
            ("Own gap at the end: median (\\%)", lambda x: pc(x["gap_median"])),
            ("Own gap at the end: 90th percentile (\\%)", lambda x: pc(x["gap_p90"])),
            ("Sum of upper bounds / sum of best known", lambda x: f"{x['bound_over_best']:.3f}"),
            ("Proved within 1\\% (\\%)", lambda x: pc(x["proved_1pct"])),
            ("Wrong upper bounds (problems)", lambda x: str(x["wrong_bounds"])),
            ("Stopped by the time limit (\\%)", lambda x: pc(x["timeout"])),
            ("Median time (s)", lambda x: f"{x['wall'][1]:.1f}"),
            ("Mean time (s)", lambda x: f"{x['wall_mean']:.1f}")]
    body = [f"{t} & {cell(f)}\\\\" for t, f in rows]
    pairs = [[x["square against product"] for x in (C[f"{s} all"], D[f"{s} all"])] for s in "AM"]
    other = lambda g: " & ".join(f"-- & {g(two[0])} & {g(two[1])}" for two in pairs)
    body += ["\\midrule"]
    for title, up, down in (("Better / worse order than the product form", "better", "worse"), ("\\quad by more than 1\\%", "better_1", "worse_1"),
                            ("\\quad by more than 5\\%", "better_5", "worse_5")):
        body.append(f"{title} & {other(lambda x: f'{x[up]} / {x[down]}')}\\\\")
    body.append("Finished where the other form did not & "+" & ".join(
        f"{two[1]['solved_only_by']['product']} & {two[0]['solved_only_by']['square']} & {two[1]['solved_only_by']['square']}" for two in pairs)+"\\\\")
    n = [C[f"{s} all"]["problems"] for s in "AM"]
    write(tables, "order_solver.tex", "lrrrrrr",
          [f"& \\multicolumn{{3}}{{c}}{{Set A ({n[0]} problems)}} & \\multicolumn{{3}}{{c}}{{Set M ({n[1]} problems)}}\\\\",
           "At most 20~s, 1\\% gap, one thread & Product & Square, registered & Square, corrected & Product & Square, registered & Square, corrected\\\\"], body)


if __name__ == "__main__":
    main(*sys.argv[1:])
