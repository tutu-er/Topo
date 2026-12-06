"""Accuracy of each ladder rung's tree against the true network (the user, 2026-11-30: does probing improve accuracy,
or only certify?). For the ladder rows of main_cases (probe_out files): F1, meters whose whole path to the transformer
is right, the same for the meters behind cabinets, extra and missing lines, cabinet lines found and certified; with
--refit, the fair 8 + 0 (passive_refit_check.py: the ladder's own Algorithm 1 run on the 8 passive days) as one more
row, over the feeders it covers. Prints one markdown table per case set (A, M), MAST accuracy first (the user,
2026-12-04: MAST accuracy is the accuracy; 1 - D / n, D the meters to delete before the found and true trees agree),
then x + 1 against (x + 1) + 0 case by case on MAST accuracy (the user, 2026-12-04: a probing day is judged against the
passive day it replaces). The (x + 1) + 0 tree is Algorithm 1's own (`proposed`, E1's tree, made by the same steps as
the ladder's start and day end); until 2026-12-04 it was `proposed_finished`, that tree given the root swap and polish
once more at 60 s (F2 of EXPERIMENTS.md section 6). An evaluation with a crossing tree in any rung (not laminar: no network; until 79ba0b8 the
polish could make one) is abandoned: listed, not scored (the user, 2026-12-04).
--passive RUN_ROWS (main_cases run rows; phase G: the fuse cases' x + 0 again, the passive data changed): for their
cases the (x + 1) + 0 tree is their proposed arm's (the arm that is not a baseline), not the ladder row's `proposed`.
--days D: the case's length in the labels (8; E4's 5 + 1 rows: 6). --day: per case, split 1's probing day: MAST
accuracy (x + 1) + 0 -> x + 1, cabinet lines certified, wrong certificates, CNY committed and settled, kWh accepted and
delivered, kWh cut at the fuse, and the fates of the start's undecided lines as questions (FLEX_MODEL.md sections 4, 7).
Run from topology_study:
    python -B experiments/node_miqp/diagnostics/ladder_accuracy.py ROWS [ROWS ...] [--refit REFIT_ROWS ...]
        [--passive RUN_ROWS ...] [--days D] [--day]
"""
import argparse
from math import comb
import json

from ptid.method import mast
from ptid.method.sets import laminar
from ptid.runs import main_cases as mc
from ptid.runs.node_study import root_lines, truth

def rung_labels(D=8):
    """The rungs' labels for a D-day case (the keys keep the 8-day names)."""
    return (("8+0", f"{D}+0 (Algorithm 1's tree, as E1)"), ("8+0 refit", f"{D}+0 (the ladder's Algorithm 1, fair)"),
            ("1 start", f"{D-1} passive days, before probing"), ("1", f"{D-1}+1"),
            ("2 start", f"{D-2} passive days, before probing"),
            ("2 day 1", f"{D-2}+1 ({D-1} days, against {D-1} passive)"), ("2", f"{D-2}+2"))


def path(tree, i):
    return frozenset(tuple(sorted(C)) for C in tree if i in C)


def feeder_of(name):
    pool, layout, draw, _, seed = name.replace("main_edp_", "").split("_")
    return mc.make_main(layout, int(seed[1:]), int(draw), pool)


def score(f, d):
    T = [tuple(sorted(C)) for C in truth(f)[0]]
    tree = [tuple(sorted(C)) for C in d["tree"]]
    behind = sorted({i for L in root_lines(f) for i in L})
    certified = {i for L, c in zip(root_lines(f), d["certified"]) if c for i in L}
    on_meters = {tuple(i for i in C if i < f.n) for C in tree}         # (an unmetered load, leaf n, left out)
    return dict(mast=f.n-mast.agreement([C for C in on_meters if 2 <= len(C) < f.n], T, f.n)[0],
                f1=d["f1"], right=sum(path(tree, i) == path(T, i) for i in range(f.n)), n=f.n,
                right_b=sum(path(tree, i) == path(T, i) for i in behind), nb=len(behind),
                verified=sum(path(tree, i) == path(T, i) for i in certified),
                extra=len(set(tree)-set(T)), missing=len(set(T)-set(tree)),
                found=sum(map(bool, d["found"])), cert=sum(map(bool, d["certified"])), lines=len(d["found"]),
                wrong=d.get("wrong", d.get("decided_wrong")))      # (a run row's arm: decided_wrong)


def main():
    p = argparse.ArgumentParser()
    p.add_argument("rows", nargs="+")
    p.add_argument("--refit", nargs="*", default=[])
    p.add_argument("--passive", nargs="*", default=[])
    p.add_argument("--days", type=int, default=8)
    p.add_argument("--day", action="store_true")
    a = p.parse_args()
    refit = {r["feeder"]: r for fn in a.refit for r in map(json.loads, open(fn)) if r.get("rung") == "8+0 refit"}
    rerun = {r["feeder"]["name"]: r["arms"][mc.proposed_arm(r["arms"])]
             for fn in a.passive for r in map(json.loads, open(fn))}
    by_feeder = {}                              # rows of one evaluation from several files (extra_split.py) merged
    for fn in a.rows:
        for line in open(fn):
            r = json.loads(line)
            rungs = by_feeder.setdefault(r["feeder"], {})
            if "proposed" in r:                # Algorithm 1's own tree (F2; proposed_finished until 2026-12-04)
                rungs["8+0"] = r["proposed"]
            if "passive" in r:                  # ladders run from 2026-12-01 carry the fair 8 + 0
                rungs["8+0 refit"] = r["passive"]
            if r["feeder"] in refit:
                rungs["8+0 refit"] = refit[r["feeder"]]
            for k, S in r["splits"].items():
                rungs[f"{k} start"] = S["start"]
                if len(S["days"]) == int(k):     # all k probing days (a 6 + 1 row has split 2 with one day)
                    rungs[k] = S["days"][-1]
                if int(k) > 1 and S["days"]:
                    rungs[f"{k} day 1"] = S["days"][0]
    replaced = sorted(set(rerun) & set(by_feeder))
    for name_ in replaced:                      # the x + 0 run again on the case's changed data (--passive)
        by_feeder[name_]["8+0"] = rerun[name_]
    sets, names, pairs, crossed, days = {}, {}, {}, [], {}
    for name_, rungs in by_feeder.items():
        if "8+0" not in rungs:                  # an extra split without its ladder row
            continue
        f = feeder_of(name_)
        key = "M" if f.der else "A"
        label = f.label.replace("edp_dev_", "")+f"_s{f.seed}"
        bad = [name for name, d in rungs.items() if not laminar(d["tree"])]
        if bad:                                 # a crossing tree is no network: the evaluation is abandoned with its
            crossed.append(f"{label} ({', '.join(bad)})")   # days and questions (rows from before 79ba0b8 can hold
            continue                                        # one: M2p_0 s81's 7-day start in stage 0)
        names.setdefault(key, []).append(label)
        sc = {name: score(f, d) for name, d in rungs.items()}
        for name, s in sc.items():
            sets.setdefault(key, {}).setdefault(name, []).append(s)
        if "1" in sc:                           # x + 1 against (x + 1) + 0 on the same days, case by case
            pairs.setdefault(key, []).append((label, sc["8+0"]["mast"], sc["1"]["mast"]))
            days.setdefault(key, []).append((label, sc, rungs["1"], rungs.get("1 start", {})))
    for key, by in sets.items():
        n = len(by["8+0"])
        print(f"\n{key} set ({n} evaluations, {sum(x['n'] for x in by['8+0'])} meters: {', '.join(names[key])})\n")
        print("| rung | MAST accuracy | meters with the right path | behind cabinets | F1 | extra lines "
              "| cabinet lines found / certified | meters behind cabinets verified by a certificate |")
        print("| --- | ---: | ---: | ---: | ---: | ---: | ---: | ---: |")
        for name, label in rung_labels(a.days):
            xs = by.get(name)
            if not xs:
                continue
            tag = "" if len(xs) == n else f" ({len(xs)} of {n})"
            s = lambda k: sum(x[k] for x in xs)
            print(f"| {label}{tag} | {100*s('mast')/s('n'):.1f}% | {100*s('right')/s('n'):.1f}% | "
                  f"{100*s('right_b')/max(s('nb'), 1):.1f}% | {s('f1')/len(xs):.3f} | {s('extra')} | "
                  f"{s('found')} / {s('cert')} of {s('lines')} | {100*s('verified')/max(s('nb'), 1):.1f}% |")
        P = pairs.get(key, [])
        if P:                                   # the probing day against the passive day it replaces (the user,
            w = sum(b > a for _, a, b in P)     # 2026-12-04: compare x + 1 with (x + 1) + 0, not only with x days)
            l = sum(b < a for _, a, b in P)
            p = sum(comb(w+l, k) for k in range(w, w+l+1))/2**(w+l) if w+l else 1.
            print(f"\n(x + 1) against (x + 1) + 0, MAST accuracy (meters kept) per case: {w} better, {l} worse, "
                  f"{len(P)-w-l} equal (one-sided sign test p = {p:.3g})"
                  + "".join(f"; {c} {a} -> {b}" for c, a, b in P if a != b))
        if a.day and days.get(key):             # the probing day itself, case by case (FLEX_MODEL.md sections 4, 7)
            x = a.days-1
            print(f"\n| case | MAST accuracy, meters kept: {x+1}+0 -> {x}+1 | right paths | cabinet lines "
                  f"certified / found | wrong certificates | CNY committed / settled | kWh accepted / delivered "
                  f"| kWh cut at the fuse | the start's undecided lines as questions |")
            print("| --- | ---: | ---: | ---: | ---: | ---: | ---: | ---: | --- |")
            for c, sc, d, S in days[key]:
                b, s = sc["8+0"], sc["1"]
                fates = S.get("attached_status")
                fates = ("not saved (missing)" if "undecided" not in S else
                         ", ".join(f"{U['line']}: {f}" for U, f in zip(S["undecided"], fates or ()))
                         or "none")
                print(f"| {c} | {b['mast']} -> {s['mast']} of {s['n']} | {b['right']} -> {s['right']} | "
                      f"{s['cert']} / {s['found']} of {s['lines']} | {s['wrong']} | "
                      f"{d.get('cost', 0):.0f} / {d.get('settled', d.get('cost', 0)):.0f} | "
                      f"{d.get('kwh', 0):.1f} / {d.get('kwh_delivered', d.get('kwh', 0)):.1f} | "
                      f"{d.get('fuse_cut', 0):.2f} | {fates} |")
    if replaced:
        print(f"\n(x + 1) + 0 from --passive (run again on the changed data): {', '.join(replaced)}")
    print("\nAbandoned (a crossing tree in the rungs named; not a network, so the evaluation is left out): "
          + (", ".join(crossed) or "none"))


if __name__ == "__main__":
    main()
