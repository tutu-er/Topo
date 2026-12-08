"""Near misses: a true line missing from a delivered tree while a delivered line differs from it by one meter (the line
census's "1 meter away"; phaseH/search_analysis.md 8.6; development seeds only). Is the meter's place a search miss or
the data's? For each such pair, on the data the tree was found on: gap = H(the best single move of that meter that makes
the true line) - H(delivered tree), in H units (node_probe2.meter_options: the meter hung directly under the root or any
line). gap < 0: one move toward the truth lowers H (a meter move: a search miss, since the end steps' polish takes every
such move, so it was undone or never reached; an added nested line with -m < gap < 0: the decided step keeps it out, the
margin's); 0 <= gap < m: the data lean the wrong way by less than m (weak); gap >= m: the data want the wrong place.
Also the best move of that meter anywhere, and the MAST change of the true-making move.
usage: python -B near_miss_check.py OUT CENSUS ROWS... [--workers 2]
       python -B near_miss_check.py --summary OUT
       python -B near_miss_check.py --cables OUT   (the cable that tells each near miss from the truth)"""
import argparse
import json
import sys
from concurrent.futures import ProcessPoolExecutor, as_completed
from pathlib import Path

sys.path.insert(0, str(Path(__file__).resolve().parent))
KINDS = ("5+0", "6+0", "8+0", "end")


def check(path, k, label):
    from ptid.method import mast
    from ptid.method.model import Fitter
    from ptid.method.sets import canonical, laminar
    from ptid.runs.node_probe2 import meter_options
    from ptid.runs.node_study import score
    from end_strategies import on_meters
    from line_census import case_model
    f, model, x, name = case_model(path, k, label)
    n, leaves, half = f.n, model.leaves, model.N/2
    X = canonical([tuple(C) for C in x["tree"] if 2 <= len(C) < leaves])
    h0 = score(model, X)
    Tm = {tuple(sorted(T)) for T in on_meters(canonical(f.truth()[0]), n)}
    Xm = {tuple(sorted(i for i in L if i < n)) for L in X}
    lost0 = mast.agreement(sorted(Xm), sorted(Tm), n)[0]
    out = []
    for T in sorted(Tm - Xm, key=len):
        for L in sorted(Xm, key=len):
            d = set(T) ^ set(L)
            if len(d) != 1:
                continue
            i = d.pop()
            if L in Tm:                     # a held true line: T is a missing line nested in it or holding it
                full = [C for C in X if tuple(sorted(j for j in C if j < n)) == L][0]
                Tf = tuple(sorted(set(T) | ({model.n} if model.leaves > n and model.n in full and len(T) > len(L)
                                            else set())))
                Y = canonical([*X, Tf])
                ok = laminar(Y)
                g = score(model, Y)-h0 if ok else None
                Ym = sorted({tuple(sorted(j for j in C if j < n)) for C in Y if len([j for j in C if j < n]) >= 2})
                out.append(dict(file=Path(path).name, feeder=name, tree=label, n=n, true_size=len(T), line_size=len(L),
                                meter=i, inside=i in T, kind="missing nested line", best_any=None,
                                gap=None if g is None else round(g, 2),
                                mast_change=lost0-mast.agreement(Ym, sorted(Tm), n)[0] if ok else None))
                continue
            opts = meter_options(X, i, leaves)
            if not opts:
                continue
            fit = Fitter(model, [C for _, Y in opts for C in Y])
            scored = [(fit.crit(Y)*half-h0, Y) for _, Y in opts]
            to_true = [(g, Y) for g, Y in scored if T in {tuple(sorted(j for j in C if j < n)) for C in Y}]
            best = min(g for g, _ in scored)
            row = dict(file=Path(path).name, feeder=name, tree=label, n=n, true_size=len(T), line_size=len(L),
                       meter=i, inside=i in T, kind="misplaced meter", best_any=round(best, 2))
            if to_true:
                g, Y = min(to_true, key=lambda t: t[0])
                Ym = sorted({tuple(sorted(j for j in C if j < n)) for C in Y if len([j for j in C if j < n]) >= 2})
                row.update(gap=round(g, 2), mast_change=lost0-mast.agreement(Ym, sorted(Tm), n)[0])
            else:
                row.update(gap=None, mast_change=None)
            out.append(row)
    return out


def summary(path, m=4.6):
    """Per tree group and kind. Misplaced meter (the delivered line is false): gap = H(the meter moved to make the true
    line) - H(delivered). Missing nested line (the delivered line is a true line one meter bigger or smaller): gap =
    H(delivered + the missing line) - H(delivered). gap <= -m: the step lowers H by the margin (a search miss);
    -m < gap < 0: it lowers H, but by less than m (a meter move: the polish takes it, so a search miss too; an added
    line: the decided step keeps it out, the margin's); 0-2 and 2-m: the data lean the wrong way by less than m; >= m:
    the data want the delivered tree."""
    import collections
    rows = [json.loads(x) for x in open(path)]
    for kinds, title in ((("5+0", "6+0", "8+0"), "passive trees"), (("end",), "day ends")):
        for kind in ("misplaced meter", "missing nested line"):
            R = [r for r in rows if r["tree"] in kinds and r.get("kind", "misplaced meter") == kind]
            g = [r["gap"] for r in R if r["gap"] is not None]
            print("%s, %s: %d (%d without the step); gap <= -m %d, -m to 0 %d, 0-2 %d, 2-m %d, >= m %d; median %s; "
                  "MAST change of the step: %s" % (
                      title, kind, len(R), len(R)-len(g), sum(v <= -m for v in g), sum(-m < v < 0 for v in g),
                      sum(0 <= v < 2 for v in g), sum(2 <= v < m for v in g), sum(v >= m for v in g),
                      "%.1f" % sorted(g)[len(g)//2] if g else "-",
                      ", ".join("%+d: %d" % kv for kv in sorted(collections.Counter(
                          r["mast_change"] for r in R if r["mast_change"] is not None).items()))))


def cables(path, m=4.6):
    """What tells a near miss from the truth in the true network (main_cases' network(): the branches with r_ohm, the
    meters' buses): the missing true line T's own cable, i.e. the branches into the buses whose meters below are
    exactly T, against the resistance on the meter's whole path to the source. A cabinet line's own cable is a short
    root cable (r 0.0025-0.0035 ohm), a lateral's 0.03-0.05. Per tree group, kind and place (cabinet: own cable under
    0.01 ohm): the rows and their gaps."""
    import collections
    from ptid.method.sets import canonical
    from ptid.runs import main_cases as mc
    from end_strategies import on_meters
    rows = [json.loads(x) for x in open(path)]
    nets, out = {}, collections.defaultdict(list)
    for r in rows:
        if r["feeder"] not in nets:
            pool, layout, draw, _, seed = r["feeder"].replace("main_edp_", "").split("_")
            f = mc.make_main(layout, int(seed[1:]), int(draw), pool)
            net, labels = f.network()
            parent = {e["to_bus"]: e["from_bus"] for e in net["branches"]}
            rr = {e["to_bus"]: e["r_ohm"] for e in net["branches"]}
            below = {}
            for j, b in enumerate(labels):
                while b in parent:
                    below.setdefault(b, set()).add(j)
                    b = parent[b]
            nets[r["feeder"]] = (labels, parent, rr, below, [set(C) for C in on_meters(canonical(f.truth()[0]), f.n)])
        labels, parent, rr, below, T_all = nets[r["feeder"]]
        i = r["meter"]
        cand = [T for T in T_all if len(T) == r["true_size"] and (i in T) == r["inside"]]
        if not r["inside"]:         # L = T + i: prefer the T whose next true line up holds i
            cand = [T for T in cand if min((C for C in T_all if T < C), key=len, default=set()) >= T | {i}] or cand
        T = cand[0]
        own = sum(rr[b] for b, s in below.items() if s == T)
        b, path_r = labels[i], 0.0
        while b in parent:
            path_r, b = path_r+rr[b], parent[b]
        place = "cabinet" if own < 0.01 else "lateral"
        out[("day ends" if r["tree"] == "end" else "passive trees", r["kind"], place)].append(r["gap"])
        print("%s %s %s meter %d: T %d, L %d; T's own cable r %.4f ohm, %.0f%% of the meter's path r %.3f; gap %s" % (
            r["feeder"].replace("main_edp_dev_", ""), r["tree"], r["kind"], i, len(T), r["line_size"], own,
            100*own/path_r, path_r, r["gap"]))
    for k, g in sorted(out.items()):
        v = sorted(x for x in g if x is not None)
        print("%s, %s, at a %s: %d; gaps %s; median %s; in 0 to m: %d" % (
            *k, len(g), " ".join("%.2f" % x for x in v), "%.2f" % v[len(v)//2] if v else "-",
            sum(0 <= x < m for x in v)))


def main():
    if sys.argv[1:2] == ["--summary"]:
        return summary(sys.argv[2])
    if sys.argv[1:2] == ["--cables"]:
        return cables(sys.argv[2])
    p = argparse.ArgumentParser()
    p.add_argument("out")
    p.add_argument("census")
    p.add_argument("rows", nargs="+")
    p.add_argument("--workers", type=int, default=2)
    a = p.parse_args()
    from line_census import delivered_trees, trees_of
    from wrong_cert_check import name_of
    X = delivered_trees(a.rows)
    near = set()
    for x in open(a.census):
        r = json.loads(x)
        D = X.get((r["file"], r["feeder"], r["tree"]))
        if r["tree"] in KINDS and not r["held"] and D and min(len(set(r["line"]) ^ set(L)) for L in D) == 1:
            near.add((r["file"], r["feeder"], r["tree"]))
    jobs = []
    for path in a.rows:
        names = [name_of(json.loads(x)) for x in open(path)]
        for _, k, label in trees_of(path):
            if (Path(path).name, names[k], label) in near:
                jobs.append((path, k, label))
    print("%d trees with near misses" % len(jobs), flush=True)
    with ProcessPoolExecutor(a.workers) as pool:
        futs = {pool.submit(check, *j): j for j in jobs}
        for fut in as_completed(futs):
            try:
                rows = fut.result()
            except Exception as e:
                print("failed", futs[fut], repr(e), flush=True)
                continue
            with open(a.out, "a") as fh:
                for row in rows:
                    fh.write(json.dumps(row)+"\n")
            for row in rows:
                print(row["file"], row["feeder"].replace("main_edp_dev_", ""), row["tree"], "true", row["true_size"],
                      "meter", row["meter"], "gap", row["gap"], "best any", row["best_any"], "MAST", row["mast_change"],
                      flush=True)


if __name__ == "__main__":
    main()
