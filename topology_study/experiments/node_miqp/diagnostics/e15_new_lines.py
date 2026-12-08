"""E15: were the probing day's "new at" questions true lines? (2026-12-08; the user: "Keep investigating why the probing
performance on these cases"). Each case's start data (the 5 passive days before the probing day) are rebuilt, and
probe_cert.new_lines is rerun on the logged 5 + 0 start tree: the node MIQP's best new line at every node with
NEW_LINE_KIDS or more children, the line the day's "new at" question tests. Each is compared with the true lines it
overlaps most (Jaccard), and the start tree's MAST with the line added is given. Run from topology_study:
    python -B experiments/node_miqp/diagnostics/e15_new_lines.py OUT.json PROBE_ROWS... --base BASE_ROWS...
"""
import json
import sys

sys.path.insert(0, "experiments/node_miqp/diagnostics")


def main():
    from day_replay import settings_of
    from ptid.method import mast
    from ptid.method.sets import canonical, laminar
    from ptid.runs import main_cases as mc, probe_cert as P
    from ptid.runs.node_study import Simulator, model_of, read_rows
    args = sys.argv[1:]
    out, cut = args[0], args.index("--base")
    probes = [json.loads(line) for path in args[1:cut] for line in open(path)]
    base = {r["feeder"]["name"]: r for path in args[cut+1:] for r in read_rows(path)}
    res = []
    for p in probes:
        settings_of(p)
        f = mc.case_of(base[p["feeder"]]["feeder"])
        sim = Simulator(f)
        data = sim.hours(0, f.hours-24)
        model, _ = model_of(data)
        start = [tuple(C) for C in p["splits"]["1"]["start"]["tree"]]
        truth = [list(C) for C in f.truth()[0]]
        T = [set(C) for C in truth if 1 < len(C) < f.n]
        kept = lambda t: f.n-mast.metrics([list(C) for C in t], truth, f.n)["mast_distance"] if laminar(t) else None
        k0 = kept(start)
        lines = {}
        for name, tree in P.new_lines(model, start).items():
            S = set(next(iter({tuple(sorted(C)) for C in canonical(tree)}-{tuple(sorted(C)) for C in canonical(start)})))
            best = max(T, key=lambda C: len(S & C)/len(S | C))
            lines[name] = dict(size=len(S), true=S in T, jaccard=round(len(S & best)/len(S | best), 3),
                               true_size=len(best), common=len(S & best), kept=kept([tuple(C) for C in tree]))
        case = "_".join(p["feeder"].split("_")[3:5])
        res.append(dict(case=case, n=f.n, kept_start=k0, lines=lines))
        print(case, f"start {k0}/{f.n}:", "; ".join(f"{k} size {v['size']} true {v['true']} J {v['jaccard']} "
              f"({v['common']} of a {v['true_size']}-meter line) -> {v['kept']}" for k, v in lines.items()), flush=True)
    json.dump(res, open(out, "w"), indent=1)


if __name__ == "__main__":
    main()
