"""Where does a wrong line that a swap would fix enter? (search_check.py, 2026-12-07: on E7's M2s_0 s91 and M2p_0 s92
at 6 + 0 the one-line swap at the delivered tree replaces wrong lines by true ones and lowers H by 5-10, and it does so
on the tree before the decided step too.) Offline replay of the proposed arm (main_cases.arm_settings, X240, the
row's limits) on the case's passive data, the tree recorded after every step: each pass's line generation and
selection, its swaps, then the end steps as main_cases.one runs them (finish: the root swap and the one-meter polish;
prune; the decided step). Per stage: H against the truth, the MAST meters, the wrong lines (meter sizes) and the true
lines missing, and whether the delivered tree's wrong lines are there. The time limits are wall-clock, so the replay
can differ from the row; the final tree is compared with the row's.
Run from topology_study (PYTHONPATH set):
    python -B experiments/node_miqp/diagnostics/end_steps_trace.py OUT ROWS CASE [CASE ...]
CASE: part of a case's name (M2s_0_n68_s91); each matching row of ROWS (main_cases run rows) is replayed.
"""
import json
import sys
import time
from pathlib import Path

sys.path.insert(0, str(Path(__file__).resolve().parent))


def main():
    from ptid.method import mast, search
    from ptid.method.identify import identify
    from ptid.method.sets import canonical
    from ptid.runs import main_cases as mc
    from ptid.runs.node_probe2 import decided, finish
    from ptid.runs.node_study import Simulator, model_of, score
    from error_census import name_of
    from wrong_cert_check import feeder
    out, rows, cases = sys.argv[1], sys.argv[2], sys.argv[3:]
    for x in open(rows):
        r = json.loads(x)
        name = name_of(r)
        if not any(c in name for c in cases):
            continue
        f = feeder(r, 8)
        n = f.n
        data = Simulator(f).history()
        model, load = model_of(data)
        st = mc.arm_settings(mc.limits(r.get("limits", "mid")))["X240"]
        search.THREADS = st.node_threads
        Tm = {C for C in canonical(f.truth()[0]) if 2 <= len(C) < n}
        on = lambda T: {C for C in (tuple(sorted(i for i in D if i < n)) for D in T) if 2 <= len(C) < n}
        hT = score(model, sorted(Tm))
        delivered_wrong = on(r["arms"]["X240"]["tree"])-Tm
        stages = []

        def note(label, T):
            Tl = canonical(tuple(C) for C in T)
            Xm = on(Tl)
            stages.append(dict(stage=label, dH=round(score(model, Tl)-hT, 2),
                               mast=mast.agreement(sorted(Xm), sorted(Tm), n)[0],
                               wrong=sorted(len(C) for C in Xm-Tm), missing=sorted(len(C) for C in Tm-Xm),
                               delivered_wrong_here=sorted(len(C) for C in delivered_wrong & Xm)))
            print(f"{name} {label}: " + json.dumps(stages[-1]), flush=True)

        t0 = time.perf_counter()
        res = identify(data["P"], data["Q"], data["Y"], data["V0sq"], data["Ppcc"], data["Qpcc"], st)
        note("first tree", res["first"]["tree"])
        for k, rd in enumerate(res["rounds"]):
            for step, T in rd["trees"].items():
                note(f"pass {k} {step}", T)
        lines = [tuple(C) for C in res["lines"]] if model.leaves > n else [tuple(g) for g in res["tree"]]
        note("passes' end", lines)
        lines = [tuple(C) for C in finish(model, lines, st.node_seconds)[0]]
        note("finish (root swap, polish)", lines)
        lines, pruned = mc.prune(model, lines)
        note("prune", lines)
        lines, undecided = decided(model, lines)
        note("decided", lines)
        same = on(lines) == on(r["arms"]["X240"]["tree"])
        with open(out, "a") as fo:
            fo.write(json.dumps(dict(feeder=name, stages=stages, same_as_row=same, stop=res["stop"],
                                     seconds=round(time.perf_counter()-t0)))+"\n")
        print(f"{name}: final tree {'equals' if same else 'differs from'} the row's", flush=True)


if __name__ == "__main__":
    main()
