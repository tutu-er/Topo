"""The first tree MIQP on smaller pools (the user, 2026-12-02: "test it, three versions without one-, two-, three-vote
lines, give enough time"). For each case (8 passive days) and pool (all builder lines, or only lines held by at least
2, 3 or 4 of the nine builders' trees): Algorithm 1's line 3 as identify.solve runs it (local search from the empty
tree and every builder tree restricted to the pool, the best searched to convergence, then the tree MIQP from it,
tightened at its level), with LIMIT seconds for the MIQP, all on one machine. Logged: the pool (lines, true lines,
cabinet lines, lines crossing a true line), the MIQP (size, status, runtime, last improvement, final gap in H units,
gain over its local-search start) and the first tree (lines true / compatible / crossing, cabinet lines present and
blocked, right path, H - H(true)). Run from topology_study:
    python -B experiments/node_miqp/diagnostics/vote_pool_check.py OUT WORKERS LIMIT CASE [CASE ...]   (feeder names)
"""
from collections import Counter
from concurrent.futures import ProcessPoolExecutor, as_completed
import math
import sys
import time
from pathlib import Path

sys.path.insert(0, str(Path(__file__).parent))
ROWS = ("main_cab_dev_base81", "mg_bal81_base", "a82_base", "mg_bal82_83_base")
VOTES = (1, 2, 3, 4)


def job(name, min_votes, limit):
    from miqp_time_study import TRAJ, install, summary
    install()
    from ptid.method.identify import local_search
    from ptid.method.miqp import tree_miqp
    from ptid.method.model import Fitter
    from ptid.method.sets import canonical, crossing_map, lines_of
    from ptid.runs import main_cases as mc
    from ptid.runs.node_study import Simulator, model_of, read_rows, score
    row = next(r for p in ROWS for r in read_rows(f"experiments/node_miqp/{p}.jsonl") if r["feeder"]["name"] == name)
    f = mc.case_of(row["feeder"])
    model, _ = model_of(Simulator(f).history())
    half = model.N/2
    h_true = score(model, f.truth()[0])
    true = set(map(tuple, f.truth()[0]))
    cabs = [tuple(L) for L in f.root_lines()]
    cross = lambda C, R: set(C) & set(R) and not set(C) <= set(R) and not set(R) <= set(C)
    st = mc.arm_settings(mc.limits("mid"))["D"]
    trees = [canonical([tuple(C) for C in t]) for t in row["builder_trees"].values()]
    votes = Counter(C for t in trees for C in set(t))
    pool = canonical(C for C in votes if votes[C] >= min_votes)
    lines = lines_of(pool, model.leaves)
    fitter, crosses = Fitter(model, lines), crossing_map(lines)
    t0 = time.perf_counter()
    per = st.start_seconds*(1 if model.n <= st.large_n else 2)
    tried = [local_search(fitter, crosses, s, time.perf_counter()+per) for s in [frozenset(), *map(frozenset, trees)]]
    chosen, value = local_search(fitter, crosses, min(tried, key=lambda x: x[1])[0], math.inf)
    ls_seconds = time.perf_counter()-t0
    TRAJ.clear()
    r = tree_miqp(model, lines, limit, seed=st.seed, warm=chosen, known=value, tighten_at=value if st.tighten else None)
    miqp = summary(TRAJ[-1], half, 1., value) if TRAJ else dict(status="no MIQP")
    T_miqp = canonical(lines_of(r["family"], model.leaves)) if r["family"] is not None else None
    v_miqp = None if T_miqp is None else fitter.crit(frozenset(lines_of(T_miqp, model.leaves)))
    miqp["gain_over_start"] = None if v_miqp is None else round((value-v_miqp)*half, 2)
    first = T_miqp if v_miqp is not None and v_miqp < value else canonical(lines_of(chosen, model.leaves))
    first = [tuple(C) for C in first]
    kinds = ["true" if C in true else ("crossing" if any(cross(C, R) for R in true) else "compatible") for C in first]
    return dict(
        feeder=name, min_votes=min_votes, limit=limit, local_search_seconds=round(ls_seconds),
        pool=dict(lines=len(pool), true=sum(C in true for C in pool), cabinets=sum(L in set(pool) for L in cabs),
                  crossing=sum(any(cross(C, R) for R in true) for C in pool)),
        miqp=miqp,
        first=dict(lines=len(first), true=kinds.count("true"), compatible=kinds.count("compatible"),
                   crossing=kinds.count("crossing"), cabinets=sum(L in set(first) for L in cabs), of=len(cabs),
                   blocked=sum(L not in set(first) and any(cross(C, L) for C in first) for L in cabs),
                   right=round(mc.right_paths(first, f)[0]/f.n, 3), dH=round(score(model, first)-h_true, 2)))


if __name__ == "__main__":
    from ptid.runs.node_study import read_rows, write_row
    out, workers, limit, cases = Path(sys.argv[1]), int(sys.argv[2]), float(sys.argv[3]), sys.argv[4:]
    done = {(r["feeder"], r["min_votes"]) for r in read_rows(out)}
    todo = [(c, v) for v in (2, 1, 3, 4) for c in cases if (c, v) not in done]
    print(f"{len(todo)} solves -> {out}", flush=True)
    with ProcessPoolExecutor(workers) as pool:
        for j in as_completed([pool.submit(job, c, v, limit) for c, v in todo]):
            r = j.result()
            write_row(out, r)
            p, m, t = r["pool"], r["miqp"], r["first"]
            print(f"{r['feeder'].replace('main_edp_dev_', '')} votes>={r['min_votes']}: pool {p['lines']} lines "
                  f"({p['true']} true, {p['cabinets']} cabinet, {p['crossing']} crossing); MIQP status {m.get('status')} "
                  f"{m.get('runtime')} s, last improvement {m.get('time_to_best')} s, gap {m.get('final_gap')}, gain "
                  f"{m.get('gain_over_start')}; first tree {t['lines']} lines {t['true']}/{t['compatible']}/{t['crossing']}"
                  f", cabinets {t['cabinets']}/{t['of']} blocked {t['blocked']}, right {100*t['right']:.0f}%, dH "
                  f"{t['dH']:+.1f}", flush=True)
