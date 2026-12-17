"""Algorithm 1 on the kernel (DESIGN.md 5.2 and 6.2).

    Fit                       a fitted tree: refit's lines, the Model, raw H, the polish moves, the gate, the search's
                              stop and passes, LAST_REFIT, the seconds and asdict of the Settings refit received
    algorithm1(data, o, *, price)
                              kernel node_probe2.refit(data, st=settings(o), price=price) with no previous leader: the
                              gate, the model, the builders, the first tree and the passes (identify), model_of(gate),
                              then finish (a polish at 1e-3 when polish == "after", none when "loop"): the study's start
                              (day_replay start_job, day_replay.py:129-165)
    search_of(last_search)    refit's search as node_probe2.LAST_SEARCH holds it: {gate, load, stop, passes, seconds}
    loop_from(model, start, o)
                              leader_fixed.refine (leader_fixed.py:616-636): Algorithm 1's loop (identify.passes) from
                              a given tree on a given Model; its tree, raw H, passes, stop, node solves, seconds
    pass_summary(rounds)      refine's per-pass record (leader_fixed.py:624-630)
    solves(entries)           leader_fixed.solves (leader_fixed.py:231-235): node MIQPs proved and stopped

H is the raw score float(score(model, canonical(tree))) (node_study.score = crit N / 2), unrounded. It includes the
Model's line price (p2's beta under OPT, orig's under D) and never the W node price w(c), which enters line generation
only (EXPERIMENTS.md W audit, 4679-4688).
"""
from __future__ import annotations

import copy
import time
from dataclasses import asdict, dataclass

from . import core, options


@dataclass
class Fit:
    tree: list            # refit's lines over the model's leaves (leaf n = the unmetered load), canonical
    model: object
    H: float              # raw H of the tree on the model, unrounded
    moves: list           # refit's polish moves after the loop ([] under polish "loop")
    gate: dict            # search_of(LAST_SEARCH)["gate"]
    stop: str             # search_of(LAST_SEARCH)["stop"]
    passes: list          # search_of(LAST_SEARCH)["passes"], whatever the polish option
    trace: dict           # LAST_REFIT
    seconds: float
    settings: dict        # asdict of the Settings object passed to core.refit (what refit ran with, not recomputed)


def lines(tree) -> list:
    """A tree as canonical lines of plain ints."""
    return [tuple(int(i) for i in C) for C in core.canonical(tree)]


def solves(entries) -> dict:
    """leader_fixed.solves: the node MIQPs of a step (search.SOLVES entries), proved (status 2) and stopped, and the
    first stopped gaps."""
    stopped = [x for x in entries if x[2] != 2]
    return dict(proved=len(entries)-len(stopped), stopped=len(stopped), stopped_gaps=[x[3] for x in stopped][:10])


def pass_summary(rounds) -> list:
    """leader_fixed.refine's per-pass record: lines added, the re-selection's MIQP status (None when it did not run),
    the lines it removed, swaps, polish moves and gain, seconds, and identify.pass_log."""
    return [dict(added=len(r["price"].get("added", [])), reselect=(r["price"].get("re_solve") or {}).get("status"),
                 removed=r["price"].get("reselect_removed", []), swaps=len((r.get("swap") or {}).get("swaps", [])),
                 polish=r.get("polish", 0), polish_gain=r.get("polish_gain"),
                 seconds=round(r.get("search_seconds", 0.), 1), log=core.pass_log(r)) for r in rounds]


def search_of(last_search) -> dict:
    """refit's search as node_probe2.LAST_SEARCH holds it ([identify's output, its seconds, its solves], set by refit
    before its end steps): {gate, load: gate["load"], stop, passes: the per-pass summary of out["rounds"], seconds}.
    Read right after refit returns (algorithm1, end_val0), before any certificate."""
    out, seconds = last_search[0], last_search[1]
    if out is None:
        raise ValueError("no search: refit has not run since core.reset()")
    rounds = [x for x in out.get("rounds", []) if "trees" in x]
    return dict(gate=dict(out["gate"]), load=bool(out["gate"]["load"]), stop=out.get("stop"),
                passes=pass_summary(rounds), seconds=float(seconds))


def algorithm1(data: dict, o: options.Options, *, price) -> Fit:
    """Algorithm 1 on all of `data` with the options' Settings and the given price, no previous leader (the study's
    start: day_replay.start_job's refit, day_replay.py:129-165). The study's 8 + 0 / 6 + 0 rows come from
    main_cases.one, which reaches the same tree by another path (check 5 (b))."""
    t0 = time.perf_counter()
    st = options.settings(o)
    tree, model, moves, _ = core.refit(data, core.SECONDS, st=st, price=price)
    s = search_of(core.LAST_SEARCH)
    X = lines(tree)
    return Fit(tree=X, model=model, H=float(core.score(model, X)), moves=list(moves), gate=s["gate"], stop=s["stop"],
               passes=s["passes"], trace=copy.deepcopy(dict(core.LAST_REFIT)), seconds=time.perf_counter()-t0,
               settings=asdict(st))


def loop_from(model, start, o: options.Options) -> dict:
    """leader_fixed.refine (leader_fixed.py:616-636): identify.passes(model, list(start), [], settings(o)); the tree
    canonical; raw H on this Model; the passes; the stop; the node solves (search.SOLVES slice); seconds; the redundant
    lines removed (re-selections in passes that added no line). With polish "after", then finish(..., margin 1e-3,
    root_swap=False) (unregistered with the dual or single end); `moves` holds its moves; `settings` is asdict of the
    Settings object passed to core.passes."""
    n0, t1 = len(core.SOLVES), time.perf_counter()
    st = options.settings(o)
    X, _, rounds, stop = core.passes(model, list(start), [], st)
    X = core.canonical(X)
    summary = pass_summary(rounds)
    moves = []
    if o.polish == "after":
        X, moves = core.finish(model, X, margin=1e-3, root_swap=False)
        X = core.canonical(X)
    X = lines(X)
    return dict(tree=X, H=float(core.score(model, X)), passes=summary, stop=stop, node=solves(core.SOLVES[n0:]),
                seconds=round(time.perf_counter()-t1, 1), redundant=sum(len(x["removed"]) for x in summary
                                                                       if x["added"] == 0),
                removed=sum(len(x["removed"]) for x in summary), moves=moves, settings=asdict(st))
