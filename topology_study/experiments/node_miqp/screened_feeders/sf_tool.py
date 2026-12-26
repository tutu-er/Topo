"""A diagnostics script with the screened feeders' cases (PLAN_SF.md), for remaining/jobs.py (PIPE_WRAPPER): python sf_tool.py SCRIPT ARGS

It registers the cases (edp_wg.install at the pinned code) and refuses every other real feeder. PIPE_REPAIR=1: the builders' R-hat is checked and repaired (rhat_repair.py). PIPE_BUDGET=1: the run
budget of the real feeders' searches (3600 s a node problem until the run is 2 h old, 240 s until 3 h, then 60 s). SF_TEST_SECONDS: one limit for every search of the process, for
short tests of the whole path only; its rows say so in the log and are never results."""

import os
import runpy
import sys
from pathlib import Path


def install():
    if os.environ.get("PIPE_REPAIR") == "1":
        import rhat_repair
        rhat_repair.install()
    import edp_wg
    edp_wg.install()
    from ptid.runs import feeder_case as FC, screened_case as SC
    if getattr(FC, "_screened_only", None):
        return
    make = FC.make_feeder

    def make_feeder(layout, *a, **k):
        if layout not in SC.LAYOUTS and layout not in SC.BASES:
            raise SystemExit(f"refused: {layout}")
        return make(layout, *a, **k)
    FC.make_feeder, FC._screened_only = make_feeder, True


def budget(steps):
    import robustness as R
    from ptid.method import search

    class Budget(R.Budget):
        def __call__(self, m, seconds, seed):
            before = set(self.cut)
            out = super().__call__(m, seconds, seed)
            for s in set(self.cut)-before:
                print(f"RUN BUDGET: node MIQPs have {s} s from now on", flush=True)
            return out
    search._params = Budget(search._params, steps)


def inline():
    """Windows starts workers from new processes, without the registration and limits set here: the tools' one worker then runs in this process (tests on the PC; the server forks)."""
    import concurrent.futures as F

    class Inline(F.Executor):
        def __init__(self, *a, initializer=None, initargs=(), **k):
            if initializer:
                initializer(*initargs)

        def submit(self, fn, *a, **k):
            out = F.Future()
            try:
                out.set_result(fn(*a, **k))
            except Exception as e:
                out.set_exception(e)
            return out
    F.ProcessPoolExecutor = Inline


def keep_live(path):
    """SF_SAVE_LIVE (the gate of the end-to-end tests): the readings of every probing hour as the live day made them, to PATH.npz when the script ends."""
    import atexit

    import numpy as np
    from ptid.runs.node_study import Simulator
    hours, seen = Simulator.hours, {}

    def recorded(self, first, count, order=None, order_q=None):
        out = hours(self, first, count, order, order_q)
        if count == 1 and order is not None:
            seen[first] = out
        return out
    Simulator.hours = recorded
    atexit.register(lambda: seen and np.savez(path, **{f"{h}/{k}": v for h, d in seen.items() for k, v in d.items()}))


def main():
    install()
    if os.environ.get("SF_SAVE_LIVE") and Path(sys.argv[1]).name == "day_replay.py" and sys.argv[2] != "starts":
        keep_live(os.environ["SF_SAVE_LIVE"])
    if sys.platform == "win32":
        inline()
    test = os.environ.get("SF_TEST_SECONDS")
    if test:
        budget(((float("inf"), float(test)),))
    elif os.environ.get("PIPE_BUDGET") == "1":
        import robustness as R
        budget(R.STEPS)
    script = Path(sys.argv[1]).resolve()
    sys.path.insert(0, str(script.parent))
    sys.argv = [str(script), *sys.argv[2:]]
    runpy.run_path(str(script), run_name="__main__")


if __name__ == "__main__":
    main()
