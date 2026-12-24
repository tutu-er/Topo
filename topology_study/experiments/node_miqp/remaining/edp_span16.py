"""The real feeders of diagnostics/real_feeders.py for the probing-day tools: the same feeders, draws and start days, so a
probing day follows the first 5 of that test's 8, 12 and 16 days. The reserved feeders stay refused (edp_wg).

  python edp_span16.py SCRIPT ARGS      a diagnostics script with these cases (Linux: its workers are forked)

PIPE_BUDGET=1: every node MIQP and the first tree's MIQP have robustness.py's run budget, counted from the script's start, as
that test's searches have. PIPE_PAST, PIPE_LEAD_END: probing days 2 and 3 (multi_day.py). PIPE_REPAIR=1: the builders' R-hat QP is repaired where Gurobi's barrier did not solve it
(rhat_repair.py; the user, 2026-12-24). The log says when a limit is first shortened. The hourly loop of a probing day never has it: its
MIQPs stop at 240 s anyway."""

import os
import runpy
import sys
from dataclasses import replace
from pathlib import Path


def install():
    if os.environ.get("PIPE_REPAIR") == "1":
        import rhat_repair
        rhat_repair.install()
    import edp_wg
    import real_feeders as RF
    from ptid.runs import feeder_case as FC
    edp_wg.install()
    if getattr(FC, "_span16", None):
        return
    guarded = FC.make_feeder

    def make_feeder(layout, seed, index=0, *scale):
        if layout not in RF.FEEDERS+RF.APART or seed != RF.SEED81 or index not in RF.DRAWS:
            raise SystemExit(f"refused: {layout}, seed {seed}, draw {index}")
        return replace(guarded(layout, seed, index, *scale), start=RF.start_of(layout, index))
    FC.make_feeder, FC._span16 = make_feeder, True
    if os.environ.get("PIPE_PAST") or os.environ.get("PIPE_LEAD_END") == "1":       # a second or third probing day
        import multi_day
        if os.environ.get("PIPE_PAST"):
            multi_day.past()
        if os.environ.get("PIPE_LEAD_END") == "1":
            multi_day.lead_end()


def budget():
    import robustness as R
    from ptid.method import search

    class Budget(R.Budget):
        def __call__(self, m, seconds, seed):
            before = dict(self.cut)
            out = super().__call__(m, seconds, seed)
            for s in set(self.cut)-set(before):
                print(f"RUN BUDGET: node MIQPs have {s} s from now on", flush=True)
            return out
    search._params = Budget(search._params, R.STEPS)


if __name__ == "__main__":
    install()
    if os.environ.get("PIPE_BUDGET") == "1":
        budget()
    script = Path(sys.argv[1]).resolve()
    sys.path.insert(0, str(script.parent))
    sys.argv = [str(script), *sys.argv[2:]]
    runpy.run_path(str(script), run_name="__main__")
