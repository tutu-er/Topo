"""Runs one of the pinned checking tools for a value of evidence or a number of ordinary days that it does not know: PIPE_WRAPPER of eff_job.py.

    EFF_X=5 EFF_VALUE=1250 python -B expect.py TOOL.py ARGS

Only what the tool compares with is set, to one exact value; no check is taken away, and neither the day nor its end is ever run through this file:
  preflight.py    the value V = psi m of the row's budget must be EFF_VALUE (the tool itself knows 0, 5000, 20000 and 80000)
  same_world.py   the probing day is the one after EFF_X ordinary days (noise_gate.py was written for five)"""
import os
import sys
from pathlib import Path

if __name__ == "__main__":
    tool, sys.argv = Path(sys.argv[1]), sys.argv[1:]
    sys.path.insert(0, str(tool.resolve().parent))
    X, V = int(os.environ["EFF_X"]), float(os.environ["EFF_VALUE"])
    if tool.name == "preflight.py":
        import preflight as T
        assert T.BUDGET == (None, None, None, 20000.) and T.PSI_VALUES == (0., 5000., 20000., 80000.), "another preflight"
        T.BUDGET, T.PSI_VALUES = (None, None, None, V), (V,)
        sys.exit(T.main())
    assert tool.name == "same_world.py", f"not for {tool.name}"
    import same_world as T
    assert (T.G.START, T.G.END) == (120, 144), "another noise_gate"
    T.G.START, T.G.END = 24*X, 24*X+24
    T.main()
