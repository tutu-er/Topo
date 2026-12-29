"""How well the readings support each true line, for the matched load comparison (RF2) and for F34's ordinary days before study LONGS. No search and no new run: the score of the true tree with and without the line.

    python -B support.py PIPE OUT.json [WORKERS]       needs the case code of branch exp/edp_screened_20261226 (as screened_feeders/long_read.py)

support of a line = H(true tree without the line) - H(true tree) on the readings of one run, the penalty as in the run. It needs the truth. It is a size, no decision and no certificate; below 0 the score prefers the tree without the line.
For every run its own tree is scored too, and must give the H that the run stored."""

import json
import os
import sys
import tempfile
from dataclasses import replace
from multiprocessing import Pool
from pathlib import Path

GROUPS = dict(SM=("SFM1",)*4, S2M=("X2M",)*4, S3M=("X3MB", "X3MB", "X3MA", "X3MB"))         # load: the group of scenarios 0 to 3
RUNS = {"PROP 5+0": "start", "NOORD 5+1": "noord", "PROP 5+1": "proposed"}


def setup(own=[]):
    if not own:                                                           # rf_model keeps the noise variances it has calculated in a file: every process has its own, and begins with none
        own.append(tempfile.TemporaryDirectory())
        os.environ["RF_MIRROR"] = own[0].name
        (Path(own[0].name)/"RFX").mkdir()
    os.environ.update(PTID_PENALTY="p2", PTID_ETA_HOURS="120", PIPE_REPAIR="1")
    import sf_tool
    sf_tool.install()


def one(a):
    """One feeder, load and scenario: a line's support in each run; days: (first, last) ordinary days too."""
    pipe, x, kind, k, days = a
    setup()
    import probed_baselines as PB
    import rf_model as RM
    import stored
    from ptid.method import model as MO
    from ptid.method.model import Fitter
    from ptid.method.sets import canonical
    from ptid.runs import screened_case as SC
    from ptid.runs.node_study import Simulator
    f = replace(SC.make(x+kind, 81, k), hours=144)
    truth = canonical(f.truth()[0])
    order = sorted(truth, key=lambda C: (-len(C), min(C)))
    out = dict(feeder=x, load=dict(SM=1, S2M=2, S3M=3)[kind], scenario=k, sizes=[len(C) for C in order], runs={})

    def support(data, tree=None, H=None, eta=120):
        MO.ETA_HOURS = eta
        m = RM.model(data)
        F = Fitter(m, truth if tree is None else canonical([*truth, *tree]))
        score = lambda T: float(F.rss(canonical(T))[0]/2+m.beta*len(T))
        h = score(truth)
        if H is not None:
            assert abs(score(tree)-H) < 2e-3, (x, kind, k, score(tree), H)
        return dict(support=[round(score([t for t in truth if t != C])-h, 2) for C in order], **({} if tree is None else dict(lead=round(h-score(tree), 2)+0.)))
    G = stored.Group(pipe, GROUPS[kind][k])
    for name, q in RUNS.items():
        j = f"{q}_{x}{kind}_{k}"
        if q == "start":
            T, H, data = G.row(j, "start.jsonl")["splits"]["1"]["start"]["tree"], None, Simulator(replace(f, hours=120)).history()
        else:
            e, = G.json(j, "end.json").values()
            T, H, data = e["trees"]["D"], e["why"]["D"]["H"], PB.probed_data(f, G.row(j, "day.jsonl")["splits"]["1"])
        out["runs"][name] = support(data, canonical(tuple(t) for t in T), H)
    for d in range(*days) if days else ():
        out["runs"][f"{d}+0"] = support(Simulator(replace(f, hours=24*d)).history(), eta=24*d)
    return out


def main(pipe, out, workers=4):
    todo = [(pipe, x, kind, k, (5, 9) if (x, kind) == ("F34", "S3M") else None) for x in ("F34", "F101") for kind in GROUPS for k in range(4)]
    with Pool(int(workers)) as pool:
        R = pool.map(one, todo, chunksize=1)
    Path(out).write_text(json.dumps(R, indent=0)+"\n", encoding="utf-8", newline="\n")
    for r in R:
        print(r["feeder"], f"x{r['load']} scenario {r['scenario']}", r["sizes"])
        for n, v in r["runs"].items():
            print(f"   {n:10s}", *(f"{z:+9.1f}" for z in v["support"]), "  lead", v.get("lead"))


if __name__ == "__main__":
    main(*sys.argv[1:])
