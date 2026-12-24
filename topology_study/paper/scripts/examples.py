"""The trees of the two example cases of figure 13 (fig13_examples): the true tree, SB after six passive days, PROP after five, and PROP after
five passive days and one probing day; with the meters that the MAST keeps. Reads stored trees only; nothing is identified or solved.

    PYTHONPATH=<this folder; topology_study at fbe496d; the notes' remaining/ and diagnostics/> python -B examples.py DATA RUNS

DATA holds paper_data.json. The cases follow the fixed rules of make_figures.chosen_days (the case of figure 7) and make_figures.chosen_feeder.
Writes DATA/examples.json. Every tree's number of kept meters must be the one of paper_data.json."""
import json
import os
import sys

import collect as C
import make_figures as F
from lib import load, pick
from ptid.method import mast
from ptid.method.labels import grouping
from ptid.method.sets import canonical


def lines(path):
    with open(path, encoding="utf-8") as g:
        return [json.loads(x) for x in g if x.strip()]


def synthetic(name):
    sb, = [r for r in lines(os.path.join(RUNS, "P1_apply", "ref", "d6_SBP2_s8186.jsonl")) if r["feeder"]["name"] == name]
    for part in ("P13S81", "P13S82to86"):
        for r in lines(os.path.join(RUNS, "P13", part, "plan.jsonl")):
            if r["feeder"] == name:
                end = json.load(open(os.path.join(RUNS, "P13", part, "prop_end.json"), encoding="utf-8"))[name]
                return sb["arms"]["SB"]["tree"], r["splits"]["1"]["start"]["tree"], end["trees"]["D"]


def real(name):
    _, _, _, x, k, _, s = name.split("_")
    D = lambda g, run: os.path.join(RUNS, "PIPE", g, "jobs", f"{run}_{x}_{k}_{s}")
    g = next(g for g in ("EDP1", "EDP2", "EDP3") if os.path.isdir(D(g, "proposed")))
    r, = lines(os.path.join(D(g, "start"), "start.jsonl"))
    sb = json.load(open(os.path.join(D(g, "SB6"), "row.json"), encoding="utf-8"))["arms"]["SB"]["tree"]
    return sb, r["splits"]["1"]["start"]["tree"], json.load(open(os.path.join(D(g, "proposed"), "end.json"), encoding="utf-8"))[name]["trees"]["D"]


def main(data, runs):
    global RUNS
    RUNS = runs
    R = load(data)
    F.P = lambda *a, **k: pick(R, *a, **k)
    out = []
    for name, trees, tail in ((F.chosen_days()[0], synthetic, ""), (F.chosen_feeder(), real, " real")):
        if tail:
            import readout
            readout.feeders()
        f = C.case(name)
        tidy = lambda T: canonical(g for g in (grouping(tuple(X), f.n) for X in T) if g)
        truth = tidy(f.truth()[0])
        ex = dict(case=name, n=f.n, truth=[list(map(int, X)) for X in truth], roots=[list(map(int, X)) for X in f.root_lines()], trees=[])
        for (point, method), T in zip((("6+0", "SB"), ("5+0", "PROP"), ("5+1", "PROP")), trees(name)):
            T = tidy(T)
            d, _, kept = mast.agreement(T, truth, f.n)
            want = F.P(point+tail, method, "R" if tail else "A+M")[name]
            assert (len(kept), len(set(T)-set(truth)), len(set(truth)-set(T))) == (want["kept"], want["false"], want["missed"]), (name, point, method)
            ex["trees"].append(dict(point=point, method=method, lines=[list(map(int, X)) for X in T], kept=sorted(int(i) for i in kept if i < f.n)))
            print(name, point, method, "kept", len(kept), "of", f.n, "false", want["false"], "missed", want["missed"])
        out.append(ex)
    with open(os.path.join(data, "examples.json"), "w", encoding="utf-8", newline="\n") as g:
        json.dump(out, g)


if __name__ == "__main__":
    main(*sys.argv[1:3])
