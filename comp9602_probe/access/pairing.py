"""Check the effect of the signs of passive edits and of whole readings."""
from argparse import ArgumentParser
from fractions import Fraction
from itertools import combinations
from math import ceil, sqrt
from pathlib import Path
from time import perf_counter

import numpy as np
from scipy.optimize import brentq
from scipy.special import ndtr, ndtri
from threadpoolctl import threadpool_limits

from joint.panel import explicit
from joint.proof import E, exact_values, fixed, margins_witness
from joint.reproduce import science
from multi.algebra import Action, IDLE, require
from multi.feeders import network
from multi.records import inputs, read, save
from multi.solve import WEIGHT
from probe.model import make_case
from .lp import solve
from .problem import aliases, check_expansion, design
from .study import CASES, EXTRA, as_data, audit

FILES = EXTRA+["../access/pairing.py", "../access/PAIRING.md"]
SETTINGS = {(4, 9): ((4, 6), (5, 9)), (4, 5, 6): ((4, 5), (6, 8))}


def limit(r, opposite=False, eps=.05):
    """Only the central proposal and r passive, single-edit rivals coincide."""
    require(r >= 2 and (not opposite or r == 2) and 0 < eps < .5, "Star geometry")
    ratio = sqrt(2. if opposite else 2.+1/(r-1))
    v = -ndtri(eps/r)
    d = brentq(lambda a: ndtr(v-a)+(r-1)*ndtr(-ratio*a/2)-eps, v, 2*v)
    return dict(ratio=ratio, d=d, v=v, joint=3*r*d*d/(4*float(E)), mid=3*r*v*v/float(E),
                saving=1-(d/(2*v))**2)


def edit_bound(lead, first, second, read):
    """Upper bound in thirds for one action. None represents the proposal."""
    i, j = int(first in read), int(second in read)
    same = second is None or ((lead >> first) & 1) == ((lead >> second) & 1)
    return 4*(i+j+(1 if same else -1)*i*j)


def check_actions(task, lead):
    """Verify the inequalities on the uncompressed menu at equal trunks."""
    arms = task.limited
    core = [lead]+[lead ^ (1 << j) for j in arms]
    block = explicit(core, task.panel.actions)
    for f, (i, j) in zip(block.sa, combinations([None, *arms], 2), strict=True):
        bound = [edit_bound(lead, j, i, a.read) for a in block.actions]
        require(np.all(f <= bound), "Meter pairing bound")
    return core


def whole(args, arms, pairs):
    """The best possible scores on the small class bound every integer plan.

    With q=r there is exactly one reading per rival. Each two-meter trial
    is a pair or uses an ordinary partner. A crossing transfer realizes
    the envelope for the selected pairing. Check a full plan separately.
    """
    d, lead, _ = args
    task = design(*args, limited=arms, cap=len(arms), compress=False)
    p, core = task.panel, check_actions(task, lead)
    first = [Action(0, 2, pair) for pair in pairs]
    require(sorted(j for pair in pairs for j in pair if j in arms) == list(arms), "Read each once")
    sub = explicit(core, [IDLE, *first])
    count = [48-len(first)]+[1]*len(first)
    ideal = exact_values(sub, count)
    for f, (i, j) in zip(ideal, combinations([None, *arms], 2), strict=True):
        num = sum(edit_bound(lead, j, i, pair) for pair in pairs)
        require(f == Fraction(num, 3*48), "Did not reach the envelope")
    low, _ = fixed(sub, count)
    free = [j for j in range(d) if j not in arms]
    orders = first+[Action(0, -1, (7, 11))]
    for rep in range(2):
        for j, a in enumerate(free):
            pair = tuple(sorted((a, free[(j+1) % len(free)])))
            active = [i for i in (0, 1, 3, 10) if i not in pair]
            orders.append(Action(active[(j+rep) % len(active)], -1, pair))
    idx = [p.actions.index(o) for o in orders]+[0]*(48-len(orders))
    n = np.bincount(idx, minlength=p.m)
    require(sum(n) == 48 and max(task.resources@n) <= 0, "Invalid schedule")
    high, v = fixed(p, n)
    k = ceil(low["k_low"])
    require(k == ceil(high["k_high"]) and low["k_low"] <= high["k_high"], "Open integer gap")
    return dict(k=k, ideal=low, full=high, order=idx, margins=margins_witness(v),
                scores=list(map(str, ideal)), pairs=pairs, cost=int(n@p.price)/10, slots=int(n@p.meters))


def run(directory, check):
    start = perf_counter()
    path = directory/"pairing.json.gz"
    base = read(directory/"records.json.gz")
    require(base["files"] == inputs(EXTRA), "Changed core evidence")
    files = inputs(FILES)
    stored = read(path) if check else None
    net = network(make_case(*CASES[1]).inputs)
    h = net.evidence
    args = (h["d"], h["lead"], sorted(net.flex))
    require(args[:2] == (12, 3595) and args[2] == [0, 1, 2, 3, 7, 8, 10], "N6")
    rows, data = [], {}
    for arms, pairs in SETTINGS.items():
        r = len(arms)
        test = design(*args, limited=arms, cap=0)
        core = [args[1]]+[args[1] ^ (1 << j) for j in arms]
        require(aliases(test.groups, test.panel.actions) == [core], "Wrong ordinary class")
        task = design(*args, limited=arms, cap=r)
        require(task.panel.actions == net.game.actions and task.groups == tuple(net.trees), "Screened menu")
        game = check_expansion(task)
        theory = limit(r, opposite=(r == 2))
        row = dict(limited=arms, law=theory, integer=whole(args, arms, pairs))
        if r == 2:
            row["forced"] = whole(args, arms, ((4, 9),))
        for mode in ("mid", "joint"):
            key = str(r)+"-"+mode
            item = stored["data"][key] if check else solve(task, midpoint=(mode == "mid"))
            data[key] = item
            ans = audit(task, game, item, mode == "mid")
            require(ans["upper"]*r/48+1.e-7 >= theory[mode], "Scarcity floor")
            w = task.panel.expand(np.asarray(item["proof"]["plan"]["counts"])/WEIGHT)
            ans["paired"] = sum(48*x for x, a in zip(w, task.panel.actions)
                                if len(set(a.read).intersection(arms)) == 2)
            row[mode] = ans
        rows.append(row)
        print(arms, row["joint"]["upper"], row["integer"]["k"], row["joint"]["paired"])
    out = as_data(dict(files=files, rows=rows, data=data, elapsed_s=perf_counter()-start))
    require(inputs(FILES) == files, "Pairing sources changed")
    if check:
        require(science(out) == science(stored), "Unverified pairing record")
    else:
        save(path, out)


if __name__ == "__main__":
    ap = ArgumentParser(description=__doc__)
    ap.add_argument("directory", type=Path)
    ap.add_argument("--check", action="store_true")
    ap.add_argument("--compare", type=Path)
    opts = ap.parse_args()
    with threadpool_limits(limits=1):
        run(opts.directory, opts.check)
        if opts.compare:
            require(science(read(opts.directory/"pairing.json.gz")) ==
                    science(read(opts.compare/"pairing.json.gz")), "Changed pairing results")
            print("Repeated pairing checks agree.")
