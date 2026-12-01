"""Why does a tree keep a line above a cabinet that does not exist? (seed 81, M2s_0: the outer cabinet's 48 meters plus
the direct child 39-42, kept at every ladder rung.) On the 8 passive days, for the TRUE tree T: the score gain of adding
the outer cabinet line joined with each direct child of the LV board, H(T) - H(T + line), with the line's fitted r and x
(pu), and the price of a line (beta = alpha N / 2). A gain for every child alike points at a misfit shared by the
cabinet's meters (e.g. the linearised drop's loss term on the cabinet cable), not at the one child. Run from
topology_study:
    python -B experiments/node_miqp/diagnostics/extra_line_check.py LAYOUT DRAW [SEED] >> OUT.jsonl
"""
import json
import sys

from ptid.method.model import Fitter
from ptid.method.sets import basis, canonical
from ptid.runs import main_cases as mc
from ptid.runs.node_study import Simulator, model_of, root_lines, score, truth


def fitted(model, tree, line):
    """(r, x) of `line` in the bounded fit of `tree`."""
    fam = canonical([*tree, *basis(model.leaves)])
    theta = Fitter(model, fam).rss(fam)[1]
    j = fam.index(tuple(sorted(line)))
    return float(theta[j]), float(theta[len(fam)+j])


def check(layout, draw, seed=81):
    f = mc.make_main(layout, seed, draw, "dev")
    model, _ = model_of(Simulator(f).history())
    T = canonical(truth(f)[0])
    outer = max(root_lines(f), key=len)
    tops = [C for C in T if not any(set(C) < set(D) for D in T)]            # the LV board's children that are lines
    inside = {i for C in tops for i in C}
    direct = [C for C in tops if C != tuple(sorted(outer))] + [(i,) for i in range(f.n) if i not in inside]
    h0, rows = score(model, T), []
    for c in direct:
        line = tuple(sorted({*outer, *c}))
        T2 = canonical([*T, line])
        rows.append(dict(child=list(c), gain=round(h0-score(model, T2), 2), rx=[round(v, 5) for v in fitted(model, T2, line)]))
    print(json.dumps(dict(feeder=f.name, outer=len(outer), price=round(model.alpha*model.N/2, 2),
                          sigma2=model.sigma2, lines=rows)), flush=True)


if __name__ == "__main__":
    a = sys.argv[1:]
    check(a[0], int(a[1]), *(int(x) for x in a[2:3]))
