"""Checks of the wide-node search options (search.greedy_union, best_addition's wide_greedy and node_warm) and of the
main case set's layout (runs/main_cases.py). Run from topology_study:
    python -m unittest ptid.tests.test_wide_search
About a minute; needs Gurobi, no case files."""
import unittest

from ptid.method.model import Fitter
from ptid.method.search import best_addition, greedy_union
from ptid.method.sets import basis, canonical, children
from ptid.runs.main_cases import make
from ptid.runs.node_study import Feeder, Simulator, model_of, truth


def wide(seed=3, r=.012):
    """A junction of 11 blocks (wider than K = 9) with a hidden segment feeding 6 of them."""
    f = Feeder(blocks=11, per=2, shared=(0, 2, 3, 5, 7, 9), r_shared=r, excitation=.32, hours=96, seed=seed)
    model, _ = model_of(Simulator(f).history())
    return f, model


class WideSearchTest(unittest.TestCase):
    def test_greedy_finds_a_clear_segment(self):
        f, model = wide()
        _, flat, target = truth(f)
        fam = canonical([*basis(model.leaves), *flat])
        node, kids = max(children(fam, model.leaves).items(), key=lambda kv: len(kv[1]))
        self.assertEqual(greedy_union(model, flat, list(kids)), target)

    def test_warm_start_never_worse_than_greedy(self):
        f, model = wide(r=.006)
        _, flat, _ = truth(f)
        crit = lambda line: Fitter(model, [*flat, line]).crit([*flat, line])
        g, _ = best_addition(model, flat, 9, 60., wide_greedy=True)
        w, _ = best_addition(model, flat, 9, 60., node_warm=True)
        self.assertIsNotNone(w)
        if g is not None:
            self.assertLessEqual(crit(w), crit(g)+1e-9)

    def test_main_case_layout(self):
        f = make(12, "chain", .0025, 81)
        true, flat, target = f.truth()
        outer, inner = f.root_lines()
        self.assertIsNone(target)
        self.assertTrue(set(inner) < set(outer))
        self.assertEqual(len(true), len(flat)+2)
        net, labels = f.network()
        self.assertEqual(len(labels), f.n)
        # every meter hangs from exactly one branch; the root lines are the given resistance
        to = [e["to_bus"] for e in net["branches"]]
        self.assertEqual(len(to), len(set(to)))
        self.assertEqual(sorted(e["r_ohm"] for e in net["branches"] if e["to_bus"] in (200, 201)), [.0025, .0025])
        # the controls share the children, cables and loads with the root-line feeders
        c = make(12, "control", 0., 81)
        self.assertEqual(c.kids, f.kids)
        self.assertEqual(c.truth()[1], flat)


if __name__ == "__main__":
    unittest.main()
