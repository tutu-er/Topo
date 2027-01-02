"""Tests of certificates.py and order_gap.py on small made-up trees; no case code, no data: python test_certificates.py"""
import certificates as K
import order_gap

A, B, C, D, E = (0, 1), (2, 3), (0, 1, 2, 3), (4, 5), (0, 1, 2, 3, 4, 5)       # C holds A and B; E holds A, B, C, D
TRUTH = [A, B, C, D, E]
F = dict(n=8, truth=TRUTH, roots=[C, E])


def refused(call):
    try:
        call()
    except ValueError:
        return True
    return False


def test_eligible_lines_come_from_the_found_tree():
    assert K.junction_lines(TRUTH, 8) == {C, E}
    assert K.junction_lines([A, C], 8) == set(), "a line that holds one line is no junction line"
    assert K.junction_lines([[1, 0], [3, 2], [3, 2, 1, 0], [0, 1, 2, 3]], 8) == {C}, "order and repeats do not matter"
    assert K.junction_lines([A, B, (0, 1, 2, 3, 8)], 8) == {C}, "an unmetered load (leaf n) is no customer"


def test_an_unmetered_load_makes_no_line_of_its_own():
    L = 8                                                          # the load's leaf
    assert K.junction_lines([A, (*A, L), (*C, L)], 8) == set(), "a line with and without the load is one line: C holds only A"
    assert K.junction_lines([A, B, C, (*C, L)], 8) == {C}, "and is counted once"
    assert K.junction_lines([A, B, tuple(range(8))], 8) == set(), "all customers together are no line: the load is at the transformer"
    assert K.junction_lines([(0, L), (1, L), (0, 1, 2, L)], 8) == set(), "one customer with the load is no line"
    q = K.of_tree(F, [A, B, D, C, (*C, L), (*E, L)], [True, True], None)
    assert (q["certified"], q["eligible_true"], q["false_cert"], q["untested"], q["outside"]) == (2, 2, 0, 0, 0)


def test_correct_and_wrong_use_the_same_lines():
    q = K.of_tree(F, TRUTH, [True, False], dict(tested=0, wrong=0))
    assert (q["certified"], q["false_cert"], q["eligible_true"], q["eligible_false"], q["untested"], q["outside"]) == (1, 0, 2, 0, 0, 0)
    q = K.of_tree(F, [A, C, D], [True, False], None)               # C is a true junction line, but holds one line here: PROP would not certify it
    assert (q["certified"], q["outside"], q["eligible_true"], q["false_cert"]) == (0, 1, 0, 0)
    X = (0, 1, 2, 3, 4)                                            # a false junction line
    q = K.of_tree(F, [A, B, C, X], [True, False], dict(tested=1, wrong=1, lines=[X]))
    assert (q["certified"], q["false_cert"], q["eligible_true"], q["eligible_false"]) == (1, 1, 1, 1), "correct and wrong are counted apart"


def test_a_true_line_without_an_answer_is_untested():
    q = K.count([A, B, C, D], 8, TRUTH, {}, None)                  # C is eligible and true, but the archive holds no answer for it
    assert (q["certified"], q["untested"]) == (0, 1) and "1 true lines not tested" in K.cell(q)


def test_missing_checks_are_not_zero():
    X = (0, 1, 2, 3, 4)
    q = K.of_tree(F, [A, B, X], [False, False], None)
    assert q["false_cert"] is None and K.cell(q) == "0 / not verified"
    z = K.of_tree(F, [A, D], [False, False], None)
    assert z["false_cert"] == 0, "no false junction line: nothing to verify"
    t = K.total([q, z])
    assert (t["false_cert"], t["unverified"]) == (0, 1) and K.cell([q, z]) == "0 / 0 (1 of 2 not verified)"
    assert K.cell({}) == "none made" and K.cell([{}, {}]) == "none made" and refused(lambda: K.cell([q, {}]))


def test_a_check_of_other_lines_is_refused():
    X, tree = (0, 1, 2, 3, 4), [A, B, (0, 1, 2, 3, 4)]
    none = [False, False]
    assert K.of_tree(F, tree, none, dict(tested=1, wrong=0, lines=[X]))["false_cert"] == 0
    for bad in (dict(tested=0, wrong=0), dict(tested=2, wrong=0), dict(tested=1, wrong=0, lines=[(0, 1, 2)]), dict(tested=1, wrong=2), dict(tested=1, wrong=1, wrong_lines=[]), dict(tested=1, wrong=1, wrong_lines=[C])):
        assert refused(lambda: K.of_tree(F, tree, none, bad)), bad
    assert refused(lambda: K.of_tree(F, tree, [True, False], None)), "a certified line that is not in the tree"
    assert refused(lambda: K.of_tree(F, tree, [False], None)), "an answer is missing"


def test_the_runs_own_count_is_no_bound():
    """The restricted count of the runs covers any false line of more than half the customers. Such a line need not be a junction line: here it passes, and the full count is 0."""
    X = (0, 1, 2, 3, 4)
    e = dict(trees=dict(D=[X]), cert_source=dict(D=dict(logged=False)), outcomes=dict(D=[dict(certified=[False, False]), dict(certified=0, wrong=1, full_wrong=0, false_cabinets=0, full=[])]))
    assert K.of_tree(F, [X], *K.day_answers(e, None))["false_cert"] == 0


def test_answers_of_a_probing_day():
    e = dict(trees=dict(D=TRUTH), cert_source=dict(D=dict(logged=True, full=dict(full_wrong=0, false_cabinets=0, full=[]))), logged_certs=dict(certified=1, wrong=0))
    day = dict(tree=[list(L) for L in TRUTH], certified=[True, False])
    assert K.of_tree(F, TRUTH, *K.day_answers(e, day))["certified"] == 1
    assert refused(lambda: K.day_answers(e, None)) and refused(lambda: K.day_answers(e, dict(day, tree=[list(A)]))), "the answers must be those of the reported tree"
    assert refused(lambda: K.day_answers(e, dict(day, certified=[True, True]))), "two counts of the same answers"


def test_the_log_of_a_start():
    log = "| tree | rows | false | wrong |\n| start | 1 | 3 | 1 | x |\n"
    assert K.start_check(log) == dict(tested=3, wrong=1)
    assert refused(lambda: K.start_check(log+"skipped: 1")) and refused(lambda: K.start_check(log.replace("| 1 | 3", "| 2 | 3"))) and refused(lambda: K.start_check("nothing"))


def test_certified_lines():
    t = {C: True, E: True}
    assert K.certified_lines([A, B, C, D, E], 8, t) == [list(C), list(E)] and K.certified_lines([A, C], 8, {C: True}) == [] and K.certified_lines([A, C], 8, {C: True}, True) == [list(C)]


def test_gaps():
    assert order_gap.over_value(100, 150) == .5 and abs(order_gap.over_bound(100, 150)-1/3) < 1e-12
    for J, b in ((0., 0.), (0., -0.), (-0., 0.), (0., .001), (5., 5.), (417.929, 417.93), (3., 2.9995)):
        assert order_gap.over_value(J, b) == 0 and order_gap.over_bound(J, b) == 0, (J, b)
    for J, b in ((0., 18.479), (.0004, 18.), (0., float("inf")), (12., float("inf"))):
        assert order_gap.over_value(J, b) is None, (J, b)
    assert order_gap.over_bound(0., 18.479) == 1 and order_gap.over_bound(12., float("inf")) == 1
    assert refused(lambda: order_gap.over_value(None, 1.)) and refused(lambda: order_gap.over_value(1., None)) and refused(lambda: order_gap.over_value(2., 1.)) and refused(lambda: order_gap.over_bound(float("nan"), 1.))


def test_gap_sums():
    o = order_gap.summary([(1, 2, 1), (1, 3, 1), (1, 5, 1), (1, 1, 0)])
    assert (o["solves"], o["stopped"], o["median_gap_percent"], o["largest_gap_percent"], o["without_finite_gap"]) == (4, 3, 150., 400., 0) and order_gap.text(o) == "150% | 400%"
    o = order_gap.summary([(0, 0, 0), (1, 2, 1), (0, 9, 1)])
    assert (o["median_gap_percent"], o["largest_gap_percent"], o["without_finite_gap"]) == (100., 100., 1) and order_gap.text(o) == "100% | 100% (1 not finite)"
    o = order_gap.summary([(0, 9, 1), (0, float("inf"), 1), (1, 2, 1)])
    assert o["median_gap_percent"] is None and o["largest_gap_percent"] == 100 and order_gap.text(o).startswith("not finite")
    assert order_gap.summary([]) == dict(solves=0, stopped=0, median_gap_percent=0., largest_gap_percent=0., without_finite_gap=0) and order_gap.text(order_gap.summary([(0, 9, 1)])) == "not finite | not finite"


if __name__ == "__main__":
    for k, f in list(globals().items()):
        if k.startswith("test_"):
            f()
            print("ok", k)
