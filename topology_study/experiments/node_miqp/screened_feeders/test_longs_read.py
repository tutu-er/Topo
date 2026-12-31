"""Tests of longs_read.py's rule and of what was added after the results; made-up numbers, no case code, no data: python test_longs_read.py"""

import longs_read as R


def test_rule():
    assert R.rule([3, 3, 3]) == R.rule([9, 3, -2.9]) == "the gain persists"
    assert R.rule([20, 2, 2]) == R.rule([20, 20, -3]) == R.rule([1, 1, 1]) == R.rule([2.9, 2.9, 2.9]) == "mixed"
    assert R.rule([0, 0, 0]) == R.rule([5, 0, -5]) == "the gain does not persist"


def test_near():
    z = dict(sizes=[5, 3, 2], tree=[[1, 2, 3, 4, 5], [6, 7]], wrong_lines=[[6, 7]], missing=[[6, 7, 8], [4, 5]])
    assert R.near(z) == [["B", 2, 3, 0]] and R.which(z) == "B 2 of 3"
    z = dict(z, tree=[[1, 2, 3, 4, 5], [6, 7, 9]], wrong_lines=[[6, 7, 9]])
    assert R.near(z) == [["B", 2, 3, 1]] and R.which(z) == "B 2 of 3 and 1 others"
    assert R.which(dict(sizes=[3, 2], tree=[[1, 2, 3], [4, 5]], wrong_lines=[], missing=[])) == "-"


def test_best_known():
    get = {(k, m, 3): dict(cross=c) for k, a, b in ((1, -9.5, 1.4), (2, -21., -4.), (3, None, None)) for m, c in (("PROP", a), ("NOORD", b))}
    assert R.best_known(get, {(1, 3): 14.8, (2, 3): 9.8, (3, 3): 4.9}) == [0., 9.8, 4.9]


if __name__ == "__main__":
    for n, t in list(globals().items()):
        if n.startswith("test_"):
            t()
            print("passed", n)
