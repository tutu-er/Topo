"""Audit the published comparison from serialized matrices and independent SDP outputs."""

import csv
from fractions import Fraction
from pathlib import Path

import numpy as np
from numpy.testing import assert_allclose

from audit.heterogeneous import examples
from evidence import records
from roles import design

HERE = Path(__file__).parent


def audit(name):
    with (HERE / (name + ".csv")).open(encoding="utf8") as f:
        return list(csv.DictReader(f))


def key(row):
    return tuple(row[c] for c in ("k", "n", "seed", "family"))


def check_reference():
    errors = []
    for (name, case), ref in zip(examples(), audit("heterogeneous"), strict=True):
        assert name == ref["case"] and case.k == int(ref["k"]) and case.n == int(ref["n"])
        if case.extra is not None:
            plan, _ = design(case)
            errors.append(abs(case.risk(plan.W) - float(ref["reference"])))
    assert max(errors) < 1e-7
    print("Independent Gram checks for budget cases", len(errors), max(errors))


def check_focus(result):
    rows = records("roles32")
    assert len(rows) == 192
    greedy = next(r for r in records("rates") if key(r) == key(result))
    result = dict(result, greedy=greedy["greedy"], A_greedy=greedy["greedy_mean"])
    by_name = {r["quantity"]: r for r in audit("certificate")}
    for method in ("half", "prefix", "one", "folded", "joint", "greedy"):
        group = [r for r in rows if r["method"] == method]
        assert [int(r["meter"]) for r in group] == list(range(1, 33))

        def col(name):
            return np.array([float(r[name]) for r in group])

        U, W = (np.stack([col(letter + str(j)) for j in [1, 2, 3]], axis=1) for letter in "uw")
        assert_allclose((U**2).sum(axis=1) @ col("price"), 1, rtol=1e-10)
        assert_allclose((W * U).sum(axis=1), 0, atol=1e-10)
        assert_allclose(W.sum(axis=0) @ U.sum(axis=0), 1, rtol=1e-10)
        z = (W**2).sum(axis=1)
        base = col("base") @ z + (W.sum(axis=0) ** 2).sum() / 8
        delta = col("extra") * z
        assert_allclose(delta, col("exposure"), atol=1e-12)
        loss = base + sum(sorted(delta, reverse=True)[:8])
        assert_allclose(loss, float(result[method]), rtol=2e-10)
        assert_allclose(base + sum(delta) / 4, float(result["A_" + method]), rtol=2e-10)
        if method in ("joint", "one", "folded"):
            bounds = by_name["two" if method == "folded" else method]
            assert (
                float(Fraction(bounds["lower"])) - 1e-12
                <= loss
                <= float(Fraction(bounds["upper"])) + 1e-12
            )
        if method == "joint":
            t = col("theta")
            q = col("base") + t * col("extra")
            rho, sigma = float(result["rho"]), float(result["sigma"])
            assert_allclose(
                q,
                np.clip(
                    np.minimum(rho * col("price"), sigma * np.sqrt(col("extra"))),
                    col("base"),
                    col("base") + col("extra"),
                ),
                rtol=2e-10,
            )
            assert_allclose(t.sum(), 8, rtol=1e-10)
            assert_allclose(delta @ t + base, loss, rtol=1e-10)
            assert np.count_nonzero(abs(delta - delta.max()) < 1e-10) == 20
            assert np.count_nonzero((col("c") > 0) & (col("c") < 1)) == 9
        if method == "one":
            assert set(1 + np.flatnonzero(z)) == {5, *range(12, 19), 20, *range(23, 33)}
    print("Checked six designs against the original constraints and the 32-meter certificate.")


def check_comparison():
    data = records("comparison")
    reference = {key(r): r for r in records("many")}
    assert len(data) == len(set(map(key, data))) == len(reference) == 240
    n = 0
    for row in data:
        source = reference[key(row)]
        r = {
            k: float(x)
            for k, x in row.items()
            if k not in {"family", "method", "one_complete", "sdp", "fee1", "fee2", "fee5"} and x
        }
        assert row["one_complete"] == "True" and r["one_gap"] < 1.01e-8
        assert abs(r["raw_gap"]) < 6.1e-9 and r["residual"] < 1e-10
        # The reference can return a three-trial factor with small transverse
        # slack where interpolation produces a better two-trial incumbent.
        # Test overlap of the actual numerical brackets, allowing CSV rounding.
        hi = min(r["joint"], float(source["risk"]))
        lo = max(r["lower"], float(source["lower"]))
        assert lo <= hi * (1 + 2e-11)
        assert r["vs_single_low"] <= r["vs_single_high"] + 1e-9
        assert_allclose(r["joint"], float(source["risk"]), rtol=1e-8, atol=0)
        assert_allclose(r["vs_single_low"], 100 * (1 - r["joint"] / r["one_lower"]), atol=2e-8)
        assert_allclose(r["vs_single_high"], 100 * (1 - r["lower"] / r["one"]), atol=2e-8)
        assert r["third_upper"] < 0.189 and r["move_only"] + r["read_only"] + r["mixed"] == r["k"]
        for j in (1, 2, 5):
            # Normalize effort to the one-trial cost. Test 1, 2 and >=3 trials directly.
            if row["fee" + str(j)] == "one":
                assert (1 - j / 100) * r["one"] <= r["lower"]
            else:
                assert row["fee" + str(j)] == "two"
                cost = min(r["folded"], r["one"])
                assert cost <= (1 - j / 100) * r["one_lower"]
                assert cost <= r["lower"] + j / 100 * r["one_lower"]
        if row["family"] != "list":
            assert 0 < r["first_1e8"] <= r["iterations"]
            if row["sdp"] == "unused":
                n += 1
                assert r["fold_formula_error"] < 1e-8
            else:
                assert r["trials"] <= 2 and abs(r["gap"]) < 3e-9
        if key(row) == ("32", "8", "96020", "shuffled"):
            check_focus(row)
    print("Verified all", len(data), "records and", n, "two-trial loss identities.")


if __name__ == "__main__":
    check_reference()
    check_comparison()
