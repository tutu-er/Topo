"""Exhaust the 8,128 pairs of trees at the 32-meter design. No SDP or inverse variance."""

import csv
import json
from itertools import combinations, product
from pathlib import Path

import numpy as np
from scipy.optimize import lsq_linear

from cases import benchmark
from checks import responses

OUT = Path(__file__).parent / "results"


def exhaust(net, X, width=3.0):
    """Eliminate the unbounded private differences and solve each box by BVLS."""
    S, P = np.split(responses(net, net.inputs(X)), [net.m], axis=1)
    H = S - P @ np.linalg.lstsq(P, S, rcond=None)[0]
    # QR shortens the raw data vectors without altering any squared distance.
    R = np.linalg.qr(H, mode="r")
    best, low, residual, count = np.inf, np.inf, 0.0, 0
    for s, t in combinations(product((0, 1), repeat=net.m), 2):
        s, t = np.asarray(s), np.asarray(t)
        a, b = s - (1 + width) * t, (1 + width) * s - t
        x = np.zeros(net.m)
        live = a < b
        fit = lsq_linear(
            R[:, live], np.zeros(len(R)), bounds=(a[live], b[live]), method="bvls", tol=1e-12
        )
        x[live] = fit.x
        if not fit.success or np.any(x < a - 1e-12) or np.any(x > b + 1e-12):
            raise ArithmeticError(fit.message)
        x = np.clip(x, a, b)
        gx = 2 * R.T @ (R @ x)
        obj = np.linalg.norm(R @ x) ** 2
        # Minimize the supporting affine function over the box.
        gap = gx @ (x - np.where(gx > 0, a, b))
        low = min(low, obj - gap)
        residual = max(residual, gap)
        count += 1
        if obj < best:
            best, pair, d = obj, (s, t), x
    return dict(
        pairs=count,
        lower=low,
        upper=best,
        max_box_gap=residual,
        s="".join(map(str, pair[0])),
        t="".join(map(str, pair[1])),
        diff=" ".join(f"{z:.9g}" for z in d),
    )


def main():
    designs = json.loads((OUT / "witness.json").read_text("utf8"))
    controls = json.loads((OUT / "support.json").read_text("utf8"))
    rows = []
    for name in ("ten", "depth3"):
        net = benchmark(name)
        for mode, X in [("robust", designs[name]["full"]["X"]), ("nominal", controls[name]["X"])]:
            X = np.array(X)
            record = exhaust(net, X)
            pred = 1 / net.variances(X).max()
            error = max(abs(record[k] - pred) for k in ("lower", "upper"))
            assert error < 1e-8 and record["max_box_gap"] < 1e-8
            assert record["pairs"] == 2**net.m * (2**net.m - 1) // 2
            print(name, mode, record["pairs"], "pairs, distance squared", pred, "error", error)
            rows.append(dict(case=name, mode=mode, predicted=pred, error=error, **record))
    with (OUT / "pairs.csv").open("w", encoding="utf8", newline="") as stream:
        table = csv.DictWriter(stream, list(rows[0]), lineterminator="\n")
        table.writeheader()
        table.writerows(rows)


if __name__ == "__main__":
    main()
