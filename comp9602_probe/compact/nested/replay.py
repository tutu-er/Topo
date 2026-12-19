"""Optional nonlinear check, entirely separate from the design. NumPy only."""

import csv
import json
from itertools import product
from pathlib import Path

import numpy as np

from cases import benchmark
from readout import decoder

HERE = Path(__file__).parent
OUT = HERE / "results"
DELTA, READINGS, RUNS = 0.00015, 1800, 2000


def commands(name):
    """Unit cost per signed pair, counting the average cost of its two polarities."""
    net = benchmark(name)
    if name == "six":
        return {"robust": np.diag([0.0, 1.0]), "equal_spend": np.diag(1 / np.sqrt(2 * net.price))}
    designs = json.loads((OUT / "witness.json").read_text("utf8"))[name]
    nominal = json.loads((OUT / "support.json").read_text("utf8"))[name]
    return {
        "robust": net.inputs(np.array(designs["full"]["X"])),
        "nominal": net.inputs(np.array(nominal["X"])),
        "mean": net.inputs(np.array(designs["average"]["X"])),
        "solo": np.eye(4) / np.sqrt(6),
    }


def flow(data, net, h, U):
    """Radial constant-power equations in complex terminal coordinates."""
    p, q = np.array(data["p"]), np.array(data["q"])
    ids = data["meters"]
    rows = list(data["edges"])
    for g, x in zip(net.groups, h):
        if x:
            members = [j for i in g for j in (ids[i], ids[i] + 1)]
            rows.append([members, 0.004 * x, 0.0016 * x])
    A = np.array([[i in e[0] for e in rows] for i in range(len(p))], float)
    z = np.array([r + 1j * x for _, r, x in rows]) / 0.8
    Z = (A * z) @ A.T
    S = np.tile(p + 1j * q, (2 * net.k, 1))
    S[:, ids[:-1]] += np.vstack([U.T, -U.T]) * (3 / 200)
    v0 = np.sqrt(data["v0sq"])
    v = np.full_like(S, v0)
    for _ in range(300):
        new = v0 - np.conj(S / v) @ Z
        if np.max(abs(new - v)) < 1e-12:
            break
        v = new
    else:
        raise ArithmeticError("AC fixed point")
    current = np.conj(S / new)
    # A sum over descendant branches gives the voltage drop to each branch end.
    path = np.array([[set(b[0]) <= set(a[0]) for a in rows] for b in rows])
    buses = abs(v0 - ((current @ A) * z) @ path.T)
    voltage = abs(new[:, ids]).reshape(2, net.k, net.k + 1)
    return voltage, min(v0, buses.min()), max(v0, buses.max()), abs(v0 * current.sum(axis=1)).max()


def evaluate(data, net, h, U, factors):
    weights, whiten = decoder(net, U)
    W = (
        np.linalg.solve(np.linalg.cholesky(net.C), np.eye(net.k)).T
        @ weights.reshape(net.k, net.k, net.m).transpose(2, 0, 1)
    ).transpose(0, 2, 1)
    v, low, high, peak = flow(data, net, h, U)
    gain = np.array(data["gain"])

    def estimate(mult):
        squared = mult * v**2
        drop = (squared[..., 1, :, :] - squared[..., 0, :, :]) / (2 * DELTA)
        return np.einsum("...ij,kij->...k", drop[..., :-1] - drop[..., -1:], W)

    clean = estimate(1.0)
    # Independently check the axes of the vectorized estimator.
    Y = (v[1] ** 2 - v[0] ** 2).T / (2 * DELTA)
    np.testing.assert_allclose(clean, weights.T @ whiten(Y[:-1] - Y[-1:]), atol=1e-10, rtol=0)
    central = estimate((1 + gain) ** 2)
    actual = np.array(h) > 0
    success = ((estimate(factors) > 0.5) == actual).all(axis=1)
    np.testing.assert_allclose(net.price @ (U**2).sum(axis=1), 1, atol=1e-10, rtol=0)
    return success, dict(
        correct=int(success.sum()),
        wrong=int((~success).sum()),
        undecided=0,
        bias=max(abs(clean - h)),
        gain_bias=max(abs(central - h)),
        margin=min((central - 0.5) * (2 * actual - 1)),
        min_pu=low,
        max_pu=high,
        peak_pu=peak,
        max_kw=3 * abs(U).max(),
    )


def main():
    data = json.loads((HERE / "operating.json").read_text("utf8"))
    rows = []
    for name in ("six", "ten"):
        net, case = benchmark(name), data[name]
        plans = commands(name)
        rng = np.random.default_rng([20261219, net.k])
        for h in product((0, 1, 4), repeat=net.m):
            size = (RUNS, 2, net.k, net.k + 1)
            sd = case["sd"]
            factors = (
                1 + np.array(case["gain"]) + sd * rng.normal(size=size) / np.sqrt(READINGS)
            ) ** 2
            factors += sd**2 * rng.chisquare(READINGS - 1, size=size) / READINGS
            results = {mode: evaluate(case, net, h, U, factors) for mode, U in plans.items()}
            robust = results["robust"][0]
            for mode, (ok, r) in results.items():
                rows.append(
                    dict(
                        case=name,
                        gain="".join(map(str, h)),
                        mode=mode,
                        **r,
                        only_robust=int((robust & ~ok).sum()),
                        only_other=int((ok & ~robust).sum()),
                    )
                )
        for mode in plans:
            part = [r for r in rows if (r["case"], r["mode"]) == (name, mode)]
            print(
                name,
                mode,
                sum(r["correct"] for r in part),
                "/",
                RUNS * len(part),
                "max bias",
                max(r["bias"] for r in part),
                "min margin",
                min(r["margin"] for r in part),
            )
    with (OUT / "replay.csv").open("w", encoding="utf8", newline="") as stream:
        w = csv.DictWriter(stream, list(rows[0]), lineterminator="\n")
        w.writeheader()
        w.writerows(rows)


if __name__ == "__main__":
    main()
