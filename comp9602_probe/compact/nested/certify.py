"""Rational sign checks for the small cases and the overlap study. Run after study.py and nominal.py.

Only the proposals (including a congruence for checking definiteness) use floats.
An unsuccessful check stops the script. No solver status is used as a bound.
"""

import csv
import json
from fractions import Fraction as Q
from itertools import product
from math import isqrt, lcm, floor, ceil
from pathlib import Path

import numpy as np

from cases import benchmark
from design import lower_bound

OUT = Path(__file__).parent / "results"
D = 10**9
rat = np.vectorize(lambda a: Q(str(float(a))), otypes=[object])
integer = np.vectorize(int, otypes=[object])


def down(x):
    return Q(floor(x * D), D)


def up(x):
    return Q(ceil(x * D), D)


def require(test, label):
    if not test:
        raise ArithmeticError(label)


def posdef(A):
    """Prove A > 0 with integer arithmetic and a strict row-dominance test."""
    require(np.array_equal(A, A.T), "not exactly symmetric")
    s = lcm(*(a.denominator for a in A.flat))
    J = integer(A * s)
    chol = np.linalg.cholesky(A.astype(float))
    P = integer(np.rint(np.linalg.inv(chol) * 10**12))
    T = P @ J @ P.T
    require(np.all(2 * T.diagonal() > np.abs(T).sum(axis=1)), "inconclusive PD test")


class Audit:
    def __init__(self, name, net=None):
        net = benchmark(name) if net is None else net
        k, m = net.k, net.m
        self.k, self.m = k, m
        self.price = p = rat(net.price.round(6))
        self.K = np.diag(p)
        self.groups = net.groups
        self.A = integer(net.A)
        self.E = integer(net.E)
        n = {"ten": 1, "depth3": 8, "mixed": 8}[name]
        q = (net.C.diagonal() - 1 / n).round(6)
        require(np.array_equal(net.price, net.price.round(6)), "price precision")
        require(np.array_equal(net.C, np.diag(q) + 1 / n), "reference covariance")
        require(np.min(q) > 0 and m <= 8, "only small enumerated audits")
        h = 1 / rat(q)
        W = np.diag(h) - np.outer(h, h) / (n + sum(h))
        self.M = self.A.T @ W @ self.A
        self.codes = integer([d for d in product((-1, 0, 1), repeat=m) if d > (0,) * m])

    def info(self, X):
        # Convert the proposal to physical coordinates, then fix the spend exactly.
        p = self.price.astype(float)
        G = rat(np.array(X) / np.sqrt(np.outer(p, p)))
        G = (G + G.T) / (2 * (self.price @ G.diagonal()))
        posdef(G)
        require(self.price @ G.diagonal() == 1, "cost")
        return self.M * (self.A.T @ G @ self.A)

    def widths(self, name, full):
        """A narrow box still contains every retained one-toggle witness."""
        raw = np.array(full["weights"])
        raw[raw < 1e-6] = 0
        Z = rat(full["Z"])
        columns = np.flatnonzero(raw > 0)
        widths = []
        for i in range(self.m):
            radius = max((abs(Z[i, j] / Z[j, j]) for j in columns if i != j), default=Q(0))
            widths.append(Q(ceil(1000 * radius), 1000))
        require(max(widths) < 1, "width test inconclusive")
        suggestion = lower_bound(benchmark(name), Z.astype(float), raw)
        lower = self.restricted_lower(dict(full, weights=raw, lower=suggestion), "full")
        return " ".join(f"{float(t):.3f}" for t in widths), lower

    def verify_short(self, name, Rhi):
        # Read the exported decimals themselves, including the exact zero rows.
        with (OUT / f"{name}_short.csv").open(encoding="utf8") as stream:
            rows = list(csv.reader(stream))[1:]
        U = np.array([[Q(z) for z in row[1:]] for row in rows], dtype=object)
        require(len(U) == self.k, "short inputs")
        G = U @ U.T
        spend = self.price @ G.diagonal()
        use = np.r_[np.ones(self.m, dtype=bool), G.diagonal() > 0]
        F = self.M * (self.A.T @ G @ self.A) / spend
        require(not np.any(F[~use]), "removed rows")
        for e in self.E.T:
            posdef((Rhi * F - np.outer(e, e))[np.ix_(use, use)])
        return U.shape[1], int(use.sum() - self.m)

    def adjoint(self, T):
        return self.A @ (self.M * T) @ self.A.T

    def separation(self, F):
        """Enclose the costs of this plan under both gain models."""
        E, m = self.E, self.m
        Z = np.linalg.solve(F.astype(float), E.astype(float))
        j = int(Z.diagonal().argmax())
        Rhi = up(Z[j, j] * (1 + 1e-8))
        for e in E.T:
            posdef(Rhi * F - np.outer(e, e))
        d = rat(Z[:, j])
        Rlo = down(d[j] ** 2 / (d @ F @ d))
        # T is a rational under-estimate of the information after private refits.
        FF = F.astype(float)
        L = -np.linalg.solve(FF[m:, m:], FF[m:, :m])
        S = FF[:m, :m] + FF[:m, m:] @ L
        T = rat((S + S.T) / 2 - 1e-9 * np.eye(m))
        posdef(F - E @ T @ E.T)
        sep = ((self.codes @ T) * self.codes).sum(axis=1)
        Nhi = up(1 / min(sep))
        code = self.codes[sep.argmin()]
        d = np.r_[code, rat(L @ code.astype(float))]
        Nlo = down(1 / (d @ F @ d))
        require(0 < Nlo <= Nhi and 0 < Rlo <= Rhi, "plan bound")
        return Nlo, Nhi, Rlo, Rhi

    def restricted_lower(self, w, mode):
        Z, b = rat(w["Z"]), rat(w["weights"])
        require(min(b) >= 0, "negative weight")
        H = self.adjoint((Z * b) @ Z.T)
        a = b @ (Z.diagonal() ** 2)
        cost = down(w["lower"] * (1 - 1e-8))
        P = a * self.K - cost * H
        if mode == "dnn":
            p = np.sqrt(self.price.astype(float))
            shift = rat(np.array(w["shift"]) * np.outer(p, p))
            require(shift.min() >= 0 and np.array_equal(shift, shift.T), "DNN shift")
            P -= cost * shift
        if mode in ("full", "dnn"):
            posdef(P)
        else:
            u = P.diagonal()
            require(min(u) > 0, "solo")
            if mode in ("two", "hybrid"):
                i, j = np.triu_indices(self.k, 1)
                require(min(u[i] * u[j] - P[i, j] ** 2) > 0, "pair witnesses")
            if mode == "hybrid":
                for g in self.groups:
                    idx = sorted(g)
                    A, p = P[np.ix_(idx, idx)], self.price[idx]
                    require(A.sum() > 0 and (1 / p) @ A @ (1 / p) > 0, "group")
                    # Bound each inverse square root by an interval of width 10^-18.
                    lo = integer([isqrt(10**36 * t.denominator // t.numerator) for t in p])
                    low, high = np.outer(lo, lo), np.outer(lo + 1, lo + 1)
                    require((A * np.where(A >= 0, low, high)).sum() > 0, "irrational group")
        return cost

    def support(self, data):
        V = np.vstack([integer(np.eye(self.m)), rat(data["L"])])
        b, Y = rat(data["b"]), rat(data["Q"])
        require(min(b) >= 0, "negative price")
        rho = up(data["rho"] * (1 + 1e-9))
        codes = rat(data.get("codes", np.eye(self.m)))
        require(codes.shape == (len(b), self.m), "contrast shape")
        require(all(z in (-1, 0, 1) for z in codes.flat), "non-ternary contrast")
        require(all(any(row) for row in codes), "null contrast")
        W = (codes.T * b) @ codes
        posdef(rho * self.K - self.adjoint(V @ (W + Y @ Y.T) @ V.T))
        return sum(Y.diagonal() ** 2), sum(b), rho


def certify(name, designs, controls):
    check = Audit(name)
    result = {
        key + "_lo": check.restricted_lower(designs[key], key)
        for key in ("full", "solo", "two", "hybrid", "dnn")
    }
    Nlo, Nhi, Rlo, Rhi = check.separation(check.info(designs["full"]["X"]))
    result.update(full_hi=Rhi, Nrob_lo=Nlo, Nrob_hi=Nhi)
    widths, narrow = check.widths(name, designs["full"])
    result.update(narrow_lo=narrow, narrow_rel_hi=up(Rhi / narrow - 1))
    require(Rhi / narrow - 1 < Q(2, 10**7), "narrow gap")
    short_hi = up(Rhi * (1 + Q(1, 10**7)))
    rounds, active = check.verify_short(name, short_hi)
    result.update(short_hi=short_hi, short_rel_hi=up(short_hi / result["full_lo"] - 1))
    _, N0hi, R0lo, R0hi = check.separation(check.info(controls["X"]))
    a, b, rho = check.support(controls["nominal"])
    require(a == 0, "nominal support")
    N0lo = down(b / rho)
    result.update(Nstar_lo=N0lo, Nstar_hi=N0hi, R0_lo=R0lo, R0_hi=R0hi)
    a, b, rho = check.support(controls["near"])
    cap = Q(1001, 1000)
    require(rho > b / (cap * N0hi), "near support")
    nearlo = down(a / (rho - b / (cap * N0hi)))
    # Mix slightly towards the nominal design for strict feasibility.
    Y = np.array(controls["near_plan"])
    X = np.array(controls["X"])
    _, Nnearhi, _, nearhi = check.separation(check.info(Y + (X - Y) * 1e-4))
    require(Nnearhi <= cap * N0lo and nearlo <= nearhi, "near plan")
    result.update(near_lo=nearlo, near_hi=nearhi, Nnear_hi=Nnearhi)
    for key in ("full", "Nstar", "R0", "near"):
        ratio = result[key + "_hi"] / result[key + "_lo"]
        require(1 <= ratio < 1 + Q(1, 10000), key)
    result.update(
        saving_pct_lo=down(100 * (1 - Rhi / nearlo)),
        saving_pct_hi=up(100 * (1 - result["full_lo"] / nearhi)),
        sign_pct_lo=down(100 * (1 - Rhi / result["dnn_lo"])),
        pair_pct_lo=max(0, down(100 * (1 - Rhi / result["two_lo"]))),
        menu_pct_lo=max(0, down(100 * (1 - Rhi / result["hybrid_lo"]))),
    )
    return dict(
        case=name,
        widths=widths,
        rounds=rounds,
        active=active,
        codes=len(check.codes),
        **{k: f"{float(x):.9f}" for k, x in result.items()},
    )


def main():
    designs, controls = (
        json.loads((OUT / (f + ".json")).read_text("utf8")) for f in ("witness", "support")
    )
    records = [certify(name, designs[name], controls[name]) for name in ("ten", "depth3")]
    with (OUT / "certified.csv").open("w", encoding="utf8", newline="") as stream:
        table = csv.DictWriter(stream, list(records[0]), lineterminator="\n")
        table.writeheader()
        table.writerows(records)
    for row in records:
        print(row)


if __name__ == "__main__":
    main()
