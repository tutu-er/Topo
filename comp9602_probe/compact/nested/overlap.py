"""Two consecutive line candidates, all aligned taps and both original price orders."""

from statistics import median

import numpy as np

from cases import benchmark
from certify import Audit, Q, down, require, up
from checks import pair_distance
from design import Feeder, solve
from nominal import effective, support
from study import witness, write


def layout(name, tap, start):
    base = benchmark(name)
    parent = np.arange(base.k)
    child = np.delete(parent, np.s_[start : start + tap])
    return Feeder([parent, child], base.price, base.C)


def enclosure(check, net, X, mode, status):
    """Enclose this feasible plan, then independently check the two scalar formulas."""
    bounds = check.separation(check.info(X))
    a, c, b = effective(net, X)[(0, 0, 1), (0, 1, 1)]
    L, weak = max(a, b), min(a, b)
    z = abs(c) / L
    nominal = min(weak, a + b - 2 * abs(c))
    robust = weak - L * z**2
    loss = L * min(z, 1 - z) ** 2
    require(abs(nominal - robust - loss) < 1e-10, "refit identity")
    U = net.inputs(X)
    require(abs(net.price @ (U**2).sum(axis=1) - 1) < 1e-10, "unit spend")
    errors = [abs(pair_distance(net, U, w) - t) for w, t in [(0, nominal), (3, robust)]]
    require(max(errors) < 1e-8, "six-pair cross-check")
    row = dict(
        mode=mode,
        status=status,
        a=a,
        b=b,
        c=c,
        cancellation=z,
        loss=loss,
        fixed_error=errors[0],
        refit_error=errors[1],
        **dict(zip(("N_lo", "N_hi", "R_lo", "R_hi"), bounds)),
    )
    return bounds, row


def saving(A, B):
    """Outward bounds for 100(1 - new/old), knowing the new feasible set expands."""
    lo = max(0, down(100 * (1 - B[1] / A[0])))
    hi = up(100 * (1 - B[0] / A[1]))
    require(lo <= hi, "empty savings interval")
    return lo, hi


def experiment(name, tap, start):
    net = layout(name, tap, start)
    check = Audit(name, net)
    case = dict(
        order="ordered" if name == "depth3" else "shuffled", tap=tap, first=start + 1
    )
    plans, frontier = [], {}

    def test(plan, mode, status, mix=0.0):
        bounds, detail = enclosure(check, net, plan, mode, status)
        plans.append(dict(**case, **detail, mix=mix))
        return bounds

    X, _, status, proof = support(net, all_codes=True)
    a, b, rho = check.support(proof)
    require(a == 0, "nominal witness")
    Nlo = down(b / rho)
    _, Nhi, _, _ = test(X, "nominal", status)
    r = solve(net, tol=1e-7)
    require(r.converged, "Newton iteration limit")
    Rlo = check.restricted_lower(witness(r), "full")
    nlow, nhigh, _, Rhi = test(r.X, "full", "Newton")
    require(0 < Nlo <= Nhi < Q(100001, 100000) * Nlo, "nominal gap")
    require(0 < Rlo <= Rhi < Q(100001, 100000) * Rlo, "full gap")

    # A dual support line also bounds every exact nominal minimizer at cap = 1.
    exact = Rlo
    for pct in (0.1, 1, 3, 5):
        cap = 1 + Q(str(pct)) / 100
        if nhigh <= cap * Nlo:
            frontier[pct] = Rlo, Rhi
            plans.append(dict(plans[1], mode=pct, status="reuse full"))
            continue
        # Tighten the proposal slightly. Check feasibility at the original cap.
        floor = (1 + 3e-7) / float(cap * Nlo)
        Y, _, status, proof = support(net, floor, all_codes=True)
        a, b, rho = check.support(proof)
        require(a > 0 and rho > b / Nhi, "support denominator")
        exact = max(exact, down(a / (rho - b / Nhi)))
        lower = max(Rlo, down(a / (rho - b / (cap * Nhi))))
        _, cost, _, upper = test(Y, pct, status)
        if cost > cap * Nlo:
            # Squared separation is concave in the priced Gram matrix.
            target = Q(10000001, 10000000) / (cap * Nlo)
            mix = float((target - 1 / cost) / (1 / Nhi - 1 / cost))
            require(0 < mix < 1, "nominal mixture")
            plans.pop()
            _, cost, _, upper = test((1 - mix) * Y + mix * X, pct, status, mix)
        require(cost <= cap * Nlo, "nominal budget")
        require(lower <= upper < Q(10001, 10000) * lower, "frontier gap")
        frontier[pct] = lower, upper

    rows = []
    for pct, bounds in frontier.items():
        lo, hi = saving(bounds, (Rlo, Rhi))
        inc, sup = saving(frontier[0.1], bounds) if pct > 0.1 else (0, 0)
        rows.append(
            dict(
                **case,
                allowance_pct=pct,
                Nstar_lo=Nlo,
                Nstar_hi=Nhi,
                Rstar_lo=Rlo,
                Rstar_hi=Rhi,
                Rnom_lower=exact,
                Rcap_lo=bounds[0],
                Rcap_hi=bounds[1],
                premium_lo=down(100 * (nlow / Nhi - 1)),
                premium_hi=up(100 * (nhigh / Nlo - 1)),
                full_save_lo=lo,
                full_save_hi=hi,
                vs_tight_lo=inc,
                vs_tight_hi=sup,
                vs_exact_lo=down(100 * (1 - bounds[1] / exact)),
            )
        )
    return rows, plans


def summarize(rows):
    """Medians of paired savings, with outward rounding of both endpoints."""
    result = []
    for tap in (4, 8, 16):
        for pct in (0.1, 1, 3, 5):
            cases = [r for r in rows if r["tap"] == tap and r["allowance_pct"] == pct]
            require(len(cases) == 64 // tap, "incomplete grid")
            out = dict(shared=32 - tap, cases=len(cases), allowance_pct=pct)
            for key in ("full_save", "vs_tight", "vs_exact", "premium"):
                for side, rounding in [("lo", down), ("hi", up)]:
                    if key == "vs_exact" and side == "hi":
                        continue
                    col = key + "_" + side
                    out["median_" + col] = rounding(median(r[col] for r in cases))
            out["min_full_lo"] = min(r["full_save_lo"] for r in cases)
            out["max_full_hi"] = max(r["full_save_hi"] for r in cases)
            out["above_10_lo"] = sum(r["full_save_lo"] > 10 for r in cases)
            out["above_10_hi"] = sum(r["full_save_hi"] > 10 for r in cases)
            result.append(out)
    return result


def main():
    rows, plans = [], []
    for name in ("depth3", "mixed"):
        for tap in (4, 8, 16):
            for start in range(0, 32, tap):
                print(name, tap, start + 1, end=" ", flush=True)
                r, p = experiment(name, tap, start)
                rows.extend(r)
                plans.extend(p)
                print(
                    "1% cap, saving interval",
                    *(float(r[1]["full_save_" + j]) for j in ("lo", "hi")),
                    flush=True,
                )
    for path, data in [
        ("overlap.csv", rows),
        ("overlap_plans.csv", plans),
        ("overlap_summary.csv", summarize(rows)),
    ]:
        write(
            path,
            [
                {
                    k: f"{float(x):.9f}" if isinstance(x, Q) else x
                    for k, x in row.items()
                }
                for row in data
            ],
        )


if __name__ == "__main__":
    main()
