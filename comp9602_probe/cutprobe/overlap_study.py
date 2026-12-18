"""Reproduce the two-cone experiment and check its archived certificates."""

from argparse import ArgumentParser
from fractions import Fraction as Q
from hashlib import sha256
from pathlib import Path
from time import perf_counter
import traceback

import numpy as np
from threadpoolctl import threadpool_limits

from .feeder import K, history, screen
from .limited import complete
from .overlap import solve, frame, price, TOL
from .overlap_check import check_frame, cones, certify, require
from .overlap_cases import headroom, calendar, orders, score, ac
from .study import environment, load, save, csv_text

HERE = Path(__file__).parent
SIZES = (2, 3, 4, 8, 16, 64)
RATIOS = (0, 1, 10, 25, 50, 75, 90, 99, 100, 125)
KEYS = ("game", "trace", "examples", "commands", "counts", "errors")
SOURCE = (
    "OVERLAP.md",
    "overlap.py",
    "overlap_check.py",
    "overlap_cases.py",
    "overlap_study.py",
    "limited.py",
    "dispatch.py",
    "device_study.py",
    "alternatives.py",
    "review.py",
)


def settings():
    files = {
        name: sha256((HERE / name).read_bytes().replace(b"\r\n", b"\n")).hexdigest()
        for name in SOURCE
    }
    return dict(**environment(), overlap_hash_lf=files, tolerance=str(TOL))


def inputs():
    for m in SIZES:
        for rho in RATIOS:
            yield f"m{m}_{rho}", m, Q(rho, 100 * m)


def row(name, m, q, sol, ref):
    certify(m, q, sol)
    delta = abs(float(sol.point.z) - ref["value"])
    require(delta < 1e-7 and ref["status"] == "optimal", "Conic reference")
    residual = check_frame(frame(m, sol.point), sol.point, q)
    return dict(
        case=name,
        m=m,
        q=float(q),
        relative=float(q * m),
        lower=float(sol.lower),
        upper=float(sol.upper),
        scaled_gap=float(m * (sol.upper - sol.lower)),
        iterations=len(sol.history),
        conic=ref["value"],
        difference=delta,
        conic_steps=ref["iterations"],
        gram_error=residual,
    )


def path(name, sol):
    return [
        dict(
            case=name,
            iteration=j,
            t=float(t),
            lower=float(lo),
            upper=float(hi),
            gap=float(hi - lo),
        )
        for j, (t, lo, hi) in enumerate(sol.history, 1)
    ]


def one(name, m, q, tables, proofs, timings):
    start = perf_counter()
    sol = solve(m, q)
    elapsed = perf_counter() - start
    ref = cones(m, q)
    timings[name] = dict(bisection=elapsed, reference=perf_counter() - start - elapsed)
    tables["game"].append(row(name, m, q, sol, ref))
    tables["trace"].extend(path(name, sol))
    proofs[name] = dict(
        m=m,
        q=str(q),
        lower=str(sol.lower),
        upper=str(sol.upper),
        price=str(sol.t),
        point={k: str(v) for k, v in vars(sol.point).items()},
        reference=ref,
    )
    return sol


def commands(m, plans):
    for name, u in plans.items():
        for j, values in enumerate(u, 1):
            yield dict(
                m=m,
                plan=name,
                round=j,
                **{
                    f"kw{i + 1}": float(K * values[i]) if i < m else ""
                    for i in range(4)
                },
            )


def generate():
    tables = {k: [] for k in KEYS}
    proofs, cases, timings = {}, {}, {}
    for name, m, q in inputs():
        one(name, m, q, tables, proofs, timings)
    for m in (2, 4):
        ctx, hist = history(m)
        limits = screen(ctx, complete(m))
        kw = headroom(ctx)
        early, _, pct = calendar(m)
        q = (kw[early] / Q(K)) ** 2
        sol = one(f"homes{2 * m + 2}", m, q, tables, proofs, timings)
        plans = orders(m, q, sol.point)
        scores = {k: score(v, kw) for k, v in plans.items()}
        bound = price(m - 1, q, sol.t)
        tables["commands"].extend(commands(m, plans))
        raw, counts, totals = ac(ctx, hist["cap"], plans, scores)
        tables["counts"].extend(counts)
        tables["errors"].extend(totals)
        for name, s in scores.items():
            tables["examples"].append(
                dict(
                    m=m,
                    percent=pct,
                    early=early + 1,
                    plan=name,
                    q=float(q),
                    phi=s["phi"],
                    used=s["budget"],
                    upper=float(bound),
                    refit=s["box"]["value"],
                    pairs=s["box"]["count"],
                    no_private=float(q),
                )
            )
        cases[str(m)] = dict(
            kw=list(map(str, kw)),
            history=hist,
            screen=limits,
            q=str(q),
            bound=str(bound),
            scores=scores,
            plans=plans,
            replay=raw,
        )
    return dict(proofs=proofs, cases=cases, tables=tables), timings


def audit(folder):
    old = load(folder / "environment.json")
    now = settings()
    for name in ("overlap_hash_lf", "pinned", "hash_lf", "tolerance"):
        require(old[name] == now[name], "Changed input or source: " + name)
    data = load(folder / "overlap.json.gz")
    tables = data["tables"]
    for name in KEYS:
        require(
            (folder / f"{name}.csv").read_text(encoding="utf8")
            == csv_text(tables[name]),
            f"Modified {name} table",
        )
    require(
        {k: len(tables[k]) for k in KEYS if k != "trace"}
        == {"game": 62, "examples": 10, "commands": 72, "counts": 204, "errors": 20},
        "Incomplete record",
    )
    expected = list(inputs()) + [
        (f"homes{2 * m + 2}", m, Q(data["cases"][str(m)]["q"])) for m in (2, 4)
    ]
    game, trace = [], []
    for name, m, q in expected:
        sol = solve(m, q)
        rec = data["proofs"][name]
        require(
            str(q) == rec["q"]
            and str(sol.t) == rec["price"]
            and str(sol.lower) == rec["lower"]
            and str(sol.upper) == rec["upper"]
            and rec["point"] == {k: str(v) for k, v in vars(sol.point).items()},
            "Changed scalar certificate",
        )
        game.append(row(name, m, q, sol, rec["reference"]))
        trace.extend(path(name, sol))
    require(game == tables["game"] and trace == tables["trace"], "Trace mismatch")
    for m in (2, 4):
        info = data["cases"][str(m)]
        require(info["history"]["min_slack"] > 0, "Missing witnesses")
        kw = tuple(map(Q, info["kw"]))
        q = Q(info["q"])
        sol = solve(m, q)
        upper = Q(info["bound"])
        require(
            q == (kw[calendar(m)[0]] / Q(K)) ** 2 and upper == price(m - 1, q, sol.t),
            "Certificate inputs",
        )
        plans = orders(m, q, sol.point)
        require(
            list(commands(m, plans)) == [v for v in tables["commands"] if v["m"] == m],
            "Archived commands",
        )
        for card in info["replay"]["cases"]:
            require(
                card["truth"]["truth_in_set"]
                and all(a["ok"] for v in card["methods"].values() for a in v["checks"]),
                "Nonlinear replay validity",
            )
        for name, u in plans.items():
            np.testing.assert_array_equal(u, info["plans"][name])
            np.testing.assert_array_equal(K * u, info["replay"]["commands"][name])
            v = score(u, kw)
            oldv = info["scores"][name]
            for key in ("phi", "cut", "budget", "shift", "min_edge"):
                require(oldv["exact"][key] == v["exact"][key], "Exact recheck")
            dist = Q(v["exact"]["phi"])
            require(dist <= upper, "Impossible value")
            if name == "optimum":
                require(upper - dist < TOL, "Constructed solution misses upper bound")
            if name == "balanced":
                require(
                    q - dist >= 0
                    and q - dist < TOL
                    and not np.any(u[0])
                    and not np.any(u.sum(axis=1)),
                    "No-private optimum",
                )
            if name == "fair":
                e = Q(1, m)
                for col in u.T:
                    energy = sum(Q(float(v)) ** 2 for v in col)
                    require(abs(energy - e) < Q(1, 10**13), "Equal column energies")

                def residual(z):
                    c = m * z - (m - 1) * e
                    return c**2 + (m - 2) * q * c - (m - 1) * q * e

                require(
                    m * dist >= (m - 1) * e
                    and residual(dist - TOL) <= 0 <= residual(dist + TOL),
                    "Best equal-energy guarantee",
                )
            if name in ("mixed", "separate"):
                require(not u[1].sum(), "Joint balance")
                if m == 2:
                    restricted = 2 * q - q * q / (1 - 2 * q)
                    require(0 <= restricted - dist < TOL, "Two-player mixed design")
                elif name == "separate":
                    # Compare to the irrational chord by squaring positive sides.
                    def slack(z):
                        return (m - 1) * (1 - m * z) ** 2 - 4 * (z - q) ** 2

                    require(slack(dist) >= 0 > slack(dist + TOL), "Joint balance bound")
            (summary,) = [
                s for s in tables["examples"] if s["m"] == m and s["plan"] == name
            ]
            require(
                summary["phi"] == v["phi"]
                and summary["used"] == v["budget"]
                and summary["upper"] == float(upper)
                and summary["refit"] == oldv["box"]["value"],
                "Comparison table",
            )
            found = [r for r in tables["errors"] if r["m"] == m and r["plan"] == name]
            require({r["sigma"] for r in found} == {0.00025, 0.0005}, "Noise levels")
            for r in found:
                entries = [
                    e
                    for e in tables["counts"]
                    if all(e[k] == r[k] for k in ("m", "plan", "sigma"))
                ]
                require(
                    r["phi"] == v["phi"]
                    and {e["mask"] for e in entries} == set(range(2**m - 1))
                    and len(entries) == 2**m - 1
                    and all(
                        e["draws"] == 2000
                        and e["wrong"] + e["right"] + e["ties"] == 2000
                        for e in entries
                    )
                    and r["rate"] == (r["wrong"] + r["ties"]) / r["draws"]
                    and all(
                        sum(e[k] for e in entries) == r[k]
                        for k in ("wrong", "right", "ties", "draws")
                    )
                    and r["right"] + r["wrong"] + r["ties"]
                    == r["draws"]
                    == 2000 * (2**m - 1),
                    "Replay accounting",
                )
    return data


def main():
    parser = ArgumentParser(description=__doc__)
    parser.add_argument("folder", type=Path)
    mode = parser.add_mutually_exclusive_group()
    mode.add_argument("--check", action="store_true")
    mode.add_argument("--compare", type=Path)
    args = parser.parse_args()
    folder = args.folder
    if not args.check:
        folder.mkdir(parents=True, exist_ok=False)
        try:
            start = perf_counter()
            save(folder / "environment.json", settings())
            record, times = generate()
            save(folder / "overlap.json.gz", record)
            for k, rows in record["tables"].items():
                (folder / f"{k}.csv").write_text(
                    csv_text(rows), encoding="utf8", newline="\n"
                )
            save(
                folder / "timings.json",
                dict(seconds=times, total=perf_counter() - start),
            )
            record = audit(folder)
            if args.compare:
                require(record == audit(args.compare), "Rerun differs")
        except Exception:
            (folder / "failure.txt").write_text(traceback.format_exc(), encoding="utf8")
            raise
    else:
        record = audit(folder)
    print("Verified", folder, {k: len(v) for k, v in record["tables"].items()})


if __name__ == "__main__":
    with threadpool_limits(limits=1):
        main()
