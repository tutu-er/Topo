"""Reproduce and verify the priced subset experiments in RANGE.md."""

from argparse import ArgumentParser
from fractions import Fraction as Q
from hashlib import sha256
from pathlib import Path
from time import perf_counter
import traceback

import numpy as np
from threadpoolctl import threadpool_limits

from .feeder import BASE, history
from .overlap_check import exact_game
from .rangegame import premium, probes, solve, uniform_test
from .range_check import certify, raw_score, reference, require
from .study import environment, load, save, csv_text

HERE = Path(__file__).parent
TOL = Q(1, 10**6)
SOURCE = ("rangegame.py", "range_check.py", "range_study.py", "overlap_check.py")
# Besides the two inputs calculated from the histories.
CASES = {
    "two": [1, 16],
    "triple": [1, 1, 4],
    "flat": [1, 1, 1, 1],
    "below": [1, 1, 1, 4],
    "boundary": [1, 1, 1, 5],
    "above": [1, 1, 1, 6],
    "premium": [1, 1, 1, 16],
    "costly": [1, 1, 1, 120],
    "mixed": [1, 2, 3, 16],
    "split": [1, 1, 16, 16],
    "powers": [1, 2, 4, 8, 16, 32],
    "uneven": [2, 5, 7, 19, 22, 30, 37, 51],
    "large": [1] * 9 + [70],
}
WIDTHS = (Q(0), Q(1, 8), Q(1, 4), Q(1, 3), Q(2, 5), Q(1, 2), Q(1), Q(3))
KEYS = ("inputs", "wide", "widths", "pairs", "trace")


def settings():
    files = {
        name: sha256((HERE / name).read_bytes().replace(b"\r\n", b"\n")).hexdigest()
        for name in SOURCE
    }
    return dict(**environment(), range_hash_lf=files, tolerance=str(TOL))


def feeders():
    sources = {}
    for m in (2, 4):
        ctx, hist = history(m)
        _, h, _, _, _, controls, meter = ctx
        kw = np.asarray([h.p[i] * BASE for i in controls])
        sources[f"homes{2 * (m + 1)}"] = dict(
            history=hist, meter=meter, kw=kw, prices=(kw.max() / kw) ** 2
        )
    return sources


def cases(sources):
    return {**CASES, **{k: d["prices"] for k, d in sources.items()}}


def run(name, c, start):
    path = []

    def record(k, low, high, avg, lo, hi):
        path.append(
            dict(
                case=name,
                start=start,
                step=k,
                low=low,
                high=high,
                avg=avg,
                lower=lo,
                upper=hi,
                gap=hi / lo - 1,
            )
        )

    ans = solve(c, start=start, rtol=float(TOL), record=record)
    require(ans.status == "tolerance", "Iteration limit")
    return ans, path


def proof(c, ans):
    audit = certify(c, ans.edges, ans.weights, ans.witness)
    require(audit["gap"] <= TOL, "Unverified cost bracket")
    return {k: str(v) for k, v in audit.items()}


def ref_key(name, width):
    return name + ("_sdp" if width is None else "_box_" + str(width))


def generate():
    times, refs, solutions = {}, {}, {}
    sources = feeders()

    def compare(name, c, width):
        key = ref_key(name, width)
        if key not in refs:
            r = reference(np.asarray(c), None if width is None else float(width))
            times[key] = r.pop("seconds")
            refs[key] = r

    for name, c in cases(sources).items():
        for init in ("uniform", "price"):
            k = name + "_" + init
            now = perf_counter()
            ans, _ = run(name, c, init)
            times[k] = perf_counter() - now
            solutions[k] = dict(
                edges=ans.edges,
                weights=ans.weights,
                witness=ans.witness,
                proof=proof(c, ans),
            )
        compare(name, c, None)
        if len(c) <= 4:
            compare(name, c, Q(1))
    for width in WIDTHS:
        compare("premium", CASES["premium"], width)
    return dict(sources=sources, refs=refs, solutions=solutions), times


def check_ref(ref, estimate):
    require(ref["status"] == "optimal" and ref["margin"] > -2e-6, "Reference failed")
    err = abs(ref["value"] / estimate - 1)
    require(err < 2e-6, "Solver mismatch")
    return err


def compare_one(tables, data, name, c, init):
    m = len(c)
    ans, path = run(name, c, init)
    tables["trace"].extend(path)
    rec = data["solutions"][name + "_" + init]
    for k in ("edges", "weights", "witness"):
        np.testing.assert_array_equal(rec[k], getattr(ans, k))
    cert = proof(c, ans)
    require(rec["proof"] == cert, "Changed exact certificate")
    lo, hi, gap, scale = (Q(cert[k]) for k in ("lower", "upper", "gap", "scale"))
    equal = 2 * (m - 1) * np.mean(c)
    if uniform_test(c) >= 0:
        target = sum(Q(float(v)) for v in c) * 2 * (m - 1) / m
        require(lo <= target <= hi, "Equal cost check")
    else:
        require(hi < equal, "Check price gain")
    if np.all(c[:-1] == 1) and c[-1] >= 1:
        value = premium(m, c[-1], 1).cost
        require(float(lo) - 1e-10 <= value <= float(hi) + 1e-10, "Closed form")
    ref = data["refs"][ref_key(name, None)]
    err = check_ref(ref, float(hi))
    box = boxerr = common = score = count = ""
    g = ans.edges * float(scale)
    if m <= 4:
        u = probes(m, g)
        raw = raw_score(u, 1)
        score, count = raw.min(), len(raw)
        require(abs(score - 1) <= 1e-10, "Independent box fit")
        old = exact_game(u)
        require(old["cut"] == old["phi"] and old["count"] == count, "Common gain")
        common = float(old["cut"])
        full = data["refs"][ref_key(name, Q(1))]
        boxerr = check_ref(full, float(hi))
        box = full["value"]
    tables["wide"].append(
        dict(
            case=name,
            m=m,
            start=init,
            steps=ans.steps,
            lower=float(lo),
            upper=float(hi),
            gap=float(gap),
            equal=equal,
            test=uniform_test(c),
            sdp=ref["value"],
            sdp_diff=err,
            box=box,
            box_diff=boxerr,
            fit=score,
            count=count,
            common=common,
        )
    )
    if init == "price":
        i, j = np.triu_indices(m, 1)
        for a, b, v, w in zip(i, j, g, ans.weights, strict=True):
            tables["pairs"].append(dict(case=name, i=a + 1, j=b + 1, edge=v, weight=w))


def frontier(data):
    c = np.array(CASES["premium"])
    i, j = np.triu_indices(4, 1)
    for width in WIDTHS:
        d = float(width)
        sol = premium(4, 16, d)
        g = np.where(j == 3, sol.premium_edge, sol.ordinary_edge)
        opt = probes(4, g)
        equal = probes(4, np.ones(6) * sol.equal_cost / 57)
        r = data["refs"][ref_key("premium", width)]
        err = check_ref(r, sol.cost)
        for u, cost in ((opt, sol.cost), (equal, sol.equal_cost)):
            require(abs((u**2).sum(0) @ c - cost) < 1e-11, "Cost mismatch")
            require(abs(raw_score(u, d).min() - 1) < 1e-10, "Frontier miss")
        yield dict(
            width=str(width),
            cost=sol.cost,
            equal=sol.equal_cost,
            cheap=sol.ordinary_edge,
            premium=sol.premium_edge,
            level=sol.level,
            box=r["value"],
            difference=err,
            steps=r["steps"],
        )


def summaries(data):
    tables = {k: [] for k in KEYS}
    for name, c in cases(data["sources"]).items():
        c = np.asarray(c, dtype=float)
        hist = data["sources"].get(name)
        if hist:
            kw = np.asarray(hist["kw"])
            np.testing.assert_array_equal(c, (kw.max() / kw) ** 2)
            require(
                hist["history"]["min_slack"] > 0
                and len(hist["history"]["records"]) == 2 ** len(c) - 1,
                "Missing labels",
            )
        for i, v in enumerate(c):
            tables["inputs"].append(
                dict(
                    case=name,
                    m=len(c),
                    member=i + 1,
                    noon_kw=hist["kw"][i] if hist else "",
                    cost=v,
                )
            )
        for init in ("uniform", "price"):
            compare_one(tables, data, name, c, init)
    tables["widths"] = list(frontier(data))
    return tables


def audit(folder):
    env = load(folder / "environment.json")
    fresh = settings()
    for k in ("range_hash_lf", "hash_lf", "tolerance", "pinned"):
        require(fresh[k] == env[k], "Changed code or inputs: " + k)
    data = load(folder / "record.json.gz")
    tables = summaries(data)
    for key in KEYS:
        require(
            csv_text(tables[key]) == (folder / f"{key}.csv").read_text(encoding="utf8"),
            "Changed table " + key,
        )
    return data, tables


def main():
    parser = ArgumentParser(description=__doc__)
    parser.add_argument("folder", type=Path)
    modes = parser.add_mutually_exclusive_group()
    modes.add_argument("--check", action="store_true")
    modes.add_argument("--compare", type=Path)
    args = parser.parse_args()
    folder = args.folder
    if not args.check:
        folder.mkdir(parents=True, exist_ok=False)
        try:
            now = perf_counter()
            save(folder / "environment.json", settings())
            record, times = generate()
            save(folder / "record.json.gz", record)
            for k, rows in summaries(record).items():
                (folder / f"{k}.csv").write_text(
                    csv_text(rows), encoding="utf8", newline="\n"
                )
            save(
                folder / "timings.json", dict(seconds=times, total=perf_counter() - now)
            )
            if args.compare:
                require(audit(folder) == audit(args.compare), "Rerun differs")
        except Exception:
            (folder / "failure.txt").write_text(traceback.format_exc(), encoding="utf8")
            raise
    data, tables = audit(folder)
    print(
        "Verified",
        folder,
        {k: len(v) for k, v in tables.items()},
        "references",
        len(data["refs"]),
    )


if __name__ == "__main__":
    with threadpool_limits(limits=1):
        main()
