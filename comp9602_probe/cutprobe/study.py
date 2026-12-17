"""Generate or independently audit the compact COMP9602 study."""

from argparse import ArgumentParser
import csv
from fractions import Fraction as Q
import gzip
from hashlib import sha256
from importlib import metadata
from io import StringIO
import json
from pathlib import Path
import platform
import sys
from time import perf_counter
import traceback

import numpy as np
from scipy.optimize._highspy._core import _Highs
from threadpoolctl import threadpool_limits

from prepare import HERE, check_vendor
from probe.model import to_json
from .design import Cut, path, simplex, solve, upper, worst
from .feeder import history, check, screen, hidden_line, replay, SCALE
from .reference import point_plan, conic, all_pairs


TOL = 1.0e-7
SIZES = (2, 4, 8, 16)
WIDTHS = (Q(0), Q(1, 8), Q(1, 4), Q(3, 8))
MODULES = ("design", "reference", "feeder", "study")


def environment():
    files = [
        HERE / name
        for name in (
            "requirements.txt",
            "config.json",
            "prepare.py",
            "source_lock.json",
            "box_check.py",
            "cutprobe/PROTOCOL.md",
        )
    ] + sorted((HERE / "probe").glob("*.py"))
    files += [HERE / "cutprobe" / (s + ".py") for s in MODULES]
    versions = [
        s.split("==")[0]
        for s in (HERE / "requirements.txt").read_text().splitlines()
        if s
    ]
    return dict(
        pinned=check_vendor(),
        python=sys.version,
        os=platform.platform(),
        scipy_highs=_Highs().version(),
        packages={s: metadata.version(s) for s in versions},
        hash_lf={
            f.relative_to(HERE).as_posix(): sha256(
                f.read_bytes().replace(b"\r\n", b"\n")
            ).hexdigest()
            for f in files
        },
    )


def save(path, obj):
    buf = (
        json.dumps(
            obj,
            default=to_json,
            ensure_ascii=False,
            allow_nan=False,
            indent=None if path.suffix == ".gz" else 2,
        )
        + "\n"
    ).encode()
    with path.open("xb") as stream:
        stream.write(gzip.compress(buf, mtime=0) if path.suffix == ".gz" else buf)


def load(path):
    data = path.read_bytes()
    return json.loads(gzip.decompress(data) if path.suffix == ".gz" else data)


def code(n, close, width):
    return (
        ("ring" if close else "path")
        + str(n)
        + ("" if width >= Q(1, 2) else f"_width{float(width):.3f}")
    )


def settings():
    for m in SIZES:
        for close in [False] if m == 2 else [False, True]:
            yield m, close, Q(15)
    for w in WIDTHS:
        yield 4, False, w


def make_plan(n, close, width, seconds):
    menu = path(n, close=close)
    name = code(n, close, width)
    sol = solve(menu, tol=TOL, width=width)
    seconds[name] = dict(total=sol.seconds, cumulative=sol.elapsed)
    ref = conic(menu, float(width)) if n <= 4 else None
    return dict(
        key=name,
        n=n,
        cycle=close,
        width=str(width),
        x=list(map(str, sol.x)),
        lower=str(sol.lower),
        upper=str(sol.upper),
        trace=sol.trace,
        reference=ref,
        dual=[[h.mask, str(h.b), str(q)] for h, q in sol.active],
    )


def all_sides(m, x, width):
    """Independent verification on the final plan only, by subset sums.

    No graph contraction, no construction of virtual edges. All path and
    ring menus have m solos. With integer efforts on denominator D,
    a candidate value times 2*D*sum(p) is an integer in the wide case.
    """
    from math import lcm

    den = lcm(*(q.denominator for q in x))
    units = [int(q * den) for q in x]
    solo = units[: m.n]
    crossing = units[m.n :]
    total = sum(solo)
    vals = []
    for s in range(1, (1 << m.n) - 1):
        a = sum(k for j, k in enumerate(solo) if (s >> j) & 1)
        w = sum(k for (i, j), k in zip(m.edges, crossing) if ((s >> i) ^ (s >> j)) & 1)
        if width >= Q(1, 2):
            vals.append(w * max(1, total) + 2 * a * (total - a))
        else:
            b = min(width, Q(a, max(1, total)))
            vals.append(
                (w + 2 * a * (1 - b) ** 2 + 2 * (total - a) * b * b) * max(1, total)
            )
    return Q(min(vals), 2 * den * max(1, total))


def check_solution(record):
    n = record["n"]
    menu = path(n, close=record["cycle"])
    w = Q(record["width"])
    x = tuple(map(Q, record["x"]))
    lo, _ = worst(menu, x, w)
    check(lo == all_sides(menu, x, w), "Direct subset audit disagrees with the oracle")
    dual = [(Cut(s, Q(b)), Q(q)) for s, b, q in record["dual"]]
    check(all(c.b <= min(w, Q(1, 2)) for c, q in dual), "Inadmissible trunk shift")
    hi = upper(menu, dual)
    check(
        str(lo) == record["lower"]
        and str(hi) == record["upper"]
        and 0 <= hi - lo <= TOL,
        "Invalid bracket",
    )
    ref = record["reference"]
    if n <= 4:
        check(
            ref["status"] == "optimal"
            and float(lo) - 5.0e-8 <= ref["value"] <= float(hi) + 5.0e-8,
            "SOCP mismatch",
        )
    check(0 <= lo <= Q(1, n), "Singleton bound")
    if record["cycle"] or n == 2:
        check(lo <= Q(1, n) <= hi, "Cycle bound")
    if n == 4 and not record["cycle"] and w >= Q(1, 2):
        check(float(lo) < (np.sqrt(2) - 1) / 2 < float(hi), "Four-node radical")
    hist = record["trace"]
    check(
        hist[-1]["lower"] == float(lo)
        and hist[-1]["upper"] == float(hi)
        and all(
            t["step"] == k + 1 and t["rows"] == n + k and t["lower"] <= t["upper"]
            for k, t in enumerate(hist)
        )
        and all(
            t["upper"] >= r["upper"] and t["lower"] <= r["lower"]
            for t, r in zip(hist, hist[1:])
        ),
        "Iteration history",
    )
    return dict(
        key=record["key"],
        n=n,
        stop="gap",
        maps=(1 << n) - 1,
        rounds=len(hist),
        pivots=sum(t["pivots"] for t in hist),
        lower=float(lo),
        upper=float(hi),
        gap=float(hi - lo),
        solos=sum(float(q) for q in x[:n]),
        reference=ref["value"] if ref else None,
    )


def policies(n, records, h):
    menu = path(n)
    nominal, point = point_plan(menu, h["fit"])
    plans = dict(
        equal=simplex(np.ones(menu.size)),
        solo=simplex([1] * n + [0] * (n - 1)),
        transfers=simplex([0] * n + [1] * (n - 1)),
        fitted=nominal,
        robust=tuple(map(Q, records["path" + str(n)]["x"])),
    )
    if n > 2:
        plans = {k: v + (Q(0),) for k, v in plans.items()}
        plans["ring"] = tuple(map(Q, records["ring" + str(n)]["x"]))
    return plans, point


def checked_rows(n, plans, validation):
    menu = path(n, close=True)
    out = []
    for name, x in plans.items():
        val, cut = worst(menu, x)
        fit = all_pairs(menu, x)
        check(abs(fit["value"] - float(val)) < 5.0e-11, "Unexpected direct refit")
        cards = validation["cases"]
        H = validation["repeats"]
        totals = np.zeros(3, dtype=int)
        freq = []
        for s, row in enumerate(cards):
            t = row["methods"][name]
            counts = np.array(t["counts"])
            check(
                row["mask"] == s
                and min(counts) >= 0
                and sum(counts) == H
                and counts[0] == t["undecided"]
                and t["right"] == counts[s + 1]
                and t["wrong"] == H - counts[0] - t["right"],
                "Count mismatch",
            )
            check(all(z["ok"] for z in t["checks"]), "AC failed")
            totals += [t["right"], t["wrong"], t["undecided"]]
            freq.append((H - t["right"]) / H)
        out.append(
            dict(
                m=n,
                policy=name,
                phi=float(val),
                d2=SCALE * float(val),
                mask=cut.mask,
                b=float(cut.b),
                refit=fit["value"],
                pairs=fit["count"],
                right=int(totals[0]),
                wrong=int(totals[1]),
                unresolved=int(totals[2]),
                denominator=len(cards) * H,
                mean=float(np.mean(freq)),
                worst=max(freq),
            )
        )
    return out


def case_study(n, records):
    ctx, h = history(n)
    menu = path(n, close=True)
    safety = screen(ctx, menu)
    plans, pred = policies(n, records, h)
    # All plans and the history screen are fixed before any AC outcomes are available.
    validation = replay(ctx, h["cap"], menu, plans)
    negative = hidden_line(ctx) if n == 2 else None
    return dict(
        history=h,
        screen=safety,
        point_prediction=pred,
        replay=validation,
        plans={k: list(map(str, v)) for k, v in plans.items()},
        miss=negative,
    )


def checks(data):
    records = data["designs"]
    names = [code(*s) for s in settings()]
    check(list(records) == names, "Missing scenarios")
    summary = [check_solution(records[k]) for k in names]
    comparison = []
    commands = []
    counts = []
    for n in (2, 4):
        case = data["feeders"][str(n)]
        validation = case["replay"]
        x, pred = policies(n, records, case["history"])
        check(
            abs(pred - case["point_prediction"]) < 1e-10
            and {k: list(map(str, v)) for k, v in x.items()} == case["plans"],
            "Different controls",
        )
        comparison += checked_rows(n, x, validation)
        for key, u in validation["commands"].items():
            cmds = np.array(u)
            menu = path(n, close=True)
            expected = menu.profiles() * 3 * np.sqrt(np.asarray(x[key], float))[:, None]
            np.testing.assert_allclose(cmds, expected, atol=1e-12, rtol=0)
            for slot, vals in zip(menu.labels, cmds, strict=True):
                commands.append(
                    dict(
                        m=n,
                        policy=key,
                        slot=slot,
                        **{f"kW_{i + 1}": vals[i] if i < n else "" for i in range(4)},
                    )
                )
        for card in validation["cases"]:
            for key, t in card["methods"].items():
                counts.append(
                    dict(
                        m=n,
                        mask=card["mask"],
                        policy=key,
                        right=t["right"],
                        wrong=t["wrong"],
                        unresolved=t["undecided"],
                    )
                )
    trace = [dict(key=name, **row) for name in names for row in records[name]["trace"]]
    return dict(
        bounds=trace,
        comparison=comparison,
        convergence=summary,
        commands=commands,
        counts=counts,
    )


def csv_text(rows):
    buf = StringIO()
    w = csv.DictWriter(buf, list(rows[0]), lineterminator="\n")
    w.writeheader()
    w.writerows(rows)
    return buf.getvalue()


def audit(folder, full=False):
    data = load(folder / "record.json.gz")
    for name, rows in checks(data).items():
        check(
            csv_text(rows) == (folder / (name + ".csv")).read_text(),
            f"Changed {name}.csv",
        )
    for key in ["hash_lf", "pinned"]:
        check(
            load(folder / "environment.json")[key] == environment()[key],
            f"Source mismatch {key}",
        )
    if full:
        for n in (2, 4):
            fresh = case_study(n, data["designs"])
            check(
                json.loads(json.dumps(fresh, default=to_json))
                == data["feeders"][str(n)],
                "History/AC mismatch",
            )
    return data


def generate(folder, compare=None):
    folder.mkdir(parents=True, exist_ok=False)
    try:
        start = perf_counter()
        seconds = {}
        save(folder / "environment.json", environment())
        records = {code(*s): make_plan(*s, seconds) for s in settings()}
        cases = {str(n): case_study(n, records) for n in (2, 4)}
        save(folder / "record.json.gz", dict(designs=records, feeders=cases))
        data = load(folder / "record.json.gz")
        for key, rows in checks(data).items():
            (folder / (key + ".csv")).write_text(
                csv_text(rows), encoding="utf8", newline="\n"
            )
        save(folder / "timings.json", dict(solve=seconds, total=perf_counter() - start))
        if compare:
            check(audit(compare) == data, "Archived results and rerun differ")
    except Exception:
        (folder / "failure.txt").write_text(traceback.format_exc())
        raise


def main():
    parser = ArgumentParser(description=__doc__)
    parser.add_argument("folder", type=Path)
    flag = parser.add_mutually_exclusive_group()
    flag.add_argument("--check", action="store_true")
    flag.add_argument("--compare", type=Path)
    args = parser.parse_args()
    with threadpool_limits(limits=1):
        if args.check:
            audit(args.folder, full=True)
        else:
            generate(args.folder, args.compare)
    print("Verified", args.folder)


if __name__ == "__main__":
    main()
