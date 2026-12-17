"""Reproduce the revised six- and ten-home study. Use a fresh output directory."""

from argparse import ArgumentParser
from fractions import Fraction as Q
from hashlib import sha256
import json
from math import sqrt
from pathlib import Path
from time import perf_counter
import traceback

import numpy as np
from threadpoolctl import threadpool_limits

from .alternatives import centered
from .design import Cut
from .dispatch import ReusedSlots, split_slots
from .feeder import (
    BASE,
    DELTA,
    K,
    NOISE,
    PS,
    READINGS,
    TRIALS,
    check,
    decide,
    hidden_line,
    history,
    replay,
    screen,
)
from .limited import (
    benchmark,
    complete,
    cost_limits,
    equal,
    nominal,
    solve,
    transfers,
    upper,
    value,
)
from .reference import all_pairs, groups
from .study import csv_text, environment, load, save


HERE = Path(__file__).resolve().parent
EXTRA = (
    "alternatives.py",
    "DEVICE.md",
    "dispatch.py",
    "limited.py",
    "device_study.py",
    "review.py",
)
KEYS = ("designs", "actions", "errors", "counts")
REPLAY = (50, 60, 100)


def settings():
    info = environment()
    info["device_hash_lf"] = {
        s: sha256((HERE / s).read_bytes().replace(b"\r\n", b"\n")).hexdigest()
        for s in EXTRA
    }
    return info


def exposure(m, eta, baseline, room):
    menu = complete(m)
    kw = [min(a, b * Q(eta, 100)) for a, b in zip(room, baseline, strict=True)]
    return menu, kw, cost_limits(menu, kw, K)


def plan(menu, cap, theta):
    m = menu.n
    opt = solve(menu, cap)
    ref = benchmark(menu, cap)
    check(
        float(opt.lower) - 2.0e-8 <= ref <= float(opt.upper) + 2.0e-8,
        "Full-pair dual mismatch",
    )
    fitted, pred = nominal(menu, cap, theta)
    plans = dict(
        equal=equal(cap),
        transfers=transfers(menu, cap),
        solos=equal(cap[:m]) + (Q(0),) * len(menu.edges),
        fitted=fitted,
        robust=opt.x,
    )
    scores = {}
    for name, x in plans.items():
        check(
            sum(x) <= 1 and all(0 <= u <= v for u, v in zip(x, cap, strict=True)),
            "Infeasible design",
        )
        phi, side = value(menu, x)
        fit = all_pairs(menu, x)
        check(abs(fit["value"] - float(phi)) < 5.0e-11, "Direct bounded refits")
        check(phi <= opt.upper and phi == side.value(menu, x), "Bounds or witness")
        scores[name] = dict(
            phi=float(phi),
            pair=fit["pair"],
            refit=fit["value"],
            mask=side.mask,
            shift=str(side.b),
            used=float(sum(x)),
        )
    return plans, scores, opt, ref, pred


def responses(ctx, hist, menu, plans, limits, split=None):
    """The AC draws are paired across all schedules, including the spare-slot test."""
    full = replay(ctx, hist["cap"], menu, plans)
    if split is not None:
        slots, spend = split
        added = replay(ctx, hist["cap"], slots, {"reuse": spend})
        full["commands"].update(added["commands"])
        for dst, src in zip(full["cases"], added["cases"], strict=True):
            dst["methods"].update(src["methods"])
    for name, command in full["commands"].items():
        peak = np.abs(command).max(axis=0)
        check(np.all(peak <= np.asarray(limits, float)), "Actuator or export limit")
        check(sum(Q(float(v)) ** 2 for v in command.ravel()) <= 9, "Total cost")
        if name == "reuse":
            check(
                abs(
                    all_pairs(ReusedSlots(command / K), np.ones(len(command)))["value"]
                    - 1 / menu.n
                )
                < 1e-11,
                "Repeated transfers changed the distance",
            )
    check(full["truth_in_history"] == 2**menu.n - 1, "True fits failed history screen")
    return full


def count_rows(ctx, eta, data):
    """Reconstruct both standard deviations from one sample of standardized errors."""
    case, _, trees, _, _, controls, meter = ctx
    m = len(controls)
    hardware = case.simulator.meters.base
    gain = np.r_[hardware.v0_gain, hardware.v_gain[meter]]
    for card in data["cases"]:
        mask = card["mask"]
        rng = np.random.default_rng([NOISE, 31, m, mask])
        size = (TRIALS, 2, complete(m).size, 2)
        g = rng.standard_normal(size) / sqrt(READINGS)
        chi = rng.chisquare(READINGS - 1, size) / READINGS
        for std in (PS.sigma_v / 2, PS.sigma_v):
            factors = (1 + gain + std * g) ** 2 + std**2 * chi
            for name, method in card["methods"].items():
                v = factors * method["voltage2"]
                delta = v[..., 0] - v[..., 1]
                y = (delta[:, 0] - delta[:, 1]) / (2 * DELTA)
                pred = decide(y, data["commands"][name])
                if std == PS.sigma_v:
                    np.testing.assert_array_equal(
                        np.bincount(pred + 1, minlength=len(trees) + 1),
                        method["counts"],
                    )
                right = int((pred == mask).sum())
                ties = int((pred < 0).sum())
                yield dict(
                    m=m,
                    percent=eta,
                    mask=mask,
                    sigma=std,
                    plan=name,
                    draws=TRIALS,
                    right=right,
                    wrong=TRIALS - right - ties,
                    ties=ties,
                )


def errors(rows, plans, scores):
    first = rows[0]
    m = first["m"]
    for std in (PS.sigma_v / 2, PS.sigma_v):
        for name in plans:
            subset = [e for e in rows if e["plan"] == name and e["sigma"] == std]
            check(len(subset) == 2**m - 1, "Incomplete replay")
            right, wrong, ties = [
                sum(e[k] for e in subset) for k in ("right", "wrong", "ties")
            ]
            total = TRIALS * len(subset)
            check(right + wrong + ties == total, "Trial total")
            yield dict(
                m=m,
                percent=first["percent"],
                sigma=std,
                plan=name,
                phi=scores[name]["phi"] if name != "reuse" else 1 / m,
                draws=total,
                right=right,
                wrong=wrong,
                ties=ties,
                rate=(wrong + ties) / total,
                worst=max((e["wrong"] + e["ties"]) / TRIALS for e in subset),
            )


def geometry():
    """Explain the archived seven-action comparison at the *exact* analytic plans."""
    from .design import path

    menu = path(4)
    h = (sqrt(2) - 1) / 2
    P = 1 - 2 * h
    q = 1 / sqrt(8)
    c, d = 2 * P * q * q, 2 * P * (q - 0.25)
    symmetric = np.array([h, P / 2 - h, P / 2 - h, h, c, d, c])
    summary = {}
    for name, x in (("equal", np.ones(7) / 7), ("robust", symmetric)):
        A = centered(menu.profiles() * np.sqrt(x)[:, None])
        G = groups(4) @ A.T
        pair = ((G[:, None, :] - G[None, :, :]) ** 2).sum(-1)[np.triu_indices(15, k=1)]
        trace = float((A**2).sum())
        check(abs(pair.mean() - 4 * trace / 7) < 1e-12, "Centered distance identity")
        summary[name] = dict(
            minimum=float(pair.min()),
            mean=float(pair.mean()),
            trace=trace,
            pairs=len(pair),
            tight=int((pair <= pair.min() + 1e-12).sum()),
            near_flat=int(((G[1:] ** 2).sum(axis=1) <= pair.min() + 1e-12).sum()),
        )
    return summary


def generate():
    tables = {k: [] for k in KEYS}
    cases = {}
    timings = {}
    for m in (2, 4):
        ctx, hist = history(m)
        case, h, _, _, _, controls, _ = ctx
        menu = complete(m)
        mean = [Q(float(h.p[i])) * Q(BASE) for i in controls]
        room = [
            min(Q(float(h.inputs.room_down[i])), Q(float(h.inputs.room_up[i])))
            * Q(BASE)
            for i in controls
        ]
        limits = screen(ctx, menu)
        noon = case.inputs.history["P"][12::24, controls] * BASE
        np.testing.assert_allclose(
            noon.mean(0), [float(v) for v in mean], atol=1.0e-12, rtol=0
        )
        runs = {}
        for eta in (100,) if m == 2 else range(50, 101, 5):
            menu, kw, cap = exposure(m, eta, mean, room)
            plans, scores, opt, ref, pred = plan(menu, cap, hist["fit"])
            timings[f"{m}_{eta}"] = opt.seconds
            target = (Q(0),) * m + (Q(1, len(menu.edges)),) * len(menu.edges)
            slots, split = split_slots(menu, target, cap)
            tables["designs"].append(
                dict(
                    m=m,
                    percent=eta,
                    weak_kw=float(min(kw)),
                    total_limits=float(sum(cap)),
                    budget=float(sum(opt.x)),
                    solos=float(sum(opt.x[:m])),
                    phi=float(opt.lower),
                    ub=float(opt.upper),
                    gap=float(opt.upper - opt.lower),
                    conic=opt.conic_value,
                    reference=ref,
                    cones=opt.cuts,
                    iterations=opt.iterations,
                    status=opt.status,
                    equal=scores["equal"]["phi"],
                    fitted=scores["fitted"]["phi"],
                    prediction=pred,
                    individual=scores["solos"]["phi"],
                    transfers=scores["transfers"]["phi"],
                    equal_pair_slots=slots,
                )
            )
            for name, x in plans.items():
                for j, (label, cost, bound) in enumerate(
                    zip(menu.labels, x, cap, strict=True)
                ):
                    tables["actions"].append(
                        dict(
                            m=m,
                            percent=eta,
                            plan=name,
                            slot=label,
                            cost=float(cost),
                            cap=float(bound),
                            kw=K * sqrt(float(cost) / (1 if j < m else 2)),
                        )
                    )
            d = dict(
                kw=list(map(str, kw)),
                caps=list(map(str, cap)),
                lower=str(opt.lower),
                upper=str(opt.upper),
                proposal=list(map(str, opt.candidate)),
                proof=[[s.mask, str(s.b), str(w)] for s, w in opt.proof],
                plans={n: list(map(str, x)) for n, x in plans.items()},
                scores=scores,
            )
            if eta in REPLAY:
                reuse = split if slots > len(menu.edges) else None
                data = responses(ctx, hist, menu, plans, kw, reuse)
                d["replay"] = data
                counts = list(count_rows(ctx, eta, data))
                tables["counts"].extend(counts)
                tables["errors"].extend(errors(counts, data["commands"], scores))
            runs[str(eta)] = d
        cases[str(m)] = dict(
            noon=noon,
            screen=limits,
            history=hist,
            designs=runs,
            invisible=hidden_line(ctx) if m == 2 else None,
        )
    return dict(cases=cases, path_geometry=geometry(), tables=tables), timings


def audit(folder):
    info = settings()
    previous = load(folder / "environment.json")
    for key in ["pinned", "hash_lf", "device_hash_lf"]:
        check(info[key] == previous[key], f"Code or inputs changed: {key}")
    data = load(folder / "device.json.gz")
    for key in KEYS:
        check(
            (folder / (key + ".csv")).read_text(encoding="utf8")
            == csv_text(data["tables"][key]),
            f"Changed {key}",
        )
    for row in data["tables"]["designs"]:
        m = row["m"]
        item = data["cases"][str(m)]["designs"][str(row["percent"])]
        menu = complete(m)
        cap = tuple(map(Q, item["caps"]))
        x = tuple(map(Q, item["plans"]["robust"]))
        proof = [(Cut(j, Q(b)), Q(w)) for j, b, w in item["proof"]]
        lo, hi = value(menu, x)[0], upper(menu, cap, proof)
        check(
            sum(x) <= 1 and all(0 <= a <= b for a, b in zip(x, cap, strict=True)),
            "Stored allocation",
        )
        check(
            str(lo) == item["lower"]
            and str(hi) == item["upper"]
            and 0 <= hi - lo <= Q(1, 10**7),
            "Stored bracket",
        )
        check(row["phi"] == float(lo) and row["ub"] == float(hi), "Recorded value")
        check(
            abs(float(lo) - row["reference"]) < 2.0e-8
            and abs(float(lo) - row["conic"]) <= 1.0e-7,
            "Reference values",
        )
    return data


def main():
    parser = ArgumentParser(description=__doc__)
    parser.add_argument("folder", type=Path)
    mode = parser.add_mutually_exclusive_group()
    mode.add_argument("--compare", type=Path)
    mode.add_argument("--check", action="store_true")
    args = parser.parse_args()
    folder = args.folder
    if args.check:
        data = audit(folder)
    else:
        folder.mkdir(parents=True, exist_ok=False)
        try:
            start = perf_counter()
            save(folder / "environment.json", settings())
            record, timings = generate()
            save(folder / "device.json.gz", record)
            for key, rows in record["tables"].items():
                (folder / (key + ".csv")).write_text(
                    csv_text(rows), encoding="utf8", newline="\n"
                )
            save(
                folder / "timings.json",
                dict(solves=timings, total=perf_counter() - start),
            )
            data = audit(folder)
            if args.compare:
                check(data == audit(args.compare), "Records differ")
        except Exception:
            (folder / "failure.txt").write_text(traceback.format_exc(), encoding="utf8")
            raise
    print("Verified", folder, {k: len(v) for k, v in data["tables"].items()})
    print(json.dumps(data["path_geometry"], indent=2))


if __name__ == "__main__":
    with threadpool_limits(limits=1):
        main()
