"""A separate nonlinear check at a common energy. No AC data enter the optimizer.

Use --export in the pinned Topo checkout to regenerate the bundled AC records.
The portable run needs only those records and the two history files.
"""

import argparse
from dataclasses import replace
import json
from pathlib import Path
from math import sqrt

import numpy as np

from silent.history import data, local_centers
from .model import Game, solve
from .policy import Plan, Decoder, uniform_share
from .reference import masks
from .study import write_json, write_csv
from .point import fitted, forecast


READINGS = 1800
RUNS = 2000
SEED = 20261218
DELTA = 1.5e-4
SD_V = 0.0005
SIGMA = 2 * 1.02**2 * SD_V / (sqrt(2 * READINGS) * DELTA)
SOURCE = Path(__file__).with_name("ac_inputs.json")


def plans(case, recorded=None):
    """All six plans pay the tagged minimum and use k pairs of signed commands."""
    k = len(case["inside"])
    game = Game.with_cap(k, 3)
    tagged = Plan.tagged(solve(game), sigma=SIGMA)
    blind = replace(Plan.untagged(game, sigma=SIGMA), energy=tagged.energy)
    p = game.single()[1]
    column, check = forecast(case, game, recorded)
    x0 = uniform_share(k, 1, 1)
    old_dense = replace(tagged, share=x0).inputs
    v = (-1.0) ** np.arange(k)
    old_pair = sqrt(tagged.energy) * (sqrt(x0) + sqrt(1 - x0) * np.outer(v, v)) / k
    u = np.tile(column[:, None], (1, k)) * sqrt(tagged.energy / k)
    one = np.zeros_like(u)
    one[:p] = sqrt(tagged.energy / (k * p))
    return (
        tagged,
        blind,
        dict(
            tagged=tagged.inputs,
            blind=blind.inputs,
            single=one,
            point=u,
            old_pair=old_pair,
            old_dense=old_dense,
        ),
        check,
    )


def export_ac(path):
    """Export paired voltage magnitudes from the original nonlinear power flow."""
    from cutprobe.feeder import history, topo, K, BASE, physical, truth_audit
    from prepare import REV, check_vendor

    check_vendor()
    result = {}
    for k in (2, 4):
        h = 2 * k + 2
        case = data(h)
        if REV != case["revision"] or BASE != 200 or K != 3:
            raise ArithmeticError("Input revision or base mismatch")
        (_, _, commands, fit) = plans(case)
        (base, hist, trees, members, group, _, _), _ = history(k)
        m = case["mask"]
        # Give each new active device the same hypothetical bidirectional 3 kW room.
        room = np.zeros(h)
        room[case["controls"]] = K / BASE
        inp = replace(hist.inputs, group=group(m), room_up=room, room_down=room)
        info = replace(hist, inputs=inp, trees=(trees[0], trees[m]))
        rows = []
        for label in (0, 1):
            config = replace(
                base.simulator.f,
                shared=members(m) if label else (),
                r_shared=0.004 if label else 0.0,
            )
            sim = topo.Simulator(config)
            sample = replace(base, simulator=sim, inputs=inp)
            truth = truth_audit(sample, info, case["cap"])
            if truth["label"] != label:
                raise ArithmeticError("Incorrect AC candidate")
            meter = sim.meters.base
            if meter.v_noise != SD_V:
                raise ArithmeticError("Meter standard deviation changed")
            batch = {}
            for name, u in commands.items():
                power = np.zeros((k, h))
                power[:, case["controls"]] = u.T * K / BASE
                rec = physical(sample, info, np.vstack((power, -power)))
                v = rec.voltages[:, 1 + np.asarray(case["meters"])].reshape(2, k, k + 1)
                batch[name] = dict(probe=u, voltages=v, checks=rec.checks)
            rows.append(
                dict(
                    label=label,
                    truth=truth,
                    gain=meter.v_gain[case["meters"]],
                    methods=batch,
                )
            )
        result[str(h)] = dict(
            revision=REV,
            hour=inp.hour,
            controls=case["controls"],
            rows=rows,
            forecast=fit,
            op=dict(p=info.p, q=info.q, v0sq=info.v0sq),
        )
    write_json(path, result)


def policies(case, w, tagged, blind, commands):
    """Refit the reader for the actual mask in all tagged comparisons."""
    k = len(w)
    p = tagged.game.single()[1]
    tests = {"tagged": tagged.decode(w), "blind": blind.decode()}
    a = w[p:].sum()
    r = np.zeros(k + 1)
    r[p:k] = w[p:] / (1 + a)
    r[-1] = -a / (1 + a)
    single = np.outer(r, commands["single"].sum(axis=0))
    point = np.vstack((fitted(case) @ commands["point"], np.zeros((1, k))))
    sw = np.r_[w, 1.0][:, None]
    point = sw * (point - (sw * point).sum(axis=0) / sw.sum())
    for key, v in (("single", single), ("point", point)):
        d = sqrt(np.sum(v**2 / sw))
        tests[key] = Decoder(
            commands[key], v / d, d, d / 2 + 2 * SIGMA**2 / d, np.zeros(k)
        )
    # The two older inputs receive new, mask-specific decoders.
    for name in ("old_pair", "old_dense"):
        u = commands[name]
        x = u @ u.T
        a = np.diag(w) - np.outer(w, w) / (1 + w.sum())
        fit = np.linalg.solve(a * x, a.sum(axis=1) * x.sum(axis=1))
        if np.max(np.abs(fit)) > 4:
            raise ArithmeticError("Fit not verified by the inner history box")
        diff = np.vstack((u.sum(axis=0) - fit[:, None] * u, np.zeros((1, k))))
        v = sw * (diff - (sw * diff).sum(axis=0) / sw.sum())
        d = sqrt(np.sum(v**2 / sw))
        tests[name] = Decoder(u, v / d, d, d / 2 + 2 * SIGMA**2 / d, fit)
    return tests


def linear_box(case, op, j, u):
    """Conservative fixed-point voltage screen over the entire impedance box."""
    h = case["homes"]
    tree = case["trees"][j]
    z = np.array([[int(i in f) for i in range(h)] for f in tree["family"]])
    vmin = vmax = op["v0sq"]
    peak = 0.0
    for command in np.r_[u.T, -u.T]:
        p = np.array(op["p"])
        p[case["controls"]] += command * case["step_kw"] / case["base_kw"]
        q = np.asarray(op["q"])
        peak = max(peak, float(np.hypot(p.sum(), q.sum())))
        coeff = np.c_[z.T * (z @ p), z.T * (z @ q)]
        left = coeff * tree["lo"]
        right = coeff * tree["hi"]
        vmin = min(vmin, op["v0sq"] - np.max(np.maximum(left, right).sum(axis=1)))
        vmax = max(vmax, op["v0sq"] - np.min(np.minimum(left, right).sum(axis=1)))
    if not (
        0.96**2 + 1.0e-10 <= vmin <= vmax <= 1.035**2 - 1.0e-10
        and peak < 1 - 1.0e-10
        and abs(u).max() < 1 - 1.0e-10
    ):
        raise ArithmeticError(
            "Outer impedance box failed the fixed operating-point screen"
        )
    return dict(
        vmin=f"{sqrt(vmin):.9f}",
        vmax=f"{sqrt(vmax):.9f}",
        peak=f"{peak:.9f}",
        max_kw=f"{abs(u).max() * case['step_kw']:.9f}",
    )


def simulate(raw):
    rows = []
    for homes in (6, 10):
        case = data(homes)
        src = raw[str(homes)]
        tagged, blind, commands, fit = plans(case, src["forecast"]["direction"])
        k = tagged.game.k
        if src["revision"] != case["revision"] or src["controls"] != case["controls"]:
            raise ArithmeticError("AC manifest disagrees with the design")
        np.testing.assert_array_equal(fit["direction"], src["forecast"]["direction"])
        patterns = masks(tagged.game)
        center = np.array(local_centers(case)) / case["unit_mohm"]
        for j, record in enumerate(src["rows"]):
            if j != record["label"] or j != record["truth"]["label"]:
                raise ArithmeticError("AC class mismatch")
            out = {key: [] for key in commands}
            for i, w in enumerate(patterns):
                rng = np.random.default_rng([SEED, homes, j, i])
                loc = np.asarray(record["gain"])
                sd = SD_V / np.sqrt(np.r_[w, 1])
                shape = (RUNS, 2, k, k + 1)
                normals = rng.normal(size=shape) / sqrt(READINGS)
                scatter = rng.chisquare(READINGS - 1, size=shape) / READINGS
                multiplier = (1 + loc + sd * normals) ** 2 + sd**2 * scatter
                draw = rng.uniform(size=RUNS)
                for name, test in policies(case, w, tagged, blind, commands).items():
                    state = record["methods"][name]
                    np.testing.assert_allclose(
                        state["probe"], test.probe, atol=1e-14, rtol=0
                    )
                    np.testing.assert_allclose(
                        np.sum(test.probe**2), tagged.energy, atol=1e-14, rtol=0
                    )
                    np.testing.assert_allclose(test.score.sum(axis=0), 0, atol=1e-12)
                    v2 = multiplier * np.square(state["voltages"])
                    # Source voltage cancels, so only the negative change of V^2 is needed.
                    y = (v2[:, 1] - v2[:, 0]).transpose(0, 2, 1) / (2 * DELTA)
                    if name == "point":
                        y[:, :k] -= center[:, None] * test.probe
                    s = np.sum(test.score * y, axis=(1, 2)) - test.threshold
                    prob = np.clip(0.5 + s / test.width, 0, 1)
                    np.testing.assert_allclose(
                        prob[0], test.probability(y[0]), atol=1e-12
                    )
                    out[name].append((draw < prob) != j)
            for name, trials in out.items():
                mistakes = np.sum(trials, axis=1).tolist()
                diff = np.array(trials, dtype=int) - np.array(out["tagged"], dtype=int)
                # Independent strata, common random numbers within each stratum.
                variance_sum = RUNS * np.sum(np.var(diff, axis=1, ddof=1))
                n = RUNS * len(mistakes)
                errors = sum(mistakes)
                ok = sum(
                    int(check["ok"]) for check in record["methods"][name]["checks"]
                )
                rows.append(
                    dict(
                        homes=homes,
                        label=j,
                        method=name,
                        masks=len(mistakes),
                        n=n,
                        right=n - errors,
                        wrong=errors,
                        method_only=int(np.sum(diff > 0)),
                        tagged_only=int(np.sum(diff < 0)),
                        paired_count_variance=f"{variance_sum:.10f}",
                        undecided=0,
                        max_mask_errors=max(mistakes),
                        errors_by_mask=" ".join(map(str, mistakes)),
                        realized_energy=f"{tagged.energy:.10f}",
                        checks=2 * k,
                        passed=ok,
                        history_truth=record["truth"]["truth_in_set"],
                        **linear_box(case, src["op"], j, commands[name]),
                    )
                )
    return rows


def main():
    p = argparse.ArgumentParser(description=__doc__)
    p.add_argument(
        "file", type=Path, help="CSV output, or AC JSON output when exporting"
    )
    p.add_argument("--export", action="store_true", help="requires original project")
    args = p.parse_args()
    if args.export:
        export_ac(args.file)
    else:
        rows = simulate(json.loads(SOURCE.read_text(encoding="utf8")))
        write_csv(args.file, rows)
        for z in rows:
            print(
                z["homes"],
                z["label"],
                z["method"],
                z["wrong"],
                "/",
                z["n"],
                "truth",
                z["history_truth"],
                "ops",
                z["passed"],
                "/",
                z["checks"],
            )


if __name__ == "__main__":
    main()
