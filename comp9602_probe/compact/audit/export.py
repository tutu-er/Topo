"""Regenerate the tables in results/ with 'python -m audit.export'. NumPy only."""

import csv
from pathlib import Path

import numpy as np

from robust import early, probes, solve, weights

OUT = Path(__file__).resolve().parents[1] / "results"
RULES = ("fixed", "meter", "pair")


def save(name, records):
    with (OUT / f"{name}.csv").open("w", newline="", encoding="utf8") as f:
        writer = csv.DictWriter(f, fieldnames=list(records[0]), lineterminator="\n")
        writer.writeheader()
        writer.writerows(records)


def energy(sd, x):
    """Directly evaluate the raw reading coefficients after refitting pair weights."""
    U = probes(len(sd), x)
    Z = weights(sd, x)
    W = np.linalg.solve(U, Z.T).T
    variance = np.sum((np.array(sd)[:, None] * W) ** 2) + np.sum(W.sum(axis=0) ** 2)
    return 16 * variance


def case(k, tau, traces):
    sd = [1] * (k // 2) + [tau] * (k // 2)
    row = dict(homes=2 * k + 2, k=k, tau=tau)
    for rule in RULES:
        x, bounds = solve(sd, rule)
        row[rule] = 16 * bounds[-1, 1]
        row["x_" + rule] = x
        for j, (lo, hi) in enumerate(bounds):
            traces.append(
                dict(
                    k=k,
                    tau=tau,
                    rule=rule,
                    update=j,
                    low=lo,
                    high=hi,
                    gap=(hi - lo) / lo,
                )
            )
    fixed, meter, pair = (row[r] for r in RULES)
    columns = weights(sd, x).sum(axis=0)
    U, W, value = early(sd)
    # With a single trial, each lateral either listens or moves. Choose
    # the most precise d listeners, then share the energy across k-d inputs.
    d = np.arange(1, k)
    D = np.cumsum(np.sort(1 / np.square(sd))[::-1])[:-1]
    single = 16 * (1 + 1 / D) / (k - d)
    row.update(
        updates=len(bounds) - 1,
        one_update=16 * bounds[1, 1],
        one_bound_pct=100 * (bounds[1, 1] - bounds[1, 0]) / bounds[1, 0],
        one_excess_pct=100 * (16 * bounds[1, 1] / pair - 1),
        separate=energy(sd, 1 / k),
        same_split=energy(sd, row["x_fixed"]),
        half=energy(sd, 0.5),
        early_rescaled=pair / (k * (columns @ columns)),
        # Half listen, half probe. At tau=1 any half can listen.
        half_readers=float(single[k // 2 - 1]),
        best_single=float(min(single)),
        single_readers=int(d[np.argmin(single)]),
        early=16 * value,
        trials_early=U.shape[1],
        readers_early=np.count_nonzero(np.linalg.norm(W, axis=1)),
        clean=16 * ((1 + np.sqrt(1 + k)) / k) ** 2,
        save_fixed_pct=100 * (1 - pair / fixed),
        save_meter_pct=100 * (1 - pair / meter),
    )
    row["save_separate_pct"] = 100 * (1 - pair / row["separate"])
    row["save_retune_pct"] = 100 * (1 - pair / row["same_split"])
    row["save_half_pct"] = 100 * (1 - pair / row["half"])
    row["save_timing_pct"] = 100 * (1 - row["early"] / pair)
    row["save_roles_pct"] = 100 * (1 - row["best_single"] / row["half_readers"])
    row["save_single_pct"] = 100 * (1 - row["early"] / row["best_single"])
    row["retune_upper_pct"] = 100 * (
        1
        - 1 / (1 + (x - row["x_fixed"]) ** 2 / (row["x_fixed"] * (1 - row["x_fixed"])))
    )
    assert row["save_retune_pct"] <= row["retune_upper_pct"] + 1e-10
    assert np.isclose(energy(sd, x), pair, rtol=1e-12, atol=1e-13)
    assert pair <= min(row["same_split"], row["separate"], meter, fixed) + 1e-11
    assert row["early"] <= min(row["best_single"], pair) + 1e-11
    assert row["early"] <= row["early_rescaled"] + 1e-11
    assert row["clean"] <= row["early"] + 1e-11
    for key in row:
        if key.endswith("_pct") and abs(row[key]) < 1e-12:
            row[key] = 0.0
    return row


def early_plans():
    for sd, names in [([1, 3], "AB"), ([1, 1, 3, 3], "ABCE")]:
        U, W, _ = early(sd)
        for (i, t), entry in np.ndenumerate(U):
            yield dict(
                k=len(sd),
                lateral=names[i],
                sd=sd[i],
                trial=t + 1,
                probe=entry + 0.0,
                weight=W[i, t],
            )


def threshold():
    for n in (1, 4):
        for k in range(3, 25):
            clean = ((np.sqrt(1 + k / n) + 1) / k) ** 2
            m = min(j for j in range(1, k + 1) if k * n <= 2 * j * n + j * j)

            def evaluate(good):
                return early([1] * good + [3] * (k - good), n)[2]

            at, below = evaluate(m), evaluate(m - 1)
            assert abs(at - clean) < 1e-12 and below > clean + 1e-12
            yield dict(
                k=k,
                n=n,
                min_good=m,
                clean=16 * clean,
                at=16 * at,
                below=16 * below,
                two_good=16 * evaluate(2),
            )


def patterns():
    for tau in (2, 3, 4):
        for ell, n in [(i, 1) for i in range(5)] + [(2, j) for j in (2, 4, 8, 16)]:
            sd = [1] * (4 - ell) + [tau] * ell
            f, m, p = [16 * solve(sd, r, n)[1][-1, 1] for r in RULES]
            yield dict(
                tau=tau,
                ell=ell,
                n=n,
                fixed=f,
                meter=m,
                pair=p,
                save_fixed_pct=100 * (1 - p / f),
                save_meter_pct=100 * (1 - p / m),
            )


def matrices():
    for k, labels in [(2, "AB"), (4, "ABCE")]:
        sd = [1] * (k // 2) + [3] * (k // 2)
        for rule in RULES:
            x, _ = solve(sd, rule)
            Z, U = weights(sd, x, rule), probes(k, x)
            for (i, j), z in np.ndenumerate(Z):
                yield dict(
                    k=k, rule=rule, row=labels[i], column=labels[j], Z=z, U=U[i, j]
                )


def latex(cases):
    """One source for the numeric entries of the English and Chinese tables."""
    lines = ["% Generated by audit/export.py"]
    a, b = [s for s in cases if s["tau"] == 3]
    for name, t in [("Six", a), ("Ten", b)]:
        for key, label, digits in [
            ("fixed", "Fixed", 3),
            ("meter", "Meter", 3),
            ("pair", "Pair", 3),
            ("x_pair", "Share", 6),
            ("one_update", "One", 6),
            ("updates", "Updates", 0),
            ("separate", "Separate", 3),
            ("same_split", "Frozen", 6),
            ("save_fixed_pct", "Save", 2),
            ("save_meter_pct", "Extra", 2),
            ("save_separate_pct", "Orth", 2),
            ("save_retune_pct", "Tune", 6),
            ("early", "Early", 6),
            ("early_rescaled", "Rescaled", 6),
            ("half_readers", "Listen", 6),
            ("save_roles_pct", "Roles", 2),
            ("best_single", "Single", 6),
            ("clean", "Clean", 6),
            ("half", "Half", 6),
            ("save_half_pct", "HalfGain", 2),
            ("save_timing_pct", "Timing", 2),
            ("save_single_pct", "Second", 2),
            ("retune_upper_pct", "TuneLimit", 5),
            ("one_bound_pct", "Bound", 6),
            ("one_excess_pct", "Excess", 6),
        ]:
            lines.append(rf"\newcommand{{\{label}{name}}}{{{t[key]:.{digits}f}}}")
    for key in ("fixed", "meter", "pair", "separate"):
        for name, t in [("Six", a), ("Ten", b)]:
            lines.append(rf"\newcommand{{\Full{key.title()}{name}}}{{{t[key]:.6f}}}")
    lines.append(r"\newcommand{\SweepRows}{%")
    for s, t in zip(cases[:5], cases[5:]):
        assert s["tau"] == t["tau"]
        cells = [f"{s['tau']:g}"]
        for row in (s, t):
            cells.extend(
                [
                    f"{row['pair']:.3f}",
                    f"{row['early']:.3f}",
                    str(row["updates"]),
                ]
            )
        lines.append(" & ".join(cells) + r"\\")
    lines.append("}")
    (OUT / "values.tex").write_text(
        "\n".join(lines) + "\n", encoding="utf8", newline="\n"
    )


if __name__ == "__main__":
    OUT.mkdir(exist_ok=True)
    traces = []
    cases = [case(k, t, traces) for k in (2, 4) for t in (1, 1.5, 2, 3, 4)]
    save("energy", cases)
    save("iterations", traces)
    save("sensitivity", list(patterns()))
    save("matrices", list(matrices()))
    save("early_plans", list(early_plans()))
    save("threshold", list(threshold()))
    latex(cases)
    print(f"Wrote six CSV files and values.tex to {OUT}.")
