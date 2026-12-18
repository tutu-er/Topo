"""Solve a quality-budget game and print probes before reading the flags."""

import argparse
from fractions import Fraction as Q
import json

from .model import Game, solve, outward, required, uniform_bounds, fixed_score_bounds
from .policy import Plan
from .scores import score_count


def main():
    p = argparse.ArgumentParser(description=__doc__)
    p.add_argument("k", type=int, help="inside meters, one per affected lateral")
    p.add_argument("cap", type=Q, help="standard-deviation cap multiplier, at least 1")
    p.add_argument("-n", type=int, default=1, help="protected reference meters")
    p.add_argument("--bad", type=int, help="integer budget, half by default")
    p.add_argument("--flags", type=Q, nargs="+", help="observed precisions, e.g. 1 1/9")
    p.add_argument("--alpha", type=Q, default=Q(1, 10))
    p.add_argument("--sigma", type=float, default=1.0)
    p.add_argument("--tol", type=Q, default=Q(1, 10**12))
    args = p.parse_args()
    try:
        game = Game.with_cap(args.k, args.cap, args.n, args.bad)
        run = solve(game, args.tol)
        plan = Plan.tagged(run, args.alpha, args.sigma)
        f, senders = game.single()
        out = dict(
            steps=run.steps,
            tagged_energy_over_sigma2=outward(run.energy(args.alpha)),
            single_energy_over_sigma2=float(required(args.alpha) / f),
            single_senders=senders,
            binary_flag_min_linear_scores=score_count(game),
            fixed_score_energy_over_sigma2=outward(
                [required(args.alpha) * x for x in fixed_score_bounds(game)]
            ),
            share=plan.share,
            probe=plan.inputs.tolist(),
        )
        if args.flags is not None:
            test = plan.decode(args.flags)
            out["tagged_rule"] = dict(
                score=test.score.tolist(),
                threshold=test.threshold,
                uniform_width=test.width,
            )
        if game.bad * 2 == game.k or game.bad in (0, game.k) or game.eta == 1:
            out["untagged_energy_over_sigma2"] = outward(
                [required(args.alpha) * x for x in uniform_bounds(game)]
            )
        print(json.dumps(out, indent=2, allow_nan=False))
    except ValueError as e:
        p.error(str(e))


if __name__ == "__main__":
    main()
