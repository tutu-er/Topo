"""Solve a robust test and print the scaled probes with their energy bounds."""

import argparse

from .design import solve
from .proof import certify
from .risk import energy_bounds, policy

parser = argparse.ArgumentParser(description=__doc__)
parser.add_argument("bounds", nargs="+", type=float, help="local difference bounds b_i")
parser.add_argument("-n", type=int, default=1, help="number of outside meters")
parser.add_argument("--tol", type=float, default=1e-10)
parser.add_argument(
    "--alpha", type=float, default=0.10, help="target conditional error"
)
parser.add_argument("--sigma", type=float, default=1.0, help="contrast noise scale")
parser.add_argument("--deterministic", action="store_true")
args = parser.parse_args()
run = solve(args.bounds, args.n, args.tol)
bounds = certify(args.bounds, args.n, run)
energy = energy_bounds(args.bounds, args.n, run, args.alpha, not args.deterministic)
test = policy(args.bounds, args.n, run, args.alpha, args.sigma, not args.deterministic)
print("Unit gap in", bounds["distance"], "  minimum B/sigma^2 in", energy)
print("probe (trials are columns)\n", test.probe)
print("detector (last rows are outside the group)\n", test.decoder)
print("threshold", test.threshold, "  ramp width", test.width, "  fit", run.fit)
print(len(run.trace) - 1, "bisections,", run.reason, "  recovery", run.construction)
