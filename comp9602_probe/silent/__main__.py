"""Solve a normalized probe design and print a checkable gap."""

import argparse

from .design import solve
from .proof import certify

parser = argparse.ArgumentParser(description=__doc__)
parser.add_argument("bounds", nargs="+", type=float, help="difference bounds b_i")
parser.add_argument("-n", type=int, default=1, help="number of outside meters")
parser.add_argument("--tol", type=float, default=1e-9)
args = parser.parse_args()
run = solve(args.bounds, args.n, args.tol)
bounds = certify(args.bounds, args.n, run)
print("D in", bounds["distance"], "  limiting noise radius in", bounds["radius"])
print("probe (trials are columns)\n", run.probe)
print("detector (last rows are outside the group)\n", run.decoder)
print("nominal threshold", run.threshold, "  fit", run.fit)
print(len(run.trace) - 1, "bisections,", run.reason, "  recovery", run.construction)
